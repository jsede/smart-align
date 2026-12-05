"""
Liftover and coordinate mapping module for Smart-Align.
Maps coordinates between a reference genome and query genomes using fast MAFFT alignment.
"""
from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple
from urllib.parse import unquote

from smart_align.codon import reverse_complement, translate_dna
from smart_align.models import (
    ExternalToolError,
    FeatureSpan,
    ViralRecord,
    bio_order_indices,
    resolve_executable,
    resolve_feature_bio_5p_phase,
    run_external_command,
)


def find_miniprot(explicit_path: Optional[str] = None) -> Optional[str]:
    """
    Locates the miniprot executable.
    If `explicit_path` is provided and missing/non-executable, raises ExternalToolError(is_missing_binary=True).
    Otherwise returns resolved path or None if not installed.
    """
    if explicit_path is not None:
        resolved = resolve_executable(explicit_path)
        if not resolved:
            raise ExternalToolError(
                f"Miniprot binary '{explicit_path}' not found or not executable.",
                cmd=[explicit_path],
                is_missing_binary=True,
            )
        return resolved
    return resolve_executable("miniprot")


class LiftoverError(ExternalToolError):
    """Raised when pairwise MAFFT liftover fails or produces invalid output."""

    def __init__(
        self,
        message: str,
        cmd: Optional[List[str]] = None,
        returncode: Optional[int] = None,
        stderr: str = "",
        is_missing_binary: bool = False,
    ):
        super().__init__(
            message,
            cmd=cmd,
            returncode=returncode,
            stderr=stderr,
            is_missing_binary=is_missing_binary,
        )


class PairwiseLiftover:
    """
    Computes and caches coordinate mappings between a reference sequence and a query sequence.
    """
    def __init__(self, ref_seq: str, query_seq: str, mafft_bin: str = "mafft", accuracy: str = "default"):
        self.ref_seq = ref_seq.upper()
        self.query_seq = query_seq.upper()
        self.mafft_bin = mafft_bin
        self.accuracy = accuracy
        self._ref_to_col: List[int] = []
        self._col_to_query: List[int] = []
        self._query_to_col: List[int] = []
        self._col_to_ref: List[int] = []
        self._ref_aln: str = ""
        self._query_aln: str = ""
        self._aligned = False

    def release_alignments(self) -> None:
        """
        Frees large pairwise alignment strings and coordinate lookup tables while
        keeping sequence inputs and scalar config intact for lazy re-alignment.
        """
        self._ref_to_col = []
        self._col_to_query = []
        self._query_to_col = []
        self._col_to_ref = []
        self._ref_aln = ""
        self._query_aln = ""
        self._aligned = False

    def _align(self) -> None:
        if self._aligned:
            return

        # If sequences are identical
        if self.ref_seq == self.query_seq:
            self._ref_to_col = list(range(len(self.ref_seq) + 1))
            self._col_to_query = list(range(len(self.ref_seq) + 1))
            self._query_to_col = list(range(len(self.query_seq) + 1))
            self._col_to_ref = list(range(len(self.ref_seq) + 1))
            self._aligned = True
            return

        # If query is empty
        if not self.query_seq:
            self._ref_to_col = [0] * (len(self.ref_seq) + 1)
            self._col_to_query = [0] * (len(self.ref_seq) + 1)
            self._query_to_col = [0]
            self._col_to_ref = [0] * (len(self.ref_seq) + 1)
            self._aligned = True
            return

        # Run fast pairwise MAFFT
        with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fasta") as f:
            f.write(f">ref\n{self.ref_seq}\n>query\n{self.query_seq}\n")
            tmp_fasta = f.name

        try:
            preset_flags = ["--retree", "2"] if self.accuracy == "fast" else ["--auto"]
            cmd = [self.mafft_bin, *preset_flags, "--quiet", tmp_fasta]
            try:
                proc = run_external_command(cmd, context="Liftover MAFFT")
            except ExternalToolError as exc:
                is_missing = exc.is_missing_binary or (
                    exc.returncode is None and isinstance(exc.__cause__, OSError)
                )
                raise LiftoverError(
                    str(exc),
                    cmd=exc.cmd,
                    returncode=exc.returncode,
                    stderr=exc.stderr,
                    is_missing_binary=is_missing,
                ) from exc
            output = proc.stdout
            stderr_text = (proc.stderr or "").strip()
        finally:
            try:
                Path(tmp_fasta).unlink()
            except Exception:
                pass

        # Parse aligned FASTA
        ref_aln_parts = []
        query_aln_parts = []
        curr = None
        for line in output.splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header_id = line[1:].strip().split()[0]
                curr = "ref" if header_id == "ref" else ("query" if header_id == "query" else None)
            elif curr == "ref":
                ref_aln_parts.append(line.upper())
            elif curr == "query":
                query_aln_parts.append(line.upper())

        ref_aln = "".join(ref_aln_parts)
        query_aln = "".join(query_aln_parts)

        if not ref_aln or not query_aln or len(ref_aln) != len(query_aln):
            raise LiftoverError(
                f"Liftover MAFFT produced invalid or empty alignment "
                f"(ref_aln_len={len(ref_aln)}, query_aln_len={len(query_aln)})."
                + (f"\nStderr:\n{stderr_text}" if stderr_text else ""),
                cmd=cmd,
                returncode=0,
                stderr=stderr_text,
            )
        if ref_aln.replace("-", "") != self.ref_seq or query_aln.replace("-", "") != self.query_seq:
            raise LiftoverError(
                "Liftover MAFFT alignment failed lossless sequence verification against inputs."
                + (f"\nStderr:\n{stderr_text}" if stderr_text else ""),
                cmd=cmd,
                returncode=0,
                stderr=stderr_text,
            )

        # Build column maps
        aln_len = len(ref_aln)
        self._col_to_query = [0] * (aln_len + 1)
        self._col_to_ref = [0] * (aln_len + 1)
        self._ref_to_col = [0] * (len(self.ref_seq) + 1)
        self._query_to_col = [0] * (len(self.query_seq) + 1)

        ref_pos = 0
        query_pos = 0
        for col in range(aln_len):
            self._col_to_ref[col] = ref_pos
            self._col_to_query[col] = query_pos
            if ref_pos < len(self.ref_seq) and ref_aln[col] != "-":
                self._ref_to_col[ref_pos] = col
                ref_pos += 1
            if query_pos < len(self.query_seq) and query_aln[col] != "-":
                self._query_to_col[query_pos] = col
                query_pos += 1

        self._col_to_ref[aln_len] = ref_pos
        self._col_to_query[aln_len] = query_pos
        self._ref_to_col[len(self.ref_seq)] = aln_len
        self._query_to_col[len(self.query_seq)] = aln_len
        self._ref_aln = ref_aln
        self._query_aln = query_aln
        self._aligned = True

    def compute_span_identity(self, ref_start: int, ref_end: int) -> float:
        """Computes pairwise nucleotide percent identity across [ref_start, ref_end)."""
        self._align()
        if ref_end <= ref_start:
            return 0.0
        if self.ref_seq == self.query_seq:
            return 100.0
        if not self.query_seq or not self._ref_aln:
            return 0.0
        rs = max(0, min(ref_start, len(self.ref_seq)))
        re_ = max(rs, min(ref_end, len(self.ref_seq)))
        c0 = self._ref_to_col[rs]
        c1 = self._ref_to_col[re_]
        if c1 <= c0:
            return 0.0
        ra = self._ref_aln[c0:c1]
        qa = self._query_aln[c0:c1]
        matches = 0
        cols = 0
        for a, b in zip(ra, qa):
            if a != "-" or b != "-":
                cols += 1
                if a == b:
                    matches += 1
        return (100.0 * matches / cols) if cols > 0 else 0.0

    def map_ref_position(self, ref_pos: int) -> int:
        """Maps a 0-based reference coordinate to 0-based query coordinate."""
        self._align()
        ref_pos = max(0, min(ref_pos, len(self.ref_seq)))
        if not self._ref_to_col:
            return 0
        col = self._ref_to_col[ref_pos]
        return self._col_to_query[col]

    def map_ref_span(self, ref_start: int, ref_end: int) -> Tuple[int, int]:
        """Maps a [start, end) 0-based reference interval to query coordinates."""
        q_start = self.map_ref_position(ref_start)
        q_end = self.map_ref_position(ref_end)
        if q_end < q_start:
            q_end = q_start
        return q_start, q_end

    def map_query_position(self, query_pos: int) -> int:
        """Maps a 0-based query coordinate to 0-based reference coordinate."""
        self._align()
        query_pos = max(0, min(query_pos, len(self.query_seq)))
        if not self._query_to_col:
            return 0
        col = self._query_to_col[query_pos]
        return self._col_to_ref[col]

    def map_query_span(self, query_start: int, query_end: int) -> Tuple[int, int]:
        """Maps a [start, end) 0-based query interval to reference coordinates."""
        r_start = self.map_query_position(query_start)
        r_end = self.map_query_position(query_end)
        if r_end < r_start:
            r_end = r_start
        return r_start, r_end

    def aligned_ref_coverage_for_query_span(
        self,
        query_start: int,
        query_end: int,
        ref_bounds: Optional[Tuple[int, int]] = None,
    ) -> Tuple[int, float]:
        """
        Counts aligned non-gap reference bases paired with [query_start, query_end) columns
        (optionally restricted to `ref_bounds = (r_lo, r_hi)`), and computes pairwise NT
        identity fraction in [0.0, 1.0] across those columns.
        """
        self._align()
        if query_end <= query_start or not self.query_seq:
            return 0, 0.0
        qs = max(0, min(query_start, len(self.query_seq)))
        qe = max(qs, min(query_end, len(self.query_seq)))
        if qe <= qs:
            return 0, 0.0
        if self.ref_seq == self.query_seq:
            if ref_bounds is not None:
                r_lo, r_hi = ref_bounds
                ov = max(0, min(qe, r_hi) - max(qs, r_lo))
                return ov, (1.0 if ov > 0 else 0.0)
            return qe - qs, 1.0
        if not self._ref_aln or not self._query_aln:
            return 0, 0.0

        c0 = self._query_to_col[qs]
        c1 = self._query_to_col[qe]
        if c1 <= c0:
            return 0, 0.0

        r_lo = ref_bounds[0] if ref_bounds is not None else 0
        r_hi = ref_bounds[1] if ref_bounds is not None else len(self.ref_seq)

        paired_ref_bases = 0
        matches = 0
        cols = 0
        for col in range(c0, c1):
            ra = self._ref_aln[col]
            qa = self._query_aln[col]
            ref_pos = self._col_to_ref[col]
            if ra != "-":
                if ref_pos < r_lo or ref_pos >= r_hi:
                    continue
                if qa != "-":
                    paired_ref_bases += 1
            if ra != "-" or qa != "-":
                cols += 1
                if ra == qa:
                    matches += 1
        ident = (matches / cols) if cols > 0 else 0.0
        return paired_ref_bases, ident

    def aligned_query_coverage_for_ref_span(
        self,
        ref_start: int,
        ref_end: int,
    ) -> Tuple[int, float]:
        """
        Counts aligned non-gap query bases paired with [ref_start, ref_end) columns
        and computes pairwise NT identity fraction in [0.0, 1.0] across those columns.
        """
        self._align()
        if ref_end <= ref_start or not self.query_seq:
            return 0, 0.0
        rs = max(0, min(ref_start, len(self.ref_seq)))
        re_ = max(rs, min(ref_end, len(self.ref_seq)))
        if re_ <= rs:
            return 0, 0.0
        if self.ref_seq == self.query_seq:
            return re_ - rs, 1.0
        if not self._ref_aln or not self._query_aln:
            return 0, 0.0

        c0 = self._ref_to_col[rs]
        c1 = self._ref_to_col[re_]
        if c1 <= c0:
            return 0, 0.0

        paired_q_bases = 0
        matches = 0
        cols = 0
        for col in range(c0, c1):
            ra = self._ref_aln[col]
            qa = self._query_aln[col]
            if ra != "-" and qa != "-":
                paired_q_bases += 1
            if ra != "-" or qa != "-":
                cols += 1
                if ra == qa:
                    matches += 1
        ident = (matches / cols) if cols > 0 else 0.0
        return paired_q_bases, ident

    def aligned_query_span_identity(self) -> Tuple[int, int, float, float]:
        """
        Computes (ref_start, ref_end, pct_identity, query_cov_ratio) over the aligned
        span of `query_seq` inside `ref_seq`, excluding leading/trailing query-gap flanks.
        Trims up to 10% (or at least 12 nt) at each query terminus across >= 25-column
        reference gaps to avoid MAFFT single-base terminal peeling artifacts.
        """
        self._align()
        qlen = len(self.query_seq)
        if not qlen or not self.ref_seq:
            return 0, 0, 0.0, 0.0
        if self.ref_seq == self.query_seq:
            return 0, len(self.ref_seq), 100.0, 1.0
        if not self._ref_aln or not self._query_aln:
            return 0, 0, 0.0, 0.0

        max_trim = min(qlen // 4, max(12, qlen // 10))
        i_lo = 0
        for i in range(max_trim):
            if self._query_to_col[i + 1] - self._query_to_col[i] - 1 >= 25:
                i_lo = i + 1
        i_hi = qlen - 1
        for i in range(qlen - 1, qlen - 1 - max_trim, -1):
            if self._query_to_col[i] - self._query_to_col[i - 1] - 1 >= 25:
                i_hi = i - 1
        if i_hi < i_lo:
            i_lo, i_hi = 0, qlen - 1

        c0 = self._query_to_col[i_lo]
        c1 = self._query_to_col[i_hi] + 1
        if c1 <= c0:
            return 0, 0, 0.0, 0.0
        rs = self._col_to_ref[c0]
        re_ = self._col_to_ref[c1]
        ra = self._ref_aln[c0:c1]
        qa = self._query_aln[c0:c1]
        matches = 0
        cols = 0
        for a, b in zip(ra, qa):
            if a != "-" or b != "-":
                cols += 1
                if a == b:
                    matches += 1
        ident = (100.0 * matches / cols) if cols > 0 else 0.0
        cov_ratio = (i_hi - i_lo + 1) / max(1, re_ - rs)
        return rs, re_, ident, cov_ratio


def liftover_features(
    ref_record: ViralRecord,
    query_record: ViralRecord,
    mafft_bin: str = "mafft"
) -> List[FeatureSpan]:
    """
    Lifts over all annotated features from ref_record onto query_record.
    Adjusts codon phases and marks partial spans if truncated.
    """
    liftover = PairwiseLiftover(ref_record.seq, query_record.seq, mafft_bin=mafft_bin)
    lifted_features: List[FeatureSpan] = []

    for f in ref_record.features:
        if f.feature_type == "source":
            continue

        q_s, q_e = liftover.map_ref_span(f.start, f.end)

        # If sub_locations exist (e.g. join ribosomal slippage)
        q_sub_locs: List[Tuple[int, int]] = []
        if f.sub_locations:
            for s, e in f.sub_locations:
                qs, qe = liftover.map_ref_span(s, e)
                q_sub_locs.append((qs, qe))

        is_part_start = f.is_partial_start or (q_s == 0 and f.start > 0)
        is_part_end = f.is_partial_end or (q_e == len(query_record.seq) and f.end < len(ref_record.seq))

        new_feat = FeatureSpan(
            feature_type=f.feature_type,
            start=q_s,
            end=q_e,
            strand=f.strand,
            qualifiers={k: list(v) for k, v in f.qualifiers.items()},
            is_partial_start=is_part_start,
            is_partial_end=is_part_end,
            sub_locations=q_sub_locs,
            phase=f.phase,
        )
        # Add liftover note
        if "note" not in new_feat.qualifiers:
            new_feat.qualifiers["note"] = []
        new_feat.qualifiers["note"].append(f"Inferred via homology liftover from {ref_record.id}")

        lifted_features.append(new_feat)

    return lifted_features


def _reverse_complement(seq: str) -> str:
    return reverse_complement(seq)


def _extract_cds_coding_nt(
    record: ViralRecord,
    feat: FeatureSpan,
    circular: bool = False,
) -> str:
    seq_len = len(record.seq)
    eff_circular = circular or feat.origin_wrapped
    subs = list(feat.sub_locations) if feat.sub_locations else [(feat.start, feat.end)]
    if feat.sub_locations and len(subs) > 1:
        order = bio_order_indices(feat, seq_len=seq_len, circular=eff_circular)
        ordered_subs = [subs[i] for i in order]
    else:
        ordered_subs = subs
    parts = [
        _reverse_complement(record.seq[s:e]) if feat.strand == -1 else record.seq[s:e]
        for s, e in ordered_subs
    ]
    nt = "".join(parts)
    eff_phase = resolve_feature_bio_5p_phase(feat, seq_len=seq_len, circular=eff_circular)
    if 0 < eff_phase < len(nt):
        nt = nt[eff_phase:]
    return nt


def parse_miniprot_gff3(gff_text: str) -> Dict[Tuple[str, str], FeatureSpan]:
    """
    Parses `miniprot --gff-only` output into best FeatureSpan per (target_seqid, prot_id).
    """
    mrnas: Dict[str, Dict[str, object]] = {}
    cds_by_parent: Dict[str, List[Tuple[int, int, int]]] = {}

    for raw_line in gff_text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 9:
            continue
        seqid, _src, ftype, start_s, end_s, score_s, strand_ch, phase_ch, attr_str = cols[:9]
        if ftype not in ("mRNA", "CDS"):
            continue
        try:
            s0 = int(start_s) - 1
            e0 = int(end_s)
        except ValueError:
            continue
        strand = -1 if strand_ch == "-" else 1
        attrs: Dict[str, str] = {}
        for item in attr_str.split(";"):
            item = item.strip()
            if "=" in item:
                k, v = item.split("=", 1)
                attrs[unquote(k.strip())] = unquote(v.strip())

        if ftype == "mRNA":
            mrna_id = attrs.get("ID", "")
            if not mrna_id:
                continue
            target_raw = attrs.get("Target", "")
            prot_id = target_raw.split()[0] if target_raw else ""
            if not prot_id:
                continue
            try:
                identity = float(attrs.get("Identity", "0.0"))
            except ValueError:
                identity = 0.0
            try:
                rank = int(attrs.get("Rank", "999"))
            except ValueError:
                rank = 999
            try:
                score_val = float(score_s)
            except ValueError:
                score_val = 0.0
            mrnas[mrna_id] = {
                "seqid": seqid,
                "prot_id": prot_id,
                "strand": strand,
                "start": s0,
                "end": e0,
                "identity": identity,
                "rank": rank,
                "score": score_val,
                "target": target_raw,
            }
        elif ftype == "CDS":
            parent = attrs.get("Parent", "")
            if not parent:
                continue
            try:
                phase = int(phase_ch) % 3
            except ValueError:
                phase = 0
            for pid in parent.split(","):
                pid = pid.strip()
                if pid:
                    cds_by_parent.setdefault(pid, []).append((s0, e0, phase))

    best_hits: Dict[Tuple[str, str], Tuple[Tuple[int, float, float, float, int], FeatureSpan]] = {}
    for mrna_id, info in mrnas.items():
        segs = cds_by_parent.get(mrna_id, [])
        if not segs:
            continue
        segs_sorted = sorted(segs, key=lambda x: (x[0], x[1]))
        strand = int(info["strand"])  # type: ignore[arg-type]
        sub_locs = [(s, e) for s, e, _ in segs_sorted]
        root_phase = segs_sorted[-1][2] if strand == -1 else segs_sorted[0][2]
        total_len = sum(max(0, e - s) for s, e in sub_locs)
        identity = float(info["identity"])  # type: ignore[arg-type]
        rank = int(info["rank"])  # type: ignore[arg-type]
        score_val = float(info["score"])  # type: ignore[arg-type]
        seqid = str(info["seqid"])
        prot_id = str(info["prot_id"])

        feat = FeatureSpan(
            feature_type="CDS",
            start=min(s for s, _ in sub_locs),
            end=max(e for _, e in sub_locs),
            strand=strand,
            qualifiers={
                "gene": [prot_id],
                "miniprot_identity": [f"{identity:.4f}"],
                "Target": [str(info["target"])],
            },
            sub_locations=sub_locs,
            phase=root_phase,
        )
        rank_key = (
            1 if rank == 1 else 0,
            identity * total_len,
            score_val,
            identity,
            -feat.start,
        )
        key = (seqid, prot_id)
        if key not in best_hits or rank_key > best_hits[key][0]:
            best_hits[key] = (rank_key, feat)

    return {k: v[1] for k, v in best_hits.items()}


def run_miniprot_boundary_transfer(
    ref_record: ViralRecord,
    query_records: List[ViralRecord],
    miniprot_bin: str,
    genetic_code: int = 1,
    threads: int = 4,
    target_feat_indices: Optional[Set[int]] = None,
    circular: bool = False,
) -> Dict[Tuple[str, int], FeatureSpan]:
    """
    Runs `miniprot --gff-only` to transfer reference CDS boundaries onto query genomes.
    Returns mapping `(query_record_id, ref_cds_feat_idx) -> FeatureSpan`.
    """
    ref_cds = ref_record.get_cds_features()
    if not ref_cds or not query_records:
        return {}

    prot_entries: List[Tuple[str, str]] = []
    for feat_idx, feat in enumerate(ref_cds):
        if target_feat_indices is not None and feat_idx not in target_feat_indices:
            continue
        coding_nt = _extract_cds_coding_nt(ref_record, feat, circular=circular)
        aa = translate_dna(coding_nt, table=genetic_code, allow_partial=False)
        if aa.endswith("*"):
            aa = aa[:-1]
        aa = aa.replace("*", "X")
        if len(aa) < 5:
            continue
        prot_entries.append((f"ref_cds_{feat_idx}", aa))

    if not prot_entries:
        return {}

    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".faa") as f_prot:
        for pid, aa in prot_entries:
            f_prot.write(f">{pid}\n{aa}\n")
        tmp_prot = f_prot.name

    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fna") as f_target:
        for rec in query_records:
            f_target.write(f">{rec.id}\n{rec.seq}\n")
        tmp_target = f_target.name

    try:
        cmd = [
            miniprot_bin,
            "--gff",
            "--gff-only",
            "-t",
            str(max(1, threads)),
            tmp_target,
            tmp_prot,
        ]
        proc = run_external_command(cmd, context="Miniprot boundary transfer")
        parsed = parse_miniprot_gff3(proc.stdout)
    finally:
        for p_tmp in (tmp_prot, tmp_target):
            try:
                Path(p_tmp).unlink()
            except Exception:
                pass

    results: Dict[Tuple[str, int], FeatureSpan] = {}
    for (seqid, prot_id), feat in parsed.items():
        if prot_id.startswith("ref_cds_"):
            try:
                f_idx = int(prot_id.split("ref_cds_", 1)[1])
                results[(seqid, f_idx)] = feat
            except ValueError:
                continue
    return results
