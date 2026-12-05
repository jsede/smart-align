"""
Stitcher and Coordinate Projector for Smart-Align.
Concatenates aligned blocks into a complete multiple sequence alignment,
verifies 100% lossless sequence reconstruction, and projects all original features
onto the alignment coordinates for seamless Geneious compatibility.
"""
from __future__ import annotations

import re
import statistics
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from smart_align.codon import reverse_complement, translate_codon
from smart_align.models import (
    AlignedBlock,
    AlignmentResult,
    FeatureSpan,
    GenomeBlock,
    TransformRecord,
    ViralRecord,
    bio_order_indices,
    resolve_feature_bio_5p_phase,
    validate_records,
)


def build_raw_to_aln_map(raw_seq: str, aln_seq: str) -> List[int]:
    """
    Constructs a lookup table mapping 0-based ungapped raw sequence indices
    to 0-based gapped alignment indices.
    """
    raw_len = len(raw_seq)
    aln_len = len(aln_seq)
    raw_to_aln = [0] * (raw_len + 1)

    raw_idx = 0
    for aln_idx, char in enumerate(aln_seq):
        if raw_idx < raw_len and char != "-":
            raw_to_aln[raw_idx] = aln_idx
            raw_idx += 1

    raw_to_aln[raw_len] = aln_len
    return raw_to_aln


def project_features_to_alignment(
    record: ViralRecord,
    aligned_seq: str
) -> List[FeatureSpan]:
    """
    Projects all features of a ViralRecord onto the gapped alignment coordinate system.
    """
    raw_to_aln = build_raw_to_aln_map(record.seq, aligned_seq)
    projected: List[FeatureSpan] = []

    for f in record.features:
        if f.feature_type == "source":
            continue

        orig_s = max(0, min(f.start, len(record.seq)))
        orig_e = max(0, min(f.end, len(record.seq)))

        new_s = raw_to_aln[orig_s]
        new_e = raw_to_aln[orig_e - 1] + 1 if orig_e > orig_s else new_s

        new_subs: List[Tuple[int, int]] = []
        if f.sub_locations:
            for s, e in f.sub_locations:
                s_bound = max(0, min(s, len(record.seq)))
                e_bound = max(0, min(e, len(record.seq)))
                sub_s = raw_to_aln[s_bound]
                sub_e = raw_to_aln[e_bound - 1] + 1 if e_bound > s_bound else sub_s
                new_subs.append((sub_s, sub_e))

        new_f = FeatureSpan(
            feature_type=f.feature_type,
            start=new_s,
            end=new_e,
            strand=f.strand,
            qualifiers={k: list(v) for k, v in f.qualifiers.items()},
            is_partial_start=f.is_partial_start,
            is_partial_end=f.is_partial_end,
            sub_locations=new_subs,
            phase=f.phase,
            sub_phases=list(f.sub_phases),
            origin_wrapped=f.origin_wrapped,
        )
        projected.append(new_f)

    return projected


def stitch_alignment(
    aligned_blocks: List[AlignedBlock],
    original_records: List[ViralRecord],
    verify_lossless: bool = True,
    project_annotations: bool = True,
    transforms: Optional[Dict[str, TransformRecord]] = None,
    segment_id: Optional[str] = None,
) -> AlignmentResult:
    """
    Stitches aligned blocks into a single complete Multiple Sequence Alignment.
    """
    if not aligned_blocks:
        raise ValueError("No aligned blocks to stitch.")

    validate_records(original_records)
    if len(aligned_blocks) >= 2:
        from smart_align.aligner import reconcile_split_codon_seams

        reconcile_split_codon_seams(None, aligned_blocks)
    aligned_records: List[ViralRecord] = []

    # Compute total aligned length from blocks
    total_aln_len = sum(b.aligned_length for b in aligned_blocks)

    for r in original_records:
        # Concatenate aligned parts for record r
        seq_parts = [b.aligned_seqs.get(r.id, "-" * b.aligned_length) for b in aligned_blocks]
        full_aln_seq = "".join(seq_parts)

        # Invariant Check: Lossless Reconstruction
        if verify_lossless:
            ungapped = full_aln_seq.replace("-", "")
            if ungapped != r.seq:
                diff_len = len(ungapped) - len(r.seq)
                raise AssertionError(
                    f"Lossless alignment check failed for record '{r.id}'! "
                    f"Original len={len(r.seq)}, ungapped len={len(ungapped)} (diff={diff_len})."
                )

        # Project annotations to alignment coordinates
        if project_annotations:
            aln_features = project_features_to_alignment(r, full_aln_seq)
        else:
            aln_features = [f.copy() for f in r.features]

        new_rec = ViralRecord(
            id=r.id,
            name=r.name,
            description=r.description,
            seq=full_aln_seq,
            features=aln_features,
            metadata=dict(r.metadata),
        )
        aligned_records.append(new_rec)

    # Compute QC metrics & rectangular (block x record) QC records
    num_cds_blocks = sum(1 for b in aligned_blocks if b.block_type in ("CDS", "CDS_OVERLAP"))
    num_overlap_blocks = sum(1 for b in aligned_blocks if b.block_type == "CDS_OVERLAP")
    num_nc_blocks = len(aligned_blocks) - num_cds_blocks

    qc_records: List[Dict[str, Any]] = []
    cls_counts: Counter = Counter()

    for b in aligned_blocks:
        if b.block_type not in ("CDS", "CDS_OVERLAP"):
            continue
        metrics = b.metrics or {}
        qc_per_seq: Dict[str, Dict[str, Any]] = metrics.get("qc_per_seq", {})
        gene_name = str(metrics.get("gene_name") or metrics.get("priority_gene") or b.name)

        # Gather per-record base QC values and pairwise identity for cohort outlier detection
        block_rows: List[Dict[str, Any]] = []
        non_empty_idents: List[float] = []
        ref_aln_str = ""
        for tier_pref in ("REFERENCE", "OWN_CDS"):
            for r in original_records:
                s_aln = b.aligned_seqs.get(r.id, "")
                if s_aln.replace("-", "") and qc_per_seq.get(r.id, {}).get("boundary_source") == tier_pref:
                    ref_aln_str = s_aln
                    break
            if ref_aln_str:
                break
        if not ref_aln_str:
            for r in original_records:
                s_aln = b.aligned_seqs.get(r.id, "")
                if s_aln.replace("-", ""):
                    ref_aln_str = s_aln
                    break

        if b.ref_end > b.ref_start:
            ref_len_b = b.ref_end - b.ref_start
        else:
            rep_nt_len = int(metrics.get("rep_nt_len") or 0)
            if rep_nt_len > 0:
                ref_len_b = rep_nt_len
            elif ref_aln_str:
                ref_len_b = max(1, len(ref_aln_str.replace("-", "")))
            else:
                ref_len_b = max(1, max((len(s.replace("-", "")) for s in b.aligned_seqs.values()), default=1))

        for r in original_records:
            aln_slice = b.aligned_seqs.get(r.id, "-" * b.aligned_length)
            ungapped_slice = aln_slice.replace("-", "")
            seq_nt_len = len(ungapped_slice)
            q_info = qc_per_seq.get(r.id, {})

            seq_start = int(q_info.get("seq_start", 0))
            seq_end = int(q_info.get("seq_end", seq_nt_len))
            completeness = min(100.0, 100.0 * seq_nt_len / ref_len_b) if seq_nt_len > 0 else 0.0
            internal_stops = int(q_info.get("internal_stops", 0))
            frameshift_count = int(q_info.get("frameshifts", 0))
            pct_n = (100.0 * ungapped_slice.count("N") / seq_nt_len) if seq_nt_len > 0 else 0.0

            lo_ident_val = q_info.get("liftover_identity")
            if lo_ident_val is None:
                if seq_nt_len > 0 and ref_aln_str and len(ref_aln_str) == len(aln_slice):
                    matches = 0
                    cols = 0
                    for a, c in zip(ref_aln_str, aln_slice):
                        if a != "-" or c != "-":
                            cols += 1
                            if a == c:
                                matches += 1
                    lo_ident = (100.0 * matches / cols) if cols > 0 else 0.0
                else:
                    lo_ident = 0.0
            else:
                lo_ident = float(lo_ident_val)

            if seq_nt_len > 0:
                non_empty_idents.append(lo_ident)

            boundary_source = str(q_info.get("boundary_source", "LIFTOVER"))
            b_delta_5p = q_info.get("boundary_delta_5p")
            b_delta_3p = q_info.get("boundary_delta_3p")
            lo_delta_5p = int(q_info.get("liftover_delta_5p", 0))
            lo_delta_3p = int(q_info.get("liftover_delta_3p", 0))
            overrun_trimmed = int(q_info.get("overrun_nt", 0))
            classification = str(q_info.get("classification", "INTACT" if seq_nt_len > 0 else "ABSENT"))
            cls_counts[classification] += 1
            tf = transforms.get(r.id) if transforms else None
            flipped_str = "true" if (tf and tf.flipped) else "false"
            rot_offset = int(tf.rotation_offset) if tf else 0
            seg_val = (tf.segment_id if tf and tf.segment_id is not None else segment_id) or "NA"

            block_rows.append(
                {
                    "record_id": r.id,
                    "block_name": b.name,
                    "block_type": b.block_type,
                    "gene_name": gene_name,
                    "ref_start": b.ref_start,
                    "ref_end": b.ref_end,
                    "seq_start": seq_start,
                    "seq_end": seq_end,
                    "seq_nt_len": seq_nt_len,
                    "completeness": round(completeness, 2),
                    "internal_stops": internal_stops,
                    "frameshift_count": frameshift_count,
                    "pct_n": round(pct_n, 2),
                    "liftover_identity": round(lo_ident, 2),
                    "boundary_source": boundary_source,
                    "boundary_delta_5p": b_delta_5p if b_delta_5p is not None else "NA",
                    "boundary_delta_3p": b_delta_3p if b_delta_3p is not None else "NA",
                    "liftover_delta_5p": lo_delta_5p,
                    "liftover_delta_3p": lo_delta_3p,
                    "overrun_trimmed_nt": overrun_trimmed,
                    "classification": classification,
                    "outlier_flags": "NONE",
                    "flipped": flipped_str,
                    "rotation_offset": rot_offset,
                    "segment_id": seg_val,
                    "_non_collinear": bool(q_info.get("non_collinear", False)),
                }
            )

        # Compute cohort median & scaled MAD for IDENTITY_OUTLIER
        med_ident = statistics.median(non_empty_idents) if non_empty_idents else 100.0
        if len(non_empty_idents) >= 3:
            abs_devs = [abs(x - med_ident) for x in non_empty_idents]
            scaled_mad = 1.4826 * statistics.median(abs_devs)
            ident_cutoff = med_ident - max(5.0, 3.0 * scaled_mad)
        else:
            ident_cutoff = -1.0

        for row in block_rows:
            flags: List[str] = []
            d5 = row["boundary_delta_5p"]
            d3 = row["boundary_delta_3p"]
            if (d5 != "NA" and abs(int(d5)) > 15) or (d3 != "NA" and abs(int(d3)) > 15):
                flags.append("HIGH_BOUNDARY_DELTA")
            if abs(int(row["liftover_delta_5p"])) > 15 or abs(int(row["liftover_delta_3p"])) > 15:
                flags.append("HIGH_LIFTOVER_DRIFT")
            if row["seq_nt_len"] > 0 and len(non_empty_idents) >= 3 and row["liftover_identity"] < ident_cutoff:
                flags.append("IDENTITY_OUTLIER")
            if row["pct_n"] >= 5.0:
                flags.append("HIGH_N_CONTENT")
            if 0 < row["completeness"] < 80.0:
                flags.append("LOW_COMPLETENESS")
            if row["frameshift_count"] >= 2 or (row["frameshift_count"] >= 1 and row["seq_nt_len"] < 150):
                flags.append("HIGH_FRAMESHIFT_DENSITY")
            if row["internal_stops"] >= 1:
                flags.append("PREMATURE_STOP")
            if row["classification"] in ("ABSENT", "DEGRADED"):
                flags.append("ABSENT_OR_DEGRADED")
            if row.pop("_non_collinear", False):
                flags.append("NON_COLLINEAR")

            row["outlier_flags"] = ",".join(sorted(flags)) if flags else "NONE"
            qc_records.append(row)

    if num_cds_blocks == 0 and original_records:
        ref_len_total = max(
            1,
            max((b.ref_end for b in aligned_blocks), default=0) or len(original_records[0].seq),
        )
        ref_aln_nc = aligned_records[0].seq if aligned_records else ""
        for r, aln_r in zip(original_records, aligned_records):
            seq_len_r = len(r.seq)
            pct_n_val = round(100.0 * r.seq.count("N") / seq_len_r, 2) if seq_len_r > 0 else 0.0
            comp_val = round(min(100.0, 100.0 * seq_len_r / ref_len_total), 2) if seq_len_r > 0 else 0.0
            if seq_len_r > 0 and ref_aln_nc and len(ref_aln_nc) == len(aln_r.seq):
                matches = 0
                cols = 0
                for a_ch, c_ch in zip(ref_aln_nc, aln_r.seq):
                    if a_ch != "-" or c_ch != "-":
                        cols += 1
                        if a_ch == c_ch:
                            matches += 1
                lo_ident_nc = round((100.0 * matches / cols) if cols > 0 else 0.0, 2)
            else:
                lo_ident_nc = 0.0
            tf = transforms.get(r.id) if transforms else None
            flipped_str = "true" if (tf and tf.flipped) else "false"
            rot_offset = int(tf.rotation_offset) if tf else 0
            seg_val = (tf.segment_id if tf and tf.segment_id is not None else segment_id) or "NA"
            cls_counts["NON_CODING"] += 1
            qc_records.append(
                {
                    "record_id": r.id,
                    "block_name": "NON_CODING",
                    "block_type": "NON_CODING",
                    "gene_name": "NON_CODING",
                    "ref_start": 0,
                    "ref_end": ref_len_total,
                    "seq_start": 0,
                    "seq_end": seq_len_r,
                    "seq_nt_len": seq_len_r,
                    "completeness": comp_val,
                    "internal_stops": 0,
                    "frameshift_count": 0,
                    "pct_n": pct_n_val,
                    "liftover_identity": lo_ident_nc,
                    "boundary_source": "NON_CODING",
                    "boundary_delta_5p": "NA",
                    "boundary_delta_3p": "NA",
                    "liftover_delta_5p": 0,
                    "liftover_delta_3p": 0,
                    "overrun_trimmed_nt": 0,
                    "classification": "NON_CODING",
                    "outlier_flags": "HIGH_N_CONTENT" if pct_n_val >= 5.0 else "NONE",
                    "flipped": flipped_str,
                    "rotation_offset": rot_offset,
                    "segment_id": seg_val,
                }
            )

    rearranged_records = sorted(
        {
            str(row["record_id"])
            for row in qc_records
            if "NON_COLLINEAR" in str(row.get("outlier_flags", "")).split(",")
        }
    )

    summary = {
        "num_sequences": len(aligned_records),
        "alignment_length": total_aln_len,
        "num_blocks": len(aligned_blocks),
        "num_cds_blocks": num_cds_blocks,
        "num_overlap_blocks": num_overlap_blocks,
        "num_non_coding_blocks": num_nc_blocks,
        "qc_classification_counts": dict(sorted(cls_counts.items())),
        "rearranged_records": rearranged_records,
    }

    return AlignmentResult(
        records=aligned_records,
        blocks=aligned_blocks,
        alignment_length=total_aln_len,
        summary_report=summary,
        qc_records=qc_records,
    )


def _interval_overlap_total(subs_a: Sequence[Tuple[int, int]], subs_b: Sequence[Tuple[int, int]]) -> int:
    ov = 0
    for s1, e1 in subs_a:
        for s2, e2 in subs_b:
            if e1 > s2 and e2 > s1:
                ov += min(e1, e2) - max(s1, s2)
    return ov


_GENERIC_GENE_NAMES: Set[str] = {
    "",
    "?",
    "cds",
    "orf",
    "protein",
    "hypothetical protein",
    "putative protein",
    "unknown",
}

_GENERIC_DESC_TOKENS: Set[str] = {
    "protein",
    "control",
    "early",
    "late",
    "putative",
    "hypothetical",
    "membrane",
    "glycoprotein",
    "precursor",
    "capsid",
    "core",
    "encapsidation",
    "major",
    "minor",
    "kda",
    "like",
    "e1a",
    "e1b",
    "e2a",
    "e2b",
    "e3",
    "e4",
    "l1",
    "l2",
    "l3",
    "l4",
    "l5",
}


def _norm_gene_token(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", s.strip().lower())


def _edit_distance_le_1(a: str, b: str) -> bool:
    """
    Safe Damerau-Levenshtein <= 1 fuzzy gene-name match (e.g. OFR3 <-> ORF3),
    explicitly rejecting trailing gene-index/paralog differences (ORF1a/ORF1b,
    ORF3/ORF6, ORF3/ORF3a, NS4A/NS4B, UL10/UL11) and digit substitutions.
    """
    na = _norm_gene_token(a)
    nb = _norm_gene_token(b)
    if na == nb:
        return bool(na)
    if len(na) < 4 or len(nb) < 4:
        return False
    if na.startswith(nb) or nb.startswith(na):
        return False
    if len(na) == len(nb):
        diffs = [i for i in range(len(na)) if na[i] != nb[i]]
        if len(diffs) == 1:
            i = diffs[0]
            if i == len(na) - 1 or na[i].isdigit() or nb[i].isdigit():
                return False
            return True
        if len(diffs) == 2 and diffs[1] == diffs[0] + 1:
            i = diffs[0]
            if na[i] == nb[i + 1] and na[i + 1] == nb[i]:
                if na[i].isdigit() and nb[i].isdigit():
                    return False
                return True
        return False
    if abs(len(na) - len(nb)) == 1:
        longer, shorter = (na, nb) if len(na) > len(nb) else (nb, na)
        for i in range(len(shorter)):
            if longer[i] != shorter[i]:
                return longer[i + 1:] == shorter[i:] and not longer[i].isdigit()
    return False


def _feature_all_names(feat: FeatureSpan) -> List[str]:
    out: List[str] = []
    if feat.gene_name and feat.gene_name.strip().lower() not in _GENERIC_GENE_NAMES:
        out.append(feat.gene_name.strip())
    for k in ("gene", "gene_name", "Name", "name", "product", "standard_name"):
        for val in feat.qualifiers.get(k, ()):
            vs = str(val).strip()
            if vs and vs.lower() not in _GENERIC_GENE_NAMES and vs not in out:
                out.append(vs)
    return out


def _distinctive_gene_tokens(names: Sequence[str]) -> Set[str]:
    tokens: Set[str] = set()
    for name in names:
        for raw_tok in re.split(r"[\s_,;:|()]+", name.lower()):
            nt = _norm_gene_token(raw_tok)
            if len(nt) < 4:
                continue
            if nt in _GENERIC_DESC_TOKENS or nt.isdigit():
                continue
            tokens.add(nt)
    return tokens


def _feature_5p_col(feat: FeatureSpan, seq_len: int) -> int:
    subs = feat.sub_locations if feat.sub_locations else [(feat.start, feat.end)]
    order = (
        bio_order_indices(feat, seq_len=seq_len, circular=feat.origin_wrapped)
        if feat.sub_locations
        else [0]
    )
    s0, e0 = subs[order[0]]
    return e0 if feat.strand == -1 else s0


def _col_frame_map(feat: FeatureSpan, seq: str) -> Dict[int, int]:
    subs = feat.sub_locations if feat.sub_locations else [(feat.start, feat.end)]
    order = (
        bio_order_indices(feat, seq_len=len(seq), circular=feat.origin_wrapped)
        if feat.sub_locations
        else [0]
    )
    phase = resolve_feature_bio_5p_phase(feat, seq_len=len(seq), circular=feat.origin_wrapped)
    out: Dict[int, int] = {}
    t = 0
    for si in order:
        s, e = subs[si]
        col_iter = range(e - 1, s - 1, -1) if feat.strand == -1 else range(s, e)
        for ci in col_iter:
            if 0 <= ci < len(seq) and seq[ci] != "-":
                out[ci] = (t - phase) % 3
                t += 1
    return out


def _col_frames_compatible(m1: Dict[int, int], m2: Dict[int, int]) -> bool:
    matches = 0
    total = 0
    for ci, ph1 in m1.items():
        if ci in m2:
            total += 1
            if ph1 == m2[ci]:
                matches += 1
            if total >= 30:
                break
    return total > 0 and (matches / total) >= 0.80


def _exon_boundary_jaccard(subs_a: Sequence[Tuple[int, int]], subs_b: Sequence[Tuple[int, int]]) -> float:
    if len(subs_a) <= 1 and len(subs_b) <= 1:
        return 1.0
    if len(subs_a) != len(subs_b):
        return 0.0
    hits = 0
    for (s1, e1), (s2, e2) in zip(subs_a, subs_b):
        if abs(s1 - s2) <= 15 and abs(e1 - e2) <= 15:
            hits += 1
    return hits / max(1, len(subs_a))


def _sanitize_gene_stem(raw_name: str, fallback: str) -> str:
    stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(raw_name)).strip("_")
    if not stem or stem in (".", ".."):
        return fallback
    return stem


def _cluster_matches_gene(cl: Dict[str, Any], target: str) -> bool:
    tgt = target.strip().lower()
    if not tgt:
        return False
    if str(cl.get("gene_name") or "").strip().lower() == tgt:
        return True
    keys = ("gene", "gene_name", "Name", "name", "product", "standard_name", "note", "locus_tag", "ID", "id")
    for feat in (cl.get("members") or {}).values():
        if feat.gene_name and feat.gene_name.strip().lower() == tgt:
            return True
        for k in keys:
            for val in feat.qualifiers.get(k, ()):
                if str(val).strip().lower() == tgt:
                    return True
    return False


def write_per_gene_msas(
    result: AlignmentResult,
    output_dir: Union[str, Path],
    *,
    strip_stops: bool = False,
    include_defective_per_gene: bool = False,
    genetic_code: int = 1,
    mafft_bin: str = "mafft",
    algorithm: str = "auto",
    accuracy: str = "default",
    protein_aligner: str = "mafft",
    famsa_bin: str = "famsa",
    threads: int = 1,
    scale_mode: bool = False,
    core_size: int = 100,
    core_ids: Optional[Set[str]] = None,
) -> Dict[str, Path]:
    """
    Exports full-length, in-frame codon NT MSAs (<gene>.fasta) and matching AA MSAs
    (<gene>.aa.fasta) for every CDS gene cluster across `result.records`.
    """
    from smart_align.aligner import align_codon_block
    from smart_align.io import write_fasta

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written: Dict[str, Path] = {}
    result.summary_report["per_gene_excluded"] = []

    if not result.records:
        return written

    ref_id = str(result.summary_report.get("reference_id") or "")
    ordered_records = sorted(
        result.records,
        key=lambda r: (0 if r.id == ref_id else 1),
    )

    # Cluster CDS features across records in alignment coordinates (1-to-1 per record)
    clusters: List[Dict[str, Any]] = []
    for rec in ordered_records:
        seq_len = len(rec.seq)
        rec_feats: List[Tuple[FeatureSpan, List[Tuple[int, int]], int, int, List[str], Set[str], Dict[int, int]]] = []
        for feat in rec.get_cds_features():
            subs = sorted(feat.sub_locations if feat.sub_locations else [(feat.start, feat.end)])
            flen = sum(max(0, e - s) for s, e in subs)
            if flen <= 0:
                continue
            fnames = _feature_all_names(feat)
            rec_feats.append(
                (
                    feat,
                    subs,
                    flen,
                    _feature_5p_col(feat, seq_len),
                    fnames,
                    _distinctive_gene_tokens(fnames),
                    _col_frame_map(feat, rec.seq),
                )
            )

        candidates: List[Tuple[int, float, int, int, int]] = []
        for fi, (feat, subs, flen, f5p, fnames, ftoks, fmap) in enumerate(rec_feats):
            for ci, cl in enumerate(clusters):
                if cl["strand"] != feat.strand:
                    continue
                seed_subs = cl["seed_subs"]
                seed_len = cl["seed_len"]
                ov = _interval_overlap_total(subs, seed_subs)
                if ov <= 0:
                    continue
                recip_ok = (ov / flen) >= 0.5 and (ov / seed_len) >= 0.5
                name_match = (
                    any(_cluster_matches_gene(cl, fn) for fn in fnames)
                    or any(_edit_distance_le_1(fn, cn) for fn in fnames for cn in cl["seed_names"])
                    or any(
                        ft == ct or _edit_distance_le_1(ft, ct)
                        for ft in ftoks
                        for ct in cl["seed_tokens"]
                    )
                )
                trunc_ok = (
                    (ov / flen) >= 0.5
                    and (ov / seed_len) >= 0.35
                    and ov >= 30
                    and (
                        name_match
                        or (
                            abs(f5p - cl["seed_5p"]) <= 15
                            and _col_frames_compatible(fmap, cl["seed_fmap"])
                        )
                    )
                )
                if recip_ok or trunc_ok:
                    jacc = ov / max(1, flen + seed_len - ov)
                    candidates.append((1 if name_match else 0, round(jacc, 6), ov, fi, ci))

        candidates.sort(reverse=True)
        assigned_feats: Set[int] = set()
        assigned_clusters: Set[int] = set()
        for _nm, _jacc, _ov, fi, ci in candidates:
            if fi in assigned_feats or ci in assigned_clusters:
                continue
            assigned_feats.add(fi)
            assigned_clusters.add(ci)
            clusters[ci]["members"][rec.id] = rec_feats[fi][0]

        for fi, (feat, subs, flen, f5p, fnames, ftoks, fmap) in enumerate(rec_feats):
            if fi in assigned_feats:
                continue
            gname = feat.gene_name or f"CDS_{feat.start + 1}_{feat.end}"
            clusters.append(
                {
                    "gene_name": gname,
                    "strand": feat.strand,
                    "seed_feat": feat,
                    "seed_rec": rec,
                    "seed_subs": subs,
                    "seed_len": flen,
                    "seed_seq_len": seq_len,
                    "seed_5p": f5p,
                    "seed_names": fnames,
                    "seed_tokens": ftoks,
                    "seed_fmap": fmap,
                    "members": {rec.id: feat},
                }
            )

    if not clusters:
        return written

    # Merge any residual synonymous clusters sitting at the same aligned genomic locus
    merged_clusters: List[Dict[str, Any]] = []
    for cl in clusters:
        merged_into: Optional[Dict[str, Any]] = None
        for mcl in merged_clusters:
            if mcl["strand"] != cl["strand"]:
                continue
            if set(mcl["members"].keys()) & set(cl["members"].keys()):
                continue
            ov = _interval_overlap_total(cl["seed_subs"], mcl["seed_subs"])
            if ov <= 0:
                continue
            if (
                (ov / cl["seed_len"]) >= 0.80
                and (ov / mcl["seed_len"]) >= 0.80
                and _col_frames_compatible(cl["seed_fmap"], mcl["seed_fmap"])
                and _exon_boundary_jaccard(cl["seed_subs"], mcl["seed_subs"]) >= 0.75
            ):
                merged_into = mcl
                break
        if merged_into is not None:
            merged_into["members"].update(cl["members"])
            if merged_into["gene_name"].strip().lower() in _GENERIC_GENE_NAMES and cl["gene_name"].strip().lower() not in _GENERIC_GENE_NAMES:
                merged_into["gene_name"] = cl["gene_name"]
        else:
            merged_clusters.append(cl)
    clusters = merged_clusters

    # Map alignment block spans and per-record QC status
    block_spans: List[Tuple[int, int, str, str, Tuple[str, ...], Dict[str, Dict[str, Any]]]] = []
    aligned_block_spans: List[Tuple[int, int, AlignedBlock]] = []
    aln_cursor = 0
    for b in result.blocks:
        c0 = aln_cursor
        c1 = c0 + b.aligned_length
        aln_cursor = c1
        if b.aligned_length > 0:
            aligned_block_spans.append((c0, c1, b))
        b_metrics = b.metrics or {}
        ov_genes = tuple(str(g) for g in (b_metrics.get("overlapping_genes") or ()) if str(g))
        if (b.block_type in ("CDS", "CDS_OVERLAP") or ov_genes) and b.aligned_length > 0:
            qc_map = b_metrics.get("qc_per_seq") or {}
            pri_g = str(b_metrics.get("priority_gene") or b_metrics.get("gene_name") or "")
            block_spans.append((c0, c1, b.block_type, pri_g, ov_genes, qc_map))

    rec_uses_u_map: Dict[str, bool] = {
        r.id: ("U" in r.seq.upper() and "T" not in r.seq.upper())
        for r in result.records
    }

    # Resolve clean canonical non-numeric-suffixed filenames when generic names collide
    initial_stems = [
        _sanitize_gene_stem(str(cl["gene_name"]), f"gene_{idx_cl}")
        for idx_cl, cl in enumerate(clusters, start=1)
    ]
    stem_counts = Counter(initial_stems)
    taken_canonical: Set[str] = {
        s
        for cl, s in zip(clusters, initial_stems)
        if stem_counts[s] == 1 and str(cl["gene_name"]).strip().lower() not in _GENERIC_GENE_NAMES
    }

    def _pick_canonical_stem(cl: Dict[str, Any], init_stem: str, idx_cl: int) -> str:
        raw_low = str(cl["gene_name"]).strip().lower()
        if stem_counts[init_stem] == 1 and raw_low not in _GENERIC_GENE_NAMES:
            return init_stem
        # If multiple clusters share init_stem, keep init_stem for the primary ref/largest cluster if appropriate
        matching_blocks = [
            (b1 - b0, bt, pg)
            for b0, b1, bt, pg, _ovg, _qm in block_spans
            if bt in ("CDS", "CDS_OVERLAP")
            and pg
            and pg.strip().lower() not in _GENERIC_GENE_NAMES
            and (_interval_overlap_total(cl["seed_subs"], [(b0, b1)]) / max(1, cl["seed_len"])) >= 0.80
        ]
        if matching_blocks:
            matching_blocks.sort(reverse=True)
            cand_pg = _sanitize_gene_stem(matching_blocks[0][2], init_stem)
            if cand_pg not in taken_canonical:
                taken_canonical.add(cand_pg)
                return cand_pg

        # Collect distinctive candidate qualifiers across cluster members (short gene symbols before product)
        for key_group in (("gene", "standard_name", "Name", "name"), ("product",)):
            qual_counts: Counter = Counter()
            for feat_m in (cl.get("members") or {}).values():
                for key_q in key_group:
                    for v_q in feat_m.qualifiers.get(key_q, ()):
                        vs = str(v_q).strip()
                        if vs and vs.lower() not in _GENERIC_GENE_NAMES:
                            cand_s = _sanitize_gene_stem(vs, "")
                            if cand_s and cand_s != init_stem:
                                qual_counts[cand_s] += 1
            for cand_s, _cnt in qual_counts.most_common():
                if cand_s not in taken_canonical:
                    taken_canonical.add(cand_s)
                    return cand_s

        if init_stem not in taken_canonical:
            taken_canonical.add(init_stem)
            return init_stem
        return init_stem

    excluded_entries: List[Dict[str, Any]] = []
    used_stems: Set[str] = set()
    for idx_cl, cl in enumerate(clusters, start=1):
        seed_f: FeatureSpan = cl["seed_feat"]
        seed_subs: List[Tuple[int, int]] = cl["seed_subs"]
        raw_name = str(cl["gene_name"])
        base_stem = _pick_canonical_stem(cl, initial_stems[idx_cl - 1], idx_cl)
        stem = base_stem
        suffix_idx = 2
        while stem in used_stems:
            stem = f"{base_stem}_{suffix_idx}"
            suffix_idx += 1
        used_stems.add(stem)

        # Overlapping coding blocks for ABSENT/DEGRADED & contained-overlap non-carrier check
        ov_blocks_meta = [
            (b0, b1, b_type, pri_g, ov_genes, qc_map)
            for b0, b1, b_type, pri_g, ov_genes, qc_map in block_spans
            if _interval_overlap_total(seed_subs, [(b0, b1)]) > 0
        ]
        is_overlapping_cluster = any(
            bt == "CDS_OVERLAP"
            or bool(ov_genes)
            or (bt in ("CDS", "CDS_OVERLAP") and bool(pg) and not _cluster_matches_gene(cl, pg))
            for _b0, _b1, bt, pg, ov_genes, _qm in ov_blocks_meta
        )

        seed_rec: ViralRecord = cl["seed_rec"]
        seed_subs_f = seed_f.sub_locations if seed_f.sub_locations else [(seed_f.start, seed_f.end)]
        seed_order_f = (
            bio_order_indices(seed_f, seq_len=len(seed_rec.seq), circular=seed_f.origin_wrapped)
            if seed_f.sub_locations
            else [0]
        )
        seed_phase_f = resolve_feature_bio_5p_phase(
            seed_f, seq_len=len(seed_rec.seq), circular=seed_f.origin_wrapped
        )
        seed_col_frame: Dict[int, int] = {}
        seed_t = 0
        for s_seg_i in seed_order_f:
            ss_i, se_i = seed_subs_f[s_seg_i]
            col_iter = range(se_i - 1, ss_i - 1, -1) if seed_f.strand == -1 else range(ss_i, se_i)
            for ci_s in col_iter:
                if 0 <= ci_s < len(seed_rec.seq) and seed_rec.seq[ci_s] != "-":
                    seed_col_frame[ci_s] = (seed_t - seed_phase_f) % 3
                    seed_t += 1

        gene_seqs: Dict[str, str] = {}
        seq_frames: Dict[str, int] = {}
        binfo: Dict[str, Dict[str, Any]] = {}
        excluded_map: Dict[str, str] = {}
        for r in result.records:
            f_r: Optional[FeatureSpan] = cl["members"].get(r.id)
            r_cds_feats = r.get_cds_features()
            r_cds_spans = [
                (rf.sub_locations if rf.sub_locations else [(rf.start, rf.end)])
                for rf in r_cds_feats
            ]
            is_excluded = bool(ov_blocks_meta) and (
                all(
                    bt in ("CDS", "CDS_OVERLAP")
                    and bool(qm)
                    and (qm.get(r.id, {}).get("classification") in ("ABSENT", "DEGRADED"))
                    and (
                        f_r is None
                        or (
                            (_cluster_matches_gene(cl, pg) or not pg)
                            and qm.get(r.id, {}).get("boundary_source") != "OWN_CDS_SPLIT"
                        )
                    )
                    for _b0, _b1, bt, pg, _ovg, qm in ov_blocks_meta
                )
                or (
                    f_r is None
                    and bool(r_cds_spans)
                    and (
                        any(
                            bt in ("CDS", "CDS_OVERLAP")
                            and qm.get(r.id, {}).get("classification") == "ABSENT"
                            for _b0, _b1, bt, _pg, _ovg, qm in ov_blocks_meta
                        )
                        or all(
                            (
                                bt in ("CDS", "CDS_OVERLAP")
                                and bool(qm)
                                and qm.get(r.id, {}).get("classification") in ("ABSENT", "DEGRADED")
                            )
                            or (
                                bt == "CDS_OVERLAP"
                                and bool(pg)
                                and not _cluster_matches_gene(cl, pg)
                                and qm.get(r.id, {}).get("boundary_source")
                                in ("REFERENCE", "OWN_CDS", "OWN_CDS_SPLIT")
                            )
                            or (
                                bt == "NON_CODING"
                                and bool(ov_genes)
                                and not _cluster_matches_gene(cl, pg)
                                and any(
                                    _interval_overlap_total(subs_r, [(b0, b1)]) > 0
                                    for subs_r in r_cds_spans
                                )
                            )
                            for b0, b1, bt, pg, ov_genes, qm in ov_blocks_meta
                        )
                    )
                )
            )
            if is_excluded:
                if not include_defective_per_gene and any(
                    bt in ("CDS", "CDS_OVERLAP")
                    and bool(qm)
                    and qm.get(r.id, {}).get("classification") == "DEGRADED"
                    and (not pg or _cluster_matches_gene(cl, pg) or (bt == "CDS" and f_r is None))
                    for _b0, _b1, bt, pg, _ovg, qm in ov_blocks_meta
                ):
                    excluded_map[r.id] = "DEGRADED"
                gene_seqs[r.id] = ""
                seq_frames[r.id] = 0
                continue

            use_f = f_r if f_r is not None else seed_f
            subs = use_f.sub_locations if use_f.sub_locations else [(use_f.start, use_f.end)]
            order = (
                bio_order_indices(use_f, seq_len=len(r.seq), circular=use_f.origin_wrapped)
                if use_f.sub_locations
                else [0]
            )
            rec_uses_u = "U" in r.seq.upper() and "T" not in r.seq.upper()
            parts: List[str] = []
            for seg_i in order:
                s, e = subs[seg_i]
                seg_nt = r.seq[s:e].replace("-", "")
                if use_f.strand == -1:
                    seg_nt = reverse_complement(seg_nt, preserve_u=(rec_uses_u or "U" in seg_nt.upper()))
                    if rec_uses_u:
                        seg_nt = seg_nt.replace("T", "U")
                parts.append(seg_nt)
            raw_nt = "".join(parts)

            # Upfront defective quarantine from ov_blocks_meta (excluding ABSENT)
            if not include_defective_per_gene and raw_nt and ov_blocks_meta:
                is_short_own_ortholog = f_r is not None and len(raw_nt) < 0.85 * max(1, cl["seed_len"])
                def_reason_upfront: Optional[str] = None
                for _b0, _b1, bt, pg, _ovg, qm in ov_blocks_meta:
                    if not qm or bt not in ("CDS", "CDS_OVERLAP"):
                        continue
                    if pg and not _cluster_matches_gene(cl, pg) and not (bt == "CDS" and f_r is None):
                        continue
                    q_info = qm.get(r.id)
                    if not q_info:
                        continue
                    if f_r is not None and q_info.get("boundary_source") == "OWN_CDS_SPLIT":
                        continue
                    cls_q = str(q_info.get("classification", ""))
                    istops_q = int(q_info.get("internal_stops", 0))
                    if cls_q in ("FRAMESHIFT_REPAIRED", "DEGRADED"):
                        def_reason_upfront = cls_q
                        break
                    if not is_short_own_ortholog and (
                        cls_q == "PREMATURE_STOP" or (strip_stops and istops_q >= 1)
                    ):
                        def_reason_upfront = "PREMATURE_STOP"
                        break
                if def_reason_upfront is not None:
                    excluded_map[r.id] = def_reason_upfront
                    gene_seqs[r.id] = ""
                    seq_frames[r.id] = 0
                    continue

            gene_seqs[r.id] = raw_nt
            if raw_nt:
                if f_r is not None:
                    phase = resolve_feature_bio_5p_phase(use_f, seq_len=len(r.seq), circular=use_f.origin_wrapped)
                else:
                    eff_phase: Optional[int] = None
                    delta_bases = 0
                    for seg_i in order:
                        s, e = subs[seg_i]
                        r_col_iter = range(e - 1, s - 1, -1) if use_f.strand == -1 else range(s, e)
                        for ci_r in r_col_iter:
                            if 0 <= ci_r < len(r.seq) and r.seq[ci_r] != "-":
                                if ci_r in seed_col_frame:
                                    p_start = (seed_col_frame[ci_r] - delta_bases) % 3
                                    eff_phase = (3 - p_start) % 3
                                    break
                                delta_bases += 1
                        if eff_phase is not None:
                            break
                    if eff_phase is None:
                        eff_phase = resolve_feature_bio_5p_phase(
                            use_f, seq_len=len(r.seq), circular=use_f.origin_wrapped
                        )
                    phase = eff_phase
                seq_frames[r.id] = (3 - (phase % 3)) % 3
                is_5p_p = bool(use_f.is_partial_end if use_f.strand == -1 else use_f.is_partial_start)
                is_3p_p = bool(use_f.is_partial_start if use_f.strand == -1 else use_f.is_partial_end)
                if f_r is None and not is_3p_p and subs:
                    last_s, last_e = subs[order[-1]]
                    if use_f.strand == -1:
                        if not r.seq[:last_s].replace("-", "") and r.seq[last_s:last_e].startswith("-"):
                            is_3p_p = True
                    else:
                        if not r.seq[last_e:].replace("-", "") and r.seq[last_s:last_e].endswith("-"):
                            is_3p_p = True
                binfo[r.id] = {
                    "own_cds_matched": f_r is not None,
                    "tier": "REFERENCE" if r.id == ref_id else ("OWN_CDS" if f_r is not None else "LIFTOVER"),
                    "is_5p_partial": is_5p_p,
                    "is_3p_partial": is_3p_p,
                }
            else:
                seq_frames[r.id] = 0

        if not any(gene_seqs.values()):
            for rid_ex, rsn_ex in sorted(excluded_map.items()):
                excluded_entries.append(
                    {
                        "gene": stem,
                        "gene_name": raw_name,
                        "record_id": rid_ex,
                        "reason": rsn_ex,
                        "cluster_skipped": True,
                    }
                )
            continue

        def _try_direct_extract_single_block(
            _is_ov: bool = is_overlapping_cluster,
            _seed_subs: List[Tuple[int, int]] = seed_subs,
            _seed_strand: int = seed_f.strand,
            _gene_seqs: Dict[str, str] = gene_seqs,
            _seq_frames: Dict[str, int] = seq_frames,
        ) -> Optional[Tuple[Dict[str, str], int]]:
            if _is_ov:
                return None
            matching_blks = [
                (b0, b1, blk)
                for b0, b1, blk in aligned_block_spans
                if _interval_overlap_total(_seed_subs, [(b0, b1)]) > 0
            ]
            if len(matching_blks) != 1:
                return None
            _b0, _b1, src_blk = matching_blks[0]
            if src_blk.block_type != "CDS" or src_blk.strand != _seed_strand or src_blk.aligned_length <= 0:
                return None
            src_metrics = src_blk.metrics or {}
            if src_metrics.get("codon_fallback"):
                return None
            if include_defective_per_gene and (
                src_metrics.get("case4_insertion_cols")
                or src_metrics.get("frameshifted_sequences")
                or src_metrics.get("degraded_sequences")
                or src_metrics.get("premature_stop_sequences")
            ):
                return None

            pfx_c = int(src_metrics.get("prefix_cols", 0))
            sfx_c = int(src_metrics.get("suffix_cols", 0))
            b_end = max(pfx_c, src_blk.aligned_length - sfx_c)
            raw_b_len = b_end - pfx_c
            if raw_b_len <= 0:
                return None
            excl_rel: Set[int] = {
                int(c) - pfx_c
                for c in (src_metrics.get("case4_insertion_cols") or [])
                if pfx_c <= int(c) < b_end
            }
            if strip_stops:
                excl_rel |= {
                    int(c) - pfx_c
                    for c in (src_metrics.get("stop_cols") or [])
                    if pfx_c <= int(c) < b_end
                }
            keep_cols_blk = [pfx_c + c for c in range(raw_b_len) if c not in excl_rel]
            if not keep_cols_blk or (len(keep_cols_blk) % 3) != 0:
                return None

            src_qc = src_metrics.get("qc_per_seq") or {}
            direct_seqs: Dict[str, str] = {}
            out_len = len(keep_cols_blk)
            for r_rec in result.records:
                rid_r = r_rec.id
                raw_nt_r = _gene_seqs.get(rid_r, "")
                if not raw_nt_r:
                    direct_seqs[rid_r] = "-" * out_len
                    continue
                b_aln_full = src_blk.aligned_seqs.get(rid_r, "")
                if len(b_aln_full) != src_blk.aligned_length:
                    return None
                q_src = src_qc.get(rid_r, {})
                cls_src = str(q_src.get("classification", ""))
                if not include_defective_per_gene and (
                    cls_src in ("FRAMESHIFT_REPAIRED", "DEGRADED", "PREMATURE_STOP", "ABSENT")
                    or (strip_stops and int(q_src.get("internal_stops", 0)) >= 1)
                ):
                    return None
                chosen_fr_b = int(q_src.get("chosen_frame", src_blk.reading_frame)) % 3
                if (_seq_frames.get(rid_r, 0) % 3) != chosen_fr_b:
                    return None

                uses_u = rec_uses_u_map[rid_r]
                b_ug = b_aln_full.replace("-", "")
                if src_blk.strand == -1:
                    b_ug = reverse_complement(b_ug, preserve_u=(uses_u or "U" in b_ug.upper()))
                    if uses_u:
                        b_ug = b_ug.replace("T", "U")
                if b_ug != raw_nt_r:
                    return None

                exp_pfx_len = (3 - (_seq_frames.get(rid_r, 0) % 3)) % 3
                if src_blk.strand == -1:
                    bio_pfx_str = b_aln_full[b_end:].replace("-", "")
                    bio_sfx_str = b_aln_full[:pfx_c].replace("-", "")
                else:
                    bio_pfx_str = b_aln_full[:pfx_c].replace("-", "")
                    bio_sfx_str = b_aln_full[b_end:].replace("-", "")
                if len(bio_pfx_str) != exp_pfx_len:
                    return None
                if len(bio_sfx_str) != ((len(raw_nt_r) - exp_pfx_len) % 3):
                    return None

                sl = "".join(b_aln_full[c] for c in keep_cols_blk)
                if src_blk.strand == -1:
                    sl = reverse_complement(sl, preserve_u=(uses_u or "U" in sl.upper()))
                    if uses_u:
                        sl = sl.replace("T", "U")
                if any("-" in sl[pos : pos + 3] and sl[pos : pos + 3] != "---" for pos in range(0, out_len, 3)):
                    return None
                direct_seqs[rid_r] = sl
            return direct_seqs, out_len

        direct_extracted = _try_direct_extract_single_block()
        if direct_extracted is not None:
            body_seqs, body_len = direct_extracted
        else:
            active_rids = [r.id for r in result.records if gene_seqs.get(r.id)]
            eff_seed_id = seed_rec.id if gene_seqs.get(seed_rec.id) else active_rids[0]
            seed_gene_len = len(gene_seqs[eff_seed_id])
            seed_reading_frame = seq_frames.get(eff_seed_id, 0)
            gene_block = GenomeBlock(
                name=raw_name,
                block_type="CDS",
                strand=1,
                reading_frame=seed_reading_frame,
                ref_start=0,
                ref_end=seed_gene_len,
                sequences=gene_seqs,
                seq_frames=seq_frames,
                metadata={"gene": raw_name, "boundary_info": binfo},
            )
            aln_blk = align_codon_block(
                gene_block,
                mafft_bin=mafft_bin,
                genetic_code=genetic_code,
                algorithm=algorithm,
                threads=threads,
                accuracy=accuracy,
                protein_aligner=protein_aligner,
                famsa_bin=famsa_bin,
                scale_mode=scale_mode,
                core_size=core_size,
                core_ids=core_ids,
            )
            aln_qc = (aln_blk.metrics or {}).get("qc_per_seq") or {}
            newly_defective: Dict[str, str] = {}
            newly_absent: List[str] = []
            if not include_defective_per_gene:
                for r in result.records:
                    if not gene_seqs.get(r.id):
                        continue
                    q_rec = aln_qc.get(r.id, {})
                    cls_a = str(q_rec.get("classification", ""))
                    istops_a = int(q_rec.get("internal_stops", 0))
                    if cls_a in ("FRAMESHIFT_REPAIRED", "DEGRADED", "PREMATURE_STOP"):
                        newly_defective[r.id] = cls_a
                    elif strip_stops and istops_a >= 1:
                        newly_defective[r.id] = "PREMATURE_STOP"
                    elif (
                        is_overlapping_cluster
                        and cl["members"].get(r.id) is None
                        and bool(r.get_cds_features())
                        and cls_a == "ABSENT"
                    ):
                        newly_absent.append(r.id)
            elif is_overlapping_cluster:
                for r in result.records:
                    if (
                        gene_seqs.get(r.id)
                        and cl["members"].get(r.id) is None
                        and bool(r.get_cds_features())
                    ):
                        q_rec = aln_qc.get(r.id, {})
                        cls_a = str(q_rec.get("classification", ""))
                        if cls_a in ("ABSENT", "DEGRADED") or (
                            cls_a == "PREMATURE_STOP" and int(q_rec.get("internal_stops", 0)) >= 1
                        ):
                            newly_absent.append(r.id)

            if newly_defective or newly_absent:
                for rid_d, rsn_d in newly_defective.items():
                    excluded_map[rid_d] = rsn_d
                    gene_seqs[rid_d] = ""
                    seq_frames[rid_d] = 0
                    binfo.pop(rid_d, None)
                for rid_a in newly_absent:
                    gene_seqs[rid_a] = ""
                    seq_frames[rid_a] = 0
                    binfo.pop(rid_a, None)
                if not any(gene_seqs.values()):
                    for rid_ex, rsn_ex in sorted(excluded_map.items()):
                        excluded_entries.append(
                            {
                                "gene": stem,
                                "gene_name": raw_name,
                                "record_id": rid_ex,
                                "reason": rsn_ex,
                                "cluster_skipped": True,
                            }
                        )
                    continue
                active_rids = [r.id for r in result.records if gene_seqs.get(r.id)]
                eff_seed_id = seed_rec.id if gene_seqs.get(seed_rec.id) else active_rids[0]
                seed_gene_len = len(gene_seqs[eff_seed_id])
                seed_reading_frame = seq_frames.get(eff_seed_id, 0)
                aln_blk = align_codon_block(
                    GenomeBlock(
                        name=raw_name,
                        block_type="CDS",
                        strand=1,
                        reading_frame=seed_reading_frame,
                        ref_start=0,
                        ref_end=seed_gene_len,
                        sequences=gene_seqs,
                        seq_frames=seq_frames,
                        metadata={"gene": raw_name, "boundary_info": binfo},
                    ),
                    mafft_bin=mafft_bin,
                    genetic_code=genetic_code,
                    algorithm=algorithm,
                    threads=threads,
                    accuracy=accuracy,
                    protein_aligner=protein_aligner,
                    famsa_bin=famsa_bin,
                    scale_mode=scale_mode,
                    core_size=core_size,
                    core_ids=core_ids,
                )

            metrics = aln_blk.metrics or {}
            pfx_cols = int(metrics.get("prefix_cols", 0))
            sfx_cols = int(metrics.get("suffix_cols", 0))
            body_end = max(pfx_cols, aln_blk.aligned_length - sfx_cols)
            body_seqs = {
                rid: aln_blk.aligned_seqs.get(rid, "-" * aln_blk.aligned_length)[pfx_cols:body_end]
                for rid in [r.id for r in result.records]
            }
            body_len = body_end - pfx_cols

            exclude_rel: Set[int] = {
                int(c) - pfx_cols
                for c in (metrics.get("case4_insertion_cols") or [])
                if pfx_cols <= int(c) < body_end
            }
            if strip_stops and body_len > 0:
                stop_cols = {
                    int(c) - pfx_cols
                    for c in (metrics.get("stop_cols") or [])
                    if pfx_cols <= int(c) < body_end
                }
                exclude_rel |= stop_cols

            if exclude_rel and body_len > 0:
                keep_cols = [c for c in range(body_len) if c not in exclude_rel]
                body_seqs = {
                    rid: "".join(seq[c] for c in keep_cols)
                    for rid, seq in body_seqs.items()
                }
                body_len = len(keep_cols)

        if strip_stops and body_len > 0:
            # Strip trailing all-gap codon columns if any
            while body_len >= 3 and all(seq[body_len - 3:body_len] == "---" for seq in body_seqs.values()):
                body_len -= 3
                body_seqs = {rid: seq[:body_len] for rid, seq in body_seqs.items()}

        if body_len % 3 != 0:
            body_len -= body_len % 3
            body_seqs = {rid: seq[:body_len] for rid, seq in body_seqs.items()}

        # Post-filter HyPhy/PAML safety check when include_defective_per_gene=False
        if not include_defective_per_gene and body_len > 0:
            for r in result.records:
                nt_s = body_seqs.get(r.id, "-" * body_len)
                if not nt_s.replace("-", ""):
                    continue
                has_split = any(
                    "-" in nt_s[pos:pos + 3] and nt_s[pos:pos + 3] != "---"
                    for pos in range(0, body_len, 3)
                )
                aa_chk = "".join(
                    "-" if nt_s[pos:pos + 3] == "---"
                    else ("X" if "-" in nt_s[pos:pos + 3] else translate_codon(nt_s[pos:pos + 3], table=genetic_code))
                    for pos in range(0, body_len, 3)
                )
                aa_ug = aa_chk.replace("-", "")
                has_bad_stop = ("*" in aa_chk) if strip_stops else (bool(aa_ug) and "*" in aa_ug[:-1])
                if has_split or has_bad_stop:
                    excluded_map[r.id] = "FRAMESHIFT_REPAIRED" if has_split else "PREMATURE_STOP"
                    body_seqs[r.id] = "-" * body_len

        # Strip any all-gap codon columns left after removing defective rows
        if body_len >= 3:
            keep_codon_starts = [
                pos
                for pos in range(0, body_len, 3)
                if any(seq[pos:pos + 3] != "---" for seq in body_seqs.values())
            ]
            if len(keep_codon_starts) * 3 < body_len:
                body_seqs = {
                    rid: "".join(seq[pos:pos + 3] for pos in keep_codon_starts)
                    for rid, seq in body_seqs.items()
                }
                body_len = len(keep_codon_starts) * 3

        if not include_defective_per_gene and (
            body_len == 0 or not any(seq.replace("-", "") for seq in body_seqs.values())
        ):
            for rid_ex, rsn_ex in sorted(excluded_map.items()):
                excluded_entries.append(
                    {
                        "gene": stem,
                        "gene_name": raw_name,
                        "record_id": rid_ex,
                        "reason": rsn_ex,
                        "cluster_skipped": True,
                    }
                )
            continue

        for rid_ex, rsn_ex in sorted(excluded_map.items()):
            excluded_entries.append(
                {
                    "gene": stem,
                    "gene_name": raw_name,
                    "record_id": rid_ex,
                    "reason": rsn_ex,
                    "cluster_skipped": False,
                }
            )

        nt_records: List[ViralRecord] = []
        aa_records: List[ViralRecord] = []
        for r in result.records:
            nt_s = body_seqs.get(r.id, "-" * body_len)
            aa_chars: List[str] = []
            for pos in range(0, len(nt_s) - (len(nt_s) % 3), 3):
                cod = nt_s[pos:pos + 3]
                if cod == "---":
                    aa_chars.append("-")
                elif "-" in cod:
                    aa_chars.append("X")
                else:
                    aa_chars.append(translate_codon(cod, table=genetic_code))
            nt_records.append(ViralRecord(id=r.id, name=r.name, description=r.description, seq=nt_s))
            aa_records.append(ViralRecord(id=r.id, name=r.name, description=r.description, seq="".join(aa_chars)))

        nt_path = out_dir / f"{stem}.fasta"
        aa_path = out_dir / f"{stem}.aa.fasta"
        write_fasta(nt_records, nt_path)
        write_fasta(aa_records, aa_path)
        written[f"{stem}.fasta"] = nt_path
        written[f"{stem}.aa.fasta"] = aa_path

    result.summary_report["per_gene_excluded"] = list(excluded_entries)
    if excluded_entries:
        excl_tsv = out_dir / "per_gene_excluded.tsv"
        lines = ["gene\tgene_name\trecord_id\treason\tcluster_skipped"]
        for item in excluded_entries:
            lines.append(
                f"{item['gene']}\t{item['gene_name']}\t{item['record_id']}\t{item['reason']}\t"
                f"{'true' if item['cluster_skipped'] else 'false'}"
            )
        excl_tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")
        written["per_gene_excluded.tsv"] = excl_tsv

    return written
