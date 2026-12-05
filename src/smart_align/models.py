"""
Data models for Smart-Align.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

try:
    import resource
except ImportError:  # pragma: no cover - non-POSIX fallback
    resource = None  # type: ignore[assignment]


def get_peak_rss_mb() -> Dict[str, float]:
    """Returns process peak RSS in MiB for self, children, and max."""
    if resource is None:
        return {"self_mb": 0.0, "children_mb": 0.0, "max_mb": 0.0}
    divisor = (1024.0 * 1024.0) if sys.platform == "darwin" else 1024.0
    self_mb = round(max(0.0, float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) / divisor), 3)
    children_mb = round(max(0.0, float(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / divisor), 3)
    return {
        "self_mb": self_mb,
        "children_mb": children_mb,
        "max_mb": round(max(self_mb, children_mb), 3),
    }


def resolve_executable(bin_name: str) -> Optional[str]:
    """Resolves a binary name or explicit path, returning an executable path or None."""
    if not bin_name or not bin_name.strip():
        return None
    p = Path(bin_name)
    if p.parent != Path(".") or os.sep in bin_name or (os.altsep and os.altsep in bin_name):
        if p.is_file() and os.access(p, os.X_OK):
            return str(p)
        return None
    found = shutil.which(bin_name)
    if found and os.access(found, os.X_OK):
        return found
    return None


class ExternalToolError(RuntimeError):
    """Raised when an external binary (e.g., MAFFT) is missing or fails."""

    def __init__(
        self,
        message: str,
        cmd: Optional[List[str]] = None,
        returncode: Optional[int] = None,
        stderr: str = "",
        is_missing_binary: bool = False,
    ):
        super().__init__(message)
        self.cmd = cmd or []
        self.returncode = returncode
        self.stderr = stderr
        self.is_missing_binary = is_missing_binary


def run_external_command(cmd: List[str], context: str = "") -> subprocess.CompletedProcess:
    """Runs an external command and surfaces full stderr/stdout on failure."""
    prefix = f"{context}: " if context else ""
    env: Optional[Dict[str, str]] = None
    if cmd and Path(cmd[0]).name == "mafft" and shutil.which("dirname") is None:
        env = dict(os.environ)
        cur_path = env.get("PATH", "")
        env["PATH"] = f"{cur_path}:/usr/bin:/bin" if cur_path else "/usr/bin:/bin"
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True, env=env)
    except FileNotFoundError as exc:
        raise ExternalToolError(
            f"{prefix}External tool '{cmd[0]}' not found ({exc}).",
            cmd=list(cmd),
            returncode=None,
            stderr=str(exc),
            is_missing_binary=True,
        ) from exc
    except (PermissionError, OSError) as exc:
        raise ExternalToolError(
            f"{prefix}External tool '{cmd[0]}' could not be executed ({exc}).",
            cmd=list(cmd),
            returncode=None,
            stderr=str(exc),
            is_missing_binary=True,
        ) from exc
    except subprocess.CalledProcessError as exc:
        stderr_text = (exc.stderr or "").strip()
        stdout_text = (exc.stdout or "").strip()
        detail = stderr_text or stdout_text or "(no stderr/stdout output)"
        raise ExternalToolError(
            f"{prefix}Command '{' '.join(cmd)}' failed (exit code {exc.returncode}).\nStderr:\n{detail}",
            cmd=list(cmd),
            returncode=exc.returncode,
            stderr=stderr_text,
        ) from exc
    return proc


def validate_records(records: List[ViralRecord]) -> None:
    """Validates that records are non-empty, have unique non-empty IDs, and non-empty sequences."""
    if not records:
        raise ValueError("No sequence records provided.")
    seen_ids: Set[str] = set()
    duplicates: List[str] = []
    for r in records:
        rid = (r.id or "").strip()
        if not rid:
            raise ValueError("Encountered a sequence record with an empty ID.")
        if rid in seen_ids and rid not in duplicates:
            duplicates.append(rid)
        seen_ids.add(rid)
        ungapped = r.seq.replace("-", "").strip()
        if not ungapped:
            raise ValueError(f"Record '{r.id}' has an empty sequence.")
    if duplicates:
        raise ValueError(
            f"Duplicate record ID(s) detected: {', '.join(duplicates)}. Record IDs must be unique."
        )


@dataclass
class FeatureSpan:
    """Represents an annotated genomic feature (e.g., CDS, gene, UTR, mat_peptide)."""
    feature_type: str
    start: int  # 0-based inclusive
    end: int    # 0-based exclusive
    strand: int = 1  # 1 for +, -1 for -
    qualifiers: Dict[str, List[str]] = field(default_factory=dict)
    is_partial_start: bool = False  # e.g., <1
    is_partial_end: bool = False    # e.g., >1000
    sub_locations: List[Tuple[int, int]] = field(default_factory=list)  # for join(...)
    phase: int = 0  # 0, 1, or 2 (offset to first codon triplet)
    sub_phases: List[int] = field(default_factory=list)  # per-segment GFF3 phases parallel to sub_locations
    origin_wrapped: bool = False

    @property
    def length(self) -> int:
        if self.sub_locations:
            return sum(e - s for s, e in self.sub_locations)
        return self.end - self.start

    @property
    def gene_name(self) -> str:
        for k in ("gene", "gene_name", "Name", "name", "product", "standard_name", "note", "ID", "id"):
            if k in self.qualifiers and self.qualifiers[k]:
                return self.qualifiers[k][0]
        return ""

    @property
    def has_ribosomal_slippage(self) -> bool:
        if "ribosomal_slippage" in self.qualifiers or any(
            "ribosomal" in str(q).lower() and "slippage" in str(q).lower()
            for vals in self.qualifiers.values()
            for q in vals
        ):
            return True
        if len(self.sub_locations) <= 1:
            return False

        if self.origin_wrapped:
            ordered = [self.sub_locations[i] for i in bio_order_indices(self)]
            for (s1, e1), (s2, e2) in zip(ordered, ordered[1:]):
                if self.strand == -1:
                    if s2 > e1:
                        continue  # skip 0 -> L circular wrap seam
                    overlap = e2 - s1
                    gap = s1 - e2
                else:
                    if s2 < s1:
                        continue  # skip L -> 0 circular wrap seam
                    overlap = e1 - s2
                    gap = s2 - e1
                if (1 <= overlap <= 2) or (1 <= gap <= 2):
                    return True
        else:
            sorted_subs = sorted(self.sub_locations, key=lambda x: (x[0], x[1]))
            # 1. Check 1-2 nt overlap (-1/-2 PRF) or 1-2 nt skip (+1/+2 PRF)
            for (_s1, e1), (s2, _e2) in zip(sorted_subs, sorted_subs[1:]):
                overlap = e1 - s2
                if 1 <= overlap <= 2:
                    return True
                gap = s2 - e1
                if 1 <= gap <= 2:
                    return True
            ordered = list(reversed(sorted_subs)) if self.strand == -1 else sorted_subs

        # 2. Check abutting frame shift (s2 == e1 with non-multiple-of-3 coding length)
        eff_phase = resolve_feature_bio_5p_phase(self)
        cum_len = 0
        for idx, (s, e) in enumerate(ordered[:-1]):
            cum_len += max(0, e - s)
            next_s, next_e = ordered[idx + 1]
            if self.origin_wrapped:
                is_wrap_seam = (next_s > e) if self.strand == -1 else (next_s < s)
                if is_wrap_seam:
                    continue
            abutting = (s == next_e) if self.strand == -1 else (e == next_s)
            if abutting and (cum_len - eff_phase) % 3 != 0:
                return True

        return False

    def copy(self) -> FeatureSpan:
        return FeatureSpan(
            feature_type=self.feature_type,
            start=self.start,
            end=self.end,
            strand=self.strand,
            qualifiers={k: list(v) for k, v in self.qualifiers.items()},
            is_partial_start=self.is_partial_start,
            is_partial_end=self.is_partial_end,
            sub_locations=list(self.sub_locations),
            phase=self.phase,
            sub_phases=list(self.sub_phases),
            origin_wrapped=self.origin_wrapped,
        )


def is_origin_wrapped_feature(
    feat: FeatureSpan,
    seq_len: Optional[int] = None,
    circular: bool = False,
) -> bool:
    """Returns True if a multi-segment FeatureSpan wraps across the circular 0/L origin."""
    subs = feat.sub_locations
    if len(subs) < 2:
        return False
    if feat.origin_wrapped:
        return True
    asc = sorted(subs, key=lambda x: (x[0], x[1]))
    has_gap = any(asc[i][1] < asc[i + 1][0] for i in range(len(asc) - 1))
    if not has_gap:
        return False
    if feat.strand == 1 and any(subs[i][0] > subs[i + 1][0] for i in range(len(subs) - 1)):
        if seq_len is None or seq_len <= 0 or circular or (asc[0][0] == 0 and asc[-1][1] == seq_len):
            return True
    if feat.strand == -1:
        rise_indices = [i for i in range(len(subs) - 1) if subs[i][0] < subs[i + 1][0]]
        if len(rise_indices) == 1 and any(subs[i][0] > subs[i + 1][0] for i in range(len(subs) - 1)):
            if seq_len is None or seq_len <= 0 or circular or (asc[0][0] == 0 and asc[-1][1] == seq_len):
                return True
    if circular and seq_len is not None and seq_len > 0 and asc[0][0] == 0 and asc[-1][1] == seq_len:
        if not (feat.is_partial_start and feat.is_partial_end):
            return True
    return False


def plus_wrap_order(
    segs: Sequence[Tuple[int, int]],
    strand: int = 1,
) -> List[Tuple[int, int]]:
    """
    Orders origin-wrapped segments in '+' circular wrap order (starting after the
    largest intergenic gap, or preserving an explicit single descending drop on '+1').
    """
    if len(segs) <= 1:
        return list(segs)
    if strand == 1:
        drop_indices = [i for i in range(len(segs) - 1) if segs[i][0] > segs[i + 1][0]]
        if len(drop_indices) == 1:
            return list(segs)
    asc = sorted(segs, key=lambda x: (x[0], x[1]))
    if len(asc) <= 1:
        return asc
    max_gap_idx = max(range(len(asc) - 1), key=lambda i: asc[i + 1][0] - asc[i][1])
    if asc[max_gap_idx + 1][0] <= asc[max_gap_idx][1]:
        return asc
    return asc[max_gap_idx + 1:] + asc[:max_gap_idx + 1]


def bio_order_indices(
    feat: FeatureSpan,
    seq_len: Optional[int] = None,
    circular: bool = False,
) -> List[int]:
    """
    Returns indices into `feat.sub_locations` in biological 5'->3' coding order,
    handling both linear spliced/slippage features and circular origin-wrapped features.
    """
    subs = feat.sub_locations
    n = len(subs)
    if n <= 1:
        return list(range(n))
    if is_origin_wrapped_feature(feat, seq_len=seq_len, circular=circular):
        if feat.strand == 1:
            drop_indices = [i for i in range(n - 1) if subs[i][0] > subs[i + 1][0]]
            if len(drop_indices) == 1:
                return list(range(n))
        elif feat.strand == -1:
            rise_indices = [i for i in range(n - 1) if subs[i][0] < subs[i + 1][0]]
            if len(rise_indices) == 1 and any(subs[i][0] > subs[i + 1][0] for i in range(n - 1)):
                return list(range(n))
        asc_idx = sorted(range(n), key=lambda idx: (subs[idx][0], subs[idx][1]))
        max_gap_pos = max(
            range(n - 1),
            key=lambda pos: subs[asc_idx[pos + 1]][0] - subs[asc_idx[pos]][1],
        )
        if subs[asc_idx[max_gap_pos + 1]][0] > subs[asc_idx[max_gap_pos]][1]:
            plus_idx = asc_idx[max_gap_pos + 1:] + asc_idx[:max_gap_pos + 1]
        else:
            plus_idx = asc_idx
        cand_order = list(reversed(plus_idx)) if feat.strand == -1 else plus_idx
        if feat.feature_type == "CDS" and len(feat.sub_phases) == n:
            is_bio_5p_partial = feat.is_partial_end if feat.strand == -1 else feat.is_partial_start

            def _phases_ok(ord_list: Sequence[int]) -> bool:
                curr_p = feat.sub_phases[ord_list[0]] % 3
                if not is_bio_5p_partial and curr_p != 0:
                    return False
                for pos_i in range(len(ord_list) - 1):
                    ps, pe = subs[ord_list[pos_i]]
                    exp_p = (3 - ((max(0, pe - ps) - curr_p) % 3)) % 3
                    if (feat.sub_phases[ord_list[pos_i + 1]] % 3) != exp_p:
                        return False
                    curr_p = exp_p
                return True

            if not _phases_ok(cand_order):
                valid_rots: List[List[int]] = []
                for k in (*range(1, n), 0):
                    rot_plus = asc_idx[k:] + asc_idx[:k]
                    rot_ord = list(reversed(rot_plus)) if feat.strand == -1 else rot_plus
                    if _phases_ok(rot_ord):
                        valid_rots.append(rot_ord)
                if valid_rots:
                    if not is_bio_5p_partial:
                        zero_rots = [r for r in valid_rots if (feat.sub_phases[r[0]] % 3) == 0]
                        if zero_rots:
                            return zero_rots[0]
                    return valid_rots[0]
        return cand_order
    return sorted(
        range(n),
        key=lambda idx: (subs[idx][0], subs[idx][1]),
        reverse=(feat.strand == -1),
    )


def resolve_feature_bio_5p_phase(
    feat: FeatureSpan,
    seq_len: Optional[int] = None,
    circular: bool = False,
) -> int:
    """Resolves the biological 5'-most segment phase (0, 1, or 2) of a FeatureSpan."""
    if feat.sub_locations and len(feat.sub_phases) == len(feat.sub_locations):
        order = bio_order_indices(feat, seq_len=seq_len, circular=circular)
        if order:
            return feat.sub_phases[order[0]] % 3
    return feat.phase % 3


@dataclass
class ViralRecord:
    """Represents a viral sequence record with optional annotations."""
    id: str
    name: str = ""
    description: str = ""
    seq: str = ""
    features: List[FeatureSpan] = field(default_factory=list)
    metadata: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        if not self.name:
            self.name = self.id
        self.seq = self.seq.upper()

    @property
    def length(self) -> int:
        return len(self.seq)

    def get_cds_features(self) -> List[FeatureSpan]:
        return [f for f in self.features if f.feature_type == "CDS"]

    def copy(self) -> ViralRecord:
        return ViralRecord(
            id=self.id,
            name=self.name,
            description=self.description,
            seq=self.seq,
            features=[f.copy() for f in self.features],
            metadata=dict(self.metadata),
        )


@dataclass
class GenomeBlock:
    """Represents a syntenic partition of the genome across all records."""
    name: str
    block_type: str  # "CDS", "NON_CODING", "CDS_OVERLAP"
    strand: int = 1
    reading_frame: int = 0  # 0, 1, or 2 for CDS
    ref_start: int = 0
    ref_end: int = 0
    sequences: Dict[str, str] = field(default_factory=dict)  # record_id -> raw seq
    # Per-sequence feature information (start, end, partial)
    seq_coords: Dict[str, Tuple[int, int]] = field(default_factory=dict)
    seq_frames: Dict[str, int] = field(default_factory=dict)  # per-record start frame override (0, 1, 2)
    metadata: Dict[str, Any] = field(default_factory=dict)


@dataclass
class AlignedBlock:
    """Represents an aligned block where all sequences have the same length."""
    name: str
    block_type: str
    aligned_seqs: Dict[str, str] = field(default_factory=dict)  # record_id -> aligned seq with '-'
    aligned_length: int = 0
    protein_seqs: Optional[Dict[str, str]] = None  # record_id -> aligned AA seq (for CDS)
    metrics: Dict[str, Any] = field(default_factory=dict)
    ref_start: int = 0
    ref_end: int = 0
    strand: int = 1
    reading_frame: int = 0


@dataclass
class TransformRecord:
    """Reversible preprocessing provenance for orientation, circular rotation, and segment assignment."""
    record_id: str
    flipped: bool = False
    rotation_offset: int = 0
    segment_id: Optional[str] = None
    uses_uracil: bool = False
    u_positions: Optional[List[int]] = None


@dataclass
class AlignmentResult:
    """Represents the complete stitched multiple sequence alignment."""
    records: List[ViralRecord]  # records whose .seq is now the full aligned sequence
    blocks: List[AlignedBlock]
    alignment_length: int
    summary_report: Dict[str, Any] = field(default_factory=dict)
    qc_records: List[Dict[str, Any]] = field(default_factory=list)
    transforms: Dict[str, TransformRecord] = field(default_factory=dict)
    preprocessed_records: List[ViralRecord] = field(default_factory=list)
    segment_results: Optional[Dict[str, "AlignmentResult"]] = None
    timings_sec: Dict[str, float] = field(default_factory=dict)
