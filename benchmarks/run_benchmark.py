#!/usr/bin/env python3
"""
Virosphere Benchmark Runner for Smart-Align vs. MAFFT --auto.

Executes Smart-Align (v0.2.0) and orientation/rotation-matched MAFFT --auto
baselines across curated multi-genome viral GenBank panels (or single-file
smoke mode), wrapped with macOS `/usr/bin/time -l` for process-tree peak RSS
tracking, diagnostic failure ablations, `smart-align validate --json`, internal
CDS frame-breaking indel auditing, QC summarization, and downstream format
integrity checks (Biopython GenBank, GFF3 cumulative phase, NEXUS SETS, and
HyPhy/PAML per-gene MSAs).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import time
import warnings
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from Bio import SeqIO

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from smart_align.codon import reverse_complement, translate_dna  # noqa: E402
from smart_align.io import parse_fasta, parse_genbank  # noqa: E402
from smart_align.models import (  # noqa: E402
    ViralRecord,
    bio_order_indices,
    is_origin_wrapped_feature,
    plus_wrap_order,
    resolve_feature_bio_5p_phase,
)
from smart_align.preprocess import (  # noqa: E402
    assign_segments,
    auto_orient_records,
    rotate_circular_records,
    rotate_record,
    transform_record_rc,
    untransform_sequence,
)
from smart_align.stitcher import build_raw_to_aln_map  # noqa: E402

CORE_FAMILIES: Tuple[str, ...] = (
    "coronaviridae",
    "flaviviridae",
    "picornaviridae",
    "paramyxoviridae",
    "orthomyxoviridae",
    "arenaviridae",
    "circoviridae",
    "hepadnaviridae",
    "retroviridae",
    "adenoviridae",
)

FAMILY_CONFIGS: Dict[str, Dict[str, Any]] = {
    "coronaviridae": {
        "flags": ["--overlap-mode", "primary", "--block-mode", "union", "--auto-orient"],
        "genetic_code": 1,
        "circular": False,
        "segmented": False,
        "auto_orient": True,
    },
    "flaviviridae": {
        "flags": ["--auto-orient"],
        "genetic_code": 1,
        "circular": False,
        "segmented": False,
        "auto_orient": True,
    },
    "picornaviridae": {
        "flags": ["--auto-orient"],
        "genetic_code": 1,
        "circular": False,
        "segmented": False,
        "auto_orient": True,
    },
    "paramyxoviridae": {
        "flags": ["--overlap-mode", "primary", "--auto-orient"],
        "genetic_code": 1,
        "circular": False,
        "segmented": False,
        "auto_orient": True,
    },
    "orthomyxoviridae": {
        "flags": ["--segmented", "--overlap-mode", "primary", "--auto-orient"],
        "genetic_code": 1,
        "circular": False,
        "segmented": True,
        "auto_orient": True,
    },
    "arenaviridae": {
        "flags": ["--segmented", "--auto-orient"],
        "genetic_code": 1,
        "circular": False,
        "segmented": True,
        "auto_orient": True,
    },
    "circoviridae": {
        "flags": ["--circular", "--auto-orient", "--overlap-mode", "primary"],
        "genetic_code": 1,
        "circular": True,
        "segmented": False,
        "auto_orient": True,
    },
    "hepadnaviridae": {
        "flags": ["--circular", "--auto-orient", "--overlap-mode", "primary"],
        "genetic_code": 1,
        "circular": True,
        "segmented": False,
        "auto_orient": True,
    },
    "retroviridae": {
        "flags": ["--overlap-mode", "primary", "--block-mode", "union", "--auto-orient"],
        "genetic_code": 1,
        "circular": False,
        "segmented": False,
        "auto_orient": True,
    },
    "adenoviridae": {
        "flags": ["--overlap-mode", "primary", "--auto-orient"],
        "genetic_code": 1,
        "circular": False,
        "segmented": False,
        "auto_orient": True,
    },
    "poxviridae": {
        "flags": [
            "--overlap-mode",
            "primary",
            "--scale-mode",
            "--core-size",
            "25",
            "--accuracy",
            "fast",
        ],
        "genetic_code": 1,
        "circular": False,
        "segmented": False,
        "auto_orient": False,
    },
}

QC_CLASSIFICATIONS: Tuple[str, ...] = (
    "INTACT",
    "BOUNDARY_TRIMMED",
    "PREMATURE_STOP",
    "FRAMESHIFT_REPAIRED",
    "DEGRADED",
    "ABSENT",
    "NON_CODING",
)

BOUNDARY_SOURCES: Tuple[str, ...] = (
    "REFERENCE",
    "OWN_CDS",
    "OWN_CDS_SPLIT",
    "MINIPROT",
    "CODON_SNAPPED",
    "LIFTOVER",
    "ABSENT_COLLAPSED",
    "NON_CODING",
)

SUMMARY_TSV_COLUMNS: Tuple[str, ...] = (
    "family",
    "primary_status",
    "fallback_used",
    "n_records",
    "n_segments",
    "median_length_bp",
    "total_annotated_cds",
    "mean_pairwise_nt_id_pct",
    "sa_wall_clock_s",
    "sa_peak_rss_mb",
    "mafft_wall_clock_s",
    "mafft_peak_rss_mb",
    "lossless_status",
    "lossless_dropped_count",
    "validate_exit_code",
    "validate_passed",
    "overall_codon_consistency_pct",
    "min_block_consistency_pct",
    "intact_input_cds_total",
    "sa_internal_cds_gap_runs_total",
    "sa_frame_breaking_gap_runs_count",
    "sa_frame_breaking_indels_pct",
    "sa_disrupted_intact_cds_count",
    "sa_disrupted_intact_cds_pct",
    "mafft_internal_cds_gap_runs_total",
    "mafft_frame_breaking_gap_runs_count",
    "mafft_frame_breaking_indels_pct",
    "mafft_disrupted_intact_cds_count",
    "mafft_disrupted_intact_cds_pct",
    "qc_intact",
    "qc_boundary_trimmed",
    "qc_premature_stop",
    "qc_frameshift_repaired",
    "qc_degraded",
    "qc_absent",
    "qc_non_coding",
    "qc_own_cds",
    "qc_own_cds_split",
    "qc_codon_snapped",
    "qc_liftover",
    "qc_non_collinear_records",
    "qc_auto_oriented_records",
    "qc_rotated_records",
    "biopython_gbk_ok",
    "gff3_integrity_ok",
    "nexus_coverage_ok",
    "per_gene_hyphy_ok",
    "per_gene_msa_count",
    "per_gene_mod3_pct",
    "per_gene_zero_internal_stops_pct",
)

_TIME_HEADER_RE = re.compile(
    r"[ \t]*\d+(?:\.\d+)?[ \t]+real[ \t]+\d+(?:\.\d+)?[ \t]+user[ \t]+\d+(?:\.\d+)?[ \t]+sys[ \t]*\r?\n"
)
_TIME_STAT_LINE_RE = re.compile(r"^\s*\d+\s+[A-Za-z][A-Za-z0-9 _-]*\s*$")
_MAX_RSS_RE = re.compile(r"^\s*(\d+)\s+maximum resident set size\b", re.MULTILINE)


def resolve_smart_align_cmd(explicit_bin: Optional[str] = None) -> List[str]:
    if explicit_bin:
        return [explicit_bin]
    venv_bin = REPO_ROOT / ".venv" / "bin" / "smart-align"
    if venv_bin.is_file() and os.access(venv_bin, os.X_OK):
        return [str(venv_bin)]
    which_sa = shutil.which("smart-align")
    if which_sa:
        return [which_sa]
    return [sys.executable, "-m", "smart_align.cli"]


def resolve_mafft_bin(explicit_bin: Optional[str] = None) -> str:
    if explicit_bin:
        return explicit_bin
    if Path("/opt/homebrew/bin/mafft").is_file():
        return "/opt/homebrew/bin/mafft"
    found = shutil.which("mafft")
    return found or "/opt/homebrew/bin/mafft"


def parse_and_strip_time_l(stderr_text: str) -> Tuple[str, Optional[float]]:
    """
    Parses `maximum resident set size` (bytes -> MiB) from macOS `/usr/bin/time -l`
    trailing stats block and strips that trailing block cleanly while preserving
    all preceding tool warnings and diagnostics.
    """
    if not stderr_text:
        return "", None

    matches = list(_TIME_HEADER_RE.finditer(stderr_text))
    if not matches:
        return stderr_text, None

    last_match = matches[-1]
    tail = stderr_text[last_match.end() :]
    tail_lines = [ln for ln in tail.splitlines() if ln.strip()]
    if not tail_lines or not all(_TIME_STAT_LINE_RE.match(ln) for ln in tail_lines):
        return stderr_text, None

    rss_match = _MAX_RSS_RE.search(tail)
    peak_rss_mb: Optional[float] = None
    if rss_match:
        peak_rss_mb = round(int(rss_match.group(1)) / (1024.0 * 1024.0), 3)

    cleaned = stderr_text[: last_match.start()]
    if cleaned and not cleaned.endswith("\n"):
        cleaned += "\n"
    return cleaned, peak_rss_mb


def _decode_stream(raw: Any) -> str:
    if raw is None:
        return ""
    if isinstance(raw, bytes):
        return raw.decode("utf-8", errors="replace")
    return str(raw)


def run_timed_subprocess(
    cmd: List[str],
    *,
    timeout: float,
    stdout_path: Optional[Path] = None,
    use_time_l: bool = True,
) -> Dict[str, Any]:
    """Runs a subprocess optionally wrapped with `/usr/bin/time -l`."""
    time_bin = "/usr/bin/time"
    wrapped_cmd = (
        [time_bin, "-l", *cmd] if (use_time_l and Path(time_bin).is_file()) else list(cmd)
    )
    env = dict(os.environ)
    cur_path = env.get("PATH", "")
    for extra in ("/opt/homebrew/bin", "/usr/local/bin", "/usr/bin", "/bin"):
        if extra not in cur_path.split(":"):
            cur_path = f"{cur_path}:{extra}" if cur_path else extra
    env["PATH"] = cur_path

    t0 = time.perf_counter()
    timed_out = False
    exit_code = -1
    stdout_text = ""
    stderr_raw = ""

    if stdout_path is not None:
        stdout_path.parent.mkdir(parents=True, exist_ok=True)
        with open(stdout_path, "w", encoding="utf-8") as out_fh:
            try:
                proc = subprocess.run(
                    wrapped_cmd,
                    stdout=out_fh,
                    stderr=subprocess.PIPE,
                    text=True,
                    timeout=timeout,
                    env=env,
                    cwd=str(REPO_ROOT),
                )
                exit_code = proc.returncode
                stderr_raw = proc.stderr or ""
            except subprocess.TimeoutExpired as exc:
                timed_out = True
                stderr_raw = _decode_stream(exc.stderr)
    else:
        try:
            proc = subprocess.run(
                wrapped_cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=timeout,
                env=env,
                cwd=str(REPO_ROOT),
            )
            exit_code = proc.returncode
            stdout_text = proc.stdout or ""
            stderr_raw = proc.stderr or ""
        except subprocess.TimeoutExpired as exc:
            timed_out = True
            stdout_text = _decode_stream(exc.stdout)
            stderr_raw = _decode_stream(exc.stderr)

    wall_clock_s = round(time.perf_counter() - t0, 3)
    stderr_clean, peak_rss_mb = parse_and_strip_time_l(stderr_raw)
    return {
        "cmd": cmd,
        "wrapped_cmd": wrapped_cmd,
        "exit_code": exit_code,
        "timed_out": timed_out,
        "wall_clock_s": wall_clock_s,
        "peak_rss_mb": peak_rss_mb,
        "stdout": stdout_text,
        "stderr": stderr_clean,
    }


def _read_fasta_pairs(path: Path) -> List[Tuple[str, str]]:
    """Lightweight FASTA reader that preserves all-gap sequences (e.g., absent genes in per_gene MSAs)."""
    records: List[Tuple[str, str]] = []
    cur_id: Optional[str] = None
    parts: List[str] = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, "".join(parts).upper()))
                header = line[1:].strip()
                cur_id = header.split(None, 1)[0] if header else ""
                parts = []
            else:
                parts.append(line.replace(" ", ""))
    if cur_id is not None:
        records.append((cur_id, "".join(parts).upper()))
    return records


def compute_exact_pairwise_nt_identity(msa_paths: Sequence[Path]) -> float:
    """
    Computes exact O(N * L) column-wise pairwise nucleotide identity (%)
    across one or more aligned FASTA files (weighted across segments).
    """
    total_matches = 0
    total_comparisons = 0
    for path in msa_paths:
        if not path.is_file():
            continue
        recs = parse_fasta(path)
        seqs = [r.seq.upper() for r in recs if r.seq.replace("-", "")]
        if len(seqs) < 2:
            continue
        aln_len = len(seqs[0])
        if aln_len == 0 or any(len(s) != aln_len for s in seqs):
            continue
        for col in zip(*seqs):
            counts = Counter(col)
            m = len(col) - counts.pop("-", 0)
            if m >= 2:
                total_comparisons += m * (m - 1) // 2
                for cnt in counts.values():
                    if cnt >= 2:
                        total_matches += cnt * (cnt - 1) // 2
    return round((100.0 * total_matches / total_comparisons), 4) if total_comparisons > 0 else 100.0


def _build_smart_align_args(
    raw_gb: Path,
    out_prefix: Path,
    run_dir: Path,
    bio_flags: List[str],
    threads: int,
    mafft_bin: str,
    include_per_gene: bool = True,
) -> List[str]:
    args = [
        str(raw_gb),
        "-o",
        str(out_prefix),
        "-t",
        str(threads),
        "--mafft-path",
        mafft_bin,
        *bio_flags,
        "--qc-tsv",
        str(run_dir / "qc.tsv"),
        "--blocks-tsv",
        str(run_dir / "blocks.tsv"),
        "--blocks-bed",
        str(run_dir / "blocks.bed"),
        "--partitions",
        str(run_dir / "partitions.nex"),
        "--manifest",
        str(run_dir / "manifest.json"),
        "--report",
    ]
    if include_per_gene:
        idx_manifest = args.index("--manifest")
        args[idx_manifest:idx_manifest] = [
            "--per-gene-dir",
            str(run_dir / "per_gene"),
            "--strip-stops",
        ]
    return args


def _make_ablation_flags(bio_flags: List[str], label: str) -> Tuple[Optional[List[str]], bool, Optional[str]]:
    flags = list(bio_flags)
    if label == "no_per_gene":
        return flags, False, None
    if label == "ref_blocks_only":
        if "--block-mode" in flags:
            i = flags.index("--block-mode")
            if i + 1 < len(flags) and flags[i + 1] == "union":
                flags[i + 1] = "reference"
                return flags, True, None
        return None, True, "Primary flags do not include '--block-mode union'."
    if label == "overlap_nucleotide":
        if "--overlap-mode" in flags:
            i = flags.index("--overlap-mode")
            if i + 1 < len(flags) and flags[i + 1] == "primary":
                flags[i + 1] = "nucleotide"
                return flags, True, None
        return None, True, "Primary flags do not include '--overlap-mode primary'."
    if label == "no_auto_orient":
        if "--auto-orient" in flags:
            flags = [f for f in flags if f != "--auto-orient"]
            return flags, True, None
        return None, True, "Primary flags do not include '--auto-orient'."
    if label == "skip_failed_liftover":
        if "--skip-failed-liftover" not in flags:
            flags.append("--skip-failed-liftover")
            return flags, True, None
        return None, True, "Primary flags already include '--skip-failed-liftover'."
    if label == "accuracy_fast":
        if "--accuracy" in flags:
            i = flags.index("--accuracy")
            if i + 1 < len(flags) and flags[i + 1] == "fast":
                return None, True, "Primary flags already include '--accuracy fast'."
            if i + 1 < len(flags):
                flags[i + 1] = "fast"
                return flags, True, None
        flags.extend(["--accuracy", "fast"])
        return flags, True, None
    raise ValueError(f"Unknown ablation label: {label}")


def _write_smart_align_log(log_path: Path, run_res: Dict[str, Any]) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    parts: List[str] = [
        f"# Command: {' '.join(run_res['cmd'])}\n",
        f"# Exit code: {run_res['exit_code']} | Timed out: {run_res['timed_out']} | "
        f"Wall clock: {run_res['wall_clock_s']:.3f}s | Peak RSS: {run_res['peak_rss_mb']} MB\n",
    ]
    if run_res["stdout"]:
        parts.append("=== STDOUT ===\n")
        parts.append(run_res["stdout"])
        if not run_res["stdout"].endswith("\n"):
            parts.append("\n")
    if run_res["stderr"]:
        parts.append("=== STDERR ===\n")
        parts.append(run_res["stderr"])
        if not run_res["stderr"].endswith("\n"):
            parts.append("\n")
    log_path.write_text("".join(parts), encoding="utf-8")


def _discover_segment_outputs(
    run_dir: Path,
    out_prefix: Path,
    manifest_data: Dict[str, Any],
    segmented_flag: bool,
) -> Tuple[bool, List[Dict[str, Any]]]:
    """
    Deterministically discovers output paths using manifest['blocks'] keys when segmented.
    Returns (is_segmented, list of segment artifact dicts).
    """
    raw_blocks = manifest_data.get("blocks")
    is_seg = isinstance(raw_blocks, dict) or segmented_flag
    if isinstance(raw_blocks, dict):
        seg_tags = list(raw_blocks.keys())
        items: List[Dict[str, Any]] = []
        for seg_tag in seg_tags:
            seg_prefix = Path(f"{out_prefix}_{seg_tag}")
            items.append(
                {
                    "seg_tag": seg_tag,
                    "fasta": Path(f"{seg_prefix}.fasta"),
                    "gbk": Path(f"{seg_prefix}.gbk"),
                    "gff3": Path(f"{seg_prefix}.gff3"),
                    "ungapped_gff3": Path(f"{seg_prefix}.ungapped.gff3"),
                    "geneious": Path(f"{seg_prefix}.geneious"),
                    "blocks_tsv": run_dir / f"blocks_{seg_tag}.tsv",
                    "blocks_bed": run_dir / f"blocks_{seg_tag}.bed",
                    "partitions": run_dir / f"partitions_{seg_tag}.nex",
                    "per_gene_dir": run_dir / "per_gene" / seg_tag,
                }
            )
        return True, items

    return is_seg, [
        {
            "seg_tag": None,
            "fasta": Path(f"{out_prefix}.fasta"),
            "gbk": Path(f"{out_prefix}.gbk"),
            "gff3": Path(f"{out_prefix}.gff3"),
            "ungapped_gff3": Path(f"{out_prefix}.ungapped.gff3"),
            "geneious": Path(f"{out_prefix}.geneious"),
            "blocks_tsv": run_dir / "blocks.tsv",
            "blocks_bed": run_dir / "blocks.bed",
            "partitions": run_dir / "partitions.nex",
            "per_gene_dir": run_dir / "per_gene",
        }
    ]


def _run_validate_for_run(
    *,
    sa_cmd: List[str],
    raw_gb: Path,
    run_dir: Path,
    out_prefix: Path,
    manifest_path: Path,
    manifest_data: Dict[str, Any],
    circular: bool,
    segmented_flag: bool,
    genetic_code: int,
    timeout: float,
) -> Dict[str, Any]:
    is_seg, seg_items = _discover_segment_outputs(
        run_dir, out_prefix, manifest_data, segmented_flag
    )
    qc_tsv = run_dir / "qc.tsv"

    if not is_seg:
        item = seg_items[0]
        cmd = [
            *sa_cmd,
            "validate",
            str(item["fasta"]),
            "--raw",
            str(raw_gb),
            "--manifest",
            str(manifest_path),
            "-g",
            str(genetic_code),
            "--json",
        ]
        if qc_tsv.is_file():
            cmd.extend(["--qc-tsv", str(qc_tsv)])
        if item["blocks_tsv"].is_file():
            cmd.extend(["--blocks-tsv", str(item["blocks_tsv"])])
        if circular:
            cmd.append("--circular")

        res = run_timed_subprocess(cmd, timeout=min(timeout, 600.0), use_time_l=False)
        parsed: Dict[str, Any] = {}
        try:
            parsed = json.loads(res["stdout"])
        except json.JSONDecodeError:
            parsed = {
                "passed": False,
                "uniform_length_ok": False,
                "lossless_ok": False,
                "overall_consistency_pct": 0.0,
                "per_block": [],
                "rearranged_records": [],
                "errors": [
                    f"Failed to parse validate JSON output (exit={res['exit_code']}): {res['stderr'].strip()}"
                ],
            }
        per_block = parsed.get("per_block") or []
        audited_blocks = [b for b in per_block if int(b.get("audited_cols", 0)) > 0]
        min_blk_pct = (
            min(float(b["consistency_pct"]) for b in audited_blocks)
            if audited_blocks
            else 100.0
        )
        parsed["validate_exit_code"] = res["exit_code"]
        parsed["min_block_consistency_pct"] = round(min_blk_pct, 4)
        return parsed

    # Segmented validation: once per segment via manifest["blocks"].keys()
    seg_reports: Dict[str, Dict[str, Any]] = {}
    exit_codes: List[int] = []
    all_errors: List[str] = []
    rearranged_set: Set[str] = set()
    total_audited = 0
    total_consistent = 0
    min_blk_pcts: List[float] = []

    for item in seg_items:
        seg_tag = str(item["seg_tag"])
        cmd = [
            *sa_cmd,
            "validate",
            str(item["fasta"]),
            "--raw",
            str(raw_gb),
            "--manifest",
            str(manifest_path),
            "-g",
            str(genetic_code),
            "--segmented",
            "--json",
        ]
        if qc_tsv.is_file():
            cmd.extend(["--qc-tsv", str(qc_tsv)])
        if item["blocks_tsv"].is_file():
            cmd.extend(["--blocks-tsv", str(item["blocks_tsv"])])
        if circular:
            cmd.append("--circular")

        res = run_timed_subprocess(cmd, timeout=min(timeout, 600.0), use_time_l=False)
        exit_codes.append(res["exit_code"])
        try:
            seg_rep = json.loads(res["stdout"])
        except json.JSONDecodeError:
            seg_rep = {
                "passed": False,
                "uniform_length_ok": False,
                "lossless_ok": False,
                "overall_consistency_pct": 0.0,
                "per_block": [],
                "rearranged_records": [],
                "errors": [
                    f"[{seg_tag}] Failed to parse validate JSON (exit={res['exit_code']}): {res['stderr'].strip()}"
                ],
            }
        seg_rep["validate_exit_code"] = res["exit_code"]
        seg_reports[seg_tag] = seg_rep

        for b in seg_rep.get("per_block") or []:
            ac = int(b.get("audited_cols", 0))
            cc = int(b.get("consistent_cols", 0))
            total_audited += ac
            total_consistent += cc
            if ac > 0:
                min_blk_pcts.append(float(b["consistency_pct"]))
        for rid in seg_rep.get("rearranged_records") or []:
            rearranged_set.add(str(rid))
        for err in seg_rep.get("errors") or []:
            all_errors.append(f"[{seg_tag}] {err}")

    overall_pct = (
        round(100.0 * total_consistent / total_audited, 4) if total_audited > 0 else 100.0
    )
    first_nonzero = next((ec for ec in exit_codes if ec != 0), 0)
    return {
        "passed": bool(seg_reports) and all(bool(sr.get("passed")) for sr in seg_reports.values()),
        "uniform_length_ok": bool(seg_reports)
        and all(bool(sr.get("uniform_length_ok")) for sr in seg_reports.values()),
        "lossless_ok": bool(seg_reports)
        and all(bool(sr.get("lossless_ok")) for sr in seg_reports.values()),
        "segmented": True,
        "validate_exit_code": first_nonzero,
        "overall_consistency_pct": overall_pct,
        "min_block_consistency_pct": round(min(min_blk_pcts), 4) if min_blk_pcts else 100.0,
        "total_audited_cols": total_audited,
        "total_consistent_cols": total_consistent,
        "rearranged_records": sorted(rearranged_set),
        "errors": all_errors,
        "segments": seg_reports,
    }


def _apply_seq_transform(
    seq: str,
    *,
    flipped: bool = False,
    rotation_offset: int = 0,
) -> str:
    res = reverse_complement(seq) if flipped else seq
    n = len(res)
    if n > 0 and rotation_offset:
        off = rotation_offset % n
        if off != 0:
            res = res[off:] + res[:off]
    return res


def _fallback_segment_grouping(raw_records: List[ViralRecord]) -> List[Tuple[str, List[ViralRecord]]]:
    """Fallback grouping using GenBank /segment qualifier or CDS gene names when assign_segments raises."""
    groups: Dict[str, List[ViralRecord]] = defaultdict(list)
    for rec in raw_records:
        seg_val = None
        for feat in rec.features:
            if feat.feature_type == "source":
                vals = feat.qualifiers.get("segment") or []
                if vals and vals[0].strip():
                    seg_val = re.sub(r"[^A-Za-z0-9_.-]+", "_", vals[0].strip())
                    break
        if not seg_val:
            cds_genes = sorted({f.gene_name for f in rec.get_cds_features() if f.gene_name})
            seg_val = (
                re.sub(r"[^A-Za-z0-9_.-]+", "_", "_".join(cds_genes[:2]))
                if cds_genes
                else "unassigned"
            )
        groups[seg_val or "unassigned"].append(rec.copy())
    return [(seg_tag, recs) for seg_tag, recs in groups.items()]


def _prepare_and_run_mafft_baseline(
    *,
    raw_records: List[ViralRecord],
    run_dir: Path,
    out_prefix: Path,
    manifest_data: Optional[Dict[str, Any]],
    bio_flags: List[str],
    threads: int,
    mafft_bin: str,
    timeout: float,
) -> Dict[str, Any]:
    """
    Constructs mafft_input*.fasta matching Smart-Align transforms (Case A: manifest.json;
    Case B: read-only smart_align.preprocess helpers with /segment fallback) and runs
    `/usr/bin/time -l mafft --auto --thread <threads> --quiet`.
    """
    raw_by_id = {r.id: r for r in raw_records}
    is_circular = "--circular" in bio_flags
    is_segmented = "--segmented" in bio_flags
    do_auto_orient = "--auto-orient" in bio_flags

    cohorts: List[Tuple[Optional[str], List[Tuple[str, str]]]] = []
    resolved_transforms: Dict[str, Dict[str, Any]] = {}
    cohort_source = "manifest"

    if manifest_data is not None:
        tf_map = manifest_data.get("transforms") or {}
        for rid, tf in tf_map.items():
            resolved_transforms[rid] = {
                "flipped": bool(tf.get("flipped", False)),
                "rotation_offset": int(tf.get("rotation_offset", 0)),
                "segment_id": tf.get("segment_id"),
                "uses_uracil": bool(tf.get("uses_uracil", False)),
                "u_positions": tf.get("u_positions"),
            }
        raw_blocks = manifest_data.get("blocks")
        if isinstance(raw_blocks, dict):
            is_segmented = True
            for seg_tag in raw_blocks.keys():
                sa_fa = Path(f"{out_prefix}_{seg_tag}.fasta")
                if sa_fa.is_file():
                    active_ids = [r.id for r in parse_fasta(sa_fa)]
                else:
                    active_ids = [
                        r.id
                        for r in raw_records
                        if (tf_map.get(r.id) or {}).get("segment_id") == seg_tag
                    ]
                seq_pairs: List[Tuple[str, str]] = []
                for rid in active_ids:
                    if rid not in raw_by_id:
                        continue
                    tf = resolved_transforms.get(rid, {})
                    seq_pairs.append(
                        (
                            rid,
                            _apply_seq_transform(
                                raw_by_id[rid].seq,
                                flipped=bool(tf.get("flipped", False)),
                                rotation_offset=int(tf.get("rotation_offset", 0)),
                            ),
                        )
                    )
                cohorts.append((seg_tag, seq_pairs))
        else:
            sa_fa = Path(f"{out_prefix}.fasta")
            if sa_fa.is_file():
                active_ids = [r.id for r in parse_fasta(sa_fa)]
            else:
                skipped_ids = {
                    str(item.get("id"))
                    for item in (manifest_data.get("qc_summary") or {}).get("skipped_records") or []
                    if item.get("id")
                }
                active_ids = [r.id for r in raw_records if r.id not in skipped_ids]
            seq_pairs = []
            for rid in active_ids:
                if rid not in raw_by_id:
                    continue
                tf = resolved_transforms.get(rid, {})
                seq_pairs.append(
                    (
                        rid,
                        _apply_seq_transform(
                            raw_by_id[rid].seq,
                            flipped=bool(tf.get("flipped", False)),
                            rotation_offset=int(tf.get("rotation_offset", 0)),
                        ),
                    )
                )
            cohorts.append((None, seq_pairs))
    else:
        # Case B: no manifest survived; use read-only smart_align.preprocess helpers
        cohort_source = "preprocess_fallback"
        if is_segmented:
            try:
                seg_tuples = assign_segments(raw_records, mafft_bin=mafft_bin)
                seg_groups = [(tag, recs) for tag, recs, _ in seg_tuples]
            except Exception as exc:
                warnings.warn(
                    f"assign_segments failed in MAFFT Case B fallback ({exc}); "
                    f"using GenBank /segment fallback.",
                    UserWarning,
                    stacklevel=2,
                )
                seg_groups = _fallback_segment_grouping(raw_records)
        else:
            seg_groups = [(None, [r.copy() for r in raw_records])]

        for seg_tag, recs in seg_groups:
            work_recs = [r.copy() for r in recs]
            flipped_map: Dict[str, bool] = {r.id: False for r in work_recs}
            rot_map: Dict[str, int] = {r.id: 0 for r in work_recs}
            if do_auto_orient and len(work_recs) > 1:
                work_recs, flipped_map = auto_orient_records(
                    work_recs, circular=is_circular, mafft_bin=mafft_bin
                )
            if is_circular and len(work_recs) > 1:
                work_recs, rot_map = rotate_circular_records(
                    work_recs, mafft_bin=mafft_bin
                )
            for r in work_recs:
                resolved_transforms[r.id] = {
                    "flipped": bool(flipped_map.get(r.id, False)),
                    "rotation_offset": int(rot_map.get(r.id, 0)),
                    "segment_id": seg_tag,
                    "uses_uracil": False,
                    "u_positions": None,
                }
            cohorts.append((seg_tag, [(r.id, r.seq) for r in work_recs]))

    mafft_log_parts: List[str] = []
    mafft_aligned_paths: List[Path] = []
    total_wall_s = 0.0
    max_rss_mb: Optional[float] = None
    exit_codes: List[int] = []
    any_timed_out = False

    for seg_tag, seq_pairs in cohorts:
        if seg_tag is not None:
            in_fa = run_dir / f"mafft_input_{seg_tag}.fasta"
            out_fa = run_dir / f"mafft_aligned_{seg_tag}.fasta"
        else:
            in_fa = run_dir / "mafft_input.fasta"
            out_fa = run_dir / "mafft_aligned.fasta"

        with open(in_fa, "w", encoding="utf-8") as fh:
            for rid, seq in seq_pairs:
                fh.write(f">{rid}\n")
                for i in range(0, len(seq), 80):
                    fh.write(seq[i : i + 80] + "\n")

        if len(seq_pairs) <= 1:
            # Degenerate 1-sequence cohort: copy directly
            shutil.copy2(in_fa, out_fa)
            mafft_aligned_paths.append(out_fa)
            exit_codes.append(0)
            mafft_log_parts.append(f"[{seg_tag or 'single'}] 1 sequence; copied without MAFFT.\n")
            continue

        cmd = [mafft_bin, "--auto", "--thread", str(threads), "--quiet", str(in_fa)]
        res = run_timed_subprocess(cmd, timeout=timeout, stdout_path=out_fa, use_time_l=True)
        total_wall_s += float(res["wall_clock_s"])
        if res["peak_rss_mb"] is not None:
            max_rss_mb = (
                res["peak_rss_mb"]
                if max_rss_mb is None
                else max(max_rss_mb, res["peak_rss_mb"])
            )
        exit_codes.append(res["exit_code"])
        if res["timed_out"]:
            any_timed_out = True
        mafft_aligned_paths.append(out_fa)
        hdr = f"=== MAFFT [{seg_tag}] ===" if seg_tag is not None else "=== MAFFT ==="
        mafft_log_parts.append(
            f"{hdr}\n# Command: {' '.join(cmd)}\n"
            f"# Exit code: {res['exit_code']} | Timed out: {res['timed_out']} | "
            f"Wall clock: {res['wall_clock_s']:.3f}s | Peak RSS: {res['peak_rss_mb']} MB\n"
            + (res["stderr"] if res["stderr"] else "")
        )

    mafft_log_path = run_dir / "mafft.log"
    mafft_log_path.write_text("\n".join(mafft_log_parts), encoding="utf-8")

    return {
        "cohort_source": cohort_source,
        "aligned_paths": mafft_aligned_paths,
        "transforms": resolved_transforms,
        "exit_code": next((ec for ec in exit_codes if ec != 0), 0),
        "timed_out": any_timed_out,
        "wall_clock_s": round(total_wall_s, 3),
        "peak_rss_mb": max_rss_mb,
        "log_path": mafft_log_path,
    }


def evaluate_lossless_round_trip(
    raw_records: List[ViralRecord],
    sa_fasta_paths: Sequence[Path],
    transforms: Dict[str, Dict[str, Any]],
    skipped_records: Sequence[Dict[str, Any]],
) -> Dict[str, Any]:
    raw_by_id = {r.id: r for r in raw_records}
    seen_ids: Set[str] = set()
    mismatches: List[Dict[str, Any]] = []
    missing_from_raw: List[str] = []

    for fa_path in sa_fasta_paths:
        if not fa_path.is_file():
            mismatches.append({"file": str(fa_path), "error": "Aligned FASTA missing"})
            continue
        for aln_rec in parse_fasta(fa_path):
            seen_ids.add(aln_rec.id)
            if aln_rec.id not in raw_by_id:
                missing_from_raw.append(aln_rec.id)
                continue
            tf = transforms.get(aln_rec.id, {})
            recovered = untransform_sequence(
                aln_rec.seq.replace("-", ""),
                flipped=bool(tf.get("flipped", False)),
                rotation_offset=int(tf.get("rotation_offset", 0)),
                uses_uracil=bool(tf.get("uses_uracil", False)),
                u_positions=tf.get("u_positions"),
            )
            raw_seq = raw_by_id[aln_rec.id].seq
            if recovered != raw_seq:
                mismatches.append(
                    {
                        "record_id": aln_rec.id,
                        "recovered_len": len(recovered),
                        "raw_len": len(raw_seq),
                    }
                )

    missing_from_aln = sorted(set(raw_by_id.keys()) - seen_ids)
    dropped_count = max(len(missing_from_aln), len(skipped_records))

    if mismatches or missing_from_raw or not seen_ids:
        status = "FAIL"
    elif dropped_count > 0:
        status = "SKIPPED_RECORDS"
    else:
        status = "PASS"

    return {
        "status": status,
        "checked_records": len(seen_ids),
        "raw_records": len(raw_by_id),
        "dropped_count": dropped_count,
        "missing_from_alignment": missing_from_aln,
        "missing_from_raw": missing_from_raw,
        "mismatches": mismatches,
    }


def evaluate_internal_cds_frame_breaking_indels(
    *,
    raw_records: List[ViralRecord],
    msa_paths: Sequence[Path],
    transforms: Dict[str, Dict[str, Any]],
    circular: bool,
    genetic_code: int = 1,
) -> Dict[str, Any]:
    """
    M2.4 Section 5: Evaluates internal CDS frame-breaking indels identically on
    either Smart-Align or MAFFT --auto MSAs over all intact input CDS features
    belonging to active records.
    """
    raw_by_id = {r.id: r for r in raw_records}
    intact_cds_total = 0
    internal_gap_runs_total = 0
    frame_breaking_gap_runs_count = 0
    disrupted_intact_cds_count = 0
    evaluated_records = 0

    for msa_path in msa_paths:
        if not msa_path.is_file():
            continue
        aln_recs = parse_fasta(msa_path)
        for aln_rec in aln_recs:
            raw_rec = raw_by_id.get(aln_rec.id)
            if raw_rec is None:
                continue
            evaluated_records += 1
            tf = transforms.get(aln_rec.id, {})
            flipped = bool(tf.get("flipped", False))
            rot_off = int(tf.get("rotation_offset", 0))

            work_rec = raw_rec.copy()
            if flipped:
                work_rec = transform_record_rc(work_rec, circular=circular)
            if rot_off != 0:
                work_rec = rotate_record(work_rec, rot_off)

            aln_seq = aln_rec.seq.upper()
            ungapped = aln_seq.replace("-", "")
            if len(ungapped) != len(work_rec.seq):
                continue

            rec_len = len(work_rec.seq)
            r2a = build_raw_to_aln_map(ungapped, aln_seq)

            for feat in work_rec.get_cds_features():
                is_wrapped = is_origin_wrapped_feature(
                    feat, seq_len=rec_len, circular=circular
                )
                eff_circ = circular or is_wrapped
                if feat.sub_locations:
                    order = bio_order_indices(feat, seq_len=rec_len, circular=eff_circ)
                    subs = [feat.sub_locations[i] for i in order]
                else:
                    subs = [(feat.start, feat.end)]
                subs = [(s, e) for s, e in subs if 0 <= s < e <= rec_len]
                if not subs:
                    continue

                eff_phase = resolve_feature_bio_5p_phase(
                    feat, seq_len=rec_len, circular=eff_circ
                )
                nt_parts: List[str] = []
                for s, e in subs:
                    seg_nt = work_rec.seq[s:e]
                    if feat.strand == -1:
                        seg_nt = reverse_complement(seg_nt)
                    nt_parts.append(seg_nt)
                spliced_nt = "".join(nt_parts)

                if feat.is_partial_start or feat.is_partial_end:
                    continue
                if len(spliced_nt) <= eff_phase or (len(spliced_nt) - eff_phase) % 3 != 0:
                    continue
                aa = translate_dna(
                    spliced_nt[eff_phase:], table=genetic_code, allow_partial=False
                )
                if not aa:
                    continue
                internal_stops = aa[:-1].count("*") if aa.endswith("*") else aa.count("*")
                if internal_stops != 0:
                    continue

                intact_cds_total += 1
                seen_gap_runs: Set[Tuple[int, int]] = set()
                cds_disrupted = False

                # Evaluate internal gap runs strictly within each continuous exon [c_first .. c_last]
                for s, e in subs:
                    c_first = r2a[s]
                    c_last = r2a[e - 1]
                    if c_last <= c_first + 1:
                        continue
                    col = c_first
                    while col <= c_last:
                        if aln_seq[col] == "-":
                            g_start = col
                            while col <= c_last and aln_seq[col] == "-":
                                col += 1
                            g_end = col  # exclusive
                            if g_start > c_first and g_end <= c_last:
                                key = (g_start, g_end)
                                if key not in seen_gap_runs:
                                    seen_gap_runs.add(key)
                                    gap_len = g_end - g_start
                                    internal_gap_runs_total += 1
                                    if gap_len % 3 != 0:
                                        frame_breaking_gap_runs_count += 1
                                        cds_disrupted = True
                        else:
                            col += 1

                if cds_disrupted:
                    disrupted_intact_cds_count += 1

    fb_pct = (
        round(100.0 * frame_breaking_gap_runs_count / internal_gap_runs_total, 4)
        if internal_gap_runs_total > 0
        else 0.0
    )
    disrupted_pct = (
        round(100.0 * disrupted_intact_cds_count / intact_cds_total, 4)
        if intact_cds_total > 0
        else 0.0
    )
    return {
        "evaluated_records": evaluated_records,
        "intact_input_cds_total": intact_cds_total,
        "internal_cds_gap_runs_total": internal_gap_runs_total,
        "frame_breaking_gap_runs_count": frame_breaking_gap_runs_count,
        "frame_breaking_indels_pct": fb_pct,
        "disrupted_intact_cds_count": disrupted_intact_cds_count,
        "disrupted_intact_cds_pct": disrupted_pct,
    }


def summarize_qc(
    qc_tsv_path: Path,
    manifest_data: Optional[Dict[str, Any]],
) -> Dict[str, Any]:
    cls_counts: Dict[str, int] = {k: 0 for k in QC_CLASSIFICATIONS}
    bs_counts: Dict[str, int] = {k: 0 for k in BOUNDARY_SOURCES}
    outlier_counts: Counter = Counter()

    non_collinear_records: Set[str] = set()
    auto_oriented_records: Set[str] = set()
    rotated_records: Set[str] = set()
    degraded_or_absent_rows: List[Dict[str, Any]] = []
    frameshift_rows: List[Dict[str, Any]] = []
    total_rows = 0

    if qc_tsv_path.is_file():
        with open(qc_tsv_path, "r", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                total_rows += 1
                rid = str(row.get("record_id") or "").strip()
                cls = str(row.get("classification") or "").strip().upper()
                if cls:
                    cls_counts[cls] = cls_counts.get(cls, 0) + 1
                bs_raw = str(row.get("boundary_source") or "").strip().upper()
                bs_base = bs_raw.split("+", 1)[0] if bs_raw else ""
                if bs_base:
                    bs_counts[bs_base] = bs_counts.get(bs_base, 0) + 1

                oflags_raw = str(row.get("outlier_flags") or "").strip()
                if oflags_raw and oflags_raw != "NONE":
                    for tok in oflags_raw.split(","):
                        tok_c = tok.strip().upper()
                        if tok_c:
                            outlier_counts[tok_c] += 1
                            if tok_c == "NON_COLLINEAR" and rid:
                                non_collinear_records.add(rid)

                if str(row.get("flipped") or "").strip().lower() == "true" and rid:
                    auto_oriented_records.add(rid)
                try:
                    if int(row.get("rotation_offset") or 0) != 0 and rid:
                        rotated_records.add(rid)
                except ValueError:
                    pass

                if cls in ("DEGRADED", "ABSENT", "PREMATURE_STOP", "BOUNDARY_TRIMMED"):
                    degraded_or_absent_rows.append(
                        {
                            "record_id": rid,
                            "block_name": row.get("block_name"),
                            "classification": cls,
                            "boundary_source": bs_raw,
                            "internal_stops": row.get("internal_stops"),
                            "completeness": row.get("completeness"),
                        }
                    )
                if cls == "FRAMESHIFT_REPAIRED":
                    frameshift_rows.append(
                        {
                            "record_id": rid,
                            "block_name": row.get("block_name"),
                            "frameshift_count": row.get("frameshift_count"),
                            "boundary_source": bs_raw,
                        }
                    )

    if manifest_data:
        for rid, tf in (manifest_data.get("transforms") or {}).items():
            if tf.get("flipped"):
                auto_oriented_records.add(rid)
            if int(tf.get("rotation_offset", 0)) != 0:
                rotated_records.add(rid)
        for rid in (manifest_data.get("qc_summary") or {}).get("rearranged_records") or []:
            non_collinear_records.add(str(rid))

    return {
        "total_rows": total_rows,
        "classifications": cls_counts,
        "boundary_sources": bs_counts,
        "outlier_flags": dict(sorted(outlier_counts.items())),
        "non_collinear_records_count": len(non_collinear_records),
        "non_collinear_records": sorted(non_collinear_records),
        "auto_oriented_records_count": len(auto_oriented_records),
        "auto_oriented_records": sorted(auto_oriented_records),
        "rotated_records_count": len(rotated_records),
        "rotated_records": sorted(rotated_records),
        "frameshift_repaired_events": frameshift_rows,
        "non_intact_summary_sample_count": len(degraded_or_absent_rows),
    }


def _check_gff3_file(
    gff_path: Path,
    expected_seqs: Dict[str, str],
    *,
    is_gapped: bool,
    circular: bool,
) -> Tuple[bool, List[str]]:
    errors: List[str] = []
    if not gff_path.is_file():
        return False, [f"Missing GFF3 file: {gff_path}"]

    lines = gff_path.read_text(encoding="utf-8", errors="replace").splitlines()
    non_empty = [ln for ln in lines if ln.strip()]
    if not non_empty or non_empty[0].strip() != "##gff-version 3":
        errors.append(f"{gff_path.name}: missing '##gff-version 3' header")
        return False, errors

    region_lens: Dict[str, int] = {}
    cds_groups: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)

    for line_no, raw_line in enumerate(lines, start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line == "##FASTA":
            break
        if line.startswith("##sequence-region"):
            parts = line.split()
            if len(parts) < 4:
                errors.append(f"{gff_path.name}:{line_no}: malformed ##sequence-region")
                continue
            seqid = parts[1]
            try:
                sr_s = int(parts[2])
                sr_e = int(parts[3])
            except ValueError:
                errors.append(f"{gff_path.name}:{line_no}: non-integer ##sequence-region bounds")
                continue
            exp_seq = expected_seqs.get(seqid)
            if sr_s != 1 or (exp_seq is not None and sr_e != len(exp_seq)):
                errors.append(
                    f"{gff_path.name}:{line_no}: ##sequence-region {seqid} {sr_s}..{sr_e} "
                    f"!= expected 1..{len(exp_seq) if exp_seq is not None else '?'}"
                )
            region_lens[seqid] = sr_e
            continue
        if line.startswith("#"):
            continue

        cols = raw_line.split("\t")
        if len(cols) != 9:
            errors.append(f"{gff_path.name}:{line_no}: expected 9 tab columns, got {len(cols)}")
            continue
        seqid, _src, ftype, s_str, e_str, _sc, strand, phase, attrs_str = cols
        try:
            s_val = int(s_str)
            e_val = int(e_str)
        except ValueError:
            errors.append(f"{gff_path.name}:{line_no}: non-integer coordinates {s_str}..{e_str}")
            continue

        seq_len = len(expected_seqs[seqid]) if seqid in expected_seqs else region_lens.get(seqid)
        if seq_len is None or s_val < 1 or e_val < s_val or e_val > seq_len:
            errors.append(
                f"{gff_path.name}:{line_no}: out-of-bounds {seqid} {s_val}..{e_val} (len={seq_len})"
            )
            continue

        if strand not in ("+", "-", "."):
            errors.append(f"{gff_path.name}:{line_no}: invalid strand '{strand}'")

        if ftype == "CDS":
            if phase not in ("0", "1", "2"):
                errors.append(f"{gff_path.name}:{line_no}: invalid CDS phase '{phase}'")
                continue
            attrs: Dict[str, str] = {}
            for item in attrs_str.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attrs[k.strip()] = v.strip()
            gid = attrs.get("ID") or f"__line_{line_no}"
            cds_groups[(seqid, gid)].append(
                {
                    "s0": s_val - 1,
                    "e0": e_val,
                    "strand": -1 if strand == "-" else 1,
                    "phase": int(phase),
                    "origin_wrapped": attrs.get("origin_wrapped", "").lower() == "true",
                    "partial_start": attrs.get("partial_start", "").lower() == "true",
                    "partial_end": attrs.get("partial_end", "").lower() == "true",
                }
            )

    # Cumulative phase propagation check for multi-exon CDS IDs
    for (seqid, gid), exons in cds_groups.items():
        if len(exons) <= 1:
            continue
        seq_str = expected_seqs.get(seqid, "")
        seq_len = len(seq_str) if seq_str else region_lens.get(seqid, 0)
        strand_int = exons[0]["strand"]
        is_wrapped = any(ex["origin_wrapped"] for ex in exons)

        if is_wrapped or circular:
            # Determine biological order consistent with Smart-Align models/io
            subs = [(ex["s0"], ex["e0"]) for ex in exons]
            asc_idx = sorted(range(len(subs)), key=lambda i: (subs[i][0], subs[i][1]))
            has_gap = any(
                subs[asc_idx[i]][1] < subs[asc_idx[i + 1]][0] for i in range(len(asc_idx) - 1)
            )
            # Check if file order already has a wrap drop/rise
            if strand_int == 1 and any(subs[i][0] > subs[i + 1][0] for i in range(len(subs) - 1)):
                ordered_exons = list(exons)
            elif strand_int == -1 and any(
                subs[i][0] < subs[i + 1][0] for i in range(len(subs) - 1)
            ):
                ordered_exons = list(exons)
            elif is_wrapped and has_gap:
                plus_subs = plus_wrap_order(subs, strand=strand_int)
                sub_to_ex = {(ex["s0"], ex["e0"]): ex for ex in exons}
                ordered_plus = [sub_to_ex[s] for s in plus_subs]
                ordered_exons = list(reversed(ordered_plus)) if strand_int == -1 else ordered_plus
            else:
                ordered_exons = sorted(
                    exons, key=lambda x: (x["s0"], x["e0"]), reverse=(strand_int == -1)
                )
        else:
            ordered_exons = sorted(
                exons, key=lambda x: (x["s0"], x["e0"]), reverse=(strand_int == -1)
            )

        curr_phase = ordered_exons[0]["phase"]
        for idx in range(len(ordered_exons) - 1):
            ex = ordered_exons[idx]
            nxt = ordered_exons[idx + 1]
            if is_gapped and seq_str:
                sub_slice = seq_str[ex["s0"] : ex["e0"]]
                seg_len = len(sub_slice) - sub_slice.count("-")
            else:
                seg_len = max(0, ex["e0"] - ex["s0"])
            exp_next = (3 - ((seg_len - curr_phase) % 3)) % 3
            if nxt["phase"] != exp_next:
                errors.append(
                    f"{gff_path.name}: phase propagation mismatch on {seqid}/{gid} "
                    f"(exon {idx} len={seg_len}, phase={curr_phase} -> expected next={exp_next}, "
                    f"got {nxt['phase']}; len={seq_len})"
                )
                break
            curr_phase = nxt["phase"]

    return len(errors) == 0, errors


def _parse_charset_cols(spec: str) -> Tuple[List[int], Optional[str]]:
    cols: List[int] = []
    for tok in spec.strip().split():
        m = re.fullmatch(r"(\d+)(?:-(\d+)(?:\\(\d+))?)?", tok)
        if not m:
            return [], f"Unrecognized charset token '{tok}'"
        start = int(m.group(1))
        end = int(m.group(2)) if m.group(2) is not None else start
        stride = int(m.group(3)) if m.group(3) is not None else 1
        if stride < 1 or end < start or start < 1:
            return [], f"Invalid charset range '{tok}'"
        cols.extend(range(start, end + 1, stride))
    return cols, None


def _check_nexus_file(nex_path: Path, aln_len: int) -> Tuple[bool, List[str]]:
    errors: List[str] = []
    if not nex_path.is_file():
        return False, [f"Missing NEXUS partitions file: {nex_path}"]
    text = nex_path.read_text(encoding="utf-8", errors="replace")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines or not lines[0].upper().startswith("#NEXUS"):
        errors.append(f"{nex_path.name}: missing '#NEXUS' header")
        return False, errors

    low = text.lower()
    if "begin sets;" not in low or "end;" not in low:
        errors.append(f"{nex_path.name}: missing 'begin sets; ... end;' block")
        return False, errors

    seen_cols: Set[int] = set()
    overlaps: List[int] = []
    charset_count = 0

    for line in lines:
        m = re.match(r"^charset\s+\S+\s*=\s*(.+?);\s*$", line, flags=re.IGNORECASE)
        if not m:
            continue
        charset_count += 1
        cols, parse_err = _parse_charset_cols(m.group(1))
        if parse_err:
            errors.append(f"{nex_path.name}: {parse_err}")
            continue
        for c in cols:
            if c in seen_cols:
                overlaps.append(c)
            seen_cols.add(c)

    if charset_count == 0 and aln_len > 0:
        errors.append(f"{nex_path.name}: no charset definitions found")
    expected = set(range(1, aln_len + 1))
    missing = sorted(expected - seen_cols)
    extra = sorted(seen_cols - expected)
    if overlaps:
        errors.append(f"{nex_path.name}: {len(overlaps)} overlapping columns (first: {overlaps[:5]})")
    if missing:
        errors.append(f"{nex_path.name}: {len(missing)} missing columns (first: {missing[:5]})")
    if extra:
        errors.append(f"{nex_path.name}: {len(extra)} out-of-range columns (first: {extra[:5]})")

    return len(errors) == 0, errors


def evaluate_downstream_checks(
    *,
    run_dir: Path,
    out_prefix: Path,
    manifest_data: Optional[Dict[str, Any]],
    segmented_flag: bool,
    circular: bool,
) -> Dict[str, Any]:
    if manifest_data is not None:
        is_seg, seg_items = _discover_segment_outputs(
            run_dir, out_prefix, manifest_data, segmented_flag
        )
    else:
        is_seg, seg_items = False, [
            {
                "seg_tag": None,
                "fasta": Path(f"{out_prefix}.fasta"),
                "gbk": Path(f"{out_prefix}.gbk"),
                "gff3": Path(f"{out_prefix}.gff3"),
                "ungapped_gff3": Path(f"{out_prefix}.ungapped.gff3"),
                "partitions": run_dir / "partitions.nex",
                "per_gene_dir": run_dir / "per_gene",
            }
        ]

    gbk_errors: List[str] = []
    gff3_errors: List[str] = []
    nexus_errors: List[str] = []
    per_gene_errors: List[str] = []

    gbk_checked = 0
    gff3_checked = 0
    nexus_checked = 0

    for item in seg_items:
        fa_path = item["fasta"]
        if not fa_path.is_file():
            gbk_errors.append(f"Missing aligned FASTA: {fa_path}")
            gff3_errors.append(f"Missing aligned FASTA: {fa_path}")
            nexus_errors.append(f"Missing aligned FASTA: {fa_path}")
            continue

        aln_recs = parse_fasta(fa_path)
        aln_seqs = {r.id: r.seq for r in aln_recs}
        ungapped_seqs = {r.id: r.seq.replace("-", "") for r in aln_recs}
        aln_len = len(aln_recs[0].seq) if aln_recs else 0

        # 1. Biopython SeqIO.parse check on .gbk
        gbk_path = item["gbk"]
        gbk_checked += 1
        if not gbk_path.is_file():
            gbk_errors.append(f"Missing GenBank file: {gbk_path}")
        else:
            try:
                bp_recs = list(SeqIO.parse(str(gbk_path), "genbank"))
                if len(bp_recs) != len(aln_recs):
                    gbk_errors.append(
                        f"{gbk_path.name}: record count {len(bp_recs)} != FASTA {len(aln_recs)}"
                    )
                for bpr in bp_recs:
                    if len(bpr.seq) != aln_len:
                        gbk_errors.append(
                            f"{gbk_path.name}: {bpr.id} len={len(bpr.seq)} != aln_len={aln_len}"
                        )
                    for feat in bpr.features:
                        s_f = int(feat.location.start)
                        e_f = int(feat.location.end)
                        if not (0 <= s_f <= e_f <= aln_len):
                            gbk_errors.append(
                                f"{gbk_path.name}: {bpr.id} feature {feat.type} out-of-bounds {s_f}..{e_f}"
                            )
                            break
            except Exception as exc:
                gbk_errors.append(f"{gbk_path.name}: Bio.SeqIO.parse raised {type(exc).__name__}: {exc}")

        # 2. GFF3 integrity & cumulative phase propagation (.gff3 and .ungapped.gff3)
        gff3_checked += 1
        ok_g, errs_g = _check_gff3_file(
            item["gff3"], aln_seqs, is_gapped=True, circular=circular
        )
        if not ok_g:
            gff3_errors.extend(errs_g)
        ok_u, errs_u = _check_gff3_file(
            item["ungapped_gff3"], ungapped_seqs, is_gapped=False, circular=circular
        )
        if not ok_u:
            gff3_errors.extend(errs_u)

        # 3. NEXUS 1..L contiguous disjoint coverage
        nexus_checked += 1
        ok_n, errs_n = _check_nexus_file(item["partitions"], aln_len)
        if not ok_n:
            nexus_errors.extend(errs_n)

    # 4. Per-gene HyPhy/PAML cleanliness across all per_gene dirs
    pg_nt_files: List[Path] = []
    if is_seg:
        for item in seg_items:
            pg_dir = item["per_gene_dir"]
            if pg_dir.is_dir():
                pg_nt_files.extend(
                    sorted(p for p in pg_dir.glob("*.fasta") if not p.name.endswith(".aa.fasta"))
                )
    else:
        pg_dir = run_dir / "per_gene"
        if pg_dir.is_dir():
            pg_nt_files.extend(
                sorted(p for p in pg_dir.glob("*.fasta") if not p.name.endswith(".aa.fasta"))
            )

    per_gene_msa_count = len(pg_nt_files)
    mod3_clean_count = 0
    zero_stops_count = 0
    aa_checked_count = 0

    for nt_path in pg_nt_files:
        nt_recs = _read_fasta_pairs(nt_path)
        lengths = {len(seq) for _rid, seq in nt_recs}
        nt_ok = bool(nt_recs) and len(lengths) == 1
        gene_len = next(iter(lengths)) if len(lengths) == 1 else 0
        if not nt_ok or gene_len == 0 or gene_len % 3 != 0:
            per_gene_errors.append(
                f"{nt_path.name}: length={sorted(lengths)} not uniform positive mod 3"
            )
            nt_ok = False
        else:
            split_found = False
            for rid, s in nt_recs:
                for pos in range(0, gene_len, 3):
                    cod = s[pos : pos + 3]
                    if "-" in cod and cod != "---":
                        split_found = True
                        per_gene_errors.append(
                            f"{nt_path.name}: split-codon gap '{cod}' in {rid} at pos {pos}"
                        )
                        break
                if split_found:
                    break
            if not split_found:
                mod3_clean_count += 1

        aa_path = nt_path.with_name(f"{nt_path.stem}.aa.fasta")
        if not aa_path.is_file():
            per_gene_errors.append(f"Missing paired AA MSA: {aa_path}")
        else:
            aa_checked_count += 1
            aa_recs = _read_fasta_pairs(aa_path)
            stop_recs = [rid for rid, seq in aa_recs if "*" in seq]
            if stop_recs:
                per_gene_errors.append(
                    f"{aa_path.name}: '*' stop codon present in {len(stop_recs)} record(s) (first: {stop_recs[:3]})"
                )
            else:
                zero_stops_count += 1

    per_gene_mod3_pct = (
        round(100.0 * mod3_clean_count / per_gene_msa_count, 4)
        if per_gene_msa_count > 0
        else 0.0
    )
    per_gene_zero_stops_pct = (
        round(100.0 * zero_stops_count / aa_checked_count, 4)
        if aa_checked_count > 0
        else 0.0
    )
    per_gene_hyphy_ok = (
        per_gene_msa_count > 0
        and aa_checked_count == per_gene_msa_count
        and mod3_clean_count == per_gene_msa_count
        and zero_stops_count == aa_checked_count
    )

    return {
        "biopython_gbk_ok": gbk_checked > 0 and len(gbk_errors) == 0,
        "biopython_gbk_errors": gbk_errors,
        "gff3_integrity_ok": gff3_checked > 0 and len(gff3_errors) == 0,
        "gff3_integrity_errors": gff3_errors,
        "nexus_coverage_ok": nexus_checked > 0 and len(nexus_errors) == 0,
        "nexus_coverage_errors": nexus_errors,
        "per_gene_hyphy_ok": per_gene_hyphy_ok,
        "per_gene_msa_count": per_gene_msa_count,
        "per_gene_mod3_pct": per_gene_mod3_pct,
        "per_gene_zero_internal_stops_pct": per_gene_zero_stops_pct,
        "per_gene_errors": per_gene_errors,
    }


def _infer_smoke_config(gb_path: Path) -> Dict[str, Any]:
    stem = gb_path.stem.lower()
    if stem in FAMILY_CONFIGS:
        return dict(FAMILY_CONFIGS[stem])
    return {
        "flags": ["--overlap-mode", "primary", "--auto-orient"],
        "genetic_code": 1,
        "circular": False,
        "segmented": False,
        "auto_orient": True,
    }


def run_single_panel(
    *,
    family: str,
    raw_gb: Path,
    bio_flags: List[str],
    genetic_code: int,
    circular: bool,
    segmented_flag: bool,
    runs_root: Path,
    results_root: Path,
    sa_cmd: List[str],
    mafft_bin: str,
    threads: int,
    timeout: float,
) -> Dict[str, Any]:
    run_dir = runs_root / family
    res_dir = results_root / family
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    res_dir.mkdir(parents=True, exist_ok=True)
    out_prefix = run_dir / f"sa_{family}"

    raw_records = parse_genbank(raw_gb, circular=circular)
    n_records = len(raw_records)
    median_length_bp = round(float(statistics.median(len(r.seq) for r in raw_records)), 2)
    total_annotated_cds = sum(len(r.get_cds_features()) for r in raw_records)

    # 1. Primary Smart-Align execution
    primary_args = _build_smart_align_args(
        raw_gb=raw_gb,
        out_prefix=out_prefix,
        run_dir=run_dir,
        bio_flags=bio_flags,
        threads=threads,
        mafft_bin=mafft_bin,
        include_per_gene=True,
    )
    primary_res = run_timed_subprocess(
        [*sa_cmd, *primary_args], timeout=timeout, use_time_l=True
    )
    _write_smart_align_log(res_dir / "smart_align.log", primary_res)

    primary_ok = (primary_res["exit_code"] == 0) and (not primary_res["timed_out"])
    primary_status = (
        "PASS" if primary_ok else ("TIMEOUT" if primary_res["timed_out"] else "FAIL")
    )

    active_run_dir = run_dir
    active_out_prefix = out_prefix
    active_bio_flags = list(bio_flags)
    fallback_used: Optional[str] = None

    # 2. Diagnostic CLI Fallback Protocol (M2.3) if primary failed or timed out
    fallback_diag: Dict[str, Any] = {
        "primary_failed": not primary_ok,
        "primary_status": primary_status,
        "ablations": [],
    }
    if not primary_ok:
        fallback_diag["primary_failure"] = {
            "cmd": primary_res["cmd"],
            "exit_code": primary_res["exit_code"],
            "timed_out": primary_res["timed_out"],
            "wall_clock_s": primary_res["wall_clock_s"],
            "peak_rss_mb": primary_res["peak_rss_mb"],
            "stderr": primary_res["stderr"],
            "stdout_tail": primary_res["stdout"][-4000:],
        }
        ablation_order = (
            "no_per_gene",
            "ref_blocks_only",
            "overlap_nucleotide",
            "no_auto_orient",
            "skip_failed_liftover",
            "accuracy_fast",
        )
        for label in ablation_order:
            abl_flags, inc_pg, skip_reason = _make_ablation_flags(bio_flags, label)
            if abl_flags is None:
                fallback_diag["ablations"].append(
                    {
                        "label": label,
                        "status": "NOT_APPLICABLE",
                        "reason": skip_reason,
                    }
                )
                continue

            diag_dir = run_dir / f"diag_{label}"
            diag_dir.mkdir(parents=True, exist_ok=True)
            diag_prefix = diag_dir / f"sa_{family}"
            diag_args = _build_smart_align_args(
                raw_gb=raw_gb,
                out_prefix=diag_prefix,
                run_dir=diag_dir,
                bio_flags=abl_flags,
                threads=threads,
                mafft_bin=mafft_bin,
                include_per_gene=inc_pg,
            )
            diag_res = run_timed_subprocess(
                [*sa_cmd, *diag_args], timeout=timeout, use_time_l=True
            )
            _write_smart_align_log(diag_dir / "smart_align.log", diag_res)
            diag_ok = (diag_res["exit_code"] == 0) and (not diag_res["timed_out"])

            diag_entry: Dict[str, Any] = {
                "label": label,
                "status": "PASS" if diag_ok else ("TIMEOUT" if diag_res["timed_out"] else "FAIL"),
                "cmd": diag_res["cmd"],
                "exit_code": diag_res["exit_code"],
                "timed_out": diag_res["timed_out"],
                "wall_clock_s": diag_res["wall_clock_s"],
                "peak_rss_mb": diag_res["peak_rss_mb"],
                "stderr_tail": diag_res["stderr"][-2000:],
            }
            diag_manifest_path = diag_dir / "manifest.json"
            if diag_ok and diag_manifest_path.is_file():
                diag_man = json.loads(diag_manifest_path.read_text(encoding="utf-8"))
                diag_val = _run_validate_for_run(
                    sa_cmd=sa_cmd,
                    raw_gb=raw_gb,
                    run_dir=diag_dir,
                    out_prefix=diag_prefix,
                    manifest_path=diag_manifest_path,
                    manifest_data=diag_man,
                    circular="--circular" in abl_flags,
                    segmented_flag="--segmented" in abl_flags,
                    genetic_code=genetic_code,
                    timeout=timeout,
                )
                diag_entry["validate_passed"] = diag_val.get("passed", False)
                diag_entry["overall_consistency_pct"] = diag_val.get("overall_consistency_pct")
                if fallback_used is None:
                    fallback_used = label
                    active_run_dir = diag_dir
                    active_out_prefix = diag_prefix
                    active_bio_flags = abl_flags
            fallback_diag["ablations"].append(diag_entry)

    (res_dir / "fallback_diagnostics.json").write_text(
        json.dumps(fallback_diag, indent=2) + "\n", encoding="utf-8"
    )

    # Load active manifest if present (from primary or selected fallback)
    manifest_path = active_run_dir / "manifest.json"
    manifest_data: Optional[Dict[str, Any]] = None
    if manifest_path.is_file():
        manifest_data = json.loads(manifest_path.read_text(encoding="utf-8"))

    # 3. Validate Smart-Align outputs (if manifest & alignment exist)
    if manifest_data is not None:
        validate_report = _run_validate_for_run(
            sa_cmd=sa_cmd,
            raw_gb=raw_gb,
            run_dir=active_run_dir,
            out_prefix=active_out_prefix,
            manifest_path=manifest_path,
            manifest_data=manifest_data,
            circular="--circular" in active_bio_flags,
            segmented_flag="--segmented" in active_bio_flags,
            genetic_code=genetic_code,
            timeout=timeout,
        )
    else:
        validate_report = {
            "passed": False,
            "uniform_length_ok": False,
            "lossless_ok": False,
            "validate_exit_code": 1,
            "overall_consistency_pct": 0.0,
            "min_block_consistency_pct": 0.0,
            "rearranged_records": [],
            "errors": ["No Smart-Align alignment or manifest produced."],
        }
    (res_dir / "validate.json").write_text(
        json.dumps(validate_report, indent=2) + "\n", encoding="utf-8"
    )

    # 4. Run baseline MAFFT --auto with matching transforms/segments
    mafft_res = _prepare_and_run_mafft_baseline(
        raw_records=raw_records,
        run_dir=run_dir,
        out_prefix=active_out_prefix,
        manifest_data=manifest_data,
        bio_flags=active_bio_flags,
        threads=threads,
        mafft_bin=mafft_bin,
        timeout=timeout,
    )
    shutil.copy2(mafft_res["log_path"], res_dir / "mafft.log")

    # 5. Discover Smart-Align FASTA paths & compute panel stats / lossless / CDS disruption / QC / downstream
    if manifest_data is not None:
        _is_seg, seg_items = _discover_segment_outputs(
            active_run_dir,
            active_out_prefix,
            manifest_data,
            "--segmented" in active_bio_flags,
        )
        sa_fasta_paths = [item["fasta"] for item in seg_items]
        n_segments = len(seg_items)
        transforms_for_eval = {
            rid: {
                "flipped": bool(tf.get("flipped", False)),
                "rotation_offset": int(tf.get("rotation_offset", 0)),
                "segment_id": tf.get("segment_id"),
                "uses_uracil": bool(tf.get("uses_uracil", False)),
                "u_positions": tf.get("u_positions"),
            }
            for rid, tf in (manifest_data.get("transforms") or {}).items()
        }
        skipped_recs = (manifest_data.get("qc_summary") or {}).get("skipped_records") or []
    else:
        sa_fasta_paths = []
        n_segments = len(mafft_res["aligned_paths"])
        transforms_for_eval = mafft_res["transforms"]
        skipped_recs = []

    msa_for_nt_id = (
        sa_fasta_paths
        if (sa_fasta_paths and all(p.is_file() for p in sa_fasta_paths))
        else mafft_res["aligned_paths"]
    )
    mean_pairwise_nt_id_pct = compute_exact_pairwise_nt_identity(msa_for_nt_id)

    if sa_fasta_paths and manifest_data is not None:
        lossless_info = evaluate_lossless_round_trip(
            raw_records=raw_records,
            sa_fasta_paths=sa_fasta_paths,
            transforms=transforms_for_eval,
            skipped_records=skipped_recs,
        )
        sa_cds_metrics = evaluate_internal_cds_frame_breaking_indels(
            raw_records=raw_records,
            msa_paths=sa_fasta_paths,
            transforms=transforms_for_eval,
            circular="--circular" in active_bio_flags,
            genetic_code=genetic_code,
        )
    else:
        lossless_info = {
            "status": "FAIL",
            "checked_records": 0,
            "raw_records": n_records,
            "dropped_count": n_records,
            "missing_from_alignment": [r.id for r in raw_records],
            "missing_from_raw": [],
            "mismatches": [{"error": "No Smart-Align FASTA output"}],
        }
        sa_cds_metrics = {
            "evaluated_records": 0,
            "intact_input_cds_total": 0,
            "internal_cds_gap_runs_total": 0,
            "frame_breaking_gap_runs_count": 0,
            "frame_breaking_indels_pct": 0.0,
            "disrupted_intact_cds_count": 0,
            "disrupted_intact_cds_pct": 0.0,
        }

    mafft_cds_metrics = evaluate_internal_cds_frame_breaking_indels(
        raw_records=raw_records,
        msa_paths=mafft_res["aligned_paths"],
        transforms=mafft_res["transforms"],
        circular="--circular" in active_bio_flags,
        genetic_code=genetic_code,
    )

    qc_summary = summarize_qc(active_run_dir / "qc.tsv", manifest_data)
    (res_dir / "qc_summary.json").write_text(
        json.dumps(qc_summary, indent=2) + "\n", encoding="utf-8"
    )

    downstream = evaluate_downstream_checks(
        run_dir=active_run_dir,
        out_prefix=active_out_prefix,
        manifest_data=manifest_data,
        segmented_flag="--segmented" in active_bio_flags,
        circular="--circular" in active_bio_flags,
    )
    (res_dir / "downstream_checks.json").write_text(
        json.dumps(downstream, indent=2) + "\n", encoding="utf-8"
    )

    intact_denom = (
        sa_cds_metrics["intact_input_cds_total"]
        if sa_cds_metrics["intact_input_cds_total"] > 0
        else mafft_cds_metrics["intact_input_cds_total"]
    )
    cls_c = qc_summary["classifications"]
    bs_c = qc_summary["boundary_sources"]

    run_metrics: Dict[str, Any] = {
        "family": family,
        "smart_align_version": manifest_data.get("smart_align_version") if manifest_data else None,
        "raw_gb": str(raw_gb),
        "primary_status": primary_status,
        "fallback_used": fallback_used or "NONE",
        "bio_flags": bio_flags,
        "n_records": n_records,
        "n_segments": n_segments,
        "median_length_bp": median_length_bp,
        "total_annotated_cds": total_annotated_cds,
        "mean_pairwise_nt_id_pct": mean_pairwise_nt_id_pct,
        "sa_wall_clock_s": primary_res["wall_clock_s"],
        "sa_peak_rss_mb": primary_res["peak_rss_mb"],
        "mafft_wall_clock_s": mafft_res["wall_clock_s"],
        "mafft_peak_rss_mb": mafft_res["peak_rss_mb"],
        "mafft_exit_code": mafft_res["exit_code"],
        "lossless_status": lossless_info["status"],
        "lossless_dropped_count": lossless_info["dropped_count"],
        "lossless_details": lossless_info,
        "validate_exit_code": validate_report.get("validate_exit_code", 1),
        "validate_passed": bool(validate_report.get("passed", False)),
        "overall_codon_consistency_pct": validate_report.get("overall_consistency_pct", 0.0),
        "min_block_consistency_pct": validate_report.get("min_block_consistency_pct", 0.0),
        "rearranged_records": validate_report.get("rearranged_records", []),
        "validate_errors": validate_report.get("errors", []),
        "intact_input_cds_total": intact_denom,
        "smart_align_cds_metrics": sa_cds_metrics,
        "mafft_auto_cds_metrics": mafft_cds_metrics,
        "sa_internal_cds_gap_runs_total": sa_cds_metrics["internal_cds_gap_runs_total"],
        "sa_frame_breaking_gap_runs_count": sa_cds_metrics["frame_breaking_gap_runs_count"],
        "sa_frame_breaking_indels_pct": sa_cds_metrics["frame_breaking_indels_pct"],
        "sa_disrupted_intact_cds_count": sa_cds_metrics["disrupted_intact_cds_count"],
        "sa_disrupted_intact_cds_pct": sa_cds_metrics["disrupted_intact_cds_pct"],
        "mafft_internal_cds_gap_runs_total": mafft_cds_metrics["internal_cds_gap_runs_total"],
        "mafft_frame_breaking_gap_runs_count": mafft_cds_metrics["frame_breaking_gap_runs_count"],
        "mafft_frame_breaking_indels_pct": mafft_cds_metrics["frame_breaking_indels_pct"],
        "mafft_disrupted_intact_cds_count": mafft_cds_metrics["disrupted_intact_cds_count"],
        "mafft_disrupted_intact_cds_pct": mafft_cds_metrics["disrupted_intact_cds_pct"],
        "qc_intact": cls_c.get("INTACT", 0),
        "qc_boundary_trimmed": cls_c.get("BOUNDARY_TRIMMED", 0),
        "qc_premature_stop": cls_c.get("PREMATURE_STOP", 0),
        "qc_frameshift_repaired": cls_c.get("FRAMESHIFT_REPAIRED", 0),
        "qc_degraded": cls_c.get("DEGRADED", 0),
        "qc_absent": cls_c.get("ABSENT", 0),
        "qc_non_coding": cls_c.get("NON_CODING", 0),
        "qc_own_cds": bs_c.get("OWN_CDS", 0),
        "qc_own_cds_split": bs_c.get("OWN_CDS_SPLIT", 0),
        "qc_codon_snapped": bs_c.get("CODON_SNAPPED", 0),
        "qc_liftover": bs_c.get("LIFTOVER", 0),
        "qc_non_collinear_records": qc_summary["non_collinear_records_count"],
        "qc_auto_oriented_records": qc_summary["auto_oriented_records_count"],
        "qc_rotated_records": qc_summary["rotated_records_count"],
        "biopython_gbk_ok": downstream["biopython_gbk_ok"],
        "gff3_integrity_ok": downstream["gff3_integrity_ok"],
        "nexus_coverage_ok": downstream["nexus_coverage_ok"],
        "per_gene_hyphy_ok": downstream["per_gene_hyphy_ok"],
        "per_gene_msa_count": downstream["per_gene_msa_count"],
        "per_gene_mod3_pct": downstream["per_gene_mod3_pct"],
        "per_gene_zero_internal_stops_pct": downstream["per_gene_zero_internal_stops_pct"],
        "per_gene_excluded_count": len((manifest_data or {}).get("per_gene_excluded") or []),
        "sa_timings_sec": manifest_data.get("timings_sec") if manifest_data else None,
        "sa_timings_sub_sec": manifest_data.get("timings_sub_sec") if manifest_data else None,
    }
    (res_dir / "run_metrics.json").write_text(
        json.dumps(run_metrics, indent=2) + "\n", encoding="utf-8"
    )
    return run_metrics


def write_benchmark_summaries(
    results_root: Path,
    metrics_list: List[Dict[str, Any]],
) -> None:
    results_root.mkdir(parents=True, exist_ok=True)
    summary_payload = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "panels_count": len(metrics_list),
        "panels": metrics_list,
    }
    (results_root / "benchmark_summary.json").write_text(
        json.dumps(summary_payload, indent=2) + "\n", encoding="utf-8"
    )

    tsv_path = results_root / "benchmark_summary.tsv"
    with open(tsv_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(SUMMARY_TSV_COLUMNS), delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        for row in metrics_list:
            formatted = {}
            for col in SUMMARY_TSV_COLUMNS:
                val = row.get(col)
                formatted[col] = "NA" if val is None else val
            writer.writerow(formatted)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run Smart-Align Virosphere GenBank benchmark & MAFFT --auto comparison."
    )
    parser.add_argument(
        "--families",
        nargs="+",
        help=(
            "Viral family keys to benchmark (default: all 10 core families present in "
            "benchmarks/workspace/raw/)."
        ),
    )
    parser.add_argument(
        "--max-workers",
        type=int,
        default=2,
        help="Maximum concurrent panel jobs (default: 2).",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="Threads per Smart-Align / MAFFT job (default: 4).",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=1800.0,
        help="Per-panel subprocess timeout in seconds (default: 1800).",
    )
    parser.add_argument(
        "--smoke-gb",
        type=Path,
        help="Optional single-file smoke mode on a GenBank file (e.g., examples/public/WPDV.gb).",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=REPO_ROOT / "benchmarks" / "workspace" / "raw",
        help="Directory containing curated <family>.gb panels.",
    )
    parser.add_argument(
        "--runs-dir",
        type=Path,
        default=REPO_ROOT / "benchmarks" / "workspace" / "runs",
        help="Workspace directory for heavy alignment artifacts.",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=REPO_ROOT / "benchmarks" / "results",
        help="Output directory for compact benchmark JSON/TSV/log results.",
    )
    parser.add_argument(
        "--smart-align-bin",
        help="Optional explicit path to smart-align executable.",
    )
    parser.add_argument(
        "--mafft-bin",
        help="Optional explicit path to mafft executable (default: /opt/homebrew/bin/mafft).",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    sa_cmd = resolve_smart_align_cmd(args.smart_align_bin)
    mafft_bin = resolve_mafft_bin(args.mafft_bin)

    jobs: List[Tuple[str, Path, Dict[str, Any]]] = []
    if args.smoke_gb is not None:
        gb_path = args.smoke_gb.resolve()
        if not gb_path.is_file():
            print(f"Error: smoke GenBank file '{gb_path}' does not exist.", file=sys.stderr)
            return 1
        fam_key = gb_path.stem.lower()
        cfg = _infer_smoke_config(gb_path)
        jobs.append((fam_key, gb_path, cfg))
    else:
        if args.families:
            requested: List[str] = []
            for tok in args.families:
                for sub in tok.split(","):
                    s = sub.strip().lower()
                    if s:
                        requested.append(s)
        else:
            requested = [
                fam for fam in CORE_FAMILIES if (args.raw_dir / f"{fam}.gb").is_file()
            ]
        if not requested:
            print(
                f"Error: no curated <family>.gb files found under '{args.raw_dir}'.",
                file=sys.stderr,
            )
            return 1
        for fam in requested:
            if fam not in FAMILY_CONFIGS:
                print(f"Error: unknown family key '{fam}'.", file=sys.stderr)
                return 1
            gb_path = args.raw_dir / f"{fam}.gb"
            if not gb_path.is_file():
                print(f"Error: missing panel GenBank file '{gb_path}'.", file=sys.stderr)
                return 1
            jobs.append((fam, gb_path, dict(FAMILY_CONFIGS[fam])))

    print(
        f"Running Smart-Align benchmark on {len(jobs)} panel(s) "
        f"[max_workers={args.max_workers}, threads={args.threads}, timeout={args.timeout}s]"
    )

    order_idx = {fam: i for i, (fam, _, _) in enumerate(jobs)}
    results_by_fam: Dict[str, Dict[str, Any]] = {}

    if len(jobs) == 1 or args.max_workers <= 1:
        for fam, gb_path, cfg in jobs:
            print(f"-> Starting {fam} ({gb_path.name}) ...")
            m = run_single_panel(
                family=fam,
                raw_gb=gb_path,
                bio_flags=list(cfg["flags"]),
                genetic_code=int(cfg["genetic_code"]),
                circular=bool(cfg["circular"]),
                segmented_flag=bool(cfg["segmented"]),
                runs_root=args.runs_dir,
                results_root=args.results_dir,
                sa_cmd=sa_cmd,
                mafft_bin=mafft_bin,
                threads=args.threads,
                timeout=args.timeout,
            )
            results_by_fam[fam] = m
            print(
                f"<- Finished {fam}: status={m['primary_status']} "
                f"validate={m['validate_passed']} ({m['overall_codon_consistency_pct']}%) "
                f"SA_fb={m['sa_frame_breaking_indels_pct']}% MAFFT_fb={m['mafft_frame_breaking_indels_pct']}%"
            )
    else:
        with ThreadPoolExecutor(max_workers=max(1, args.max_workers)) as pool:
            fut_map = {}
            for fam, gb_path, cfg in jobs:
                print(f"-> Queuing {fam} ({gb_path.name}) ...")
                fut = pool.submit(
                    run_single_panel,
                    family=fam,
                    raw_gb=gb_path,
                    bio_flags=list(cfg["flags"]),
                    genetic_code=int(cfg["genetic_code"]),
                    circular=bool(cfg["circular"]),
                    segmented_flag=bool(cfg["segmented"]),
                    runs_root=args.runs_dir,
                    results_root=args.results_dir,
                    sa_cmd=sa_cmd,
                    mafft_bin=mafft_bin,
                    threads=args.threads,
                    timeout=args.timeout,
                )
                fut_map[fut] = fam
            for fut in as_completed(fut_map):
                fam = fut_map[fut]
                m = fut.result()
                results_by_fam[fam] = m
                print(
                    f"<- Finished {fam}: status={m['primary_status']} "
                    f"validate={m['validate_passed']} ({m['overall_codon_consistency_pct']}%) "
                    f"SA_fb={m['sa_frame_breaking_indels_pct']}% MAFFT_fb={m['mafft_frame_breaking_indels_pct']}%"
                )

    ordered_metrics = [
        results_by_fam[fam]
        for fam in sorted(results_by_fam.keys(), key=lambda k: order_idx[k])
    ]
    write_benchmark_summaries(args.results_dir, ordered_metrics)
    print(f"Wrote summaries to {args.results_dir / 'benchmark_summary.tsv'} and .json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
