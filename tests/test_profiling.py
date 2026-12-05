"""
Unit and CLI tests for Smart-Align M1 stage-level profiling instrumentation.
"""
from __future__ import annotations

import io
import json
import random
import shutil
from contextlib import redirect_stdout
from pathlib import Path
from typing import Dict, List

import pytest

from smart_align import align_file, align_genomes, write_alignment_outputs
from smart_align.cli import main as cli_main
from smart_align.codon import reverse_complement
from smart_align.io import write_manifest_json
from smart_align.models import AlignmentResult, FeatureSpan, ViralRecord

EXPECTED_TIMING_KEYS = (
    "parse_io",
    "preprocess",
    "liftover",
    "partition_and_collinearity",
    "block_msa",
    "frameshift_dp",
    "stitch",
    "per_gene_msa",
    "export_io",
    "total",
)


def _mafft_available() -> bool:
    return bool(shutil.which("mafft") or Path("/opt/homebrew/bin/mafft").is_file())


def _gen_orf(rng: random.Random, n_codons: int) -> str:
    codons = [
        "GCT", "GCC", "GCA", "CGT", "CGC", "AAT", "AAC", "GAT", "GAC", "TGT",
        "CAA", "CAG", "GAA", "GAG", "GGT", "GGC", "CAT", "ATT", "ATC", "TTG",
        "CTT", "AAA", "AAG", "TTT", "TTC", "CCT", "CCA", "TCT", "TCC", "ACT",
        "ACC", "TAT", "TAC", "GTT", "GTC",
    ]
    body = "".join(rng.choice(codons) for _ in range(max(1, n_codons - 2)))
    return "ATG" + body + "TAA"


def _mutate_synonymous(rng: random.Random, seq: str, rate: float = 0.15) -> str:
    swaps = {"GCT": "GCC", "GCC": "GCA", "CGT": "CGC", "AAT": "AAC", "GAT": "GAC", "AAA": "AAG", "TTT": "TTC"}
    out: List[str] = []
    for i in range(0, len(seq) - 2, 3):
        cod = seq[i : i + 3]
        if i > 0 and i < len(seq) - 3 and cod in swaps and rng.random() < rate:
            out.append(swaps[cod])
        else:
            out.append(cod)
    return "".join(out)


def test_models_and_manifest_backward_compatibility(tmp_path: Path) -> None:
    res = AlignmentResult(records=[], blocks=[], alignment_length=0)
    assert res.timings_sec == {}

    man_path = tmp_path / "compat_manifest.json"
    payload = write_manifest_json(man_path, mafft_bin="/nonexistent/mafft_xyz")
    assert "timings_sec" not in payload
    assert "timings_sub_sec" not in payload
    assert "peak_rss_mb" not in payload


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_non_segmented_profiling_manifest_and_cli_flags(tmp_path: Path) -> None:
    rng = random.Random(101)
    pad5 = "ACGTACGTACGTACGT"
    pad3 = "TGCATGCATGCATGCA"
    orf = _gen_orf(rng, 40)  # 120 nt
    ref_seq = pad5 + orf + pad3
    q1_seq = pad5 + _mutate_synonymous(rng, orf, 0.2) + pad3
    # Introduce a single-nt frameshift deletion inside ORF for frameshift_dp coverage
    orf_fs = orf[:45] + orf[46:]
    q2_seq = reverse_complement(pad5 + orf_fs + pad3)

    gb_path = tmp_path / "cohort.gb"
    # Build minimal GenBank for ref and FASTA+GFF? Write FASTA + GFF3 for simplicity & precision
    fa_path = tmp_path / "cohort.fasta"
    gff_path = tmp_path / "cohort.gff3"
    fa_path.write_text(
        f">ref\n{ref_seq}\n>q1\n{q1_seq}\n>q2_rc_fs\n{q2_seq}\n",
        encoding="utf-8",
    )
    cds_s = len(pad5) + 1
    cds_e = len(pad5) + len(orf)
    gff_path.write_text(
        f"##gff-version 3\nref\tsrc\tCDS\t{cds_s}\t{cds_e}\t.\t+\t0\tID=cds1;gene=GeneA\n",
        encoding="utf-8",
    )
    assert not gb_path.exists()

    out_prefix = tmp_path / "out_profile"
    man_path = tmp_path / "manifest.json"
    pg_dir = tmp_path / "per_gene"

    stdout_buf = io.StringIO()
    with redirect_stdout(stdout_buf):
        rc = cli_main([
            str(fa_path),
            "--gff", str(gff_path),
            "-r", "ref",
            "-o", str(out_prefix),
            "-t", "2",
            "--auto-orient",
            "--per-gene-dir", str(pg_dir),
            "--strip-stops",
            "--manifest", str(man_path),
            "--profile",
            "--report",
        ])
    assert rc == 0
    out_txt = stdout_buf.getvalue()
    assert "--- Stage Timing & Peak RSS Profile ---" in out_txt
    assert "Syntenic Block QC Report" in out_txt
    for key in EXPECTED_TIMING_KEYS:
        assert key in out_txt
    for sub_key in ("auto_orient", "circular_rotate", "assign_segments"):
        assert sub_key in out_txt
    assert "Peak RSS (MB):" in out_txt

    payload = json.loads(man_path.read_text(encoding="utf-8"))
    timings: Dict[str, float] = payload["timings_sec"]
    assert tuple(timings.keys()) == EXPECTED_TIMING_KEYS
    for k, v in timings.items():
        assert isinstance(v, (int, float))
        assert v >= 0.0, f"{k} was negative: {v}"

    assert timings["parse_io"] > 0.0
    assert timings["liftover"] > 0.0
    assert timings["per_gene_msa"] > 0.0
    assert timings["export_io"] > 0.0
    assert timings["frameshift_dp"] > 0.0
    assert timings["total"] > 0.0
    non_total_sum = sum(timings[k] for k in EXPECTED_TIMING_KEYS if k != "total")
    assert timings["total"] + 1e-4 >= non_total_sum

    sub = payload["timings_sub_sec"]
    assert set(sub["preprocess"].keys()) == {"auto_orient", "circular_rotate", "assign_segments"}
    assert sub["preprocess"]["auto_orient"] > 0.0
    assert sub["preprocess"]["assign_segments"] == 0.0
    assert sub["liftover_thread_sec"] > 0.0
    assert sub["block_msa_wall_sec"] >= timings["block_msa"]
    assert sub["frameshift_dp_thread_sec"] > 0.0

    rss = payload["peak_rss_mb"]
    assert set(rss.keys()) == {"self_mb", "children_mb", "max_mb"}
    assert rss["self_mb"] > 0.0
    assert rss["max_mb"] >= max(rss["self_mb"], rss["children_mb"]) - 1e-6


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_segmented_profiling_accumulation_and_align_file(tmp_path: Path) -> None:
    rng = random.Random(202)
    s1_orf = _gen_orf(rng, 30)
    s2_orf = _gen_orf(rng, 25)
    seg1_ref = "AAAAAA" + s1_orf + "TTTTTT"
    seg1_q = "AAAAAA" + _mutate_synonymous(rng, s1_orf, 0.2) + "TTTTTT"
    seg2_ref = "CCCCCC" + s2_orf + "GGGGGG"
    seg2_q = "CCCCCC" + _mutate_synonymous(rng, s2_orf, 0.2) + "GGGGGG"

    fa_path = tmp_path / "seg.fasta"
    gff_path = tmp_path / "seg.gff3"
    fa_path.write_text(
        f">seg1_ref\n{seg1_ref}\n>seg1_q\n{seg1_q}\n>seg2_ref\n{seg2_ref}\n>seg2_q\n{seg2_q}\n",
        encoding="utf-8",
    )
    gff_path.write_text(
        "##gff-version 3\n"
        f"seg1_ref\tsrc\tCDS\t7\t{6 + len(s1_orf)}\t.\t+\t0\tID=c1;gene=Seg1Gene\n"
        f"seg2_ref\tsrc\tCDS\t7\t{6 + len(s2_orf)}\t.\t+\t0\tID=c2;gene=Seg2Gene\n",
        encoding="utf-8",
    )

    out_prefix = tmp_path / "seg_out"
    pg_dir = tmp_path / "seg_per_gene"
    man_path = tmp_path / "seg_manifest.json"
    qc_path = tmp_path / "seg_qc.tsv"

    res = align_file(
        input_file=fa_path,
        output_prefix=out_prefix,
        gff_file=gff_path,
        reference_id="seg1_ref,seg2_ref",
        threads=2,
        segmented=True,
        per_gene_dir=pg_dir,
        strip_stops=True,
        qc_tsv=qc_path,
        manifest=man_path,
    )

    payload = json.loads(man_path.read_text(encoding="utf-8"))
    timings = payload["timings_sec"]
    assert res.timings_sec == timings
    assert res.summary_report["timings_sec"] == timings
    assert tuple(timings.keys()) == EXPECTED_TIMING_KEYS
    assert timings["parse_io"] > 0.0
    assert timings["preprocess"] > 0.0
    assert timings["liftover"] > 0.0
    assert timings["per_gene_msa"] > 0.0
    assert timings["export_io"] > 0.0
    assert timings["total"] > 0.0

    # Verify per_gene_msa and export_io accumulated across segments match parent
    assert res.segment_results is not None and len(res.segment_results) == 2
    seg_pg_sum = sum(sr.timings_sec["per_gene_msa"] for sr in res.segment_results.values())
    assert abs(timings["per_gene_msa"] - seg_pg_sum) <= 1e-4

    sub = payload["timings_sub_sec"]
    assert sub["preprocess"]["assign_segments"] > 0.0

    # Also test CLI --profile (without --report) in segmented mode
    stdout_buf = io.StringIO()
    with redirect_stdout(stdout_buf):
        rc = cli_main([
            str(fa_path),
            "--gff", str(gff_path),
            "-r", "seg1_ref,seg2_ref",
            "-o", str(tmp_path / "seg_cli_out"),
            "--segmented",
            "--per-gene-dir", str(tmp_path / "seg_cli_pg"),
            "--profile",
        ])
    assert rc == 0
    cli_out = stdout_buf.getvalue()
    assert "--- Stage Timing & Peak RSS Profile ---" in cli_out
    assert "Syntenic Block QC Report" not in cli_out
    assert "assign_segments" in cli_out


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_circular_sub_timing_populated(tmp_path: Path) -> None:
    rng = random.Random(303)
    pad = "ACGTACGTACGTACGTACGT"
    orf = _gen_orf(rng, 25)
    ref_seq = pad + orf + pad
    q_seq = ref_seq[20:] + ref_seq[:20]

    r1 = ViralRecord(
        id="circ_ref",
        seq=ref_seq,
        features=[FeatureSpan("CDS", len(pad), len(pad) + len(orf), strand=1, qualifiers={"gene": ["Rep"]})],
    )
    r2 = ViralRecord(id="circ_q", seq=q_seq)

    res = align_genomes([r1, r2], reference=r1, circular=True, auto_orient=True, threads=2)
    man_path = tmp_path / "circ_manifest.json"
    write_alignment_outputs(res, [r1, r2], tmp_path / "circ_out", manifest=man_path)

    payload = json.loads(man_path.read_text(encoding="utf-8"))
    sub_pp = payload["timings_sub_sec"]["preprocess"]
    assert sub_pp["auto_orient"] > 0.0
    assert sub_pp["circular_rotate"] > 0.0
    assert payload["timings_sec"]["preprocess"] >= sub_pp["auto_orient"] + sub_pp["circular_rotate"] - 1e-5
