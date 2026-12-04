"""Tier 1 opaque-box E2E tests for Milestone 4 (F13-F15: 15 tests) & Milestone 5 (F16: 5 tests)."""
from __future__ import annotations

import csv
import json
import random
from pathlib import Path
from typing import List

import pytest
from tests.e2e.conftest import build_path_without
from tests.e2e.helpers import (
    ParsedFeature,
    ParsedRecord,
    audit_codon_consistency,
    generate_circular_bidirectional_panel,
    generate_dna,
    generate_overlap_panel,
    generate_random_orf,
    generate_union_accessory_panel,
    mutate_orf_synonymous,
    parse_fasta_independent,
    parse_nexus_sets_and_verify,
    transform_record_rc,
    verify_blocks_bed_and_tsv,
    verify_lossless_fasta,
    verify_manifest_json,
    verify_per_gene_dir,
    verify_qc_tsv,
    write_fasta_file,
    write_genbank_file,
    write_gff3_file,
)


def _make_multi_gene_panel(seed: int = 1400, n_seqs: int = 4, n_codons: int = 40) -> List[ParsedRecord]:
    rng = random.Random(seed)
    u5, igr, u3 = generate_dna(rng, 30), generate_dna(rng, 25), generate_dna(rng, 30)
    orf1 = generate_random_orf(rng, n_codons)
    orf2 = generate_random_orf(rng, max(20, n_codons - 5))
    recs: List[ParsedRecord] = []
    for i in range(n_seqs):
        g1 = orf1 if i == 0 else mutate_orf_synonymous(rng, orf1, 0.18)
        g2 = orf2 if i == 0 else mutate_orf_synonymous(rng, orf2, 0.18)
        if i == n_seqs - 1 and n_seqs >= 3:
            g1 = g1[:24] + g1[27:]  # 3-nt codon deletion
        seq = u5 + g1 + igr + g2 + u3
        c1_s, c1_e = len(u5), len(u5) + len(g1)
        c2_s, c2_e = c1_e + len(igr), c1_e + len(igr) + len(g2)
        recs.append(
            ParsedRecord(
                f"iso_{i+1}",
                f"iso_{i+1}",
                f"iso_{i+1}",
                seq,
                [
                    ParsedFeature("CDS", c1_s, c1_e, strand=1, qualifiers={"gene": ["GeneA"]}),
                    ParsedFeature("CDS", c2_s, c2_e, strand=1, qualifiers={"gene": ["GeneB"]}),
                ],
            )
        )
    return recs


# ------------------------------------------------------------------------------
# F13 (Feature #14, M4): Per-Gene MSAs, NEXUS Partitions & BED/TSV Blocks
# ------------------------------------------------------------------------------


@pytest.mark.m4
def test_t1_f14_01_per_gene_dir_spanning_overlapping_genes(tmp_path: Path, run_smart_align) -> None:
    """T1-F14-01: --per-gene-dir emits full-length in-frame NT & AA MSAs for overlapping genes."""
    recs = generate_overlap_panel(random.Random(1401), n_seqs=4, with_indel=True)
    in_gb = write_genbank_file(tmp_path / "overlap.gb", recs)
    out_p = tmp_path / "out_pg"
    pg_dir = tmp_path / "genes"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--per-gene-dir", str(pg_dir)])
    assert proc.returncode == 0, proc.stderr

    verify_lossless_fasta({r.id: r.seq for r in recs}, parse_fasta_independent(Path(f"{out_p}.fasta")))
    parsed = verify_per_gene_dir(pg_dir, expected_genes=["GeneA", "GeneB"], strip_stops=False)
    for gname, (nt_map, _aa_map) in parsed.items():
        assert len(nt_map["iso1"].replace("-", "")) >= 180, f"{gname} unexpectedly truncated"


@pytest.mark.m4
def test_t1_f14_02_per_gene_dir_strip_stops_hyphy_ready(tmp_path: Path, run_smart_align) -> None:
    """T1-F14-02: --per-gene-dir --strip-stops removes terminal stops for HyPhy/PAML readiness."""
    recs = _make_multi_gene_panel(seed=1402, n_seqs=4)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)
    out_p = tmp_path / "out_ss"
    pg_dir = tmp_path / "genes_ss"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--per-gene-dir", str(pg_dir), "--strip-stops"])
    assert proc.returncode == 0, proc.stderr

    verify_per_gene_dir(pg_dir, expected_genes=["GeneA", "GeneB"], strip_stops=True)


@pytest.mark.m4
def test_t1_f14_03_partitions_nexus_sets_complete_disjoint(tmp_path: Path, run_smart_align) -> None:
    """T1-F14-03: --partitions writes valid NEXUS SETS with pos1/pos2/pos3 covering 1..L cleanly."""
    recs = _make_multi_gene_panel(seed=1403, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)
    out_p = tmp_path / "out_nex"
    nex_p = tmp_path / "parts.nex"
    tsv_p = tmp_path / "blocks.tsv"
    bed_p = tmp_path / "blocks.bed"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--partitions", str(nex_p), "--blocks-tsv", str(tsv_p), "--blocks-bed", str(bed_p)]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    aln_len = len(next(iter(aln.values())))
    blocks_tsv = verify_blocks_bed_and_tsv(bed_p, tsv_p, aln_len)
    parse_nexus_sets_and_verify(nex_p, aln_len, expected_blocks=blocks_tsv)


@pytest.mark.m4
def test_t1_f14_04_partitions_with_prefix_and_suffix_cols(tmp_path: Path, run_smart_align) -> None:
    """T1-F14-04: --partitions handles CDS with phase=1 prefix_cols while covering 1..L disjointly."""
    rng = random.Random(1404)
    u5, u3 = generate_dna(rng, 20), generate_dna(rng, 20)
    orf = generate_random_orf(rng, 30)
    cds_seq = "C" + orf  # phase=1 -> 1 leading partial base -> prefix_cols=1
    recs = [
        ParsedRecord(f"p_{i+1}", f"p_{i+1}", "ph1", u5 + "C" + mutate_orf_synonymous(rng, orf, 0.15) + u3, [
            ParsedFeature("CDS", len(u5), len(u5) + len(cds_seq), phase=1, qualifiers={"gene": ["Ph1Gene"]})
        ])
        for i in range(3)
    ]
    in_fa = write_fasta_file(tmp_path / "phase1.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "phase1.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})
    out_p = tmp_path / "out_nex_ph1"
    nex_p = tmp_path / "parts.nex"
    tsv_p = tmp_path / "blocks.tsv"
    bed_p = tmp_path / "blocks.bed"

    proc = run_smart_align(
        [
            str(in_fa),
            "--gff",
            str(in_gff),
            "-o",
            str(out_p),
            "--partitions",
            str(nex_p),
            "--blocks-tsv",
            str(tsv_p),
            "--blocks-bed",
            str(bed_p),
        ]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    aln_len = len(next(iter(aln.values())))
    blocks_tsv = verify_blocks_bed_and_tsv(bed_p, tsv_p, aln_len)
    parse_nexus_sets_and_verify(nex_p, aln_len, expected_blocks=blocks_tsv)


@pytest.mark.m4
def test_t1_f14_05_blocks_bed_and_tsv_consistency(tmp_path: Path, run_smart_align) -> None:
    """T1-F14-05: --blocks-bed and --blocks-tsv export matching 0-based coordinates and total length."""
    recs = _make_multi_gene_panel(seed=1405, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)
    out_p = tmp_path / "out_bt"
    bed_p = tmp_path / "b.bed"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--blocks-bed", str(bed_p), "--blocks-tsv", str(tsv_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_blocks_bed_and_tsv(bed_p, tsv_p, len(next(iter(aln.values()))))


# ------------------------------------------------------------------------------
# F14 (Feature #15, M4): Accuracy Presets, FAMSA & Scale Mode
# ------------------------------------------------------------------------------


@pytest.mark.m4
def test_t1_f15_01_accuracy_presets_fast_default_high(tmp_path: Path, run_smart_align, mafft_spy) -> None:
    """T1-F15-01: --accuracy {fast,default,high} invoke corresponding MAFFT flags and stay lossless."""
    recs = _make_multi_gene_panel(seed=1501, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)
    raw_seqs = {r.id: r.seq for r in recs}

    for mode, expected_tokens in (
        ("fast", ("--retree",)),
        ("default", ("--auto",)),
        ("high", ("--localpair",)),
    ):
        log_f = tmp_path / f"mafft_{mode}.jsonl"
        out_p = tmp_path / f"out_{mode}"
        proc = run_smart_align(
            [str(in_gb), "-o", str(out_p), "--accuracy", mode],
            prepend_path=mafft_spy["bin_dir"],
            env_overrides={"SMART_ALIGN_MAFFT_SPY_LOG": str(log_f)},
        )
        assert proc.returncode == 0, proc.stderr
        verify_lossless_fasta(raw_seqs, parse_fasta_independent(Path(f"{out_p}.fasta")))
        calls = [json.loads(ln) for ln in log_f.read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert any(any(tok in c["argv"] for tok in expected_tokens) for c in calls), (
            f"Expected {expected_tokens} in MAFFT argv for accuracy={mode}, got {calls}"
        )


@pytest.mark.m4
def test_t1_f15_02_scale_mode_core_selection_and_mafft_add(tmp_path: Path, run_smart_align, mafft_spy) -> None:
    """T1-F15-02: --scale-mode --core-size 5 on 25-genome panel uses --add --keeplength and passes validate."""
    recs = _make_multi_gene_panel(seed=1502, n_seqs=25, n_codons=45)
    in_gb = write_genbank_file(tmp_path / "panel25.gb", recs)
    out_p = tmp_path / "out_scale"
    tsv_p = tmp_path / "scale_blocks.tsv"
    man_p = tmp_path / "scale_manifest.json"

    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--scale-mode",
            "--core-size",
            "5",
            "--blocks-tsv",
            str(tsv_p),
            "--manifest",
            str(man_p),
        ],
        prepend_path=mafft_spy["bin_dir"],
        env_overrides={"SMART_ALIGN_MAFFT_SPY_LOG": str(mafft_spy["log_file"])},
    )
    assert proc.returncode == 0, proc.stderr

    calls = [json.loads(ln) for ln in mafft_spy["log_file"].read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert any("--add" in c["argv"] and "--keeplength" in c["argv"] for c in calls), (
        f"Expected --add and --keeplength in MAFFT calls, got {calls}"
    )

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--raw",
            str(in_gb),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
        ]
    )
    assert val.returncode == 0, f"validate failed:\n{val.stdout}\n{val.stderr}"


@pytest.mark.m4
def test_t1_f15_03_scale_mode_core_size_exceeds_dataset_size(tmp_path: Path, run_smart_align) -> None:
    """T1-F15-03: --scale-mode --core-size 50 on N=8 aligns directly and losslessly without failure."""
    recs = _make_multi_gene_panel(seed=1503, n_seqs=8)
    in_gb = write_genbank_file(tmp_path / "panel8.gb", recs)
    out_p = tmp_path / "out_s8"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--scale-mode", "--core-size", "50"])
    assert proc.returncode == 0, proc.stderr

    verify_lossless_fasta({r.id: r.seq for r in recs}, parse_fasta_independent(Path(f"{out_p}.fasta")))


@pytest.mark.m4
def test_t1_f15_04_scale_mode_mash_vs_kmer_fallback(tmp_path: Path, run_smart_align, ensure_tool) -> None:
    """T1-F15-04: --scale-mode works with mash on PATH and via pure-Python k-mer fallback without mash."""
    recs = _make_multi_gene_panel(seed=1504, n_seqs=12)
    in_gb = write_genbank_file(tmp_path / "panel12.gb", recs)
    raw_seqs = {r.id: r.seq for r in recs}

    # With mash stub/binary
    tool_info = ensure_tool("mash")
    out_mash = tmp_path / "out_mash"
    p_mash = run_smart_align(
        [str(in_gb), "-o", str(out_mash), "--scale-mode", "--core-size", "4"],
        prepend_path=tool_info["bin_dir"],
        env_overrides={"SMART_ALIGN_TOOL_SPY_LOG": str(tool_info["log_file"])},
    )
    assert p_mash.returncode == 0, p_mash.stderr
    calls = [json.loads(ln) for ln in tool_info["log_file"].read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert any(c["tool"] == "mash" for c in calls)
    verify_lossless_fasta(raw_seqs, parse_fasta_independent(Path(f"{out_mash}.fasta")))

    # Without mash (clean isolated PATH)
    no_mash_bin = build_path_without(["mash"], tmp_path)
    out_nomash = tmp_path / "out_nomash"
    p_nomash = run_smart_align(
        [str(in_gb), "-o", str(out_nomash), "--scale-mode", "--core-size", "4"],
        env_overrides={"PATH": str(no_mash_bin)},
    )
    assert p_nomash.returncode == 0, p_nomash.stderr
    verify_lossless_fasta(raw_seqs, parse_fasta_independent(Path(f"{out_nomash}.fasta")))


@pytest.mark.m4
def test_t1_f15_05_protein_aligner_famsa(tmp_path: Path, run_smart_align, ensure_tool) -> None:
    """T1-F15-05: --protein-aligner famsa invokes famsa for protein blocks and back-translates losslessly."""
    tool_info = ensure_tool("famsa")
    recs = _make_multi_gene_panel(seed=1505, n_seqs=4)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)
    out_p = tmp_path / "out_famsa"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--protein-aligner", "famsa"],
        prepend_path=tool_info["bin_dir"],
        env_overrides={"SMART_ALIGN_TOOL_SPY_LOG": str(tool_info["log_file"])},
    )
    assert proc.returncode == 0, proc.stderr

    calls = [json.loads(ln) for ln in tool_info["log_file"].read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert any(c["tool"] == "famsa" for c in calls), "Expected famsa binary to be invoked"
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


# ------------------------------------------------------------------------------
# F15 (Feature #16, M4): Built-in Validator & JSON Manifest
# ------------------------------------------------------------------------------


@pytest.mark.m4
def test_t1_f16_01_validate_fasta_gff_blocks_tsv_raw(tmp_path: Path, run_smart_align) -> None:
    """T1-F16-01: smart-align validate verifies aligned FASTA + GFF + blocks-tsv + raw inputs."""
    recs = _make_multi_gene_panel(seed=1601, n_seqs=4)
    in_fa = write_fasta_file(tmp_path / "in.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "in.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})
    out_p = tmp_path / "out_v1"
    tsv_p = tmp_path / "b.tsv"

    run_p = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--blocks-tsv", str(tsv_p)])
    assert run_p.returncode == 0, run_p.stderr

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--gff",
            str(in_gff),
            "--blocks-tsv",
            str(tsv_p),
            "--raw",
            str(in_fa),
            "--min-codon-consistency",
            "100",
        ]
    )
    assert val.returncode == 0, f"stdout={val.stdout}\nstderr={val.stderr}"


@pytest.mark.m4
def test_t1_f16_02_validate_geneious_and_gbk_self_contained(tmp_path: Path, run_smart_align) -> None:
    """T1-F16-02: smart-align validate accepts self-contained .geneious and .gbk alignment archives."""
    recs = _make_multi_gene_panel(seed=1602, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)
    out_p = tmp_path / "out_v2"

    run_p = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert run_p.returncode == 0, run_p.stderr

    vg = run_smart_align(["validate", str(f"{out_p}.geneious"), "--min-codon-consistency", "100"])
    assert vg.returncode == 0, f"geneious validate failed:\n{vg.stdout}\n{vg.stderr}"

    vb = run_smart_align(["validate", str(f"{out_p}.gbk"), "--min-codon-consistency", "100"])
    assert vb.returncode == 0, f"gbk validate failed:\n{vb.stdout}\n{vb.stderr}"


@pytest.mark.m4
def test_t1_f16_03_validate_json_structured_output(tmp_path: Path, run_smart_align) -> None:
    """T1-F16-03: smart-align validate --json outputs structured JSON with passed, lossless_ok, per_block."""
    recs = _make_multi_gene_panel(seed=1603, n_seqs=3)
    in_fa = write_fasta_file(tmp_path / "in.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "in.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})
    out_p = tmp_path / "out_v3"
    tsv_p = tmp_path / "b.tsv"

    assert run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--blocks-tsv", str(tsv_p)]).returncode == 0

    val = run_smart_align(
        ["validate", str(f"{out_p}.fasta"), "--gff", str(in_gff), "--blocks-tsv", str(tsv_p), "--json"]
    )
    assert val.returncode == 0, val.stderr
    payload = json.loads(val.stdout)
    assert payload["passed"] is True
    assert payload["lossless_ok"] is True
    assert isinstance(payload["per_block"], list) and len(payload["per_block"]) >= 2


@pytest.mark.m4
def test_t1_f16_04_validate_with_manifest_after_auto_orient_and_circular(tmp_path: Path, run_smart_align) -> None:
    """T1-F16-04: validate --manifest verifies inverse RC + circular rotation lossless round-trip."""
    panel = generate_circular_bidirectional_panel(random.Random(1604), rotation_offsets=(0, 400, 950))
    panel[1] = transform_record_rc(panel[1])
    in_gb = write_genbank_file(tmp_path / "circ_rc.gb", panel)
    out_p = tmp_path / "out_v4"
    man_p = tmp_path / "m.json"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--auto-orient", "--circular", "--manifest", str(man_p), "--blocks-tsv", str(tsv_p)]
    )
    assert proc.returncode == 0, proc.stderr

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--raw",
            str(in_gb),
            "--blocks-tsv",
            str(tsv_p),
            "--manifest",
            str(man_p),
            "--min-codon-consistency",
            "100",
        ]
    )
    assert val.returncode == 0, f"stdout={val.stdout}\nstderr={val.stderr}"


@pytest.mark.m4
def test_t1_f16_05_manifest_json_schema_and_sha256_digests(tmp_path: Path, run_smart_align) -> None:
    """T1-F16-05: --manifest JSON matches full provenance schema and exact SHA-256 input/output digests."""
    recs = _make_multi_gene_panel(seed=1605, n_seqs=3)
    in_fa = write_fasta_file(tmp_path / "in.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "in.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})
    out_p = tmp_path / "out_man"
    man_p = tmp_path / "m.json"

    proc = run_smart_align(
        [str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "-r", "iso_1", "--manifest", str(man_p)]
    )
    assert proc.returncode == 0, proc.stderr

    verify_manifest_json(
        man_p,
        input_paths=[in_fa, in_gff],
        output_paths=[Path(f"{out_p}.fasta"), Path(f"{out_p}.gbk"), Path(f"{out_p}.gff3"), Path(f"{out_p}.geneious")],
        expected_reference="iso_1",
        expected_block_mode="reference",
    )


# ------------------------------------------------------------------------------
# F16 (Feature #17, M5): Union Block Architecture (--block-mode union)
# ------------------------------------------------------------------------------


@pytest.mark.m5
def test_t1_f17_01_union_mode_captures_accessory_orfx_absent_in_ref(tmp_path: Path, run_smart_align) -> None:
    """T1-F17-01: --block-mode union creates codon-aligned ORFX block when reference lacks ORFX."""
    recs = generate_union_accessory_panel(random.Random(1701), bidirectional=False)
    in_gb = write_genbank_file(tmp_path / "union.gb", recs)
    out_p = tmp_path / "out_u1"
    qc_p = tmp_path / "qc.tsv"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align(
        [
            str(in_gb),
            "-r",
            "ref_no_orfx",
            "-o",
            str(out_p),
            "--block-mode",
            "union",
            "--qc-tsv",
            str(qc_p),
            "--blocks-tsv",
            str(tsv_p),
        ]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    ref_orfx_rows = [
        row for (rid, _b), row in qc_rows.items() if rid == "ref_no_orfx" and "ORFX" in row["gene"].upper()
    ]
    assert ref_orfx_rows and ref_orfx_rows[0]["status"] == "ABSENT"

    with tsv_p.open("r", encoding="utf-8") as fh:
        b_rows = list(csv.DictReader(fh, delimiter="\t"))
    orfx_b = next((r for r in b_rows if "ORFX" in r["block_name"].upper()), None)
    assert orfx_b is not None and orfx_b["block_type"] == "CDS"
    ref_slice = aln["ref_no_orfx"][int(orfx_b["aln_start"]) : int(orfx_b["aln_end"])]
    assert set(ref_slice) == {"-"}, f"Expected pure gaps for ref_no_orfx in ORFX block, got {ref_slice}"

    qc_map = {(rid, b): r["status"] for (rid, b), r in qc_rows.items()}
    audits = audit_codon_consistency(recs, aln, tsv_p, qc_statuses=qc_map)
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


@pytest.mark.m5
def test_t1_f17_02_block_mode_reference_default_vs_union_compat(tmp_path: Path, run_smart_align) -> None:
    """T1-F17-02: Default --block-mode reference omits ORFX CDS block while union adds it."""
    recs = generate_union_accessory_panel(random.Random(1702))
    in_gb = write_genbank_file(tmp_path / "union.gb", recs)
    out_ref = tmp_path / "out_ref"
    out_uni = tmp_path / "out_uni"
    tsv_ref = tmp_path / "ref.tsv"
    tsv_uni = tmp_path / "uni.tsv"

    assert run_smart_align([str(in_gb), "-r", "ref_no_orfx", "-o", str(out_ref), "--blocks-tsv", str(tsv_ref)]).returncode == 0
    assert run_smart_align(
        [str(in_gb), "-r", "ref_no_orfx", "-o", str(out_uni), "--block-mode", "union", "--blocks-tsv", str(tsv_uni)]
    ).returncode == 0

    with tsv_ref.open("r", encoding="utf-8") as fh:
        ref_cds = [r for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    with tsv_uni.open("r", encoding="utf-8") as fh:
        uni_cds = [r for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    assert not any("ORFX" in r["block_name"].upper() for r in ref_cds)
    assert any("ORFX" in r["block_name"].upper() for r in uni_cds)


@pytest.mark.m5
def test_t1_f17_03_union_mode_bidirectional_accessory_orfs(tmp_path: Path, run_smart_align) -> None:
    """T1-F17-03: --block-mode union detects accessory ORFs on both + and - strands."""
    recs = generate_union_accessory_panel(random.Random(1703), bidirectional=True)
    in_gb = write_genbank_file(tmp_path / "union_bidir.gb", recs)
    out_p = tmp_path / "out_ub"
    qc_p = tmp_path / "qc.tsv"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align(
        [
            str(in_gb),
            "-r",
            "ref_no_orfx",
            "-o",
            str(out_p),
            "--block-mode",
            "union",
            "--qc-tsv",
            str(qc_p),
            "--blocks-tsv",
            str(tsv_p),
        ]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    with tsv_p.open("r", encoding="utf-8") as fh:
        cds_rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    assert any(int(r["strand"]) == -1 for r in cds_rows), f"Expected minus-strand union CDS block in {cds_rows}"
    qc_rows = verify_qc_tsv(qc_p)
    qc_map = {(rid, b): r["status"] for (rid, b), r in qc_rows.items()}
    audits = audit_codon_consistency(recs, aln, tsv_p, qc_statuses=qc_map)
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


@pytest.mark.m5
def test_t1_f17_04_union_mode_clusters_heterogeneously_named_orthologs(tmp_path: Path, run_smart_align) -> None:
    """T1-F17-04: Orthologous accessory genes with different names (ORFx, hypothetical_1, gpX) merge into 1 block."""
    recs = generate_union_accessory_panel(random.Random(1704), heterogeneous_names=True)
    in_fa = write_fasta_file(tmp_path / "union_names.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "union_names.gff3",
        {r.id: len(r.seq) for r in recs},
        {r.id: r.features for r in recs},
    )
    out_p = tmp_path / "out_unames"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align(
        [
            str(in_fa),
            "--gff",
            str(in_gff),
            "-r",
            "ref_no_orfx",
            "-o",
            str(out_p),
            "--block-mode",
            "union",
            "--blocks-tsv",
            str(tsv_p),
        ]
    )
    assert proc.returncode == 0, proc.stderr

    with tsv_p.open("r", encoding="utf-8") as fh:
        cds_rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    # Core1 + 1 clustered accessory block + Core2 == 3 CDS blocks (NOT 5)
    assert len(cds_rows) == 3, f"Expected 3 clustered CDS blocks, got {len(cds_rows)}: {cds_rows}"


@pytest.mark.m5
def test_t1_f17_05_union_mode_downstream_partitions_per_gene_and_validate(tmp_path: Path, run_smart_align) -> None:
    """T1-F17-05: Union mode exports valid NEXUS partitions, per-gene MSAs, manifest, and passes validate."""
    recs = generate_union_accessory_panel(random.Random(1705))
    in_gb = write_genbank_file(tmp_path / "union.gb", recs)
    out_p = tmp_path / "out_u5"
    nex_p = tmp_path / "p.nex"
    pg_dir = tmp_path / "g"
    tsv_p = tmp_path / "b.tsv"
    bed_p = tmp_path / "b.bed"
    man_p = tmp_path / "m.json"

    proc = run_smart_align(
        [
            str(in_gb),
            "-r",
            "ref_no_orfx",
            "-o",
            str(out_p),
            "--block-mode",
            "union",
            "--partitions",
            str(nex_p),
            "--per-gene-dir",
            str(pg_dir),
            "--blocks-tsv",
            str(tsv_p),
            "--blocks-bed",
            str(bed_p),
            "--manifest",
            str(man_p),
        ]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    aln_len = len(next(iter(aln.values())))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    b_rows = verify_blocks_bed_and_tsv(bed_p, tsv_p, aln_len)
    parse_nexus_sets_and_verify(nex_p, aln_len, expected_blocks=b_rows)
    verify_per_gene_dir(pg_dir, expected_genes=["Core1", "ORFX", "Core2"])
    verify_manifest_json(man_p, expected_reference="ref_no_orfx", expected_block_mode="union")

    val = run_smart_align(
        ["validate", str(f"{out_p}.fasta"), "--raw", str(in_gb), "--blocks-tsv", str(tsv_p), "--min-codon-consistency", "100"]
    )
    assert val.returncode == 0, f"validate failed:\n{val.stdout}\n{val.stderr}"
