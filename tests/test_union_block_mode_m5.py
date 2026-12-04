"""
Unit and regression tests for Milestone 5 Phase 1 (--block-mode {reference,union}):
  - CLI/API --block-mode plumbing & validation (strict 'reference' default)
  - PairwiseLiftover query-to-reference O(1) helpers
  - GenomePartitioner union mode: clustering, Case 4A overlaps/tails, Case 4B intergenic/terminal
  - Regressions D1-D6: index-keyed breakpoints, ref ABSENT fast-path, Tier-3 rep snapping &
    micro-remnant collapse, QC completeness/gene_name, per-gene overlapping exclusion,
    validator --blocks-bed (r_s == r_e) and --block-mode union fallback
  - Cross-feature: --circular, --auto-orient, --segmented, --scale-mode, --refine-boundaries
  - Real-world WPDV.gb union verification
"""
from __future__ import annotations

import json
import random
from pathlib import Path
from typing import Dict, List, Tuple

import pytest

from smart_align import (
    FeatureSpan,
    GenomePartitioner,
    PairwiseLiftover,
    ViralRecord,
    align_genomes,
    parse_genbank,
    reverse_complement,
    validate_alignment,
    write_alignment_outputs,
)
from smart_align.cli import build_parser, find_mafft
from smart_align.cli import main as cli_main
from smart_align.codon import translate_dna
from smart_align.io import write_fasta, write_gff3

_STOP_CODONS = {"TAA", "TAG", "TGA"}


def _dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def _make_orf(rng: random.Random, n_codons: int, include_stop: bool = True) -> str:
    sense = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if a + b + c not in _STOP_CODONS
    ]
    codons = ["ATG"] + [
        rng.choice(sense) for _ in range(max(0, n_codons - (2 if include_stop else 1)))
    ]
    if include_stop:
        codons.append("TAA")
    return "".join(codons)


def _mutate_synonymous(rng: random.Random, dna: str, rate: float = 0.15) -> str:
    by_aa: Dict[str, List[str]] = {}
    for a in "ACGT":
        for b in "ACGT":
            for c in "ACGT":
                cod = a + b + c
                aa = translate_dna(cod)
                if aa != "*":
                    by_aa.setdefault(aa, []).append(cod)
    out: List[str] = []
    for i in range(0, len(dna) - (len(dna) % 3), 3):
        cod = dna[i : i + 3]
        if cod in _STOP_CODONS:
            out.append(cod)
            continue
        aa = translate_dna(cod)
        alts = by_aa.get(aa, [cod])
        if rng.random() < rate and len(alts) > 1:
            out.append(rng.choice([c for c in alts if c != cod]))
        else:
            out.append(cod)
    rem = len(dna) % 3
    if rem:
        out.append(dna[-rem:])
    return "".join(out)


def _mafft_bin() -> str:
    return find_mafft()


def test_cli_and_api_block_mode_defaults_and_validation() -> None:
    parser = build_parser()
    args_default = parser.parse_args(["in.gb", "-o", "out"])
    assert args_default.block_mode == "reference"

    args_union = parser.parse_args(["in.gb", "-o", "out", "--block-mode", "union"])
    assert args_union.block_mode == "union"

    with pytest.raises(SystemExit) as exc_info:
        parser.parse_args(["in.gb", "-o", "out", "--block-mode", "invalid"])
    assert exc_info.value.code == 2

    rng = random.Random(5001)
    seq = _dna(rng, 90)
    r1 = ViralRecord("r1", seq=seq, features=[FeatureSpan("CDS", 15, 75, strand=1, qualifiers={"gene": ["G1"]})])
    r2 = ViralRecord("r2", seq=seq)
    with pytest.raises(ValueError, match="block_mode"):
        align_genomes([r1, r2], block_mode="bogus")
    with pytest.raises(ValueError, match="block_mode"):
        GenomePartitioner([r1, r2], block_mode="bogus")


def test_pairwise_liftover_query_to_ref_helpers() -> None:
    rng = random.Random(5002)
    left = _dna(rng, 40)
    ins = _dna(rng, 60)
    right = _dna(rng, 40)

    # Identical sequences fast path
    lo_same = PairwiseLiftover(left + right, left + right, mafft_bin=_mafft_bin())
    assert lo_same.map_query_position(25) == 25
    assert lo_same.map_query_span(10, 50) == (10, 50)
    assert lo_same.aligned_ref_coverage_for_query_span(10, 50) == (40, 1.0)
    assert lo_same.aligned_ref_coverage_for_query_span(10, 50, ref_bounds=(20, 40)) == (20, 1.0)

    # Insertion in query relative to ref
    lo_ins = PairwiseLiftover(left + right, left + ins + right, mafft_bin=_mafft_bin())
    rs, re_ = lo_ins.map_query_span(40, 100)
    assert 35 <= rs <= re_ <= 45
    cov_nt, nt_id = lo_ins.aligned_ref_coverage_for_query_span(40, 100)
    assert cov_nt < 15
    assert nt_id < 0.30

    # Anchored flanking region has high ref coverage & identity
    cov_left, id_left = lo_ins.aligned_ref_coverage_for_query_span(0, 40)
    assert cov_left >= 35 and id_left >= 0.90

    # Empty query edge case
    lo_empty = PairwiseLiftover(left, "", mafft_bin=_mafft_bin())
    assert lo_empty.map_query_span(0, 0) == (0, 0)
    assert lo_empty.aligned_ref_coverage_for_query_span(0, 0) == (0, 0.0)


def test_union_d1_d2_multiple_zero_width_blocks_same_pos_and_ref_absent_fast_path() -> None:
    """
    D1: Two distinct non-homologous ORFs (ORF_A, ORF_B) inserting at the exact same
    reference locus never collide on integer ref_bp.
    D2: Reference fast-path sets ABSENT_COLLAPSED, own_cds_matched=False, liftover_identity=0.0.
    """
    rng = random.Random(5003)
    u5, igr_l, igr_r, u3 = _dna(rng, 30), _dna(rng, 25), _dna(rng, 25), _dna(rng, 30)
    core1 = _make_orf(rng, 45)
    core2 = _make_orf(rng, 45)
    orf_a = _make_orf(rng, 35)
    orf_b = _make_orf(rng, 40)

    ref = ViralRecord(
        "ref_core",
        seq=u5 + core1 + igr_l + igr_r + core2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(core1), strand=1, qualifiers={"gene": ["Core1"]}),
            FeatureSpan(
                "CDS",
                len(u5) + len(core1) + len(igr_l) + len(igr_r),
                len(u5) + len(core1) + len(igr_l) + len(igr_r) + len(core2),
                strand=1,
                qualifiers={"gene": ["Core2"]},
            ),
        ],
    )
    # Carrier carrying BOTH ORF_A and ORF_B in tandem, plus strain-specific carriers
    c1_t = _mutate_synonymous(rng, core1)
    c2_t = _mutate_synonymous(rng, core2)
    oa_s = len(u5) + len(c1_t) + len(igr_l)
    ob_s = oa_s + len(orf_a) + 9
    c2_s = ob_s + len(orf_b) + len(igr_r)
    tandem = ViralRecord(
        "tandem_ab",
        seq=u5 + c1_t + igr_l + orf_a + "ACGTACGTA" + orf_b + igr_r + c2_t + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1_t), strand=1, qualifiers={"gene": ["Core1"]}),
            FeatureSpan("CDS", oa_s, oa_s + len(orf_a), strand=1, qualifiers={"gene": ["ORF_A"]}),
            FeatureSpan("CDS", ob_s, ob_s + len(orf_b), strand=1, qualifiers={"gene": ["ORF_B"]}),
            FeatureSpan("CDS", c2_s, c2_s + len(c2_t), strand=1, qualifiers={"gene": ["Core2"]}),
        ],
    )
    oa_2 = _mutate_synonymous(rng, orf_a)
    s_a = ViralRecord(
        "only_a",
        seq=u5 + core1 + igr_l + oa_2 + igr_r + core2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(core1), strand=1, qualifiers={"gene": ["Core1"]}),
            FeatureSpan("CDS", len(u5) + len(core1) + len(igr_l), len(u5) + len(core1) + len(igr_l) + len(oa_2), strand=1, qualifiers={"gene": ["ORF_A"]}),
            FeatureSpan("CDS", len(u5) + len(core1) + len(igr_l) + len(oa_2) + len(igr_r), len(u5) + len(core1) + len(igr_l) + len(oa_2) + len(igr_r) + len(core2), strand=1, qualifiers={"gene": ["Core2"]}),
        ],
    )
    ob_2 = _mutate_synonymous(rng, orf_b)
    s_b = ViralRecord(
        "only_b",
        seq=u5 + core1 + igr_l + ob_2 + igr_r + core2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(core1), strand=1, qualifiers={"gene": ["Core1"]}),
            FeatureSpan("CDS", len(u5) + len(core1) + len(igr_l), len(u5) + len(core1) + len(igr_l) + len(ob_2), strand=1, qualifiers={"gene": ["ORF_B"]}),
            FeatureSpan("CDS", len(u5) + len(core1) + len(igr_l) + len(ob_2) + len(igr_r), len(u5) + len(core1) + len(igr_l) + len(ob_2) + len(igr_r) + len(core2), strand=1, qualifiers={"gene": ["Core2"]}),
        ],
    )

    recs = [ref, tandem, s_a, s_b]
    gp = GenomePartitioner(recs, reference=ref, block_mode="union", mafft_bin=_mafft_bin())
    blocks = gp.build_blocks()
    cds_blocks = [b for b in blocks if b.block_type == "CDS"]
    assert [b.metadata["gene"] for b in cds_blocks] == ["Core1", "ORF_A", "ORF_B", "Core2"]

    for b in cds_blocks:
        if b.metadata["gene"] in ("ORF_A", "ORF_B"):
            assert b.ref_start == b.ref_end
            assert b.sequences["ref_core"] == ""
            ref_binfo = b.metadata["boundary_info"]["ref_core"]
            assert ref_binfo["tier"] == "ABSENT_COLLAPSED"
            assert ref_binfo["own_cds_matched"] is False
            assert ref_binfo["liftover_identity"] == 0.0

    # Verify lossless concatenation across all blocks
    for r in recs:
        assert "".join(b.sequences[r.id] for b in blocks) == r.seq

    res = align_genomes(recs, reference=ref, block_mode="union", mafft_bin=_mafft_bin())
    assert res.summary_report["block_mode"] == "union"
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq


def test_union_d3_d4_unannotated_tier3_snap_and_qc_completeness() -> None:
    """
    D3: Tier-3 codon snapping uses union_rep_record for unannotated carriers and lifts
    discovered accessory feature onto unannotated carrier.
    D4: Stitcher computes completeness against rep_nt_len for ref_absent union blocks
    (truncated carrier < 100%, full carrier == 100%, absent == 0.0%).
    """
    rng = random.Random(5004)
    u5, igr1, igr2, u3 = _dna(rng, 40), _dna(rng, 35), _dna(rng, 35), _dna(rng, 40)
    core1 = _make_orf(rng, 50)
    core2 = _make_orf(rng, 50)
    orfx = _make_orf(rng, 40)  # 120 bp

    ref = ViralRecord(
        "ref_no_x",
        seq=u5 + core1 + igr1 + igr2 + core2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(core1), strand=1, qualifiers={"gene": ["Core1"]}),
            FeatureSpan(
                "CDS",
                len(u5) + len(core1) + len(igr1) + len(igr2),
                len(u5) + len(core1) + len(igr1) + len(igr2) + len(core2),
                strand=1,
                qualifiers={"gene": ["Core2"]},
            ),
        ],
    )
    ox_ann = _mutate_synonymous(rng, orfx)
    ann_full = ViralRecord(
        "ann_full",
        seq=u5 + core1 + igr1 + ox_ann + igr2 + core2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(core1), strand=1, qualifiers={"gene": ["Core1"]}),
            FeatureSpan("CDS", len(u5) + len(core1) + len(igr1), len(u5) + len(core1) + len(igr1) + len(ox_ann), strand=1, qualifiers={"gene": ["ORFx"]}),
            FeatureSpan("CDS", len(u5) + len(core1) + len(igr1) + len(ox_ann) + len(igr2), len(u5) + len(core1) + len(igr1) + len(ox_ann) + len(igr2) + len(core2), strand=1, qualifiers={"gene": ["Core2"]}),
        ],
    )
    # Truncated carrier (only 25 codons = 75 bp out of 120 bp)
    ox_trunc = ox_ann[:72] + "TAA"
    ann_trunc = ViralRecord(
        "ann_trunc",
        seq=u5 + core1 + igr1 + ox_trunc + igr2 + core2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(core1), strand=1, qualifiers={"gene": ["Core1"]}),
            FeatureSpan("CDS", len(u5) + len(core1) + len(igr1), len(u5) + len(core1) + len(igr1) + len(ox_trunc), strand=1, qualifiers={"gene": ["hypothetical_1"]}),
            FeatureSpan("CDS", len(u5) + len(core1) + len(igr1) + len(ox_trunc) + len(igr2), len(u5) + len(core1) + len(igr1) + len(ox_trunc) + len(igr2) + len(core2), strand=1, qualifiers={"gene": ["Core2"]}),
        ],
    )
    # Unannotated carrier & unannotated absent
    ox_unann = _mutate_synonymous(rng, orfx)
    unann_car = ViralRecord("unann_carrier", seq=u5 + core1 + igr1 + ox_unann + igr2 + core2 + u3)
    unann_abs = ViralRecord("unann_absent", seq=u5 + core1 + igr1 + igr2 + core2 + u3)

    res = align_genomes(
        [ref, ann_full, ann_trunc, unann_car, unann_abs],
        reference=ref,
        block_mode="union",
        mafft_bin=_mafft_bin(),
    )
    orfx_qc = {r["record_id"]: r for r in res.qc_records if r["gene_name"] == "ORFx"}
    assert len(orfx_qc) == 5
    assert orfx_qc["ref_no_x"]["classification"] == "ABSENT" and orfx_qc["ref_no_x"]["completeness"] == 0.0
    assert orfx_qc["unann_absent"]["classification"] == "ABSENT" and orfx_qc["unann_absent"]["completeness"] == 0.0
    assert orfx_qc["ann_full"]["classification"] == "INTACT" and orfx_qc["ann_full"]["completeness"] == 100.0
    assert orfx_qc["unann_carrier"]["classification"] == "INTACT" and orfx_qc["unann_carrier"]["completeness"] == 100.0
    assert orfx_qc["ann_trunc"]["classification"] == "INTACT"
    assert 50.0 <= orfx_qc["ann_trunc"]["completeness"] < 70.0
    assert "LOW_COMPLETENESS" in orfx_qc["ann_trunc"]["outlier_flags"]


def test_union_d5_d6_redundancy_per_gene_exclusion_and_bed_validate(tmp_path: Path, capsys) -> None:
    """
    - Same-frame redundant annotation (ORF1a overlapping Core1) is skipped without spawning duplicate block.
    - D5: write_per_gene_msas excludes ref_no_acc from AccOverlap when AccOverlap overlaps Core1 + tail.
    - D6: validate_alignment(--blocks-bed) resolves r_s == r_e union blocks and --block-mode union fallback works.
    - cli._print_block_report formats r_s == r_e cleanly with '^'.
    """
    rng = random.Random(5005)
    u5, u3 = _dna(rng, 35), _dna(rng, 35)
    up_core = _make_orf(rng, 100, include_stop=False)
    safe = ("GCT", "GCC", "CCA", "CCT", "ACA", "ACT", "GGA", "GGC")
    shared = "".join(rng.choice(safe) for _ in range(45)) + "TAA"
    ref_core = up_core + "GCGGCT" + shared[6:]
    tail_b = "C" + "".join(rng.choice(safe) for _ in range(5)) + "TAA"

    ref = ViralRecord(
        "ref_no_acc",
        seq=u5 + ref_core + u3,
        features=[FeatureSpan("CDS", len(u5), len(u5) + len(ref_core), strand=1, qualifiers={"gene": ["Core1"]})],
    )
    acc_recs: List[ViralRecord] = [ref]
    for i in (1, 2):
        acc_shared = "GATGCC" + shared[6:]
        full_c = up_core + acc_shared + tail_b
        c_s = len(u5)
        c_e = c_s + len(up_core) + len(acc_shared)
        a_s = c_s + len(up_core) + 1
        a_e = c_s + len(full_c)
        feats = [
            FeatureSpan("CDS", c_s, c_e, strand=1, qualifiers={"gene": ["Core1"]}),
            FeatureSpan("CDS", a_s, a_e, strand=1, qualifiers={"gene": ["AccOverlap"]}),
        ]
        if i == 1:
            # Redundant same-frame 5' sub-annotation overlapping Core1 -> must be skipped
            feats.append(FeatureSpan("CDS", c_s, c_s + 240, strand=1, qualifiers={"gene": ["Core1a_dup"]}))
        acc_recs.append(ViralRecord(f"carrier_{i}", seq=u5 + full_c + u3, features=feats))

    in_fa = tmp_path / "ov.fasta"
    in_gff = tmp_path / "ov.gff"
    write_fasta(acc_recs, in_fa)
    write_gff3(acc_recs, in_gff)

    out_prefix = tmp_path / "ov_out"
    pg_dir = tmp_path / "per_gene"
    bed_p = tmp_path / "ov.blocks.bed"
    tsv_p = tmp_path / "ov.blocks.tsv"
    man_p = tmp_path / "ov.manifest.json"
    qc_p = tmp_path / "ov.qc.tsv"

    rc = cli_main(
        [
            str(in_fa),
            "--gff",
            str(in_gff),
            "-r",
            "ref_no_acc",
            "-o",
            str(out_prefix),
            "--block-mode",
            "union",
            "--overlap-mode",
            "primary",
            "--priority-genes",
            "Core1",
            "--per-gene-dir",
            str(pg_dir),
            "--blocks-bed",
            str(bed_p),
            "--blocks-tsv",
            str(tsv_p),
            "--manifest",
            str(man_p),
            "--qc-tsv",
            str(qc_p),
            "--report",
        ]
    )
    assert rc == 0

    # No duplicate Core1a_dup block in blocks.tsv; report formats 0-width ref span cleanly
    captured = capsys.readouterr().out
    assert "473^" in captured
    assert "474..473" not in captured
    tsv_text = tsv_p.read_text(encoding="utf-8")
    assert "Core1a_dup" not in tsv_text
    acc_fa = {r.id: r.seq for r in parse_genbank(f"{out_prefix}.gbk")}
    assert len(acc_fa) == 3

    # D5: ref_no_acc must be pure gaps in AccOverlap.fasta
    pg_acc: Dict[str, str] = {}
    cur_id = ""
    for ln in (pg_dir / "AccOverlap.fasta").read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cur_id = ln[1:].strip().split()[0]
            pg_acc[cur_id] = ""
        elif cur_id:
            pg_acc[cur_id] += ln.strip()
    assert set(pg_acc["ref_no_acc"]) == {"-"}
    assert len(pg_acc["carrier_1"].replace("-", "")) > 100

    # D6: validate using ONLY --blocks-bed (must validate 0-width tail_b too!)
    rep_bed = validate_alignment(
        f"{out_prefix}.fasta",
        raw_path=in_fa,
        gff_path=in_gff,
        blocks_bed_path=bed_p,
        qc_tsv_path=qc_p,
        overlap_mode="primary",
        priority_genes="Core1",
        min_codon_consistency=100.0,
    )
    assert rep_bed["passed"] is True
    assert any(b["block_type"] == "CDS" and "AccOverlap" in b["block_name"] for b in rep_bed["per_block"])

    # D6: validate using --manifest (auto-detects block_mode="union") without --blocks-tsv
    rep_man = validate_alignment(
        f"{out_prefix}.fasta",
        raw_path=in_fa,
        gff_path=in_gff,
        manifest_path=man_p,
        qc_tsv_path=qc_p,
        overlap_mode="primary",
        priority_genes="Core1",
        min_codon_consistency=100.0,
    )
    assert rep_man["passed"] is True


def test_union_with_circular_auto_orient_segmented_and_scale_mode(tmp_path: Path) -> None:
    """Verify --block-mode union composes cleanly with --circular, --auto-orient, --segmented, and --scale-mode."""
    rng = random.Random(5006)
    u5, igr1, igr2, u3 = _dna(rng, 35), _dna(rng, 30), _dna(rng, 30), _dna(rng, 35)
    core1 = _make_orf(rng, 45)
    core2 = _make_orf(rng, 45)
    orfx = _make_orf(rng, 35)

    ref_seq = u5 + core1 + igr1 + igr2 + core2 + u3
    ref = ViralRecord(
        "ref_circ",
        seq=ref_seq,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(core1), strand=1, qualifiers={"gene": ["Core1"]}),
            FeatureSpan("CDS", len(u5) + len(core1) + len(igr1) + len(igr2), len(u5) + len(core1) + len(igr1) + len(igr2) + len(core2), strand=1, qualifiers={"gene": ["Core2"]}),
        ],
    )
    ox = _mutate_synonymous(rng, orfx)
    car_seq = u5 + _mutate_synonymous(rng, core1) + igr1 + ox + igr2 + _mutate_synonymous(rng, core2) + u3
    car_feats = [
        FeatureSpan("CDS", len(u5), len(u5) + len(core1), strand=1, qualifiers={"gene": ["Core1"]}),
        FeatureSpan("CDS", len(u5) + len(core1) + len(igr1), len(u5) + len(core1) + len(igr1) + len(ox), strand=1, qualifiers={"gene": ["ORFx"]}),
        FeatureSpan("CDS", len(u5) + len(core1) + len(igr1) + len(ox) + len(igr2), len(u5) + len(core1) + len(igr1) + len(ox) + len(igr2) + len(core2), strand=1, qualifiers={"gene": ["Core2"]}),
    ]
    # Rotate and reverse-complement carrier!
    rot = 120
    rot_seq = car_seq[rot:] + car_seq[:rot]
    rc_rot_seq = reverse_complement(rot_seq)
    from smart_align.preprocess import rotate_record, transform_record_rc

    car_plain = ViralRecord("car_plain", seq=car_seq, features=car_feats)
    car_tf = transform_record_rc(rotate_record(ViralRecord("car_rc_rot", seq=car_seq, features=car_feats), rot))
    assert car_tf.seq == rc_rot_seq
    car_extra = ViralRecord("car_extra", seq=u5 + _mutate_synonymous(rng, core1) + igr1 + _mutate_synonymous(rng, orfx) + igr2 + _mutate_synonymous(rng, core2) + u3, features=car_feats)

    res = align_genomes(
        [ref, car_plain, car_tf, car_extra],
        reference=ref,
        block_mode="union",
        auto_orient=True,
        circular=True,
        scale_mode=True,
        core_size=2,
        refine_boundaries=True,
        mafft_bin=_mafft_bin(),
    )
    assert res.transforms["car_rc_rot"].flipped is True
    assert any(b.name.startswith("CDS_ORFx") for b in res.blocks)
    orfx_b = next(b for b in res.blocks if b.name.startswith("CDS_ORFx"))
    assert set(orfx_b.aligned_seqs["ref_circ"]) == {"-"}

    # Segmented + union (distinct segment sequence)
    s2_u5, s2_igr1, s2_igr2, s2_u3 = _dna(rng, 35), _dna(rng, 30), _dna(rng, 30), _dna(rng, 35)
    s2_core = _make_orf(rng, 40)
    s2_acc = _make_orf(rng, 30)
    s2_ref = ViralRecord(
        "seg2_ref",
        seq=s2_u5 + s2_core + s2_igr1 + s2_igr2 + s2_u3,
        features=[FeatureSpan("CDS", len(s2_u5), len(s2_u5) + len(s2_core), strand=1, qualifiers={"gene": ["Seg2Core"]})],
    )
    s2_car = ViralRecord(
        "seg2_car",
        seq=s2_u5 + _mutate_synonymous(rng, s2_core) + s2_igr1 + s2_acc + s2_igr2 + s2_u3,
        features=[
            FeatureSpan("CDS", len(s2_u5), len(s2_u5) + len(s2_core), strand=1, qualifiers={"gene": ["Seg2Core"]}),
            FeatureSpan("CDS", len(s2_u5) + len(s2_core) + len(s2_igr1), len(s2_u5) + len(s2_core) + len(s2_igr1) + len(s2_acc), strand=1, qualifiers={"gene": ["Seg2Acc"]}),
        ],
    )
    seg_res = align_genomes(
        [ref, car_plain, s2_ref, s2_car],
        reference=[ref, s2_ref],
        segmented=True,
        block_mode="union",
        mafft_bin=_mafft_bin(),
    )
    assert seg_res.summary_report["block_mode"] == "union"
    assert seg_res.segment_results is not None and len(seg_res.segment_results) == 2
    assert any(
        any("Seg2Acc" in b.name for b in sr.blocks)
        for sr in seg_res.segment_results.values()
    )


def test_wpdv_real_dataset_union_mode(tmp_path: Path) -> None:
    """Verify real examples/public/WPDV.gb in --block-mode union captures nested E & GP5a overlaps cleanly."""
    wpdv_path = Path("examples/public/WPDV.gb")
    if not wpdv_path.is_file():
        pytest.skip("examples/public/WPDV.gb not present")
    recs = parse_genbank(wpdv_path)
    ref = next(r for r in recs if r.id == "MN508192")
    res = align_genomes(
        recs,
        reference=ref,
        overlap_mode="primary",
        block_mode="union",
        threads=4,
        mafft_bin=_mafft_bin(),
    )
    out_p = tmp_path / "wpdv_union"
    outs = write_alignment_outputs(res, recs, out_p, blocks_tsv=tmp_path / "wpdv.blocks.tsv", qc_tsv=tmp_path / "wpdv.qc.tsv", manifest=tmp_path / "wpdv.manifest.json")
    val = validate_alignment(
        outs["fasta"],
        raw_path=wpdv_path,
        blocks_tsv_path=outs["blocks_tsv"],
        qc_tsv_path=outs["qc_tsv"],
        manifest_path=outs["manifest"],
        overlap_mode="primary",
        min_codon_consistency=100.0,
    )
    assert val["passed"] is True
    assert val["lossless_ok"] is True
    assert val["overall_consistency_pct"] == 100.0
    block_names = [b.name for b in res.blocks]
    assert any("envelope" in n.lower() for n in block_names)
    assert any("5a" in n.lower() for n in block_names)


def test_wpdv_union_validate_without_qc_and_priority_genes_e(tmp_path: Path) -> None:
    """
    Regression for Challenger 1 Defects 1 & 2:
    - WPDV union validates at 100% with --blocks-tsv / --blocks-bed / --manifest WITHOUT --qc-tsv
      (detecting split GP4+GP5 on NC_026811/JN116253 and recording excluded_records in manifest),
      while still rejecting genuine 1-nt frameshift corruptions.
    - --priority-genes E preserves /note='E' on virtual FeatureSpans, switches OVERLAP_GP2_envelope protein
      priority to E/envelope protein, and validates cleanly across all modes.
    """
    wpdv_path = Path("examples/public/WPDV.gb")
    if not wpdv_path.is_file():
        pytest.skip("examples/public/WPDV.gb not present")
    recs = parse_genbank(wpdv_path)
    ref = next(r for r in recs if r.id == "MN508192")

    # 1. Default union mode: validate without --qc-tsv + verify manifest excluded_records
    res_u = align_genomes(
        recs,
        reference=ref,
        overlap_mode="primary",
        block_mode="union",
        threads=4,
        mafft_bin=_mafft_bin(),
    )
    outs_u = write_alignment_outputs(
        res_u,
        recs,
        tmp_path / "wpdv_u",
        blocks_tsv=tmp_path / "wpdv_u.blocks.tsv",
        blocks_bed=tmp_path / "wpdv_u.blocks.bed",
        qc_tsv=tmp_path / "wpdv_u.qc.tsv",
        manifest=tmp_path / "wpdv_u.manifest.json",
    )
    man_data = json.loads(outs_u["manifest"].read_text(encoding="utf-8"))
    gp4_man = [b for b in man_data["blocks"] if b["block_name"] == "CDS_GP4_11887_12037"][0]
    assert gp4_man["excluded_records"]["NC_026811"] == "DEGRADED"
    assert gp4_man["excluded_records"]["JN116253"] == "DEGRADED"

    for kw in (
        {"blocks_tsv_path": outs_u["blocks_tsv"]},
        {"blocks_bed_path": outs_u["blocks_bed"]},
        {"manifest_path": outs_u["manifest"]},
    ):
        val = validate_alignment(
            outs_u["fasta"],
            raw_path=wpdv_path,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val["passed"] is True
        assert val["overall_consistency_pct"] == 100.0

    # Adversarial control: 1-nt frameshift corruption in intact WPDV CDS must still FAIL
    corrupt_fa = tmp_path / "wpdv_corrupt.fasta"
    corrupt_recs = []
    for r in res_u.records:
        if r.id == "MN508190":
            # Swap 1 base with adjacent gap or shift 1 nt inside GP2 (non-overlap region)
            gp2_b = next(b for b in res_u.blocks if b.name.startswith("CDS_GP2_"))
            offset = sum(b.aligned_length for b in res_u.blocks[: res_u.blocks.index(gp2_b)])
            s_list = list(r.seq)
            s_list[offset + 15] = "-"
            corrupt_recs.append(ViralRecord(r.id, seq="".join(s_list)))
        else:
            corrupt_recs.append(ViralRecord(r.id, seq=r.seq))
    write_fasta(corrupt_recs, corrupt_fa)
    val_bad = validate_alignment(
        corrupt_fa,
        raw_path=wpdv_path,
        blocks_tsv_path=outs_u["blocks_tsv"],
        overlap_mode="primary",
        min_codon_consistency=100.0,
    )
    assert val_bad["passed"] is False

    # 2. --priority-genes E in union mode
    res_e = align_genomes(
        recs,
        reference=ref,
        overlap_mode="primary",
        priority_genes=["E"],
        block_mode="union",
        threads=4,
        mafft_bin=_mafft_bin(),
    )
    outs_e = write_alignment_outputs(
        res_e,
        recs,
        tmp_path / "wpdv_e",
        blocks_tsv=tmp_path / "wpdv_e.blocks.tsv",
        blocks_bed=tmp_path / "wpdv_e.blocks.bed",
        qc_tsv=tmp_path / "wpdv_e.qc.tsv",
        manifest=tmp_path / "wpdv_e.manifest.json",
    )
    e_blk = next(b for b in res_e.blocks if "envelope" in b.name.lower())
    assert e_blk.metrics["priority_gene"] in ("E", "envelope protein")
    assert e_blk.metrics["qc_per_seq"]["NC_026811"]["classification"] == "INTACT"
    assert e_blk.metrics["qc_per_seq"]["NC_026811"]["boundary_source"] == "OWN_CDS"
    assert e_blk.metrics["qc_per_seq"]["MN508192"]["classification"] == "DEGRADED"
    for kw in (
        {"blocks_tsv_path": outs_e["blocks_tsv"]},
        {"blocks_bed_path": outs_e["blocks_bed"]},
        {"manifest_path": outs_e["manifest"]},
        {"blocks_tsv_path": outs_e["blocks_tsv"], "qc_tsv_path": outs_e["qc_tsv"]},
    ):
        val_e = validate_alignment(
            outs_e["fasta"],
            raw_path=wpdv_path,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_e["passed"] is True
        assert val_e["overall_consistency_pct"] == 100.0


def test_union_priority_genes_accessory_overlap_all_validators(tmp_path: Path) -> None:
    """
    Regression for Challenger 2 Bug 1:
    --overlap-mode primary --priority-genes AccOverlap in union mode anchors carriers via OWN_CDS,
    marks non-carrier ref as DEGRADED, and validates at 100% across --blocks-tsv, --blocks-bed, and --manifest.
    """
    for tag, ref_extra_codons in (("eq_len", 0), ("diff_len", 2)):
        rng = random.Random(7001 + ref_extra_codons)
        u5, u3 = _dna(rng, 35), _dna(rng, 35)
        up = _make_orf(rng, 100, include_stop=False)
        safe = ("GCT", "GCC", "CCA", "CCT", "ACA", "ACT", "GGA", "GGC")
        shared = "".join(rng.choice(safe) for _ in range(44)) + "TAA"
        ref_shared = "GTTAAG" + ("GCCGCT" * ref_extra_codons) + shared[6:]
        tail_b = "C" + "".join(rng.choice(safe) for _ in range(5)) + "TAA"
        ref = ViralRecord(
            "ref_no_acc",
            seq=u5 + up + ref_shared + u3,
            features=[FeatureSpan("CDS", len(u5), len(u5) + len(up) + len(ref_shared), 1, {"gene": ["Core1"]})],
        )
        recs = [ref]
        for i in (1, 2):
            acc_sh = "GATGCC" + shared[6:]
            full_c = up + acc_sh + tail_b
            cs, ce = len(u5), len(u5) + len(up) + len(acc_sh)
            as_, ae_ = cs + len(up) + 1, cs + len(full_c)
            recs.append(
                ViralRecord(
                    f"carrier_{i}",
                    seq=u5 + full_c + u3,
                    features=[
                        FeatureSpan("CDS", cs, ce, 1, {"gene": ["Core1"]}),
                        FeatureSpan("CDS", as_, ae_, 1, {"gene": ["AccOverlap"]}),
                    ],
                )
            )
        sub = tmp_path / tag
        sub.mkdir(parents=True, exist_ok=True)
        fa, gff = sub / "in.fa", sub / "in.gff"
        write_fasta(recs, fa)
        write_gff3(recs, gff)
        res = align_genomes(
            recs,
            reference=ref,
            block_mode="union",
            overlap_mode="primary",
            priority_genes=["AccOverlap"],
            mafft_bin=_mafft_bin(),
        )
        outs = write_alignment_outputs(
            res,
            recs,
            sub / "out",
            blocks_tsv=sub / "b.tsv",
            blocks_bed=sub / "b.bed",
            qc_tsv=sub / "qc.tsv",
            manifest=sub / "m.json",
        )
        ov_qc = {q["record_id"]: q for q in res.qc_records if "OVERLAP" in q["block_name"]}
        assert ov_qc["carrier_1"]["boundary_source"] == "OWN_CDS"
        assert ov_qc["carrier_1"]["classification"] == "INTACT"
        assert ov_qc["carrier_2"]["boundary_source"] == "OWN_CDS"
        assert ov_qc["ref_no_acc"]["classification"] == "DEGRADED"
        for kw in (
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
            {"manifest_path": outs["manifest"]},
        ):
            val = validate_alignment(
                outs["fasta"],
                raw_path=fa,
                gff_path=gff,
                overlap_mode="primary",
                priority_genes="AccOverlap",
                min_codon_consistency=100.0,
                **kw,
            )
            assert val["passed"] is True
            assert val["overall_consistency_pct"] == 100.0


def test_union_tandem_zero_width_inter_orf_spacer_isolation() -> None:
    """
    Regression for Challenger 2 Bug 2:
    Adjacent 0-width union blocks at the same ref_ins_pos must not swallow inter-ORF spacers
    (7-bp spacer on +1/-1 strand, or 6-bp double-stop 'TAATAG' spacer) into the downstream ORF.
    """
    for spacer, neg_b in (("TAACGTA", False), ("TAACGTA", True), ("TAATAG", False)):
        rng = random.Random(7002)
        u5, igl, igr, u3 = _dna(rng, 30), _dna(rng, 25), _dna(rng, 25), _dna(rng, 30)
        c1, c2 = _make_orf(rng, 45), _make_orf(rng, 45)
        oa, ob_fwd = _make_orf(rng, 35), _make_orf(rng, 40)
        ob = reverse_complement(ob_fwd) if neg_b else ob_fwd
        strand_b = -1 if neg_b else 1

        ref = ViralRecord(
            "ref_core",
            seq=u5 + c1 + igl + igr + c2 + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", len(u5) + len(c1) + len(igl) + len(igr), len(u5) + len(c1) + len(igl) + len(igr) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        c1t, c2t = _mutate_synonymous(rng, c1), _mutate_synonymous(rng, c2)
        oa_s = len(u5) + len(c1t) + len(igl)
        ob_s = oa_s + len(oa) + len(spacer)
        c2_s = ob_s + len(ob) + len(igr)
        tandem = ViralRecord(
            "tandem_ab",
            seq=u5 + c1t + igl + oa + spacer + ob + igr + c2t + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(c1t), 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", oa_s, oa_s + len(oa), 1, {"gene": ["ORF_A"]}),
                FeatureSpan("CDS", ob_s, ob_s + len(ob), strand_b, {"gene": ["ORF_B"]}),
                FeatureSpan("CDS", c2_s, c2_s + len(c2t), 1, {"gene": ["Core2"]}),
            ],
        )
        oa2 = _mutate_synonymous(rng, oa)
        only_a = ViralRecord(
            "only_a",
            seq=u5 + c1 + igl + oa2 + igr + c2 + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", len(u5) + len(c1) + len(igl), len(u5) + len(c1) + len(igl) + len(oa2), 1, {"gene": ["ORF_A"]}),
                FeatureSpan("CDS", len(u5) + len(c1) + len(igl) + len(oa2) + len(igr), len(u5) + len(c1) + len(igl) + len(oa2) + len(igr) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        ob2_f = _mutate_synonymous(rng, ob_fwd)
        ob2 = reverse_complement(ob2_f) if neg_b else ob2_f
        only_b = ViralRecord(
            "only_b",
            seq=u5 + c1 + igl + ob2 + igr + c2 + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", len(u5) + len(c1) + len(igl), len(u5) + len(c1) + len(igl) + len(ob2), strand_b, {"gene": ["ORF_B"]}),
                FeatureSpan("CDS", len(u5) + len(c1) + len(igl) + len(ob2) + len(igr), len(u5) + len(c1) + len(igl) + len(ob2) + len(igr) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        recs = [ref, tandem, only_a, only_b]
        res = align_genomes(recs, reference=ref, block_mode="union", mafft_bin=_mafft_bin())
        qc_ob = next(q for q in res.qc_records if q["record_id"] == "tandem_ab" and q["gene_name"] == "ORF_B")
        assert qc_ob["seq_nt_len"] == 120
        assert qc_ob["internal_stops"] == 0
        assert qc_ob["overrun_trimmed_nt"] == 0
        assert qc_ob["classification"] == "INTACT"
        for aln_r in res.records:
            orig = next(r for r in recs if r.id == aln_r.id)
            assert aln_r.seq.replace("-", "") == orig.seq


def test_union_contained_overlapping_accessory_per_gene_exclusion(tmp_path: Path) -> None:
    """
    Regression for Challenger 2 Bug 3:
    When an accessory ORF (AccContained) is wholly contained inside Core1 with no non-overlapping tail,
    write_per_gene_msas excludes annotated non-carrier ref_no_acc (pure '-' gaps).
    """
    rng = random.Random(7003)
    u5, u3 = _dna(rng, 35), _dna(rng, 35)
    up = _make_orf(rng, 60, include_stop=False)
    safe = ("GCT", "GCC", "CCA", "CCT", "ACA", "ACT", "GGA", "GGC")
    mid = "".join(rng.choice(safe) for _ in range(32))
    tail_c = _make_orf(rng, 20)
    ref_core = up + "GTTAAG" + mid[6:] + tail_c
    ref = ViralRecord(
        "ref_no_acc",
        seq=u5 + ref_core + u3,
        features=[FeatureSpan("CDS", len(u5), len(u5) + len(ref_core), 1, {"gene": ["Core1"]})],
    )
    recs = [ref]
    for i in (1, 2):
        acc_mid = "GATGCC" + mid[6:-3] + "CTAA"
        full_c = up + acc_mid + tail_c
        cs = len(u5)
        recs.append(
            ViralRecord(
                f"carrier_{i}",
                seq=u5 + full_c + u3,
                features=[
                    FeatureSpan("CDS", cs, cs + len(full_c), 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", cs + len(up) + 1, cs + len(up) + len(acc_mid), 1, {"gene": ["AccContained"]}),
                ],
            )
        )
    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Core1"],
        mafft_bin=_mafft_bin(),
    )
    pg_dir = tmp_path / "pg"
    write_alignment_outputs(res, recs, tmp_path / "out", per_gene_dir=pg_dir)
    pg: Dict[str, str] = {}
    cid = ""
    for ln in (pg_dir / "AccContained.fasta").read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cid = ln[1:].strip().split()[0]
            pg[cid] = ""
        elif cid:
            pg[cid] += ln.strip()
    assert set(pg["ref_no_acc"]) == {"-"}
    assert len(pg["carrier_1"].replace("-", "")) == 96


def test_union_has_same_frame_overlap_auto_aligns_liftover() -> None:
    """Verify _has_same_frame_overlap works on an un-aligned PairwiseLiftover instance."""
    from smart_align.partitioner import _has_same_frame_overlap

    rng = random.Random(7004)
    left = _dna(rng, 20)
    orf1 = _make_orf(rng, 30)
    lo = PairwiseLiftover(left + orf1, left + _mutate_synonymous(rng, orf1), mafft_bin=_mafft_bin())
    # Deliberately call before lo._align()
    assert not lo._ref_aln
    assert _has_same_frame_overlap(lo, 20, 110, 20, 0, 1, 20, 110, 20, 0, 1) is True
    assert bool(lo._ref_aln)
    assert _has_same_frame_overlap(lo, 20, 110, 20, 0, 1, 21, 110, 21, 0, 1) is False


def test_union_case4b_unannotated_homolog_stays_intact(tmp_path: Path) -> None:
    """
    Regression for Reviewer 2 Major Finding:
    Case 4B non-overlapping CDS blocks (unannotated homolog on ref and/or another annotated record)
    must NOT set lacks_priority_union_gene=True or eject intact unannotated homologs to DEGRADED.
    """
    rng = random.Random(7005)
    u5, igl, igr, u3 = _dna(rng, 30), _dna(rng, 25), _dna(rng, 25), _dna(rng, 30)
    c1, c2 = _make_orf(rng, 45), _make_orf(rng, 45)
    acc = _make_orf(rng, 40)

    acc_ref = _mutate_synonymous(rng, acc)
    acc_car2 = _mutate_synonymous(rng, acc)

    ref = ViralRecord(
        "ref_unann_homolog",
        seq=u5 + c1 + igl + acc_ref + igr + c2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
            FeatureSpan(
                "CDS",
                len(u5) + len(c1) + len(igl) + len(acc_ref) + len(igr),
                len(u5) + len(c1) + len(igl) + len(acc_ref) + len(igr) + len(c2),
                1,
                {"gene": ["Core2"]},
            ),
        ],
    )
    car1 = ViralRecord(
        "car1_ann",
        seq=u5 + _mutate_synonymous(rng, c1) + igl + acc + igr + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
            FeatureSpan(
                "CDS",
                len(u5) + len(c1) + len(igl),
                len(u5) + len(c1) + len(igl) + len(acc),
                1,
                {"gene": ["AccUnann"]},
            ),
            FeatureSpan(
                "CDS",
                len(u5) + len(c1) + len(igl) + len(acc) + len(igr),
                len(u5) + len(c1) + len(igl) + len(acc) + len(igr) + len(c2),
                1,
                {"gene": ["Core2"]},
            ),
        ],
    )
    car2 = ViralRecord(
        "car2_unann_homolog",
        seq=u5 + _mutate_synonymous(rng, c1) + igl + acc_car2 + igr + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
            FeatureSpan(
                "CDS",
                len(u5) + len(c1) + len(igl) + len(acc_car2) + len(igr),
                len(u5) + len(c1) + len(igl) + len(acc_car2) + len(igr) + len(c2),
                1,
                {"gene": ["Core2"]},
            ),
        ],
    )
    recs = [ref, car1, car2]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(recs, reference=ref, block_mode="union", mafft_bin=_mafft_bin())
    acc_qc = {q["record_id"]: q for q in res.qc_records if "AccUnann" in q["block_name"]}
    assert set(acc_qc) == {"ref_unann_homolog", "car1_ann", "car2_unann_homolog"}
    for rid, q in acc_qc.items():
        assert q["classification"] == "INTACT", f"{rid} unexpectedly {q}"
        assert q["outlier_flags"] == "NONE", f"{rid} flagged {q}"

    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        manifest=tmp_path / "m.json",
    )
    for kw in (
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {"manifest_path": outs["manifest"]},
    ):
        val = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            min_codon_consistency=100.0,
            **kw,
        )
        assert val["passed"] is True
        assert val["overall_consistency_pct"] == 100.0


def test_union_tandem_zero_width_blocks_bed_validation(tmp_path: Path) -> None:
    """
    Regression for Reviewer 1 Major Finding:
    0-width NON_CODING separator (INTERGENIC_*_sep_*) in --blocks-bed must not advance
    prev_aln_end and silently drop subsequent tandem 0-width CDS blocks (CDS_ORF_B_*).
    """
    rng = random.Random(7006)
    u5, igl, igr, u3 = _dna(rng, 30), _dna(rng, 25), _dna(rng, 25), _dna(rng, 30)
    c1, c2 = _make_orf(rng, 45), _make_orf(rng, 45)
    oa, ob = _make_orf(rng, 35), _make_orf(rng, 40)
    spacer = "TAACGTA"

    ref = ViralRecord(
        "ref_core",
        seq=u5 + c1 + igl + igr + c2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
            FeatureSpan(
                "CDS",
                len(u5) + len(c1) + len(igl) + len(igr),
                len(u5) + len(c1) + len(igl) + len(igr) + len(c2),
                1,
                {"gene": ["Core2"]},
            ),
        ],
    )
    c1t, c2t = _mutate_synonymous(rng, c1), _mutate_synonymous(rng, c2)
    oa_s = len(u5) + len(c1t) + len(igl)
    ob_s = oa_s + len(oa) + len(spacer)
    c2_s = ob_s + len(ob) + len(igr)
    tandem = ViralRecord(
        "tandem_ab",
        seq=u5 + c1t + igl + oa + spacer + ob + igr + c2t + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1t), 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", oa_s, oa_s + len(oa), 1, {"gene": ["ORF_A"]}),
            FeatureSpan("CDS", ob_s, ob_s + len(ob), 1, {"gene": ["ORF_B"]}),
            FeatureSpan("CDS", c2_s, c2_s + len(c2t), 1, {"gene": ["Core2"]}),
        ],
    )
    oa2 = _mutate_synonymous(rng, oa)
    only_a = ViralRecord(
        "only_a",
        seq=u5 + c1 + igl + oa2 + igr + c2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", len(u5) + len(c1) + len(igl), len(u5) + len(c1) + len(igl) + len(oa2), 1, {"gene": ["ORF_A"]}),
            FeatureSpan(
                "CDS",
                len(u5) + len(c1) + len(igl) + len(oa2) + len(igr),
                len(u5) + len(c1) + len(igl) + len(oa2) + len(igr) + len(c2),
                1,
                {"gene": ["Core2"]},
            ),
        ],
    )
    ob2 = _mutate_synonymous(rng, ob)
    only_b = ViralRecord(
        "only_b",
        seq=u5 + c1 + igl + ob2 + igr + c2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", len(u5) + len(c1) + len(igl), len(u5) + len(c1) + len(igl) + len(ob2), 1, {"gene": ["ORF_B"]}),
            FeatureSpan(
                "CDS",
                len(u5) + len(c1) + len(igl) + len(ob2) + len(igr),
                len(u5) + len(c1) + len(igl) + len(ob2) + len(igr) + len(c2),
                1,
                {"gene": ["Core2"]},
            ),
        ],
    )
    recs = [ref, tandem, only_a, only_b]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(recs, reference=ref, block_mode="union", mafft_bin=_mafft_bin())
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
    )
    val_bed = validate_alignment(
        outs["fasta"],
        raw_path=fa,
        gff_path=gff,
        blocks_bed_path=outs["blocks_bed"],
        min_codon_consistency=100.0,
    )
    assert val_bed["passed"] is True
    assert val_bed["overall_consistency_pct"] == 100.0
    bed_names = [b["block_name"] for b in val_bed["per_block"]]
    assert any(n.startswith("CDS_ORF_A_") for n in bed_names)
    assert any(n.startswith("CDS_ORF_B_") for n in bed_names)

    # Corrupt 1 nt inside ORF_B (preserving lossless correspondence with raw/GFF)
    ob_blk = next(b for b in val_bed["per_block"] if b["block_name"].startswith("CDS_ORF_B_"))
    corrupt_aln_col = int(ob_blk["aln_start"]) + 3
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_idx_in_tandem = len(aln_by_id["tandem_ab"][:corrupt_aln_col].replace("-", ""))
    bad_aln_seq = (
        aln_by_id["tandem_ab"][:corrupt_aln_col]
        + "-"
        + aln_by_id["tandem_ab"][corrupt_aln_col + 1 :]
    )
    bad_recs_aln = [
        ViralRecord(rid, seq=(bad_aln_seq if rid == "tandem_ab" else seq))
        for rid, seq in aln_by_id.items()
    ]
    bad_tandem = ViralRecord(
        "tandem_ab",
        seq=tandem.seq[:raw_idx_in_tandem] + tandem.seq[raw_idx_in_tandem + 1 :],
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1t), 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", oa_s, oa_s + len(oa), 1, {"gene": ["ORF_A"]}),
            FeatureSpan("CDS", ob_s, ob_s + len(ob) - 1, 1, {"gene": ["ORF_B"]}),
            FeatureSpan("CDS", c2_s - 1, c2_s - 1 + len(c2t), 1, {"gene": ["Core2"]}),
        ],
    )
    bad_raw_recs = [ref, bad_tandem, only_a, only_b]
    bad_aln_fa = tmp_path / "bad_aln.fa"
    bad_raw_fa = tmp_path / "bad_raw.fa"
    bad_gff = tmp_path / "bad.gff"
    write_fasta(bad_recs_aln, bad_aln_fa)
    write_fasta(bad_raw_recs, bad_raw_fa)
    write_gff3(bad_raw_recs, bad_gff)

    val_bad = validate_alignment(
        bad_aln_fa,
        raw_path=bad_raw_fa,
        gff_path=bad_gff,
        blocks_bed_path=outs["blocks_bed"],
        min_codon_consistency=100.0,
    )
    assert val_bad["lossless_ok"] is True
    assert val_bad["passed"] is False
    ob_bad = next(b for b in val_bad["per_block"] if b["block_name"].startswith("CDS_ORF_B_"))
    assert ob_bad["consistency_pct"] < 100.0


def test_union_cds_overlap_unmatched_synonym_early_frameshift_fails_validate(tmp_path: Path) -> None:
    """
    Regression for Reviewer 2 Minor Finding:
    In CDS_OVERLAP validation, a priority-gene carrier annotated with an unmatched synonym
    that suffers an early 1-nt frameshift must fail validation rather than being silently
    marked DEGRADED.
    """
    rng = random.Random(7007)
    u5, u3 = _dna(rng, 35), _dna(rng, 35)
    up = _make_orf(rng, 100, include_stop=False)
    safe = ("GCT", "GCC", "CCA", "CCT", "ACA", "ACT", "GGA", "GGC")
    shared = "".join(rng.choice(safe) for _ in range(44)) + "TAA"
    ref_shared = "GTTAAG" + shared[6:]
    tail_b = "C" + "".join(rng.choice(safe) for _ in range(5)) + "TAA"

    ref = ViralRecord(
        "ref_no_acc",
        seq=u5 + up + ref_shared + u3,
        features=[FeatureSpan("CDS", len(u5), len(u5) + len(up) + len(ref_shared), 1, {"gene": ["Core1"]})],
    )
    acc_sh = "GATGCC" + shared[6:]
    full_c = up + acc_sh + tail_b
    cs, ce = len(u5), len(u5) + len(up) + len(acc_sh)
    as_, ae_ = cs + len(up) + 1, cs + len(full_c)
    car1 = ViralRecord(
        "carrier_1",
        seq=u5 + full_c + u3,
        features=[
            FeatureSpan("CDS", cs, ce, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", as_, ae_, 1, {"gene": ["AccOverlap"]}),
        ],
    )
    car2 = ViralRecord(
        "carrier_2",
        seq=u5 + full_c + u3,
        features=[
            FeatureSpan("CDS", cs, ce, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", as_, ae_, 1, {"gene": ["SynAccUnmatched"]}),
        ],
    )
    recs = [ref, car1, car2]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["AccOverlap"],
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        manifest=tmp_path / "m.json",
    )
    # Intact unmatched synonym passes at 100%
    val_ok = validate_alignment(
        outs["fasta"],
        raw_path=fa,
        gff_path=gff,
        blocks_bed_path=outs["blocks_bed"],
        overlap_mode="primary",
        priority_genes="AccOverlap",
        min_codon_consistency=100.0,
    )
    assert val_ok["passed"] is True
    assert val_ok["overall_consistency_pct"] == 100.0

    # Introduce an early 1-nt deletion at +3 inside SynAccUnmatched (after 1 intact codon)
    ov_blk = next(b for b in val_ok["per_block"] if b["block_name"].startswith("OVERLAP_"))
    fs_col = int(ov_blk["aln_start"]) + 3
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["carrier_2"][:fs_col].replace("-", ""))
    bad_car2_aln = (
        aln_by_id["carrier_2"][:fs_col] + "-" + aln_by_id["carrier_2"][fs_col + 1 :]
    )
    bad_aln_fa = tmp_path / "bad_aln.fa"
    write_fasta(
        [
            ViralRecord(rid, seq=(bad_car2_aln if rid == "carrier_2" else seq))
            for rid, seq in aln_by_id.items()
        ],
        bad_aln_fa,
    )
    bad_car2 = ViralRecord(
        "carrier_2",
        seq=car2.seq[:raw_fs_idx] + car2.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", cs, ce - 1, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", as_, ae_ - 1, 1, {"gene": ["SynAccUnmatched"]}),
        ],
    )
    bad_raw_recs = [ref, car1, bad_car2]
    bad_raw_fa = tmp_path / "bad_raw.fa"
    bad_gff = tmp_path / "bad.gff"
    write_fasta(bad_raw_recs, bad_raw_fa)
    write_gff3(bad_raw_recs, bad_gff)

    for kw in (
        {"blocks_bed_path": outs["blocks_bed"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
    ):
        val_bad = validate_alignment(
            bad_aln_fa,
            raw_path=bad_raw_fa,
            gff_path=bad_gff,
            overlap_mode="primary",
            priority_genes="AccOverlap",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


def test_union_case4b_overlapping_accessory_orfs_intact_and_validate(tmp_path: Path) -> None:
    """
    Regression for Challenger 2 Major Finding:
    Case 4B overlapping accessory ORFs (AccOv1 + AccOv2) with either an unannotated reference
    (require_annotated_reference=False) or an annotated reference carrying unannotated AccOv1/AccOv2
    must anchor each cluster only at its own (vs, ve) bounds, keep all records INTACT across
    CDS_AccOv1_*, OVERLAP_AccOv1_AccOv2_*, and CDS_AccOv2_*, and pass 100% validation
    while failing on a 1-nt frameshift negative control.
    """
    rng = random.Random(7008)
    u5, ig1, ig2, u3 = _dna(rng, 30), _dna(rng, 30), _dna(rng, 30), _dna(rng, 30)
    c1, c2 = _make_orf(rng, 40), _make_orf(rng, 40)
    # 75 nt AccOv1-only head + 99 nt overlap (AccOv2 +1 frame) + 37 nt AccOv2-only tail = 211 nt
    # AccOv1 = [0, 174), AccOv2 = [76, 211), overlap = [76, 174) = 98 nt
    ov_locus = (
        "ATG"
        + ("GCTGCC" * 12)
        + "GATG"
        + ("GCC" * 30)
        + "GCTAA"
        + "A"
        + ("GCC" * 11)
        + "TAA"
    )
    assert len(ov_locus) == 211

    ref_seq = u5 + c1 + ig1 + ov_locus + ig2 + c2 + u3
    o_s = len(u5) + len(c1) + len(ig1)
    c2_s = o_s + len(ov_locus) + len(ig2)

    car1_seq = u5 + _mutate_synonymous(rng, c1) + ig1 + ov_locus + ig2 + _mutate_synonymous(rng, c2) + u3
    car2_seq = u5 + _mutate_synonymous(rng, c1) + ig1 + ov_locus + ig2 + _mutate_synonymous(rng, c2) + u3
    car_feats = [
        FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
        FeatureSpan("CDS", o_s, o_s + 174, 1, {"gene": ["AccOv1"]}),
        FeatureSpan("CDS", o_s + 76, o_s + 211, 1, {"gene": ["AccOv2"]}),
        FeatureSpan("CDS", c2_s, c2_s + len(c2), 1, {"gene": ["Core2"]}),
    ]
    car1 = ViralRecord("car1", seq=car1_seq, features=list(car_feats))
    car2 = ViralRecord("car2", seq=car2_seq, features=list(car_feats))

    # 1) Unannotated reference (require_annotated_reference=False)
    ref_unann = ViralRecord("ref_unann", seq=ref_seq, features=[])
    recs_u = [ref_unann, car1, car2]
    sub_u = tmp_path / "unann_ref"
    sub_u.mkdir(parents=True, exist_ok=True)
    fa_u, gff_u = sub_u / "in.fa", sub_u / "in.gff"
    write_fasta(recs_u, fa_u)
    write_gff3(recs_u, gff_u)
    res_u = align_genomes(
        recs_u,
        reference=ref_unann,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["AccOv2"],
        require_annotated_reference=False,
        mafft_bin=_mafft_bin(),
    )
    for prefix in ("CDS_AccOv1_", "OVERLAP_AccOv1_AccOv2_", "CDS_AccOv2_"):
        qcs = {q["record_id"]: q for q in res_u.qc_records if q["block_name"].startswith(prefix)}
        assert set(qcs) == {"ref_unann", "car1", "car2"}, f"missing {prefix}: {qcs}"
        for rid, q in qcs.items():
            assert q["classification"] == "INTACT", f"{prefix} {rid}: {q}"
            assert q["seq_nt_len"] > 0

    outs_u = write_alignment_outputs(
        res_u,
        recs_u,
        sub_u / "out",
        blocks_tsv=sub_u / "b.tsv",
        blocks_bed=sub_u / "b.bed",
        manifest=sub_u / "m.json",
    )
    for kw in (
        {"manifest_path": outs_u["manifest"]},
        {"blocks_tsv_path": outs_u["blocks_tsv"]},
        {"blocks_bed_path": outs_u["blocks_bed"]},
    ):
        val_u = validate_alignment(
            outs_u["fasta"],
            raw_path=fa_u,
            gff_path=gff_u,
            overlap_mode="primary",
            priority_genes="AccOv2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_u["passed"] is True
        assert val_u["overall_consistency_pct"] == 100.0

    # 2) Annotated reference (Core1/Core2) carrying unannotated overlapping AccOv1/AccOv2
    ref_ann = ViralRecord(
        "ref_ann_cores",
        seq=ref_seq,
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c2_s, c2_s + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    recs_a = [ref_ann, car1, car2]
    sub_a = tmp_path / "ann_ref"
    sub_a.mkdir(parents=True, exist_ok=True)
    fa_a, gff_a = sub_a / "in.fa", sub_a / "in.gff"
    write_fasta(recs_a, fa_a)
    write_gff3(recs_a, gff_a)
    res_a = align_genomes(
        recs_a,
        reference=ref_ann,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["AccOv2"],
        mafft_bin=_mafft_bin(),
    )
    for prefix in ("CDS_AccOv1_", "OVERLAP_AccOv1_AccOv2_", "CDS_AccOv2_"):
        qcs = {q["record_id"]: q for q in res_a.qc_records if q["block_name"].startswith(prefix)}
        assert set(qcs) == {"ref_ann_cores", "car1", "car2"}, f"missing {prefix}: {qcs}"
        for rid, q in qcs.items():
            assert q["classification"] == "INTACT", f"{prefix} {rid}: {q}"
            assert q["seq_nt_len"] > 0

    for aln_r in res_a.records:
        orig = next(r for r in recs_a if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    outs_a = write_alignment_outputs(
        res_a,
        recs_a,
        sub_a / "out",
        blocks_tsv=sub_a / "b.tsv",
        blocks_bed=sub_a / "b.bed",
        manifest=sub_a / "m.json",
    )
    val_a = None
    for kw in (
        {"manifest_path": outs_a["manifest"]},
        {"blocks_tsv_path": outs_a["blocks_tsv"]},
        {"blocks_bed_path": outs_a["blocks_bed"]},
    ):
        val_a = validate_alignment(
            outs_a["fasta"],
            raw_path=fa_a,
            gff_path=gff_a,
            overlap_mode="primary",
            priority_genes="AccOv2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_a["passed"] is True
        assert val_a["overall_consistency_pct"] == 100.0

    # Negative control: 1-nt frameshift inside OVERLAP_AccOv1_AccOv2_* must FAIL all validators
    assert val_a is not None
    ov_blk = next(b for b in val_a["per_block"] if b["block_name"].startswith("OVERLAP_AccOv1_AccOv2_"))
    fs_col = int(ov_blk["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res_a.records}
    raw_fs_idx = len(aln_by_id["car2"][:fs_col].replace("-", ""))
    bad_car2_aln = aln_by_id["car2"][:fs_col] + "-" + aln_by_id["car2"][fs_col + 1 :]
    bad_aln_fa = sub_a / "bad_aln.fa"
    write_fasta(
        [
            ViralRecord(rid, seq=(bad_car2_aln if rid == "car2" else seq))
            for rid, seq in aln_by_id.items()
        ],
        bad_aln_fa,
    )
    bad_car2 = ViralRecord(
        "car2",
        seq=car2.seq[:raw_fs_idx] + car2.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", len(u5), len(u5) + len(c1), 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", o_s, o_s + 174 - 1, 1, {"gene": ["AccOv1"]}),
            FeatureSpan("CDS", o_s + 76, o_s + 211 - 1, 1, {"gene": ["AccOv2"]}),
            FeatureSpan("CDS", c2_s - 1, c2_s - 1 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    bad_raw_recs = [ref_ann, car1, bad_car2]
    bad_raw_fa = sub_a / "bad_raw.fa"
    bad_gff = sub_a / "bad.gff"
    write_fasta(bad_raw_recs, bad_raw_fa)
    write_gff3(bad_raw_recs, bad_gff)
    for kw in (
        {"manifest_path": outs_a["manifest"]},
        {"blocks_tsv_path": outs_a["blocks_tsv"]},
        {"blocks_bed_path": outs_a["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_aln_fa,
            raw_path=bad_raw_fa,
            gff_path=bad_gff,
            overlap_mode="primary",
            priority_genes="AccOv2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


def test_union_case4a_double_overlapping_accessory_orfs_inside_core(tmp_path: Path) -> None:
    """
    Regression for Challenger 2 Major Finding (Case 4A double-overlap):
    Two overlapping accessory ORFs (Acc1, Acc2) inside a core reference CDS (Core1) must keep
    annotated carriers INTACT (preserving union_cluster_spans across both unmerged and merged
    CDS_OVERLAP blocks) and pass 100% validation across --manifest, --blocks-tsv, and --blocks-bed.
    """
    rng = random.Random(7009)
    u5, u3 = _dna(rng, 30), _dna(rng, 30)
    # 210-nt Core1 (frame 0): Acc1 at [61, 172) (+1 frame), Acc2 at [92, 179) (+2 frame)
    core1 = (
        ("GCC" * 20)
        + "GATG"
        + ("GCC" * 8)
        + "GC"
        + "GCATG"
        + "C"
        + ("GCC" * 24)
        + "CTAAGC"
        + "GGTAAG"
        + ("GCC" * 9)
        + "TAA"
    )
    assert len(core1) == 210
    assert core1[61:64] == "ATG" and core1[169:172] == "TAA"
    assert core1[92:95] == "ATG" and core1[176:179] == "TAA"

    seq = u5 + core1 + u3
    cs = len(u5)
    ref = ViralRecord(
        "ref",
        seq=seq,
        features=[FeatureSpan("CDS", cs, cs + 210, 1, {"gene": ["Core1"]})],
    )
    car_feats = [
        FeatureSpan("CDS", cs, cs + 210, 1, {"gene": ["Core1"]}),
        FeatureSpan("CDS", cs + 61, cs + 172, 1, {"gene": ["Acc1"]}),
        FeatureSpan("CDS", cs + 92, cs + 179, 1, {"gene": ["Acc2"]}),
    ]
    car1 = ViralRecord("car1", seq=seq, features=list(car_feats))
    car2 = ViralRecord("car2", seq=seq, features=list(car_feats))
    recs = [ref, car1, car2]

    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    for tag, pgenes in (("core_pri", []), ("acc2_pri", ["Acc2"])):
        res = align_genomes(
            recs,
            reference=ref,
            block_mode="union",
            overlap_mode="primary",
            priority_genes=pgenes,
            mafft_bin=_mafft_bin(),
        )
        for aln_r in res.records:
            orig = next(r for r in recs if r.id == aln_r.id)
            assert aln_r.seq.replace("-", "") == orig.seq

        for q in res.qc_records:
            if q["record_id"] in ("car1", "car2"):
                assert q["classification"] == "INTACT", f"{tag} {q}"
                assert q["seq_nt_len"] > 0

        if tag == "acc2_pri":
            ov_acc2 = {
                q["record_id"]: q
                for q in res.qc_records
                if q["block_name"].startswith("OVERLAP_Core1_Acc1_Acc2_")
            }
            assert ov_acc2["car1"]["classification"] == "INTACT"
            assert ov_acc2["car2"]["classification"] == "INTACT"
            assert ov_acc2["ref"]["classification"] == "DEGRADED"

        sub = tmp_path / tag
        sub.mkdir(parents=True, exist_ok=True)
        outs = write_alignment_outputs(
            res,
            recs,
            sub / "out",
            blocks_tsv=sub / "b.tsv",
            blocks_bed=sub / "b.bed",
            manifest=sub / "m.json",
        )
        for kw in (
            {"manifest_path": outs["manifest"]},
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
        ):
            val = validate_alignment(
                outs["fasta"],
                raw_path=fa,
                gff_path=gff,
                overlap_mode="primary",
                priority_genes=",".join(pgenes),
                min_codon_consistency=100.0,
                **kw,
            )
            assert val["passed"] is True
            assert val["overall_consistency_pct"] == 100.0


def test_union_cds_overlap_opposite_strand_non_priority_unique_synonym_blocks_bed(
    tmp_path: Path,
) -> None:
    """
    Regression for Reviewer 2 Minor Finding (validator.py:864):
    Under --blocks-bed-only validation (no --manifest/--qc-tsv), a non-carrier carrying an
    opposite-strand non-priority gene with a unique synonym must be excluded as DEGRADED
    rather than falsely failing on 1/3 middle-codon-position agreement, while a same-strand
    1-nt frameshift must still fail validation.
    """
    rng = random.Random(7010)
    u5, u3 = _dna(rng, 30), _dna(rng, 30)
    safe_no_stop = ("GCT", "GCC", "CCA", "CCT", "GGA", "GGC")
    core_mid = "".join(rng.choice(safe_no_stop) for _ in range(19))
    ov_body = "ATG" + "".join(rng.choice(safe_no_stop) for _ in range(28)) + "CAT"
    acc_tail = "".join(rng.choice(safe_no_stop) for _ in range(9)) + "TAA"
    full_seq = u5 + "TTA" + core_mid + ov_body + acc_tail + u3

    # Core1 (-1) at [30, 180), AccOverlap (+1) at [90, 210), overlap = [90, 180)
    ref = ViralRecord(
        "ref_no_acc",
        seq=full_seq,
        features=[FeatureSpan("CDS", 30, 180, -1, {"gene": ["Core1_synonym"]})],
    )
    car1 = ViralRecord(
        "carrier_1",
        seq=full_seq,
        features=[
            FeatureSpan("CDS", 30, 180, -1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 90, 210, 1, {"gene": ["AccOverlap"]}),
        ],
    )
    car2 = ViralRecord(
        "carrier_2",
        seq=full_seq,
        features=[
            FeatureSpan("CDS", 30, 180, -1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 90, 210, 1, {"gene": ["AccOverlap"]}),
        ],
    )
    recs = [ref, car1, car2]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["AccOverlap"],
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(res, recs, tmp_path / "out", blocks_bed=tmp_path / "b.bed")
    val_ok = validate_alignment(
        outs["fasta"],
        raw_path=fa,
        gff_path=gff,
        blocks_bed_path=outs["blocks_bed"],
        overlap_mode="primary",
        priority_genes="AccOverlap",
        min_codon_consistency=100.0,
    )
    assert val_ok["passed"] is True
    assert val_ok["overall_consistency_pct"] == 100.0
    ov_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("OVERLAP_"))
    assert ov_pb["excluded_records"].get("ref_no_acc") == "DEGRADED"

    # Negative control: same-strand 1-nt frameshift inside carrier_2's AccOverlap (even with unique synonym) must FAIL
    fs_col = int(ov_pb["aln_start"]) + 3
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["carrier_2"][:fs_col].replace("-", ""))
    bad_car2_aln = aln_by_id["carrier_2"][:fs_col] + "-" + aln_by_id["carrier_2"][fs_col + 1 :]
    bad_aln_fa = tmp_path / "bad_aln.fa"
    write_fasta(
        [
            ViralRecord(rid, seq=(bad_car2_aln if rid == "carrier_2" else seq))
            for rid, seq in aln_by_id.items()
        ],
        bad_aln_fa,
    )
    bad_car2 = ViralRecord(
        "carrier_2",
        seq=car2.seq[:raw_fs_idx] + car2.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", 30, 179, -1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 90, 209, 1, {"gene": ["AccOverlap_synonym"]}),
        ],
    )
    bad_raw_recs = [ref, car1, bad_car2]
    bad_raw_fa = tmp_path / "bad_raw.fa"
    bad_gff = tmp_path / "bad.gff"
    write_fasta(bad_raw_recs, bad_raw_fa)
    write_gff3(bad_raw_recs, bad_gff)

    val_bad = validate_alignment(
        bad_aln_fa,
        raw_path=bad_raw_fa,
        gff_path=bad_gff,
        blocks_bed_path=outs["blocks_bed"],
        overlap_mode="primary",
        priority_genes="AccOverlap",
        min_codon_consistency=100.0,
    )
    assert val_bad["lossless_ok"] is True
    assert val_bad["passed"] is False
    assert val_bad["overall_consistency_pct"] < 100.0


def _read_raw_fasta_map(path: Path) -> Dict[str, str]:
    seqs: Dict[str, List[str]] = {}
    cur = None
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            seqs[cur] = []
        elif cur is not None:
            seqs[cur].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def test_union_case4a_heavy_overlap_3gene_no_silent_validator_bypass(tmp_path: Path) -> None:
    """
    Case 4A 3-gene CDS_OVERLAP where Acc1 + Acc2 jointly cover >= 80% of Core1 must NOT
    falsely exclude intact carriers as SPLIT_GENE_DEGRADED under --manifest, --blocks-tsv,
    or --blocks-bed, and must fail validation when a 1-nt frameshift is injected.
    """
    rng = random.Random(7011)
    u5, u3 = _dna(rng, 30), _dna(rng, 30)
    # 210-nt Core1 (frame 0) + 5-nt tail for Acc2
    # Core1 = [0, 210), Acc1 (+1 frame) = [19, 130) (111 nt), Acc2 (+2 frame) = [101, 215) (114 nt)
    # Acc1+Acc2 cover [19, 210) = 191/210 = 91.0% of Core1
    locus = (
        ("GCC" * 6)
        + "GATG"
        + "GC"
        + ("GCC" * 25)
        + "GCATGG"
        + ("GCC" * 7)
        + "CTAAGC"
        + ("GCC" * 25)
        + "TAA"
        + "GCTAAG"
    )
    assert len(locus) == 216
    assert locus[19:22] == "ATG" and locus[127:130] == "TAA"
    assert locus[101:104] == "ATG" and locus[212:215] == "TAA"
    assert locus[207:210] == "TAA"
    assert "*" not in translate_dna(locus[:210])[:-1]
    assert "*" not in translate_dna(locus[19:130])[:-1]
    assert "*" not in translate_dna(locus[101:215])[:-1]

    seq = u5 + locus + u3
    cs = len(u5)
    ref = ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", cs, cs + 210, 1, {"gene": ["Core1"]})])
    car_feats = [
        FeatureSpan("CDS", cs, cs + 210, 1, {"gene": ["Core1"]}),
        FeatureSpan("CDS", cs + 19, cs + 130, 1, {"gene": ["Acc1"]}),
        FeatureSpan("CDS", cs + 101, cs + 215, 1, {"gene": ["Acc2"]}),
    ]
    car1 = ViralRecord("car1", seq=seq, features=list(car_feats))
    car2 = ViralRecord("car2", seq=seq, features=list(car_feats))
    recs = [ref, car1, car2]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    for tag, pgenes in (("core_pri", []), ("acc2_pri", ["Acc2"])):
        res = align_genomes(
            recs,
            reference=ref,
            block_mode="union",
            overlap_mode="primary",
            priority_genes=pgenes,
            mafft_bin=_mafft_bin(),
        )
        sub = tmp_path / tag
        outs = write_alignment_outputs(
            res,
            recs,
            sub / "out",
            blocks_tsv=sub / "b.tsv",
            blocks_bed=sub / "b.bed",
            manifest=sub / "m.json",
        )
        val_ok = None
        for kw in (
            {"manifest_path": outs["manifest"]},
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
        ):
            val_ok = validate_alignment(
                outs["fasta"],
                raw_path=fa,
                gff_path=gff,
                overlap_mode="primary",
                priority_genes=",".join(pgenes),
                min_codon_consistency=100.0,
                **kw,
            )
            assert val_ok["passed"] is True
            assert val_ok["overall_consistency_pct"] == 100.0
            for pb in val_ok["per_block"]:
                if pb["block_type"] == "CDS_OVERLAP" and "Acc2" in pb["block_name"]:
                    assert "car1" not in pb["excluded_records"]
                    assert "car2" not in pb["excluded_records"]
                    assert pb["audited_cols"] > 0

        # Negative control: 1-nt frameshift in car2 inside OVERLAP_* (containing Acc2) must FAIL all 3
        assert val_ok is not None
        ov_pb = next(
            b
            for b in val_ok["per_block"]
            if b["block_type"] == "CDS_OVERLAP" and "Acc2" in b["block_name"]
        )
        fs_col = int(ov_pb["aln_start"]) + 6
        aln_by_id = {r.id: r.seq for r in res.records}
        raw_fs_idx = len(aln_by_id["car2"][:fs_col].replace("-", ""))
        bad_car2_aln = aln_by_id["car2"][:fs_col] + "-" + aln_by_id["car2"][fs_col + 1 :]
        bad_fa = sub / "bad_aln.fa"
        write_fasta(
            [ViralRecord(rid, seq=(bad_car2_aln if rid == "car2" else s)) for rid, s in aln_by_id.items()],
            bad_fa,
        )
        bad_car2 = ViralRecord(
            "car2",
            seq=car2.seq[:raw_fs_idx] + car2.seq[raw_fs_idx + 1 :],
            features=[
                FeatureSpan("CDS", cs, cs + 210 - 1, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", cs + 19, cs + 130 - 1, 1, {"gene": ["Acc1"]}),
                FeatureSpan("CDS", cs + 101, cs + 215 - 1, 1, {"gene": ["Acc2"]}),
            ],
        )
        bad_raw = sub / "bad_raw.fa"
        bad_gff = sub / "bad.gff"
        write_fasta([ref, car1, bad_car2], bad_raw)
        write_gff3([ref, car1, bad_car2], bad_gff)
        for kw in (
            {"manifest_path": outs["manifest"]},
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
        ):
            val_bad = validate_alignment(
                bad_fa,
                raw_path=bad_raw,
                gff_path=bad_gff,
                overlap_mode="primary",
                priority_genes=",".join(pgenes),
                min_codon_consistency=100.0,
                **kw,
            )
            assert val_bad["lossless_ok"] is True
            assert val_bad["passed"] is False
            assert val_bad["overall_consistency_pct"] < 100.0


def test_union_case4b_3way_overlap_no_silent_validator_bypass(tmp_path: Path) -> None:
    """
    Case 4B 3-way CDS_OVERLAP (Acc1 + Acc2 + Acc3) with --priority-genes Acc2 must NOT
    exclude intact carriers as SPLIT_GENE_DEGRADED and must catch a 1-nt frameshift across
    --manifest, --blocks-tsv, and --blocks-bed.
    """
    rng = random.Random(7012)
    u5, u3 = _dna(rng, 30), _dna(rng, 30)
    # 240-nt 3-frame locus:
    # Acc1 (frame 0): [0, 183)
    # Acc2 (+1 frame): [46, 208)
    # Acc3 (+2 frame): [92, 239)
    ov3 = (
        "ATG"
        + ("GCC" * 14)
        + "GATGGC"
        + ("GCC" * 13)
        + "GCATGG"
        + ("GCC" * 28)
        + "TAA"
        + ("GCC" * 7)
        + "CTAAGC"
        + ("GCC" * 8)
        + "GCTAAG"
    )
    assert len(ov3) == 240
    assert ov3[0:3] == "ATG" and ov3[180:183] == "TAA"
    assert ov3[46:49] == "ATG" and ov3[205:208] == "TAA"
    assert ov3[92:95] == "ATG" and ov3[236:239] == "TAA"
    assert "*" not in translate_dna(ov3[0:183])[:-1]
    assert "*" not in translate_dna(ov3[46:208])[:-1]
    assert "*" not in translate_dna(ov3[92:239])[:-1]

    seq = u5 + ov3 + u3
    o_s = len(u5)
    ref = ViralRecord("ref", seq=seq, features=[])
    car_feats = [
        FeatureSpan("CDS", o_s + 0, o_s + 183, 1, {"gene": ["Acc1"]}),
        FeatureSpan("CDS", o_s + 46, o_s + 208, 1, {"gene": ["Acc2"]}),
        FeatureSpan("CDS", o_s + 92, o_s + 239, 1, {"gene": ["Acc3"]}),
    ]
    car1 = ViralRecord("car1", seq=seq, features=list(car_feats))
    car2 = ViralRecord("car2", seq=seq, features=list(car_feats))
    recs = [ref, car1, car2]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Acc2"],
        require_annotated_reference=False,
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        manifest=tmp_path / "m.json",
    )
    val_ok = None
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            priority_genes="Acc2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True
        assert val_ok["overall_consistency_pct"] == 100.0
        ov_pb = next(b for b in val_ok["per_block"] if b["block_type"] == "CDS_OVERLAP")
        assert "car1" not in ov_pb["excluded_records"]
        assert "car2" not in ov_pb["excluded_records"]
        assert ov_pb["audited_cols"] > 0

    assert val_ok is not None
    ov_pb = next(b for b in val_ok["per_block"] if b["block_type"] == "CDS_OVERLAP")
    fs_col = int(ov_pb["aln_start"]) + 6
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["car2"][:fs_col].replace("-", ""))
    bad_car2_aln = aln_by_id["car2"][:fs_col] + "-" + aln_by_id["car2"][fs_col + 1 :]
    bad_fa = tmp_path / "bad_aln.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_car2_aln if rid == "car2" else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    bad_car2 = ViralRecord(
        "car2",
        seq=car2.seq[:raw_fs_idx] + car2.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", o_s + 0, o_s + 183 - 1, 1, {"gene": ["Acc1"]}),
            FeatureSpan("CDS", o_s + 46, o_s + 208 - 1, 1, {"gene": ["Acc2"]}),
            FeatureSpan("CDS", o_s + 92, o_s + 239 - 1, 1, {"gene": ["Acc3"]}),
        ],
    )
    bad_raw = tmp_path / "bad_raw.fa"
    bad_gff = tmp_path / "bad.gff"
    write_fasta([ref, car1, bad_car2], bad_raw)
    write_gff3([ref, car1, bad_car2], bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            priority_genes="Acc2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


def test_union_case4b_3way_partial_priority_gene_lt95_no_silent_bypass(tmp_path: Path) -> None:
    """
    When priority_gene (Acc2) itself covers < 95% (e.g., ~85%) of OVERLAP_Acc2_Acc1_Acc3
    alongside Acc1 (~70%) and Acc3 (~64%), intact car2 must NOT be excluded as
    SPLIT_GENE_DEGRADED, and a 1-nt frameshift in car2's Acc2 must fail all validators.
    """
    rng = random.Random(7013)
    u5, u3 = _dna(rng, 30), _dna(rng, 30)
    # 180-nt block [30, 210):
    # Acc2 (frame 0): full [30, 210) in ref & car1; truncated 5' start [57, 210) (153/179 = 85.5%) in car2
    # Acc1 (+1 frame): [31, 175) in car1; [31, 157) (126/179 = 70.4%) in car2
    # Acc3 (+2 frame): [68, 210) in car1; [95, 210) (115/179 = 64.2%) in car2
    body = "ATG" + ("GCC" * 58) + "TAA"
    assert len(body) == 180
    seq = u5 + body + u3
    ref = ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 30, 210, 1, {"gene": ["Acc2"]})])
    car1 = ViralRecord(
        "car1",
        seq=seq,
        features=[
            FeatureSpan("CDS", 30, 175, 1, {"gene": ["Acc1"]}, phase=1),
            FeatureSpan("CDS", 30, 210, 1, {"gene": ["Acc2"]}, phase=0),
            FeatureSpan("CDS", 68, 210, 1, {"gene": ["Acc3"]}, phase=2),
        ],
    )
    car2 = ViralRecord(
        "car2",
        seq=seq,
        features=[
            FeatureSpan("CDS", 30, 157, 1, {"gene": ["Acc1"]}, phase=1),
            FeatureSpan("CDS", 57, 210, 1, {"gene": ["Acc2"]}, phase=0),
            FeatureSpan("CDS", 95, 210, 1, {"gene": ["Acc3"]}, phase=2),
        ],
    )
    recs = [ref, car1, car2]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Acc2"],
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        manifest=tmp_path / "m.json",
    )
    val_ok = None
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            priority_genes="Acc2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True
        assert val_ok["overall_consistency_pct"] == 100.0
        ov_pb = next(b for b in val_ok["per_block"] if b["block_type"] == "CDS_OVERLAP")
        assert "car2" not in ov_pb["excluded_records"]
        assert ov_pb["audited_cols"] > 0

    assert val_ok is not None
    ov_pb = next(b for b in val_ok["per_block"] if b["block_type"] == "CDS_OVERLAP")
    # Inject 1-nt frameshift inside car2's Acc2 ([57, 210)) at aln_start + 33 (inside 57..210)
    fs_col = int(ov_pb["aln_start"]) + 33
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["car2"][:fs_col].replace("-", ""))
    bad_car2_aln = aln_by_id["car2"][:fs_col] + "-" + aln_by_id["car2"][fs_col + 1 :]
    bad_fa = tmp_path / "bad_aln.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_car2_aln if rid == "car2" else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    bad_car2 = ViralRecord(
        "car2",
        seq=car2.seq[:raw_fs_idx] + car2.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", 30, 157 - 1, 1, {"gene": ["Acc1"]}, phase=1),
            FeatureSpan("CDS", 57, 210 - 1, 1, {"gene": ["Acc2"]}, phase=0),
            FeatureSpan("CDS", 95, 210 - 1, 1, {"gene": ["Acc3"]}, phase=2),
        ],
    )
    bad_raw = tmp_path / "bad_raw.fa"
    bad_gff = tmp_path / "bad.gff"
    write_fasta([ref, car1, bad_car2], bad_raw)
    write_gff3([ref, car1, bad_car2], bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            priority_genes="Acc2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


def test_validate_split_gene_with_full_length_unrelated_overlap_still_excluded(
    tmp_path: Path,
) -> None:
    """
    On a CDS_OVERLAP block (priority_gene='GP4'), a record carrying a genuinely split
    priority gene (GP4 0.50 + GP5 0.50) alongside a full-length unrelated overlapping gene
    (OvGene 1.00) must STILL be detected and excluded as SPLIT_GENE_DEGRADED.
    """
    seq = "ATG" + ("GCC" * 58) + "TAA"
    assert len(seq) == 180
    ref = ViralRecord(
        "ref",
        seq=seq,
        features=[
            FeatureSpan("CDS", 0, 180, 1, {"gene": ["GP4"]}),
            FeatureSpan("CDS", 1, 178, 1, {"gene": ["OvGene"]}),
        ],
    )
    car1 = ViralRecord("car1", seq=seq, features=list(ref.features))
    split_rec = ViralRecord(
        "split",
        seq=seq,
        features=[
            FeatureSpan("CDS", 0, 90, 1, {"gene": ["GP4"]}),
            FeatureSpan("CDS", 90, 180, 1, {"gene": ["GP5"]}),
            FeatureSpan("CDS", 1, 178, 1, {"gene": ["OvGene"]}),
        ],
    )
    recs = [ref, car1, split_rec]
    aln_fa = tmp_path / "aln.fa"
    gff = tmp_path / "in.gff"
    write_fasta(recs, aln_fa)
    write_gff3(recs, gff)

    tsv_p = tmp_path / "blocks.tsv"
    tsv_p.write_text(
        "block_name\tblock_type\tstrand\tref_start\tref_end\taln_start\taln_end\t"
        "prefix_cols\tsuffix_cols\tcase4_insertion_cols\tpriority_gene\tcodon_fallback\n"
        "OVERLAP_GP4_OvGene_0_180\tCDS_OVERLAP\t1\t0\t180\t0\t180\t0\t0\t\tGP4\t\n",
        encoding="utf-8",
    )
    bed_p = tmp_path / "blocks.bed"
    bed_p.write_text(
        "ref\t0\t180\tOVERLAP_GP4_OvGene_0_180\t1000\t+\tCDS_OVERLAP\tGP4\t.\n",
        encoding="utf-8",
    )

    for kw in ({"blocks_tsv_path": tsv_p}, {"blocks_bed_path": bed_p}):
        val = validate_alignment(
            aln_fa,
            raw_path=aln_fa,
            gff_path=gff,
            overlap_mode="primary",
            priority_genes="GP4",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val["passed"] is True
        ov_pb = next(b for b in val["per_block"] if b["block_name"] == "OVERLAP_GP4_OvGene_0_180")
        assert ov_pb["excluded_records"].get("split") == "SPLIT_GENE_DEGRADED"


def test_union_zero_width_partial_overlap_priority_and_validate(tmp_path: Path) -> None:
    """
    Partially overlapping 0-width (ref_absent) accessory ORFs (AccOv1 + AccOv2) inserted at
    abutting Core1/Core2 must partition cleanly into CDS_AccOv1, OVERLAP_AccOv1_AccOv2, and
    CDS_AccOv2, honoring --priority-genes AccOv2, passing 100% validation, and failing on a
    1-nt frameshift negative control across --manifest, --blocks-tsv, and --blocks-bed.
    """
    rng = random.Random(7014)
    u5, u3 = _dna(rng, 30), _dna(rng, 30)
    c1, c2 = _make_orf(rng, 40), _make_orf(rng, 40)
    ov_locus = (
        "ATG"
        + ("GCTGCC" * 12)
        + "GATG"
        + ("GCC" * 30)
        + "GCTAA"
        + "A"
        + ("GCC" * 11)
        + "TAA"
    )
    assert len(ov_locus) == 211

    c1_s = len(u5)
    c1_e = c1_s + len(c1)
    ref_seq = u5 + c1 + c2 + u3
    ref = ViralRecord(
        "ref",
        seq=ref_seq,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    car1_seq = u5 + _mutate_synonymous(rng, c1) + ov_locus + _mutate_synonymous(rng, c2) + u3
    car2_seq = u5 + _mutate_synonymous(rng, c1) + ov_locus + _mutate_synonymous(rng, c2) + u3
    car_feats = [
        FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
        FeatureSpan("CDS", c1_e, c1_e + 174, 1, {"gene": ["AccOv1"]}),
        FeatureSpan("CDS", c1_e + 76, c1_e + 211, 1, {"gene": ["AccOv2"]}),
        FeatureSpan("CDS", c1_e + 211, c1_e + 211 + len(c2), 1, {"gene": ["Core2"]}),
    ]
    car1 = ViralRecord("car1", seq=car1_seq, features=list(car_feats))
    car2 = ViralRecord("car2", seq=car2_seq, features=list(car_feats))
    recs = [ref, car1, car2]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    for tag, pgenes in (("pri_acc2", ["AccOv2"]), ("pri_default", [])):
        res = align_genomes(
            recs,
            reference=ref,
            block_mode="union",
            overlap_mode="primary",
            priority_genes=pgenes,
            mafft_bin=_mafft_bin(),
        )
        for aln_r in res.records:
            orig = next(r for r in recs if r.id == aln_r.id)
            assert aln_r.seq.replace("-", "") == orig.seq

        for pfx in ("CDS_AccOv1_", "OVERLAP_AccOv1_AccOv2_", "CDS_AccOv2_"):
            qcs = {q["record_id"]: q for q in res.qc_records if q["block_name"].startswith(pfx)}
            assert set(qcs) == {"ref", "car1", "car2"}
            assert qcs["ref"]["classification"] == "ABSENT"
            assert qcs["car1"]["classification"] == "INTACT"
            assert qcs["car2"]["classification"] == "INTACT"

        ov_blk_res = next(b for b in res.blocks if b.name.startswith("OVERLAP_AccOv1_AccOv2_"))
        if pgenes == ["AccOv2"]:
            assert ov_blk_res.metrics["priority_gene"] == "AccOv2"

        sub = tmp_path / tag
        outs = write_alignment_outputs(
            res,
            recs,
            sub / "out",
            blocks_tsv=sub / "b.tsv",
            blocks_bed=sub / "b.bed",
            manifest=sub / "m.json",
        )
        val_ok = None
        for kw in (
            {"manifest_path": outs["manifest"]},
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
        ):
            val_ok = validate_alignment(
                outs["fasta"],
                raw_path=fa,
                gff_path=gff,
                overlap_mode="primary",
                priority_genes=",".join(pgenes),
                min_codon_consistency=100.0,
                **kw,
            )
            assert val_ok["passed"] is True
            assert val_ok["overall_consistency_pct"] == 100.0

        assert val_ok is not None
        ov_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("OVERLAP_AccOv1_AccOv2_"))
        fs_col = int(ov_pb["aln_start"]) + 4
        aln_by_id = {r.id: r.seq for r in res.records}
        raw_fs_idx = len(aln_by_id["car2"][:fs_col].replace("-", ""))
        bad_car2_aln = aln_by_id["car2"][:fs_col] + "-" + aln_by_id["car2"][fs_col + 1 :]
        bad_fa = sub / "bad_aln.fa"
        write_fasta(
            [ViralRecord(rid, seq=(bad_car2_aln if rid == "car2" else s)) for rid, s in aln_by_id.items()],
            bad_fa,
        )
        bad_car2 = ViralRecord(
            "car2",
            seq=car2.seq[:raw_fs_idx] + car2.seq[raw_fs_idx + 1 :],
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + 174 - 1, 1, {"gene": ["AccOv1"]}),
                FeatureSpan("CDS", c1_e + 76, c1_e + 211 - 1, 1, {"gene": ["AccOv2"]}),
                FeatureSpan("CDS", c1_e + 211 - 1, c1_e + 211 - 1 + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        bad_raw = sub / "bad_raw.fa"
        bad_gff = sub / "bad.gff"
        write_fasta([ref, car1, bad_car2], bad_raw)
        write_gff3([ref, car1, bad_car2], bad_gff)
        for kw in (
            {"manifest_path": outs["manifest"]},
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
        ):
            val_bad = validate_alignment(
                bad_fa,
                raw_path=bad_raw,
                gff_path=bad_gff,
                overlap_mode="primary",
                priority_genes=",".join(pgenes),
                min_codon_consistency=100.0,
                **kw,
            )
            assert val_bad["lossless_ok"] is True
            assert val_bad["passed"] is False
            assert val_bad["overall_consistency_pct"] < 100.0


def test_union_zero_width_contained_overlap_part_names_and_validate(tmp_path: Path) -> None:
    """
    Contained 0-width (ref_absent) accessory ORF (AccOv2 wholly inside AccOv1) at abutting
    Core1/Core2 must emit unique _part1 / _part2 sub-blocks, keep all sub-blocks INTACT,
    pass 100% validation across --manifest, --blocks-tsv, --blocks-bed, and fail on a 1-nt
    frameshift inside OVERLAP_AccOv1_AccOv2.
    """
    rng = random.Random(7015)
    u5, u3 = _dna(rng, 30), _dna(rng, 30)
    c1, c2 = _make_orf(rng, 40), _make_orf(rng, 40)
    # 180-nt AccOv1 [0, 180) (frame 0), 90-nt AccOv2 [46, 136) (+1 frame)
    cont_locus = (
        "ATG"
        + ("GCC" * 14)
        + "GATGGC"
        + ("GCC" * 27)
        + "CTAAGC"
        + ("GCC" * 13)
        + "TAA"
    )
    assert len(cont_locus) == 180
    assert cont_locus[0:3] == "ATG" and cont_locus[177:180] == "TAA"
    assert cont_locus[46:49] == "ATG" and cont_locus[133:136] == "TAA"
    assert "*" not in translate_dna(cont_locus)[:-1]
    assert "*" not in translate_dna(cont_locus[46:136])[:-1]

    c1_s = len(u5)
    c1_e = c1_s + len(c1)
    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    car1_seq = u5 + _mutate_synonymous(rng, c1) + cont_locus + _mutate_synonymous(rng, c2) + u3
    car2_seq = u5 + _mutate_synonymous(rng, c1) + cont_locus + _mutate_synonymous(rng, c2) + u3
    car_feats = [
        FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
        FeatureSpan("CDS", c1_e, c1_e + 180, 1, {"gene": ["AccOv1"]}),
        FeatureSpan("CDS", c1_e + 46, c1_e + 136, 1, {"gene": ["AccOv2"]}),
        FeatureSpan("CDS", c1_e + 180, c1_e + 180 + len(c2), 1, {"gene": ["Core2"]}),
    ]
    car1 = ViralRecord("car1", seq=car1_seq, features=list(car_feats))
    car2 = ViralRecord("car2", seq=car2_seq, features=list(car_feats))
    recs = [ref, car1, car2]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["AccOv2"],
        mafft_bin=_mafft_bin(),
    )
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    bnames = [b.name for b in res.blocks]
    assert any(n.startswith("CDS_AccOv1_part1_") for n in bnames), bnames
    assert any(n.startswith("CDS_AccOv1_part2_") for n in bnames), bnames
    assert any(n.startswith("OVERLAP_AccOv1_AccOv2_") for n in bnames), bnames

    for pfx in ("CDS_AccOv1_part1_", "OVERLAP_AccOv1_AccOv2_", "CDS_AccOv1_part2_"):
        qcs = {q["record_id"]: q for q in res.qc_records if q["block_name"].startswith(pfx)}
        assert qcs["ref"]["classification"] == "ABSENT"
        assert qcs["car1"]["classification"] == "INTACT"
        assert qcs["car2"]["classification"] == "INTACT"

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        manifest=tmp_path / "m.json",
    )
    val_ok = None
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            priority_genes="AccOv2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True
        assert val_ok["overall_consistency_pct"] == 100.0

    assert val_ok is not None
    ov_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("OVERLAP_AccOv1_AccOv2_"))
    fs_col = int(ov_pb["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["car2"][:fs_col].replace("-", ""))
    bad_car2_aln = aln_by_id["car2"][:fs_col] + "-" + aln_by_id["car2"][fs_col + 1 :]
    bad_fa = tmp_path / "bad_aln.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_car2_aln if rid == "car2" else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    bad_car2 = ViralRecord(
        "car2",
        seq=car2.seq[:raw_fs_idx] + car2.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 180 - 1, 1, {"gene": ["AccOv1"]}),
            FeatureSpan("CDS", c1_e + 46, c1_e + 136 - 1, 1, {"gene": ["AccOv2"]}),
            FeatureSpan("CDS", c1_e + 180 - 1, c1_e + 180 - 1 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    bad_raw = tmp_path / "bad_raw.fa"
    bad_gff = tmp_path / "bad.gff"
    write_fasta([ref, car1, bad_car2], bad_raw)
    write_gff3([ref, car1, bad_car2], bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            priority_genes="AccOv2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


def test_union_zero_width_mixed_carriers_and_unannotated_validate(tmp_path: Path) -> None:
    """
    Mixed-carrier 0-width (ref_absent) overlap:
      - ref: Core1 + Core2 (lacks AccOv1 & AccOv2)
      - car1_both: Core1 + AccOv1 + AccOv2 + Core2
      - car2_acc2_only: Core1 + 10-nt IGR + AccOv2 + Core2 (lacks AccOv1)
      - car3_acc1_only: Core1 + AccOv1 + Core2 (lacks AccOv2 -> DEGRADED in OVERLAP)
      - unann_both: unannotated carrying ov_locus (whole-cluster lifted AccOv1 + AccOv2)
      - unann_absent: unannotated lacking ov_locus
    Must preserve 100% lossless invariant, isolate car3_acc1_only as DEGRADED in OVERLAP,
    keep car2_acc2_only INTACT in OVERLAP & CDS_AccOv2, pass 100% validation across
    --manifest, --blocks-tsv, --blocks-bed, and fail on a 1-nt frameshift in car2_acc2_only.
    """
    rng = random.Random(7016)
    u5, u3 = _dna(rng, 30), _dna(rng, 30)
    c1, c2 = _make_orf(rng, 40), _make_orf(rng, 40)
    ov_locus = (
        "ATG"
        + ("GCTGCC" * 12)
        + "GATG"
        + ("GCC" * 30)
        + "GCTAA"
        + "A"
        + ("GCC" * 11)
        + "TAA"
    )
    assert len(ov_locus) == 211
    acc2_seq = ov_locus[76:211]
    igr_10 = "ACGTACGTAC"

    c1_s = len(u5)
    c1_e = c1_s + len(c1)

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    car1_both = ViralRecord(
        "car1_both",
        seq=u5 + _mutate_synonymous(rng, c1) + ov_locus + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 174, 1, {"gene": ["AccOv1"]}),
            FeatureSpan("CDS", c1_e + 76, c1_e + 211, 1, {"gene": ["AccOv2"]}),
            FeatureSpan("CDS", c1_e + 211, c1_e + 211 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    car2_acc2_only = ViralRecord(
        "car2_acc2_only",
        seq=u5 + _mutate_synonymous(rng, c1) + igr_10 + acc2_seq + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e + len(igr_10), c1_e + len(igr_10) + len(acc2_seq), 1, {"gene": ["AccOv2"]}),
            FeatureSpan("CDS", c1_e + len(igr_10) + len(acc2_seq), c1_e + len(igr_10) + len(acc2_seq) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    acc1_only = ov_locus[:174]
    car3_acc1_only = ViralRecord(
        "car3_acc1_only",
        seq=u5 + _mutate_synonymous(rng, c1) + acc1_only + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 174, 1, {"gene": ["AccOv1"]}),
            FeatureSpan("CDS", c1_e + 174, c1_e + 174 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    unann_both = ViralRecord(
        "unann_both",
        seq=u5 + _mutate_synonymous(rng, c1) + ov_locus + _mutate_synonymous(rng, c2) + u3,
        features=[],
    )
    unann_absent = ViralRecord(
        "unann_absent",
        seq=u5 + _mutate_synonymous(rng, c1) + _mutate_synonymous(rng, c2) + u3,
        features=[],
    )
    recs = [ref, car1_both, car2_acc2_only, car3_acc1_only, unann_both, unann_absent]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["AccOv2"],
        mafft_bin=_mafft_bin(),
    )
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    q_acc1 = {q["record_id"]: q["classification"] for q in res.qc_records if q["block_name"].startswith("CDS_AccOv1_")}
    q_ov = {q["record_id"]: q["classification"] for q in res.qc_records if q["block_name"].startswith("OVERLAP_AccOv1_AccOv2_")}
    q_acc2 = {q["record_id"]: q["classification"] for q in res.qc_records if q["block_name"].startswith("CDS_AccOv2_")}

    assert q_acc1["car1_both"] == "INTACT"
    assert q_acc1["car3_acc1_only"] == "INTACT"
    assert q_acc1["unann_both"] == "INTACT"
    assert q_acc1["ref"] == "ABSENT"
    assert q_acc1["car2_acc2_only"] == "ABSENT"
    assert q_acc1["unann_absent"] == "ABSENT"

    assert q_ov["car1_both"] == "INTACT"
    assert q_ov["car2_acc2_only"] == "INTACT"
    assert q_ov["unann_both"] == "INTACT"
    assert q_ov["car3_acc1_only"] == "DEGRADED"
    assert q_ov["ref"] == "ABSENT"
    assert q_ov["unann_absent"] == "ABSENT"

    assert q_acc2["car1_both"] == "INTACT"
    assert q_acc2["car2_acc2_only"] == "INTACT"
    assert q_acc2["unann_both"] == "INTACT"
    assert q_acc2["car3_acc1_only"] == "ABSENT"
    assert q_acc2["ref"] == "ABSENT"
    assert q_acc2["unann_absent"] == "ABSENT"

    # Whole-cluster feature lifting on unann_both: one AccOv1 and one AccOv2 FeatureSpan
    unann_aln = next(r for r in res.records if r.id == "unann_both")
    unann_genes = [f.gene_name for f in unann_aln.get_cds_features()]
    assert unann_genes.count("AccOv1") == 1, unann_genes
    assert unann_genes.count("AccOv2") == 1, unann_genes

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        manifest=tmp_path / "m.json",
    )
    val_ok = None
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            priority_genes="AccOv2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True
        assert val_ok["overall_consistency_pct"] == 100.0

    assert val_ok is not None
    ov_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("OVERLAP_AccOv1_AccOv2_"))
    fs_col = int(ov_pb["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["car2_acc2_only"][:fs_col].replace("-", ""))
    bad_car2_aln = (
        aln_by_id["car2_acc2_only"][:fs_col] + "-" + aln_by_id["car2_acc2_only"][fs_col + 1 :]
    )
    bad_fa = tmp_path / "bad_aln.fa"
    write_fasta(
        [
            ViralRecord(rid, seq=(bad_car2_aln if rid == "car2_acc2_only" else s))
            for rid, s in aln_by_id.items()
        ],
        bad_fa,
    )
    bad_car2 = ViralRecord(
        "car2_acc2_only",
        seq=car2_acc2_only.seq[:raw_fs_idx] + car2_acc2_only.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan(
                "CDS",
                c1_e + len(igr_10),
                c1_e + len(igr_10) + len(acc2_seq) - 1,
                1,
                {"gene": ["AccOv2"]},
            ),
            FeatureSpan(
                "CDS",
                c1_e + len(igr_10) + len(acc2_seq) - 1,
                c1_e + len(igr_10) + len(acc2_seq) - 1 + len(c2),
                1,
                {"gene": ["Core2"]},
            ),
        ],
    )
    bad_raw_recs = [ref, car1_both, bad_car2, car3_acc1_only, unann_both, unann_absent]
    bad_raw = tmp_path / "bad_raw.fa"
    bad_gff = tmp_path / "bad.gff"
    write_fasta(bad_raw_recs, bad_raw)
    write_gff3(bad_raw_recs, bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            priority_genes="AccOv2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


def test_wpdv_per_gene_envelope_protein_and_px236815_degraded(tmp_path: Path) -> None:
    """
    Regression for WPDV PX236815 & per_gene/envelope_protein.fasta:
      - Under MN508192 ref union --overlap-mode primary --priority-genes E, PX236815 must be
        classified DEGRADED in OVERLAP_GP2_envelope protein_* (not PREMATURE_STOP).
      - Across mn_u_priE, nc_u_priE, mn_u_priNone, and mn_u_nuc, per_gene/envelope_protein.fasta
        must retain only the 2 true E carriers (NC_026811, JN116253) and gap all 9/9 non-carriers
        (including PX236815), while GP2/glycoprotein_2 retains all 11/11 sequences.
    """
    wpdv_path = Path(__file__).resolve().parents[1] / "examples" / "public" / "WPDV.gb"
    records = parse_genbank(wpdv_path)

    configs = [
        ("mn_u_priE", "MN508192", "primary", ["E"]),
        ("nc_u_priE", "NC_026811", "primary", ["E"]),
        ("mn_u_priNone", "MN508192", "primary", []),
        ("mn_u_nuc", "MN508192", "nucleotide", []),
    ]
    for tag, ref_id, om, pg in configs:
        ref_rec = next(r for r in records if r.id == ref_id)
        res = align_genomes(
            records,
            reference=ref_rec,
            block_mode="union",
            overlap_mode=om,
            priority_genes=pg,
            mafft_bin=_mafft_bin(),
        )
        if tag == "mn_u_priE":
            px_q = [
                q
                for q in res.qc_records
                if q["record_id"] == "PX236815" and "envelope" in q["block_name"]
            ]
            assert len(px_q) == 1
            assert px_q[0]["classification"] == "DEGRADED", px_q[0]

        sub = tmp_path / tag
        write_alignment_outputs(
            res,
            records,
            sub / "out",
            per_gene_dir=sub / "pg",
        )
        env_map = _read_raw_fasta_map(sub / "pg" / "envelope_protein.fasta")
        nongap = [rid for rid, s in env_map.items() if s.replace("-", "")]
        allgap = [rid for rid, s in env_map.items() if not s.replace("-", "")]
        assert set(nongap) == {"NC_026811", "JN116253"}, f"{tag}: {nongap}"
        assert len(allgap) == 9 and "PX236815" in allgap, f"{tag}: {allgap}"

        gp2_p = sub / "pg" / ("glycoprotein_2.fasta" if ref_id == "NC_026811" else "GP2.fasta")
        gp2_map = _read_raw_fasta_map(gp2_p)
        assert sum(1 for s in gp2_map.values() if s.replace("-", "")) == 11


def test_union_cds_overlap_opposite_strand_bed_excluded_with_distant_same_strand_core2(
    tmp_path: Path,
) -> None:
    """
    Regression for validator.py:798-800:
    Under --blocks-bed-only validation, when ref_no_acc carries BOTH an overlapping
    opposite-strand Core1_synonym (-1) AND a distant same-strand Core2 (+1), filtering
    cds_list by non_gap_set overlap BEFORE same_strand ensures ref_no_acc is recorded in
    excluded_records['ref_no_acc'] == 'DEGRADED'.
    """
    rng = random.Random(7017)
    u5, ig, u3 = _dna(rng, 30), _dna(rng, 30), _dna(rng, 30)
    safe_no_stop = ("GCT", "GCC", "CCA", "CCT", "GGA", "GGC")
    core_mid = "".join(rng.choice(safe_no_stop) for _ in range(19))
    ov_body = "ATG" + "".join(rng.choice(safe_no_stop) for _ in range(28)) + "CAT"
    acc_tail = "".join(rng.choice(safe_no_stop) for _ in range(9)) + "TAA"
    core2 = _make_orf(rng, 30)
    full_seq = u5 + "TTA" + core_mid + ov_body + acc_tail + ig + core2 + u3
    c2_s = len(u5) + 3 + len(core_mid) + len(ov_body) + len(acc_tail) + len(ig)
    c2_e = c2_s + len(core2)

    ref = ViralRecord(
        "ref_no_acc",
        seq=full_seq,
        features=[
            FeatureSpan("CDS", 30, 180, -1, {"gene": ["Core1_synonym"]}),
            FeatureSpan("CDS", c2_s, c2_e, 1, {"gene": ["Core2"]}),
        ],
    )
    car1 = ViralRecord(
        "carrier_1",
        seq=full_seq,
        features=[
            FeatureSpan("CDS", 30, 180, -1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 90, 210, 1, {"gene": ["AccOverlap"]}),
            FeatureSpan("CDS", c2_s, c2_e, 1, {"gene": ["Core2"]}),
        ],
    )
    car2 = ViralRecord(
        "carrier_2",
        seq=full_seq,
        features=[
            FeatureSpan("CDS", 30, 180, -1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 90, 210, 1, {"gene": ["AccOverlap"]}),
            FeatureSpan("CDS", c2_s, c2_e, 1, {"gene": ["Core2"]}),
        ],
    )
    recs = [ref, car1, car2]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["AccOverlap"],
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(res, recs, tmp_path / "out", blocks_bed=tmp_path / "b.bed")
    val_ok = validate_alignment(
        outs["fasta"],
        raw_path=fa,
        gff_path=gff,
        blocks_bed_path=outs["blocks_bed"],
        overlap_mode="primary",
        priority_genes="AccOverlap",
        min_codon_consistency=100.0,
    )
    assert val_ok["passed"] is True
    assert val_ok["overall_consistency_pct"] == 100.0
    ov_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("OVERLAP_"))
    assert ov_pb["excluded_records"].get("ref_no_acc") == "DEGRADED"


def _make_4gene_chain_locus(rng: random.Random) -> tuple[str, dict[str, tuple[int, int]]]:
    """
    Build a distinct non-repetitive 268-nt 4-gene overlapping locus (OrfA, OrfB, OrfC, OrfD)
    using all 4 nucleotides (A/C/G/T) where adjacent ORFs overlap in distinct reading frames
    (0 vs 1) with zero internal stops.
    """
    sense_codons = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if a + b + c not in _STOP_CODONS
    ]

    def _sense(n_codons: int) -> str:
        return "".join(rng.choice(sense_codons) for _ in range(n_codons))

    def _ov_segment(prefix_nt: str, tail_nt: str, n_mid_codons: int, tail_frame_shift: int) -> str:
        # tail_frame_shift = 2 for OrfB/OrfD starting 1 nt into a frame-0 codon,
        # or 1 for OrfC starting 2 nt into a frame-1 codon.
        while True:
            mid = _sense(n_mid_codons)
            seg = prefix_nt + "ATG" + mid + tail_nt + "TAA"
            # Check frame of outer gene (starts at 0 of seg[:-3]) and inner gene (starts at len(prefix_nt))
            inner_s = len(prefix_nt)
            inner_sub = seg[inner_s : len(seg) - ((len(seg) - inner_s) % 3)]
            outer_ok = "*" not in translate_dna(seg[:-3])
            inner_ok = "*" not in translate_dna(inner_sub)
            # Check junction across seg[-3:] ("TAA") + next_base in inner frame
            junc_ok = True
            if tail_frame_shift == 2:
                # inner frame sees seg[-4:-1] (xxT) and seg[-1:] ("A") + ... -> need seg[-4] not in ('T',) or safe
                if seg[-4:-2] in ("TA", "TG"):
                    junc_ok = False
            else:
                # tail_frame_shift == 1: inner frame sees seg[-4:-1] ("xTA") and seg[-1:] ("A") + ...
                if seg[-4:-2] == "TT" or seg[-3:] == "TAA":
                    # seg[-4:-1] = seg[-4] + "TA"; stop iff seg[-4] == "T" -> never in sense? check explicitly
                    pass
            if outer_ok and inner_ok and junc_ok:
                # Verify inner frame around TAA + dummy "GCC" tail
                chk = seg[inner_s:] + "GCC"
                chk = chk[: len(chk) - (len(chk) % 3)]
                if "*" not in translate_dna(chk):
                    return seg

    a_head = "ATG" + _sense(15)                           # 48 nt: [0, 48)
    ab_ov = _ov_segment("G", "GG", 10, 2)                 # 39 nt: [48, 87); OrfB starts at 49
    b_mid = "C" + _sense(10)                              # 31 nt: [87, 118)
    bc_ov = _ov_segment("GG", "G", 10, 1)                 # 39 nt: [118, 157); OrfC starts at 120, OrfB ends 157
    c_mid = "GC" + _sense(10)                             # 32 nt: [157, 189)
    cd_ov = _ov_segment("G", "GG", 10, 2)                 # 39 nt: [189, 228); OrfD starts at 190, OrfC ends 228
    d_tail = "C" + _sense(12) + "TAA"                     # 40 nt: [228, 268); OrfD ends 268
    locus = a_head + ab_ov + b_mid + bc_ov + c_mid + cd_ov + d_tail
    assert len(locus) == 268
    coords = {
        "OrfA": (0, 87),
        "OrfB": (49, 157),
        "OrfC": (120, 228),
        "OrfD": (190, 268),
    }
    for name, (s, e) in coords.items():
        sub = locus[s:e]
        assert len(sub) % 3 == 0, name
        assert sub[:3] == "ATG" and sub[-3:] == "TAA", name
        assert "*" not in translate_dna(sub[:-3]), name
    return locus, coords


def test_union_zero_width_4gene_bridged_chain_annotated_and_validate(tmp_path: Path) -> None:
    """
    Regression for bridged timeline tl_seq splicing (partitioner.py:2211-2300):
    Annotated-only 4-gene bridged chain:
      - ref: Core1 + Core2 (lacks OrfA..OrfD)
      - car1: OrfA + OrfB (comp_rep_rid; lacks OrfC & OrfD)
      - car2: OrfB + OrfC
      - car3: OrfC (+3-nt codon insertion) + OrfD
    Asserts all carriers are INTACT across all bridged sub-blocks, lossless invariant holds,
    validate_alignment(..., min_codon_consistency=100.0) passes across --manifest,
    --blocks-tsv, and --blocks-bed, and a 1-nt frameshift in car3 fails all three.
    """
    rng = random.Random(7021)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    locus, lcoords = _make_4gene_chain_locus(rng)
    c1_s = len(u5)
    c1_e = c1_s + len(c1)

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    ab_seq = locus[lcoords["OrfA"][0] : lcoords["OrfB"][1]]  # [0, 157)
    car1 = ViralRecord(
        "car1",
        seq=u5 + _mutate_synonymous(rng, c1) + ab_seq + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 87, 1, {"gene": ["OrfA"]}),
            FeatureSpan("CDS", c1_e + 49, c1_e + 157, 1, {"gene": ["OrfB"]}),
            FeatureSpan("CDS", c1_e + len(ab_seq), c1_e + len(ab_seq) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    bc_s = lcoords["OrfB"][0]
    bc_seq = locus[bc_s : lcoords["OrfC"][1]]  # [49, 228)
    car2 = ViralRecord(
        "car2",
        seq=u5 + _mutate_synonymous(rng, c1) + bc_seq + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 108, 1, {"gene": ["OrfB"]}),
            FeatureSpan("CDS", c1_e + (120 - bc_s), c1_e + (228 - bc_s), 1, {"gene": ["OrfC"]}),
            FeatureSpan("CDS", c1_e + len(bc_seq), c1_e + len(bc_seq) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    # car3 carries OrfC (with 3-nt codon insertion in c_mid at offset 189) + OrfD
    cd_s = lcoords["OrfC"][0]
    ins_off = 189
    cd_seq = locus[cd_s:ins_off] + "AAG" + locus[ins_off : lcoords["OrfD"][1]]
    car3_c_len = (228 - cd_s) + 3
    car3_d_s = (190 - cd_s) + 3
    car3_d_e = (268 - cd_s) + 3
    car3 = ViralRecord(
        "car3",
        seq=u5 + _mutate_synonymous(rng, c1) + cd_seq + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + car3_c_len, 1, {"gene": ["OrfC"]}),
            FeatureSpan("CDS", c1_e + car3_d_s, c1_e + car3_d_e, 1, {"gene": ["OrfD"]}),
            FeatureSpan("CDS", c1_e + len(cd_seq), c1_e + len(cd_seq) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    recs = [ref, car1, car2, car3]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        mafft_bin=_mafft_bin(),
    )
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    # Every carrier must be INTACT in the bridged sub-blocks it carries
    bnames_all = [b.name for b in res.blocks]
    for pfxs, carriers in (
        (("CDS_OrfA_",), ("car1",)),
        (("OVERLAP_OrfA_OrfB_", "OVERLAP_OrfB_OrfA_"), ("car1", "car2")),
        (("CDS_OrfB_",), ("car1", "car2")),
        (("OVERLAP_OrfB_OrfC_", "OVERLAP_OrfC_OrfB_"), ("car2", "car3")),
        (("CDS_OrfC_",), ("car2", "car3")),
        (("OVERLAP_OrfC_OrfD_", "OVERLAP_OrfD_OrfC_"), ("car3",)),
        (("CDS_OrfD_",), ("car3",)),
    ):
        qcs = {
            q["record_id"]: q["classification"]
            for q in res.qc_records
            if any(q["block_name"].startswith(p) for p in pfxs)
        }
        assert qcs, f"Missing block {pfxs} in {bnames_all}"
        for rid_c in carriers:
            assert qcs[rid_c] == "INTACT", f"{pfxs} {rid_c}: {qcs}"
        assert qcs["ref"] == "ABSENT", f"{pfxs} ref: {qcs}"

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        manifest=tmp_path / "m.json",
    )
    val_ok = None
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True, kw
        assert val_ok["overall_consistency_pct"] == 100.0, kw
        orfc_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("CDS_OrfC_"))
        assert "car3" not in orfc_pb["excluded_records"], orfc_pb

    # 1-nt frameshift negative control inside car3's CDS_OrfC
    assert val_ok is not None
    orfc_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("CDS_OrfC_"))
    fs_col = int(orfc_pb["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["car3"][:fs_col].replace("-", ""))
    bad_car3_aln = aln_by_id["car3"][:fs_col] + "-" + aln_by_id["car3"][fs_col + 1 :]
    bad_fa = tmp_path / "bad_aln.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_car3_aln if rid == "car3" else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    bad_car3 = ViralRecord(
        "car3",
        seq=car3.seq[:raw_fs_idx] + car3.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + car3_c_len - 1, 1, {"gene": ["OrfC"]}),
            FeatureSpan("CDS", c1_e + car3_d_s - 1, c1_e + car3_d_e - 1, 1, {"gene": ["OrfD"]}),
            FeatureSpan("CDS", c1_e + len(cd_seq) - 1, c1_e + len(cd_seq) - 1 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    bad_raw = tmp_path / "bad_raw.fa"
    bad_gff = tmp_path / "bad.gff"
    write_fasta([ref, car1, car2, bad_car3], bad_raw)
    write_gff3([ref, car1, car2, bad_car3], bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


@pytest.mark.parametrize("direction", ["right", "left", "bidirectional"])
def test_union_zero_width_bridged_chain_with_unannotated_records(
    tmp_path: Path, direction: str
) -> None:
    """
    Regression for right-bridged, left-bridged, and bidirectional bridged 0-width chains
    with unannotated carriers (partitioner.py:2211-2300 & Step 5 Case C:3020-3115):
      - right: car1(A+B), car2(B+C), car3(B+C+3nt), unann_bc(B+C)
      - left:  car1(B+C), car2(A+B), unann_ab(A+B)
      - bidirectional: car1(B+C), car2(A+B), car3(C+D), unann_abcd(A+B+C+D)
    Asserts unannotated carriers resolve bridged ORFs & Core1/Core2 cleanly (INTACT, exact
    Core1/Core2 nucleotide lengths, lossless), pass 100% validation across --manifest,
    --blocks-tsv, and --blocks-bed, and fail on a 1-nt frameshift negative control.
    """
    rng = random.Random(7022 + (0 if direction == "right" else 1 if direction == "left" else 2))
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    locus, lcoords = _make_4gene_chain_locus(rng)
    c1_s = len(u5)
    c1_e = c1_s + len(c1)

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    ab_seq = locus[lcoords["OrfA"][0] : lcoords["OrfB"][1]]
    bc_s = lcoords["OrfB"][0]
    bc_seq = locus[bc_s : lcoords["OrfC"][1]]
    cd_s = lcoords["OrfC"][0]
    cd_seq = locus[cd_s : lcoords["OrfD"][1]]

    def _car_ab(rid: str) -> ViralRecord:
        return ViralRecord(
            rid,
            seq=u5 + _mutate_synonymous(rng, c1) + ab_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + 87, 1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + 49, c1_e + 157, 1, {"gene": ["OrfB"]}),
                FeatureSpan("CDS", c1_e + len(ab_seq), c1_e + len(ab_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )

    def _car_bc(rid: str, ins_c: bool = False) -> ViralRecord:
        seq_mid = bc_seq[: (189 - bc_s)] + "AAG" + bc_seq[(189 - bc_s) :] if ins_c else bc_seq
        c_end_rel = (228 - bc_s) + (3 if ins_c else 0)
        return ViralRecord(
            rid,
            seq=u5 + _mutate_synonymous(rng, c1) + seq_mid + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + 108, 1, {"gene": ["OrfB"]}),
                FeatureSpan("CDS", c1_e + (120 - bc_s), c1_e + c_end_rel, 1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(seq_mid), c1_e + len(seq_mid) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )

    def _car_cd(rid: str) -> ViralRecord:
        return ViralRecord(
            rid,
            seq=u5 + _mutate_synonymous(rng, c1) + cd_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + 108, 1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + (190 - cd_s), c1_e + (268 - cd_s), 1, {"gene": ["OrfD"]}),
                FeatureSpan("CDS", c1_e + len(cd_seq), c1_e + len(cd_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )

    if direction == "right":
        unann_id = "unann_bc"
        unann = ViralRecord(
            unann_id,
            seq=u5 + _mutate_synonymous(rng, c1) + bc_seq + _mutate_synonymous(rng, c2) + u3,
            features=[],
        )
        recs = [ref, _car_ab("car1"), _car_bc("car2"), _car_bc("car3", ins_c=True), unann]
        pri = ["OrfB", "OrfC"]
        fs_target = "car2"
        fs_gene_len_idx = 2  # OrfC
    elif direction == "left":
        unann_id = "unann_ab"
        unann = ViralRecord(
            unann_id,
            seq=u5 + _mutate_synonymous(rng, c1) + ab_seq + _mutate_synonymous(rng, c2) + u3,
            features=[],
        )
        recs = [ref, _car_bc("car1"), _car_ab("car2"), unann]
        pri = ["OrfA", "OrfB"]
        fs_target = "car2"
        fs_gene_len_idx = 1  # OrfA
    else:
        unann_id = "unann_abcd"
        unann = ViralRecord(
            unann_id,
            seq=u5 + _mutate_synonymous(rng, c1) + locus + _mutate_synonymous(rng, c2) + u3,
            features=[],
        )
        recs = [ref, _car_bc("car1"), _car_ab("car2"), _car_cd("car3"), unann]
        pri = ["OrfA", "OrfB", "OrfC", "OrfD"]
        fs_target = "car3"
        fs_gene_len_idx = 2  # OrfD

    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=pri,
        mafft_bin=_mafft_bin(),
    )
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    core1_blk = next(b for b in res.blocks if b.name.startswith("CDS_Core1_"))
    core2_blk = next(b for b in res.blocks if b.name.startswith("CDS_Core2_"))
    assert len(core1_blk.aligned_seqs[unann_id].replace("-", "")) == len(c1)
    assert len(core2_blk.aligned_seqs[unann_id].replace("-", "")) == len(c2)

    qc_unann = {q["block_name"]: q["classification"] for q in res.qc_records if q["record_id"] == unann_id}
    assert qc_unann[core1_blk.name] == "INTACT"
    assert qc_unann[core2_blk.name] == "INTACT"
    if direction == "right":
        orfc_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfC_"))
        assert qc_unann[orfc_blk.name] == "INTACT"
        assert len(orfc_blk.aligned_seqs[unann_id].replace("-", "")) == 228 - 157
        fs_blk_pfx = "CDS_OrfC_"
    elif direction == "left":
        orfa_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfA_"))
        assert qc_unann[orfa_blk.name] == "INTACT"
        assert len(orfa_blk.aligned_seqs[unann_id].replace("-", "")) == 49
        fs_blk_pfx = "CDS_OrfA_"
    else:
        orfa_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfA_"))
        orfd_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfD_"))
        assert qc_unann[orfa_blk.name] == "INTACT"
        assert qc_unann[orfd_blk.name] == "INTACT"
        assert len(orfa_blk.aligned_seqs[unann_id].replace("-", "")) == 49
        assert len(orfd_blk.aligned_seqs[unann_id].replace("-", "")) == 268 - 228
        fs_blk_pfx = "CDS_OrfD_"

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        manifest=tmp_path / "m.json",
    )
    val_ok = None
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            priority_genes=",".join(pri),
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True, kw
        assert val_ok["overall_consistency_pct"] == 100.0, kw

    # 1-nt frameshift negative control on annotated carrier in bridged tail block
    assert val_ok is not None
    fs_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith(fs_blk_pfx))
    fs_col = int(fs_pb["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id[fs_target][:fs_col].replace("-", ""))
    bad_aln = aln_by_id[fs_target][:fs_col] + "-" + aln_by_id[fs_target][fs_col + 1 :]
    bad_fa = tmp_path / "bad_aln.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_aln if rid == fs_target else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    orig_target = next(r for r in recs if r.id == fs_target)
    bad_feats = []
    for f_idx, f in enumerate(orig_target.features):
        if f_idx < fs_gene_len_idx:
            bad_feats.append(f)
        elif f_idx == fs_gene_len_idx:
            bad_feats.append(FeatureSpan(f.feature_type, f.start, f.end - 1, f.strand, f.qualifiers))
        else:
            bad_feats.append(FeatureSpan(f.feature_type, f.start - 1, f.end - 1, f.strand, f.qualifiers))
    bad_target = ViralRecord(
        fs_target,
        seq=orig_target.seq[:raw_fs_idx] + orig_target.seq[raw_fs_idx + 1 :],
        features=bad_feats,
    )
    bad_recs = [bad_target if r.id == fs_target else r for r in recs]
    bad_raw = tmp_path / "bad_raw.fa"
    bad_gff = tmp_path / "bad.gff"
    write_fasta(bad_recs, bad_raw)
    write_gff3(bad_recs, bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            priority_genes=",".join(pri),
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


def test_union_zero_width_trailing_and_leading_igr_abutting_cores_and_stop_ambiguity(
    tmp_path: Path,
) -> None:
    """
    Regression for Challenger 2 Bugs 1 & 2 (partitioner.py Step 4c spacer wrapping,
    Step 5 _map_ref_span_end/_map_ref_span_start, and union_absent_blocks collapse):
      - ref has abutting Core1 + Core2 (ref_end == ref_start == 130).
      - car_ann_igr20 (annotated) & unann_igr15_stop / unann_igr20 (unannotated) have
        intact OrfB followed by genuine 15/20-nt IGR before Core2 (lacking OrfC).
      - car_ann_lead_igr20 (annotated) & unann_lead_igr20 (unannotated) have genuine
        20-nt leading IGR between Core1 and OrfB (lacking OrfA).
      - Also verifies GGTAA stop-codon ambiguity before Core2 with NO genuine IGR
        still preserves Core2=105 INTACT and OVERLAP_OrfB_OrfC=37 INTACT, and checks
        100% validation across --manifest, --blocks-tsv, --blocks-bed + 1-nt frameshift
        negative control.
    """
    rng = random.Random(7022)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    locus, lcoords = _make_4gene_chain_locus(rng)
    c1_s = len(u5)
    c1_e = c1_s + len(c1)

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    ab_seq = locus[lcoords["OrfA"][0] : lcoords["OrfB"][1]]
    bc_s = lcoords["OrfB"][0]
    bc_seq = locus[bc_s : lcoords["OrfC"][1]]
    igr20 = "CCCGATACGTACGTAGCATG"
    igr15_stop = "TAACGATACGTACGT"

    car1 = ViralRecord(
        "car1",
        seq=u5 + _mutate_synonymous(rng, c1) + bc_seq + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 108, 1, {"gene": ["OrfB"]}),
            FeatureSpan("CDS", c1_e + (120 - bc_s), c1_e + (228 - bc_s), 1, {"gene": ["OrfC"]}),
            FeatureSpan("CDS", c1_e + len(bc_seq), c1_e + len(bc_seq) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    car2 = ViralRecord(
        "car2",
        seq=u5 + _mutate_synonymous(rng, c1) + ab_seq + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 87, 1, {"gene": ["OrfA"]}),
            FeatureSpan("CDS", c1_e + 49, c1_e + 157, 1, {"gene": ["OrfB"]}),
            FeatureSpan("CDS", c1_e + len(ab_seq), c1_e + len(ab_seq) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    car_ann_igr20 = ViralRecord(
        "car_ann_igr20",
        seq=u5 + _mutate_synonymous(rng, c1) + ab_seq + igr20 + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 87, 1, {"gene": ["OrfA"]}),
            FeatureSpan("CDS", c1_e + 49, c1_e + 157, 1, {"gene": ["OrfB"]}),
            FeatureSpan(
                "CDS",
                c1_e + len(ab_seq) + len(igr20),
                c1_e + len(ab_seq) + len(igr20) + len(c2),
                1,
                {"gene": ["Core2"]},
            ),
        ],
    )
    unann_igr20 = ViralRecord(
        "unann_igr20",
        seq=u5 + _mutate_synonymous(rng, c1) + ab_seq + igr20 + _mutate_synonymous(rng, c2) + u3,
        features=[],
    )
    unann_igr15_stop = ViralRecord(
        "unann_igr15_stop",
        seq=u5 + _mutate_synonymous(rng, c1) + ab_seq + igr15_stop + _mutate_synonymous(rng, c2) + u3,
        features=[],
    )
    car_ann_lead_igr20 = ViralRecord(
        "car_ann_lead_igr20",
        seq=u5 + _mutate_synonymous(rng, c1) + igr20 + bc_seq + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e + len(igr20), c1_e + len(igr20) + 108, 1, {"gene": ["OrfB"]}),
            FeatureSpan(
                "CDS",
                c1_e + len(igr20) + (120 - bc_s),
                c1_e + len(igr20) + (228 - bc_s),
                1,
                {"gene": ["OrfC"]},
            ),
            FeatureSpan(
                "CDS",
                c1_e + len(igr20) + len(bc_seq),
                c1_e + len(igr20) + len(bc_seq) + len(c2),
                1,
                {"gene": ["Core2"]},
            ),
        ],
    )
    unann_lead_igr20 = ViralRecord(
        "unann_lead_igr20",
        seq=u5 + _mutate_synonymous(rng, c1) + igr20 + bc_seq + _mutate_synonymous(rng, c2) + u3,
        features=[],
    )

    recs = [
        ref,
        car1,
        car2,
        car_ann_igr20,
        unann_igr20,
        unann_igr15_stop,
        car_ann_lead_igr20,
        unann_lead_igr20,
    ]
    fa, gff = tmp_path / "igr_in.fa", tmp_path / "igr_in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        mafft_bin=_mafft_bin(),
    )
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    core1_blk = next(b for b in res.blocks if b.name.startswith("CDS_Core1_"))
    core2_blk = next(b for b in res.blocks if b.name.startswith("CDS_Core2_"))
    orfa_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfA_"))
    orfb_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfB_"))
    orfc_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfC_"))
    ov_bc_blk = next(
        b for b in res.blocks if b.name.startswith(("OVERLAP_OrfB_OrfC_", "OVERLAP_OrfC_OrfB_"))
    )

    for rid_c in (
        "car_ann_igr20",
        "unann_igr20",
        "unann_igr15_stop",
        "car_ann_lead_igr20",
        "unann_lead_igr20",
    ):
        assert len(core1_blk.aligned_seqs[rid_c].replace("-", "")) == len(c1)
        assert len(core2_blk.aligned_seqs[rid_c].replace("-", "")) == len(c2)
        qc_r = {q["block_name"]: q["classification"] for q in res.qc_records if q["record_id"] == rid_c}
        assert qc_r[core1_blk.name] == "INTACT"
        assert qc_r[core2_blk.name] == "INTACT"
        assert qc_r[orfb_blk.name] == "INTACT"
        assert qc_r[ov_bc_blk.name] == "INTACT"
        if "lead" in rid_c:
            assert len(orfa_blk.aligned_seqs[rid_c].replace("-", "")) == 0
            assert qc_r[orfa_blk.name] == "ABSENT"
            assert qc_r[orfc_blk.name] == "INTACT"
        else:
            assert len(orfc_blk.aligned_seqs[rid_c].replace("-", "")) == 0
            assert qc_r[orfc_blk.name] == "ABSENT"
            assert qc_r[orfa_blk.name] == "INTACT"

    pre_sep = next(b for b in res.blocks if b.name == "INTERGENIC_130_130_sep_pre")
    post_sep = next(b for b in res.blocks if b.name == "INTERGENIC_130_130_sep_post")
    assert pre_sep.block_type == "NON_CODING"
    assert post_sep.block_type == "NON_CODING"
    assert pre_sep.aligned_seqs["car_ann_lead_igr20"].replace("-", "") == igr20
    assert pre_sep.aligned_seqs["unann_lead_igr20"].replace("-", "") == igr20
    assert post_sep.aligned_seqs["car_ann_igr20"].replace("-", "") == igr20
    assert post_sep.aligned_seqs["unann_igr20"].replace("-", "") == igr20
    assert post_sep.aligned_seqs["unann_igr15_stop"].replace("-", "") == igr15_stop

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "igr_out",
        blocks_tsv=tmp_path / "igr_b.tsv",
        blocks_bed=tmp_path / "igr_b.bed",
        manifest=tmp_path / "igr_m.json",
    )
    val_ok = None
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True, kw
        assert val_ok["overall_consistency_pct"] == 100.0, kw
        for pb in val_ok["per_block"]:
            assert all(v == "ABSENT" for v in pb["excluded_records"].values()), pb

    # 1-nt frameshift negative control in car_ann_igr20 Core2
    assert val_ok is not None
    c2_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("CDS_Core2_"))
    fs_col = int(c2_pb["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["car_ann_igr20"][:fs_col].replace("-", ""))
    bad_aln = aln_by_id["car_ann_igr20"][:fs_col] + "-" + aln_by_id["car_ann_igr20"][fs_col + 1 :]
    bad_fa = tmp_path / "igr_bad_aln.fa"
    write_fasta(
        [
            ViralRecord(rid, seq=(bad_aln if rid == "car_ann_igr20" else s))
            for rid, s in aln_by_id.items()
        ],
        bad_fa,
    )
    bad_feats = [
        (
            FeatureSpan(f.feature_type, f.start, f.end - 1, f.strand, f.qualifiers)
            if f.gene_name == "Core2"
            else f
        )
        for f in car_ann_igr20.features
    ]
    bad_rec = ViralRecord(
        "car_ann_igr20",
        seq=car_ann_igr20.seq[:raw_fs_idx] + car_ann_igr20.seq[raw_fs_idx + 1 :],
        features=bad_feats,
    )
    bad_recs = [bad_rec if r.id == "car_ann_igr20" else r for r in recs]
    bad_raw, bad_gff = tmp_path / "igr_bad.fa", tmp_path / "igr_bad.gff"
    write_fasta(bad_recs, bad_raw)
    write_gff3(bad_recs, bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0

    # Stop-codon ambiguity check (GGTAA at 3' end of both OrfB and OrfC, NO genuine IGR)
    locus_gg = locus[:152] + "GG" + locus[154:223] + "GG" + locus[225:]
    ab_gg = locus_gg[lcoords["OrfA"][0] : lcoords["OrfB"][1]]
    bc_gg = locus_gg[bc_s : lcoords["OrfC"][1]]
    assert ab_gg.endswith("GGTAA") and bc_gg.endswith("GGTAA")
    car1_gg = ViralRecord(
        "car1",
        seq=u5 + _mutate_synonymous(rng, c1) + bc_gg + _mutate_synonymous(rng, c2) + u3,
        features=car1.features,
    )
    car2_gg = ViralRecord(
        "car2",
        seq=u5 + _mutate_synonymous(rng, c1) + ab_gg + _mutate_synonymous(rng, c2) + u3,
        features=car2.features,
    )
    unann_gg = ViralRecord("unann_ab", seq=car2_gg.seq, features=[])
    recs_gg = [ref, car1_gg, car2_gg, unann_gg]
    res_gg = align_genomes(
        recs_gg,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        mafft_bin=_mafft_bin(),
    )
    ov_bc_gg = next(
        b for b in res_gg.blocks if b.name.startswith(("OVERLAP_OrfB_OrfC_", "OVERLAP_OrfC_OrfB_"))
    )
    c2_gg = next(b for b in res_gg.blocks if b.name.startswith("CDS_Core2_"))
    assert len(ov_bc_gg.aligned_seqs["unann_ab"].replace("-", "")) == 37
    assert len(c2_gg.aligned_seqs["unann_ab"].replace("-", "")) == len(c2)
    assert not any(b.name.startswith("INTERGENIC_130_130_sep") for b in res_gg.blocks)
    qc_gg = {q["block_name"]: q["classification"] for q in res_gg.qc_records if q["record_id"] == "unann_ab"}
    assert qc_gg[ov_bc_gg.name] == "INTACT"
    assert qc_gg[c2_gg.name] == "INTACT"


@pytest.mark.parametrize("circ_orient", [False, True])
def test_union_single_zero_width_flankless_case_c_and_igr(
    tmp_path: Path, circ_orient: bool
) -> None:
    """
    Regression for Challenger 2 Bug 3 (partitioner.py:3037-3040 flankless single 0-width
    Case C template) plus single 0-width leading/trailing genuine IGR handling:
      - ref: u5(120) + Core1(135, +1) + Core2(135, -1) + u3(120)
      - car: u5 + Core1 + Acc1(66, +1) + Core2 + u3 (annotated)
      - unann: identical sequence to car (or rotated + reverse-complemented when circ_orient=True),
        features=[]
      - Also includes car_igr / unann_igr (40-nt leading IGR + 20-nt trailing IGR around Acc1)
        when circ_orient=False.
    Asserts Acc1 == 66 nt INTACT, Core1 == 135 nt INTACT, Core2 == 135 nt INTACT,
    100.0% validation, and 1-nt frameshift negative control rejection.
    """
    rng = random.Random(7023 + (1 if circ_orient else 0))
    u5, u3 = _dna(rng, 120), _dna(rng, 120)
    c1 = _make_orf(rng, 45)
    c2_rc = reverse_complement(_make_orf(rng, 45))
    acc1 = _make_orf(rng, 22)

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2_rc + u3,
        features=[
            FeatureSpan("CDS", 120, 255, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 255, 390, -1, {"gene": ["Core2"]}),
        ],
    )
    car = ViralRecord(
        "car",
        seq=u5 + c1 + acc1 + c2_rc + u3,
        features=[
            FeatureSpan("CDS", 120, 255, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 255, 321, 1, {"gene": ["Acc1"]}),
            FeatureSpan("CDS", 321, 456, -1, {"gene": ["Core2"]}),
        ],
    )
    unann_seq = reverse_complement(car.seq[200:] + car.seq[:200]) if circ_orient else car.seq
    unann = ViralRecord("unann", seq=unann_seq, features=[])
    recs: List[ViralRecord] = [ref, car, unann]

    if not circ_orient:
        igr40 = _dna(rng, 40)
        igr20 = _dna(rng, 20)
        car_igr = ViralRecord(
            "car_igr",
            seq=u5 + c1 + igr40 + acc1 + igr20 + c2_rc + u3,
            features=[
                FeatureSpan("CDS", 120, 255, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 255 + 40, 255 + 40 + 66, 1, {"gene": ["Acc1"]}),
                FeatureSpan("CDS", 255 + 40 + 66 + 20, 255 + 40 + 66 + 20 + 135, -1, {"gene": ["Core2"]}),
            ],
        )
        unann_igr = ViralRecord("unann_igr", seq=car_igr.seq, features=[])
        recs.extend([car_igr, unann_igr])

    fa, gff = tmp_path / "b3_in.fa", tmp_path / "b3_in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        circular=circ_orient,
        auto_orient=circ_orient,
        mafft_bin=_mafft_bin(),
    )
    if not circ_orient:
        for aln_r in res.records:
            orig = next(r for r in recs if r.id == aln_r.id)
            assert aln_r.seq.replace("-", "") == orig.seq

    core1_blk = next(b for b in res.blocks if b.name.startswith("CDS_Core1_"))
    acc1_blk = next(b for b in res.blocks if b.name.startswith("CDS_Acc1_"))
    core2_blk = next(b for b in res.blocks if b.name.startswith("CDS_Core2_"))

    check_ids = ["car", "unann"] + ([] if circ_orient else ["car_igr", "unann_igr"])
    for rid_c in check_ids:
        assert len(core1_blk.aligned_seqs[rid_c].replace("-", "")) == 135
        assert len(acc1_blk.aligned_seqs[rid_c].replace("-", "")) == 66
        assert len(core2_blk.aligned_seqs[rid_c].replace("-", "")) == 135
        qc_r = {q["block_name"]: q["classification"] for q in res.qc_records if q["record_id"] == rid_c}
        assert qc_r[core1_blk.name] == "INTACT"
        assert qc_r[acc1_blk.name] == "INTACT"
        assert qc_r[core2_blk.name] == "INTACT"

    if not circ_orient:
        pre_sep = next(b for b in res.blocks if b.name == "INTERGENIC_255_255_sep_pre")
        post_sep = next(b for b in res.blocks if b.name == "INTERGENIC_255_255_sep_post")
        assert len(pre_sep.aligned_seqs["car_igr"].replace("-", "")) == 40
        assert len(pre_sep.aligned_seqs["unann_igr"].replace("-", "")) == 40
        assert len(post_sep.aligned_seqs["car_igr"].replace("-", "")) == 20
        assert len(post_sep.aligned_seqs["unann_igr"].replace("-", "")) == 20

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "b3_out",
        blocks_tsv=tmp_path / "b3_b.tsv",
        blocks_bed=tmp_path / "b3_b.bed",
        manifest=tmp_path / "b3_m.json",
    )
    val_kws = (
        [{"manifest_path": outs["manifest"]}]
        if circ_orient
        else [
            {"manifest_path": outs["manifest"]},
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
        ]
    )
    val_ok = None
    for kw in val_kws:
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True, kw
        assert val_ok["overall_consistency_pct"] == 100.0, kw

    # 1-nt frameshift negative control inside car's CDS_Acc1
    assert val_ok is not None
    acc_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("CDS_Acc1_"))
    fs_col = int(acc_pb["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["car"][:fs_col].replace("-", ""))
    rot_car = res.transforms["car"].rotation_offset if "car" in res.transforms else 0
    orig_fs_idx = (raw_fs_idx + rot_car) % len(car.seq)
    assert 255 <= orig_fs_idx < 321
    bad_aln = aln_by_id["car"][:fs_col] + "-" + aln_by_id["car"][fs_col + 1 :]
    bad_fa = tmp_path / "b3_bad_aln.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_aln if rid == "car" else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    bad_car = ViralRecord(
        "car",
        seq=car.seq[:orig_fs_idx] + car.seq[orig_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", 120, 255, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 255, 320, 1, {"gene": ["Acc1"]}),
            FeatureSpan("CDS", 320, 455, -1, {"gene": ["Core2"]}),
        ],
    )
    bad_recs = [bad_car if r.id == "car" else r for r in recs]
    bad_raw, bad_gff = tmp_path / "b3_bad.fa", tmp_path / "b3_bad.gff"
    write_fasta(bad_recs, bad_raw)
    write_gff3(bad_recs, bad_gff)
    for kw in val_kws:
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


@pytest.mark.parametrize("strand", [1, -1])
def test_union_bridged_component_interior_igr_missing_middle_gene_plus_and_minus_strands(
    tmp_path: Path, strand: int
) -> None:
    """
    Regression for Challenger 2 Bug 1 (partitioner.py & validator.py):
    In a 3-gene bridged 0-width component (OrfA-OrfB-OrfC on +1 or -1 strand),
    carriers lacking the middle bridge gene OrfB and carrying a genuine 20-nt or 6-nt
    interior IGR between OrfA and OrfC (both annotated and unannotated):
      - route the interior IGR into a prunable NON_CODING separator block,
      - keep Core1, Core2, OrfA, and OrfC INTACT at exact lengths,
      - keep CDS_OrfB empty (ABSENT, not DEGRADED) and OVERLAP_OrfB_OrfA/C exact (38/37 nt),
      - pass 100.0% validation across --manifest, --blocks-tsv, and --blocks-bed,
      - reject a 1-nt frameshift negative control across all 3 modes.
    """
    rng = random.Random(8021 + (0 if strand == 1 else 100))
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    locus, lcoords = _make_4gene_chain_locus(rng)
    c1_s = len(u5)
    c1_e = c1_s + len(c1)

    igr20 = "CCCGATACGTACGTAGCATG"
    igr6 = "CCCGAT"

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    if strand == 1:
        ab_seq = locus[lcoords["OrfA"][0] : lcoords["OrfB"][1]]
        bc_s = lcoords["OrfB"][0]
        bc_seq = locus[bc_s : lcoords["OrfC"][1]]
        a_seq = locus[lcoords["OrfA"][0] : lcoords["OrfA"][1]]
        c_seq = locus[lcoords["OrfC"][0] : lcoords["OrfC"][1]]

        car1 = ViralRecord(
            "car1",
            seq=u5 + _mutate_synonymous(rng, c1) + bc_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + 108, 1, {"gene": ["OrfB"]}),
                FeatureSpan("CDS", c1_e + (120 - bc_s), c1_e + (228 - bc_s), 1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(bc_seq), c1_e + len(bc_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        car2 = ViralRecord(
            "car2",
            seq=u5 + _mutate_synonymous(rng, c1) + ab_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + 87, 1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + 49, c1_e + 157, 1, {"gene": ["OrfB"]}),
                FeatureSpan("CDS", c1_e + len(ab_seq), c1_e + len(ab_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        ac20_seq = a_seq + igr20 + c_seq
        car_ac20 = ViralRecord(
            "car_AC_igr20",
            seq=u5 + _mutate_synonymous(rng, c1) + ac20_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + len(a_seq), 1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr20), c1_e + len(ac20_seq), 1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(ac20_seq), c1_e + len(ac20_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        ac6_seq = a_seq + igr6 + c_seq
        car_ac6 = ViralRecord(
            "car_AC_igr6",
            seq=u5 + _mutate_synonymous(rng, c1) + ac6_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + len(a_seq), 1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr6), c1_e + len(ac6_seq), 1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(ac6_seq), c1_e + len(ac6_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        left_gene, right_gene = "OrfA", "OrfC"
        left_ov_pfx, right_ov_pfx = "OVERLAP_OrfB_OrfA_", "OVERLAP_OrfB_OrfC_"
        left_len, right_len, left_ov_len, right_ov_len = 49, 71, 38, 37
    else:
        abc_len = lcoords["OrfC"][1]
        locus_rc = reverse_complement(locus[:abc_len])
        c_rc_s, c_rc_e = abc_len - lcoords["OrfC"][1], abc_len - lcoords["OrfC"][0]
        b_rc_s, b_rc_e = abc_len - lcoords["OrfB"][1], abc_len - lcoords["OrfB"][0]
        a_rc_s, a_rc_e = abc_len - lcoords["OrfA"][1], abc_len - lcoords["OrfA"][0]
        cb_seq = locus_rc[c_rc_s:b_rc_e]
        ba_seq = locus_rc[b_rc_s:a_rc_e]
        c_seq_m = locus_rc[c_rc_s:c_rc_e]
        a_seq_m = locus_rc[a_rc_s:a_rc_e]

        car1 = ViralRecord(
            "car1",
            seq=u5 + _mutate_synonymous(rng, c1) + cb_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e + c_rc_s, c1_e + c_rc_e, -1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + b_rc_s, c1_e + b_rc_e, -1, {"gene": ["OrfB"]}),
                FeatureSpan("CDS", c1_e + len(cb_seq), c1_e + len(cb_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        car2 = ViralRecord(
            "car2",
            seq=u5 + _mutate_synonymous(rng, c1) + ba_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + (b_rc_e - b_rc_s), -1, {"gene": ["OrfB"]}),
                FeatureSpan("CDS", c1_e + (a_rc_s - b_rc_s), c1_e + (a_rc_e - b_rc_s), -1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(ba_seq), c1_e + len(ba_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        ca20_seq = c_seq_m + igr20 + a_seq_m
        car_ac20 = ViralRecord(
            "car_AC_igr20",
            seq=u5 + _mutate_synonymous(rng, c1) + ca20_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + len(c_seq_m), -1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(c_seq_m) + len(igr20), c1_e + len(ca20_seq), -1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(ca20_seq), c1_e + len(ca20_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        ca6_seq = c_seq_m + igr6 + a_seq_m
        car_ac6 = ViralRecord(
            "car_AC_igr6",
            seq=u5 + _mutate_synonymous(rng, c1) + ca6_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + len(c_seq_m), -1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(c_seq_m) + len(igr6), c1_e + len(ca6_seq), -1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(ca6_seq), c1_e + len(ca6_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        left_gene, right_gene = "OrfC", "OrfA"
        left_ov_pfx, right_ov_pfx = "OVERLAP_OrfC_OrfB_", "OVERLAP_OrfB_OrfA_"
        left_len, right_len, left_ov_len, right_ov_len = 71, 49, 37, 38

    unann_ac20 = ViralRecord("unann_AC_igr20", seq=car_ac20.seq, features=[])
    unann_ac6 = ViralRecord("unann_AC_igr6", seq=car_ac6.seq, features=[])
    recs = [ref, car1, car2, car_ac20, unann_ac20, car_ac6, unann_ac6]
    fa, gff = tmp_path / "in.fa", tmp_path / "in.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        mafft_bin=_mafft_bin(),
    )
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    core1_blk = next(b for b in res.blocks if b.name.startswith("CDS_Core1_"))
    core2_blk = next(b for b in res.blocks if b.name.startswith("CDS_Core2_"))
    left_blk = next(b for b in res.blocks if b.name.startswith(f"CDS_{left_gene}_"))
    right_blk = next(b for b in res.blocks if b.name.startswith(f"CDS_{right_gene}_"))
    orfb_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfB_"))
    left_ov = next(b for b in res.blocks if b.name.startswith(left_ov_pfx))
    right_ov = next(b for b in res.blocks if b.name.startswith(right_ov_pfx))
    int_sep = next(b for b in res.blocks if "_sep_int_" in b.name)
    assert int_sep.block_type == "NON_CODING"

    for rid_c in ("car_AC_igr20", "unann_AC_igr20", "car_AC_igr6", "unann_AC_igr6"):
        assert len(core1_blk.aligned_seqs[rid_c].replace("-", "")) == len(c1)
        assert len(core2_blk.aligned_seqs[rid_c].replace("-", "")) == len(c2)
        assert len(left_blk.aligned_seqs[rid_c].replace("-", "")) == left_len
        assert len(left_ov.aligned_seqs[rid_c].replace("-", "")) == left_ov_len
        assert len(orfb_blk.aligned_seqs[rid_c].replace("-", "")) == 0
        assert len(right_ov.aligned_seqs[rid_c].replace("-", "")) == right_ov_len
        assert len(right_blk.aligned_seqs[rid_c].replace("-", "")) == right_len
        exp_igr = igr20 if "igr20" in rid_c else igr6
        assert int_sep.aligned_seqs[rid_c].replace("-", "") == exp_igr
        qc_r = {q["block_name"]: q["classification"] for q in res.qc_records if q["record_id"] == rid_c}
        assert qc_r[core1_blk.name] == "INTACT"
        assert qc_r[core2_blk.name] == "INTACT"
        assert qc_r[left_blk.name] == "INTACT"
        assert qc_r[right_blk.name] == "INTACT"
        assert qc_r[orfb_blk.name] == "ABSENT"

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        manifest=tmp_path / "m.json",
    )
    val_ok = None
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True, kw
        assert val_ok["overall_consistency_pct"] == 100.0, kw

    # 1-nt frameshift negative control inside car_AC_igr20's right-flank gene
    assert val_ok is not None
    r_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith(f"CDS_{right_gene}_"))
    fs_col = int(r_pb["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["car_AC_igr20"][:fs_col].replace("-", ""))
    bad_aln = aln_by_id["car_AC_igr20"][:fs_col] + "-" + aln_by_id["car_AC_igr20"][fs_col + 1 :]
    bad_fa = tmp_path / "bad_aln.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_aln if rid == "car_AC_igr20" else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    bad_feats = []
    for f in car_ac20.features:
        if f.gene_name == right_gene:
            bad_feats.append(FeatureSpan(f.feature_type, f.start, f.end - 1, f.strand, f.qualifiers))
        elif f.gene_name == "Core2":
            bad_feats.append(FeatureSpan(f.feature_type, f.start - 1, f.end - 1, f.strand, f.qualifiers))
        else:
            bad_feats.append(f)
    bad_car = ViralRecord(
        "car_AC_igr20",
        seq=car_ac20.seq[:raw_fs_idx] + car_ac20.seq[raw_fs_idx + 1 :],
        features=bad_feats,
    )
    bad_recs = [bad_car if r.id == "car_AC_igr20" else r for r in recs]
    bad_raw, bad_gff = tmp_path / "bad_raw.fa", tmp_path / "bad.gff"
    write_fasta(bad_recs, bad_raw)
    write_gff3(bad_recs, bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


def test_union_tandem_interior_igr_missing_middle_orf_and_validate(tmp_path: Path) -> None:
    """
    Regression for Reviewer 2's tandem 0-width interior IGR note:
    car_xyz carries [OrfX, 2nt, OrfY, 2nt, OrfZ] at ins_pos, while annotated car_xz_igr
    and unannotated unann_xz_igr carry [OrfX, 18-nt IGR, OrfZ] (lacking OrfY).
    Verifies Core1/Core2/OrfX/OrfZ INTACT, OrfY ABSENT, 18-nt IGR routed cleanly to NON_CODING,
    100.0% validation across all 3 modes, and 1-nt frameshift rejection.
    """
    rng = random.Random(8022)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    c1_s = len(u5)
    c1_e = c1_s + len(c1)
    x_orf = _make_orf(rng, 20)
    y_orf = _make_orf(rng, 20)
    z_orf = _make_orf(rng, 20)
    igr18 = "GCTAGCTAGCTAGCATCG"

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    car_xyz = ViralRecord(
        "car_xyz",
        seq=u5 + _mutate_synonymous(rng, c1) + x_orf + "AA" + y_orf + "TT" + z_orf + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 60, 1, {"gene": ["OrfX"]}),
            FeatureSpan("CDS", c1_e + 62, c1_e + 122, 1, {"gene": ["OrfY"]}),
            FeatureSpan("CDS", c1_e + 124, c1_e + 184, 1, {"gene": ["OrfZ"]}),
            FeatureSpan("CDS", c1_e + 184, c1_e + 184 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    car_xz = ViralRecord(
        "car_xz_igr",
        seq=u5 + _mutate_synonymous(rng, c1) + x_orf + igr18 + z_orf + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 60, 1, {"gene": ["OrfX"]}),
            FeatureSpan("CDS", c1_e + 60 + len(igr18), c1_e + 120 + len(igr18), 1, {"gene": ["OrfZ"]}),
            FeatureSpan("CDS", c1_e + 120 + len(igr18), c1_e + 120 + len(igr18) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    unann_xz = ViralRecord("unann_xz_igr", seq=car_xz.seq, features=[])
    recs = [ref, car_xyz, car_xz, unann_xz]
    fa, gff = tmp_path / "tan.fa", tmp_path / "tan.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        mafft_bin=_mafft_bin(),
    )
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    orfx_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfX_"))
    orfy_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfY_"))
    orfz_blk = next(b for b in res.blocks if b.name.startswith("CDS_OrfZ_"))
    for rid_c in ("car_xz_igr", "unann_xz_igr"):
        assert len(orfx_blk.aligned_seqs[rid_c].replace("-", "")) == 60
        assert len(orfy_blk.aligned_seqs[rid_c].replace("-", "")) == 0
        assert len(orfz_blk.aligned_seqs[rid_c].replace("-", "")) == 60
        qc_r = {q["block_name"]: q["classification"] for q in res.qc_records if q["record_id"] == rid_c}
        assert qc_r[orfx_blk.name] == "INTACT"
        assert qc_r[orfy_blk.name] == "ABSENT"
        assert qc_r[orfz_blk.name] == "INTACT"

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "tan_out",
        blocks_tsv=tmp_path / "tan.tsv",
        blocks_bed=tmp_path / "tan.bed",
        manifest=tmp_path / "tan.json",
    )
    val_ok = None
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_ok = validate_alignment(
            outs["fasta"],
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_ok["passed"] is True, kw
        assert val_ok["overall_consistency_pct"] == 100.0, kw

    assert val_ok is not None
    z_pb = next(b for b in val_ok["per_block"] if b["block_name"].startswith("CDS_OrfZ_"))
    fs_col = int(z_pb["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["car_xz_igr"][:fs_col].replace("-", ""))
    bad_aln = aln_by_id["car_xz_igr"][:fs_col] + "-" + aln_by_id["car_xz_igr"][fs_col + 1 :]
    bad_fa = tmp_path / "tan_bad_aln.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_aln if rid == "car_xz_igr" else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    bad_car = ViralRecord(
        "car_xz_igr",
        seq=car_xz.seq[:raw_fs_idx] + car_xz.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 60, 1, {"gene": ["OrfX"]}),
            FeatureSpan("CDS", c1_e + 60 + len(igr18), c1_e + 120 + len(igr18) - 1, 1, {"gene": ["OrfZ"]}),
            FeatureSpan("CDS", c1_e + 120 + len(igr18) - 1, c1_e + 120 + len(igr18) - 1 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    bad_recs = [bad_car if r.id == "car_xz_igr" else r for r in recs]
    bad_raw, bad_gff = tmp_path / "tan_bad.fa", tmp_path / "tan_bad.gff"
    write_fasta(bad_recs, bad_raw)
    write_gff3(bad_recs, bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False
        assert val_bad["overall_consistency_pct"] < 100.0


@pytest.mark.parametrize("case_tag", ["4B", "4A"])
def test_union_zero_width_3gene_overlap_case_4a_4b_bed_interval_parity_and_frameshift_rejection(
    tmp_path: Path, case_tag: str
) -> None:
    """
    Regression for Challenger 2 Bug 2 (validator.py:2212-2290):
    In 3-gene 0-width CDS_OVERLAP runs (Case 4B & Case 4A) with distinct active priority genes
    across adjacent multi-gene sub-blocks (Acc3 on -1 in OVERLAP_Acc1_Acc3 vs Acc2 on +1 in
    OVERLAP_Acc1_Acc2_Acc3):
      - --blocks-bed must never merge across a change in active priority gene / strand / frame,
        producing exact per-block (block_name, aln_start, aln_end) parity with --manifest and
        --blocks-tsv (both with and without --priority-genes passed to validate_alignment),
      - a 1-nt frameshift in c4_12 inside OVERLAP_Acc1_Acc2_Acc3 (after Acc1 ends) must fail
        validation across ALL 3 modes (--manifest, --blocks-tsv, --blocks-bed).
    """
    rng = random.Random(8023 + (0 if case_tag == "4B" else 1))
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    c1_s = len(u5)
    c1_e = c1_s + len(c1)

    body = list("".join(rng.choice(("GCT", "GCC", "GGA", "GGC", "CCA", "CCT")) for _ in range(44)))[:130]
    body[0:3] = list("ATG")
    body[96:99] = list("TAA")   # Acc1: [0..99, +1] (99 nt)
    body[31:34] = list("ATG")   # Acc2 start on +1 (frame 1)
    if case_tag == "4B":
        acc2_end = 127
        acc3_start = 22
        acc3_end = 130
        body[22:25] = list("TTA")   # Acc3: [22..130, -1] (108 nt)
        body[124:127] = list("TAA") # Acc2: [31..127, +1] (96 nt)
        body[127:130] = list("CAT")
    else:
        acc2_end = 130
        acc3_start = 21
        acc3_end = 126
        body[21:24] = list("TTA")   # Acc3: [21..126, -1] (105 nt)
        body[123:126] = list("CAT")
        body[127:130] = list("TAA") # Acc2: [31..130, +1] (99 nt)
    seq_3 = "".join(body)
    assert "*" not in translate_dna(seq_3[0:96])
    assert "*" not in translate_dna(seq_3[31 : acc2_end - 3])
    assert "*" not in translate_dna(reverse_complement(seq_3[acc3_start + 3 : acc3_end]))

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    c4_12 = ViralRecord(
        "c4_12",
        seq=u5 + _mutate_synonymous(rng, c1) + seq_3 + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 99, 1, {"gene": ["Acc1"]}),
            FeatureSpan("CDS", c1_e + 31, c1_e + acc2_end, 1, {"gene": ["Acc2"]}),
            FeatureSpan("CDS", c1_e + 130, c1_e + 130 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    c4_23 = ViralRecord(
        "c4_23",
        seq=u5 + _mutate_synonymous(rng, c1) + seq_3 + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e + 31, c1_e + acc2_end, 1, {"gene": ["Acc2"]}),
            FeatureSpan("CDS", c1_e + acc3_start, c1_e + acc3_end, -1, {"gene": ["Acc3"]}),
            FeatureSpan("CDS", c1_e + 130, c1_e + 130 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    recs = [ref, c4_12, c4_23]
    fa, gff = tmp_path / "ov3.fa", tmp_path / "ov3.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Acc2"],
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "ov3_out",
        blocks_tsv=tmp_path / "ov3.tsv",
        blocks_bed=tmp_path / "ov3.bed",
        manifest=tmp_path / "ov3.json",
    )

    v_man = validate_alignment(
        outs["fasta"],
        raw_path=fa,
        gff_path=gff,
        overlap_mode="primary",
        priority_genes="Acc2",
        min_codon_consistency=100.0,
        manifest_path=outs["manifest"],
    )
    v_tsv = validate_alignment(
        outs["fasta"],
        raw_path=fa,
        gff_path=gff,
        overlap_mode="primary",
        priority_genes="Acc2",
        min_codon_consistency=100.0,
        blocks_tsv_path=outs["blocks_tsv"],
    )
    v_bed = validate_alignment(
        outs["fasta"],
        raw_path=fa,
        gff_path=gff,
        overlap_mode="primary",
        priority_genes="Acc2",
        min_codon_consistency=100.0,
        blocks_bed_path=outs["blocks_bed"],
    )
    v_bed_nopri = validate_alignment(
        outs["fasta"],
        raw_path=fa,
        gff_path=gff,
        overlap_mode="primary",
        min_codon_consistency=100.0,
        blocks_bed_path=outs["blocks_bed"],
    )
    man_ivs = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_man["per_block"]]
    assert man_ivs == [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_tsv["per_block"]]
    assert man_ivs == [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_bed["per_block"]]
    assert man_ivs == [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_bed_nopri["per_block"]]
    for v_ok in (v_man, v_tsv, v_bed, v_bed_nopri):
        assert v_ok["passed"] is True
        assert v_ok["overall_consistency_pct"] == 100.0

    # 1-nt frameshift in c4_12 inside OVERLAP_Acc1_Acc2_Acc3 after Acc1 ends
    ov_pb = next(
        b for b in v_man["per_block"] if b["block_name"].startswith("OVERLAP_") and "Acc2" in b["block_name"]
    )
    fs_col = int(ov_pb["aln_end"]) - 10
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_fs_idx = len(aln_by_id["c4_12"][:fs_col].replace("-", ""))
    assert c1_e + 99 <= raw_fs_idx < c1_e + acc2_end
    bad_aln = aln_by_id["c4_12"][:fs_col] + "-" + aln_by_id["c4_12"][fs_col + 1 :]
    bad_fa = tmp_path / "ov3_bad_aln.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_aln if rid == "c4_12" else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    bad_c4 = ViralRecord(
        "c4_12",
        seq=c4_12.seq[:raw_fs_idx] + c4_12.seq[raw_fs_idx + 1 :],
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 99, 1, {"gene": ["Acc1"]}),
            FeatureSpan("CDS", c1_e + 31, c1_e + acc2_end - 1, 1, {"gene": ["Acc2"]}),
            FeatureSpan("CDS", c1_e + 129, c1_e + 129 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    bad_raw, bad_gff = tmp_path / "ov3_bad.fa", tmp_path / "ov3_bad.gff"
    write_fasta([ref, bad_c4, c4_23], bad_raw)
    write_gff3([ref, bad_c4, c4_23], bad_gff)
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        val_bad = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            priority_genes="Acc2",
            min_codon_consistency=100.0,
            **kw,
        )
        assert val_bad["lossless_ok"] is True
        assert val_bad["passed"] is False, kw
        assert val_bad["overall_consistency_pct"] < 100.0, kw


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("order_tag", ["first", "last"])
def test_union_4gene_bridged_chain_deletion_igr_carrier_any_order_both_strands(
    tmp_path: Path, strand: int, order_tag: str
) -> None:
    """
    Regression for Challenger 2 Bug 1 (partitioner.py:2255-2358):
    In a 4-gene bridged 0-width component (OrfA-OrfB-OrfC-OrfD on +1 or -1 strand),
    when car_ACD_igr6 (lacking OrfB with a 6-nt interior IGR) and unann_ACD_igr6 are
    placed FIRST or LAST:
      - comp_rep_rid selects a contiguous overlapping carrier (never the deletion/IGR carrier),
      - OrfA, OrfC, OrfD, Core1, Core2 remain INTACT; OrfB is ABSENT (0 nt);
      - the 6-nt IGR routes cleanly into NON_CODING _sep_int_;
      - --manifest, --blocks-tsv, and --blocks-bed achieve 100.0% validation parity.
    """
    from smart_align.partitioner import _nw_aa_identity, _nw_nt_identity

    rng = random.Random(9101 + (0 if strand == 1 else 50) + (0 if order_tag == "first" else 1))
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    c1_s = len(u5)
    c1_e = c1_s + len(c1)

    mafft = _mafft_bin()
    while True:
        locus, lcoords = _make_4gene_chain_locus(rng)
        names = ["OrfA", "OrfB", "OrfC", "OrfD"]
        distinct_ok = True
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                s_i = locus[lcoords[names[i]][0] : lcoords[names[i]][1]]
                s_j = locus[lcoords[names[j]][0] : lcoords[names[j]][1]]
                if _nw_aa_identity(translate_dna(s_i[:-3]), translate_dna(s_j[:-3])) >= 0.35:
                    distinct_ok = False
                    break
                if _nw_nt_identity(s_i, s_j, mafft_bin=mafft) >= 0.58:
                    distinct_ok = False
                    break
            if not distinct_ok:
                break
        if distinct_ok:
            break

    igr6 = "CCCGAT"
    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    if strand == 1:
        def _pair_rec(rid: str, g1: str, g2: str) -> ViralRecord:
            s0, e0 = lcoords[g1][0], lcoords[g2][1]
            sub = locus[s0:e0]
            return ViralRecord(
                rid,
                seq=u5 + _mutate_synonymous(rng, c1) + sub + _mutate_synonymous(rng, c2) + u3,
                features=[
                    FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", c1_e + lcoords[g1][0] - s0, c1_e + lcoords[g1][1] - s0, 1, {"gene": [g1]}),
                    FeatureSpan("CDS", c1_e + lcoords[g2][0] - s0, c1_e + lcoords[g2][1] - s0, 1, {"gene": [g2]}),
                    FeatureSpan("CDS", c1_e + len(sub), c1_e + len(sub) + len(c2), 1, {"gene": ["Core2"]}),
                ],
            )

        a_seq = locus[lcoords["OrfA"][0] : lcoords["OrfA"][1]]
        cd_s = lcoords["OrfC"][0]
        cd_seq = locus[cd_s : lcoords["OrfD"][1]]
        acd_seq = a_seq + igr6 + cd_seq
        car_del = ViralRecord(
            "car_ACD_igr6",
            seq=u5 + _mutate_synonymous(rng, c1) + acd_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + len(a_seq), 1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr6), c1_e + len(a_seq) + len(igr6) + (lcoords["OrfC"][1] - cd_s), 1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr6) + (lcoords["OrfD"][0] - cd_s), c1_e + len(acd_seq), 1, {"gene": ["OrfD"]}),
                FeatureSpan("CDS", c1_e + len(acd_seq), c1_e + len(acd_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        absent_gene = "OrfB"
        intact_genes = ("Core1", "Core2", "OrfA", "OrfC", "OrfD")
        pair_recs = [_pair_rec("car_ab", "OrfA", "OrfB"), _pair_rec("car_bc", "OrfB", "OrfC"), _pair_rec("car_cd", "OrfC", "OrfD")]
    else:
        tot_l = len(locus)
        locus_rc = reverse_complement(locus)
        rc_coords = {k: (tot_l - v[1], tot_l - v[0]) for k, v in lcoords.items()}

        def _pair_rec_m(rid: str, g_left: str, g_right: str) -> ViralRecord:
            s0, e0 = rc_coords[g_left][0], rc_coords[g_right][1]
            sub = locus_rc[s0:e0]
            return ViralRecord(
                rid,
                seq=u5 + _mutate_synonymous(rng, c1) + sub + _mutate_synonymous(rng, c2) + u3,
                features=[
                    FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", c1_e + rc_coords[g_left][0] - s0, c1_e + rc_coords[g_left][1] - s0, -1, {"gene": [g_left]}),
                    FeatureSpan("CDS", c1_e + rc_coords[g_right][0] - s0, c1_e + rc_coords[g_right][1] - s0, -1, {"gene": [g_right]}),
                    FeatureSpan("CDS", c1_e + len(sub), c1_e + len(sub) + len(c2), 1, {"gene": ["Core2"]}),
                ],
            )

        dc_s, dc_e = rc_coords["OrfD"][0], rc_coords["OrfC"][1]
        dc_seq = locus_rc[dc_s:dc_e]
        a_seq_m = locus_rc[rc_coords["OrfA"][0] : rc_coords["OrfA"][1]]
        dca_seq = dc_seq + igr6 + a_seq_m
        car_del = ViralRecord(
            "car_ACD_igr6",
            seq=u5 + _mutate_synonymous(rng, c1) + dca_seq + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e + rc_coords["OrfD"][0] - dc_s, c1_e + rc_coords["OrfD"][1] - dc_s, -1, {"gene": ["OrfD"]}),
                FeatureSpan("CDS", c1_e + rc_coords["OrfC"][0] - dc_s, c1_e + rc_coords["OrfC"][1] - dc_s, -1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(dc_seq) + len(igr6), c1_e + len(dca_seq), -1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(dca_seq), c1_e + len(dca_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        absent_gene = "OrfB"
        intact_genes = ("Core1", "Core2", "OrfA", "OrfC", "OrfD")
        pair_recs = [_pair_rec_m("car_dc", "OrfD", "OrfC"), _pair_rec_m("car_cb", "OrfC", "OrfB"), _pair_rec_m("car_ba", "OrfB", "OrfA")]

    unann_del = ViralRecord("unann_ACD_igr6", seq=car_del.seq, features=[])
    if order_tag == "first":
        recs = [ref, car_del, unann_del] + pair_recs
    else:
        recs = [ref] + pair_recs + [car_del, unann_del]

    fa, gff = tmp_path / "in4.fa", tmp_path / "in4.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(recs, reference=ref, block_mode="union", overlap_mode="primary", mafft_bin=mafft)
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    abs_blk = next(b for b in res.blocks if b.name.startswith(f"CDS_{absent_gene}_"))
    int_seps = [b for b in res.blocks if "_sep_int_" in b.name]
    assert int_seps and all(b.block_type == "NON_CODING" for b in int_seps)
    for rid_c in ("car_ACD_igr6", "unann_ACD_igr6"):
        assert abs_blk.aligned_seqs[rid_c].replace("-", "") == ""
        assert any(b.aligned_seqs[rid_c].replace("-", "") == igr6 for b in int_seps)
        qc_r = {q["block_name"]: q["classification"] for q in res.qc_records if q["record_id"] == rid_c}
        assert qc_r[abs_blk.name] == "ABSENT"
        for g_in in intact_genes:
            g_blk = next(b for b in res.blocks if b.name.startswith(f"CDS_{g_in}_"))
            assert qc_r[g_blk.name] == "INTACT"

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out4",
        blocks_tsv=tmp_path / "b4.tsv",
        blocks_bed=tmp_path / "b4.bed",
        manifest=tmp_path / "m4.json",
    )
    v_man = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", min_codon_consistency=100.0, manifest_path=outs["manifest"])
    v_tsv = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", min_codon_consistency=100.0, blocks_tsv_path=outs["blocks_tsv"])
    v_bed = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"])
    assert v_man["passed"] is True and v_man["overall_consistency_pct"] == 100.0
    assert v_tsv["passed"] is True and v_tsv["overall_consistency_pct"] == 100.0
    assert v_bed["passed"] is True and v_bed["overall_consistency_pct"] == 100.0
    assert [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_man["per_block"]] == [
        (b["block_name"], b["aln_start"], b["aln_end"]) for b in v_tsv["per_block"]
    ] == [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_bed["per_block"]]


def test_union_5gene_bridged_chain_multi_deletion_and_double_igr_carriers(tmp_path: Path) -> None:
    """
    Regression for Challenger 2 Bug 1 (partitioner.py:2255-2358):
    In a 5-gene bridged 0-width chain (OrfA-OrfB-OrfC-OrfD-OrfE), when car_ADE_igr
    (missing OrfB, OrfC + interior IGR) and car_ACE_2igr (missing OrfB, OrfD + 2 interior
    IGRs) are placed BEFORE all pairwise bridge carriers:
      - all 5 ORFs and overlaps splice cleanly onto the shared timeline in order,
      - interior IGRs route to NON_CODING _sep_int_ blocks,
      - --manifest, --blocks-tsv, and --blocks-bed achieve 100.0% validation parity.
    """
    from smart_align.partitioner import _nw_aa_identity, _nw_nt_identity

    rng = random.Random(9102)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    c1_s = len(u5)
    c1_e = c1_s + len(c1)

    mafft = _mafft_bin()
    sense_codons = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]

    def _sense(n_codons: int) -> str:
        return "".join(rng.choice(sense_codons) for _ in range(n_codons))

    def _ov_seg(prefix_nt: str, tail_nt: str, n_mid: int, tfs: int) -> str:
        while True:
            seg = prefix_nt + "ATG" + _sense(n_mid) + tail_nt + "TAA"
            inner_s = len(prefix_nt)
            inner_sub = seg[inner_s : len(seg) - ((len(seg) - inner_s) % 3)]
            if "*" in translate_dna(seg[:-3]) or "*" in translate_dna(inner_sub):
                continue
            if tfs == 2 and seg[-4:-2] in ("TA", "TG"):
                continue
            chk = seg[inner_s:] + "GCC"
            chk = chk[: len(chk) - (len(chk) % 3)]
            if "*" not in translate_dna(chk):
                return seg

    while True:
        a_head = "ATG" + _sense(15)
        ab_ov = _ov_seg("G", "GG", 10, 2)
        b_mid = "C" + _sense(10)
        bc_ov = _ov_seg("GG", "G", 10, 1)
        c_mid = "GC" + _sense(10)
        cd_ov = _ov_seg("G", "GG", 10, 2)
        d_mid = "C" + _sense(10)
        de_ov = _ov_seg("GG", "G", 10, 1)
        e_tail = "GC" + _sense(12) + "TAA"
        loc = a_head + ab_ov + b_mid + bc_ov + c_mid + cd_ov + d_mid + de_ov + e_tail
        sp = {
            "OrfA": (0, 87),
            "OrfB": (49, 157),
            "OrfC": (120, 228),
            "OrfD": (190, 298),
            "OrfE": (261, 378),
        }
        names = list(sp.keys())
        ok = True
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                s1 = loc[sp[names[i]][0] : sp[names[i]][1]]
                s2 = loc[sp[names[j]][0] : sp[names[j]][1]]
                if _nw_aa_identity(translate_dna(s1[:-3]), translate_dna(s2[:-3])) >= 0.35:
                    ok = False
                    break
                if _nw_nt_identity(s1, s2, mafft_bin=mafft) >= 0.58:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            break

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    def _pair5(rid: str, n1: str, n2: str) -> ViralRecord:
        s0, e0 = sp[n1][0], sp[n2][1]
        sub = loc[s0:e0]
        return ViralRecord(
            rid,
            seq=u5 + _mutate_synonymous(rng, c1) + sub + _mutate_synonymous(rng, c2) + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e + sp[n1][0] - s0, c1_e + sp[n1][1] - s0, 1, {"gene": [n1]}),
                FeatureSpan("CDS", c1_e + sp[n2][0] - s0, c1_e + sp[n2][1] - s0, 1, {"gene": [n2]}),
                FeatureSpan("CDS", c1_e + len(sub), c1_e + len(sub) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )

    a_seq = loc[sp["OrfA"][0] : sp["OrfA"][1]]
    c_seq = loc[sp["OrfC"][0] : sp["OrfC"][1]]
    de_seq = loc[sp["OrfD"][0] : sp["OrfE"][1]]
    e_seq = loc[sp["OrfE"][0] : sp["OrfE"][1]]
    igr_ade = "CCCGAT"
    ade_seq = a_seq + igr_ade + de_seq
    car_ade = ViralRecord(
        "car_ADE_igr",
        seq=u5 + _mutate_synonymous(rng, c1) + ade_seq + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(a_seq), 1, {"gene": ["OrfA"]}),
            FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ade), c1_e + len(a_seq) + len(igr_ade) + (sp["OrfD"][1] - sp["OrfD"][0]), 1, {"gene": ["OrfD"]}),
            FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ade) + (sp["OrfE"][0] - sp["OrfD"][0]), c1_e + len(ade_seq), 1, {"gene": ["OrfE"]}),
            FeatureSpan("CDS", c1_e + len(ade_seq), c1_e + len(ade_seq) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    igr_ace1, igr_ace2 = "GATTAC", "TGACCA"
    ace_seq = a_seq + igr_ace1 + c_seq + igr_ace2 + e_seq
    car_ace = ViralRecord(
        "car_ACE_2igr",
        seq=u5 + _mutate_synonymous(rng, c1) + ace_seq + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(a_seq), 1, {"gene": ["OrfA"]}),
            FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ace1), c1_e + len(a_seq) + len(igr_ace1) + len(c_seq), 1, {"gene": ["OrfC"]}),
            FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ace1) + len(c_seq) + len(igr_ace2), c1_e + len(ace_seq), 1, {"gene": ["OrfE"]}),
            FeatureSpan("CDS", c1_e + len(ace_seq), c1_e + len(ace_seq) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    recs = [
        ref,
        car_ade,
        car_ace,
        _pair5("car_ab", "OrfA", "OrfB"),
        _pair5("car_bc", "OrfB", "OrfC"),
        _pair5("car_cd", "OrfC", "OrfD"),
        _pair5("car_de", "OrfD", "OrfE"),
    ]
    fa, gff = tmp_path / "in5.fa", tmp_path / "in5.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(recs, reference=ref, block_mode="union", overlap_mode="primary", mafft_bin=mafft)
    for aln_r in res.records:
        orig = next(r for r in recs if r.id == aln_r.id)
        assert aln_r.seq.replace("-", "") == orig.seq

    int_seps = [b for b in res.blocks if "_sep_int_" in b.name]
    assert len(int_seps) >= 2
    assert any(b.aligned_seqs["car_ADE_igr"].replace("-", "") == igr_ade for b in int_seps)
    assert any(b.aligned_seqs["car_ACE_2igr"].replace("-", "") == igr_ace1 for b in int_seps)
    assert any(b.aligned_seqs["car_ACE_2igr"].replace("-", "") == igr_ace2 for b in int_seps)

    qc_ade = {q["block_name"]: q["classification"] for q in res.qc_records if q["record_id"] == "car_ADE_igr"}
    qc_ace = {q["block_name"]: q["classification"] for q in res.qc_records if q["record_id"] == "car_ACE_2igr"}
    for g_name in ("OrfA", "OrfD", "OrfE"):
        b_g = next(b for b in res.blocks if b.name.startswith(f"CDS_{g_name}_"))
        assert qc_ade[b_g.name] == "INTACT"
    for g_name in ("OrfB", "OrfC"):
        b_g = next(b for b in res.blocks if b.name.startswith(f"CDS_{g_name}_"))
        assert qc_ade[b_g.name] == "ABSENT"
    for g_name in ("OrfA", "OrfC", "OrfE"):
        b_g = next(b for b in res.blocks if b.name.startswith(f"CDS_{g_name}_"))
        assert qc_ace[b_g.name] == "INTACT"
    for g_name in ("OrfB", "OrfD"):
        b_g = next(b for b in res.blocks if b.name.startswith(f"CDS_{g_name}_"))
        assert qc_ace[b_g.name] == "ABSENT"

    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out5",
        blocks_tsv=tmp_path / "b5.tsv",
        blocks_bed=tmp_path / "b5.bed",
        manifest=tmp_path / "m5.json",
    )
    v_man = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", min_codon_consistency=100.0, manifest_path=outs["manifest"])
    v_tsv = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", min_codon_consistency=100.0, blocks_tsv_path=outs["blocks_tsv"])
    v_bed = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"])
    assert v_man["passed"] is True and v_man["overall_consistency_pct"] == 100.0
    assert v_tsv["passed"] is True and v_tsv["overall_consistency_pct"] == 100.0
    assert v_bed["passed"] is True and v_bed["overall_consistency_pct"] == 100.0
    assert [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_man["per_block"]] == [
        (b["block_name"], b["aln_start"], b["aln_end"]) for b in v_tsv["per_block"]
    ] == [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_bed["per_block"]]


def test_union_zero_width_4gene_mixed_strand_sole_carrier_frameshift_bed_rejected(
    tmp_path: Path,
) -> None:
    """
    Regression for Challenger 2 Bug 2 (validator.py:2515-2647):
    In a 4-gene mixed-strand 0-width CDS_OVERLAP cohort (Acc1+ / Acc2- / Acc3+ / Acc4-)
    with --priority-genes Acc2,Acc4:
      - clean run achieves 100.0% parity across --manifest, --blocks-tsv, --blocks-bed;
      - a 1-nt frameshift in car_234 inside sole-carrier OVERLAP_Acc3_Acc4_130_130 (with
        car_234's raw sequence and GFF updated) must NOT let car_234's frameshifted GFF
        trim hide its own frameshift under --blocks-bed, failing across all 3 modes.
    """
    rng = random.Random(9103)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    c1_s = len(u5)
    c1_e = c1_s + len(c1)

    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS]
    body = list("".join(rng.choice(sense) for _ in range(62)))[:181]
    body[0:3] = list("ATG")
    body[87:90] = list("TAA")      # Acc1 [0..90, +1]
    body[20:23] = list("TTA")
    body[119:122] = list("CAT")    # Acc2 [20..122, -1]
    body[40:43] = list("ATG")
    body[148:151] = list("TAA")    # Acc3 [40..151, +1]
    body[100:103] = list("TTA")
    body[178:181] = list("CAT")    # Acc4 [100..181, -1]
    for _ in range(25):
        for s_p, e_p, st_p in ((0, 90, 1), (20, 122, -1), (40, 151, 1), (100, 181, -1)):
            sub = "".join(body[s_p:e_p]) if st_p == 1 else reverse_complement("".join(body[s_p:e_p]))
            for k in range(3, len(sub) - 3, 3):
                if sub[k : k + 3] in _STOP_CODONS:
                    idx = s_p + k + 1 if st_p == 1 else e_p - k - 2
                    body[idx] = "C" if body[idx] != "C" else "G"
    s4 = "".join(body)

    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    car_123 = ViralRecord(
        "car_123",
        seq=u5 + _mutate_synonymous(rng, c1) + s4 + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + 90, 1, {"gene": ["Acc1"]}),
            FeatureSpan("CDS", c1_e + 20, c1_e + 122, -1, {"gene": ["Acc2"]}),
            FeatureSpan("CDS", c1_e + 40, c1_e + 151, 1, {"gene": ["Acc3"]}),
            FeatureSpan("CDS", c1_e + 181, c1_e + 181 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    car_234 = ViralRecord(
        "car_234",
        seq=u5 + _mutate_synonymous(rng, c1) + s4 + _mutate_synonymous(rng, c2) + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e + 20, c1_e + 122, -1, {"gene": ["Acc2"]}),
            FeatureSpan("CDS", c1_e + 40, c1_e + 151, 1, {"gene": ["Acc3"]}),
            FeatureSpan("CDS", c1_e + 100, c1_e + 181, -1, {"gene": ["Acc4"]}),
            FeatureSpan("CDS", c1_e + 181, c1_e + 181 + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    recs = [ref, car_123, car_234]
    fa, gff = tmp_path / "in4m.fa", tmp_path / "in4m.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Acc2", "Acc4"],
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out4m",
        blocks_tsv=tmp_path / "b4m.tsv",
        blocks_bed=tmp_path / "b4m.bed",
        manifest=tmp_path / "m4m.json",
    )
    v_man = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", priority_genes="Acc2,Acc4", min_codon_consistency=100.0, manifest_path=outs["manifest"])
    v_tsv = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", priority_genes="Acc2,Acc4", min_codon_consistency=100.0, blocks_tsv_path=outs["blocks_tsv"])
    v_bed = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", priority_genes="Acc2,Acc4", min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"])
    assert v_man["passed"] is True and v_man["overall_consistency_pct"] == 100.0
    assert v_tsv["passed"] is True and v_tsv["overall_consistency_pct"] == 100.0
    assert v_bed["passed"] is True and v_bed["overall_consistency_pct"] == 100.0
    assert [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_man["per_block"]] == [
        (b["block_name"], b["aln_start"], b["aln_end"]) for b in v_tsv["per_block"]
    ] == [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v_bed["per_block"]]

    # Inject 1-nt frameshift in car_234 inside sole-carrier OVERLAP_Acc3_Acc4_130_130
    ov34 = next(b for b in v_man["per_block"] if b["block_name"].startswith("OVERLAP_Acc3_Acc4_"))
    fs_col = int(ov34["aln_start"]) + 4
    aln_by_id = {r.id: r.seq for r in res.records}
    raw_idx = len(aln_by_id["car_234"][:fs_col].replace("-", ""))
    bad_aln = aln_by_id["car_234"][:fs_col] + "-" + aln_by_id["car_234"][fs_col + 1 :]
    bad_fa = tmp_path / "bad_4m.fa"
    write_fasta(
        [ViralRecord(rid, seq=(bad_aln if rid == "car_234" else s)) for rid, s in aln_by_id.items()],
        bad_fa,
    )
    bad_feats = []
    for f in car_234.features:
        if f.start >= raw_idx:
            bad_feats.append(FeatureSpan(f.feature_type, f.start - 1, f.end - 1, f.strand, f.qualifiers))
        elif f.end > raw_idx:
            bad_feats.append(FeatureSpan(f.feature_type, f.start, f.end - 1, f.strand, f.qualifiers))
        else:
            bad_feats.append(f)
    bad_car = ViralRecord("car_234", seq=car_234.seq[:raw_idx] + car_234.seq[raw_idx + 1 :], features=bad_feats)
    bad_raw, bad_gff = tmp_path / "bad_raw4m.fa", tmp_path / "bad4m.gff"
    write_fasta([ref, car_123, bad_car], bad_raw)
    write_gff3([ref, car_123, bad_car], bad_gff)

    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        vb = validate_alignment(
            bad_fa,
            raw_path=bad_raw,
            gff_path=bad_gff,
            overlap_mode="primary",
            priority_genes="Acc2,Acc4",
            min_codon_consistency=100.0,
            **kw,
        )
        assert vb["lossless_ok"] is True
        assert vb["passed"] is False, kw


@pytest.mark.parametrize("strand", [1, -1])
def test_validate_blocks_bed_nonzero_ref_gap_coding_extension_parity_and_frameshift(
    tmp_path: Path, strand: int
) -> None:
    """
    Regression for Challenger 1 Bug (validator.py:2049-2058) + Reviewer 2 substring note:
    When a non-zero-width CDS or CDS_OVERLAP block has leading or trailing reference-gap
    columns where non-reference genomes carry coding nucleotides (and an adjacent NON_CODING
    IGR gap must remain outside the coding block):
      - --blocks-bed expands cleanly across coding ref-gap columns on +1 and -1 strands,
        achieving exact (block_name, aln_start, aln_end) parity with --manifest and --blocks-tsv;
      - a lossless 1-nt frameshift inside those ref-gap coding columns is rejected across
        --manifest, --blocks-tsv, and --blocks-bed (with and without --qc-tsv);
      - prefix-overlapping gene names (Orf1 vs Orf10) do not mis-match.
    """
    rng = random.Random(9104 + (0 if strand == 1 else 20))
    u5, u3 = _dna(rng, 18), _dna(rng, 18)
    igr_pad = _dna(rng, 6)
    g10_ext = _make_orf(rng, 24)  # 72 nt
    # Reference lacks first 12 nt of Orf10 (4 codons) and last 9 nt of Orf10's tail?
    # Keep Orf10 valid in ref via partial 5' or distinct start, and a trailing extension in iso:
    # Actually: ref has shorter Orf10 (60 nt, missing 12 nt 5' start vs iso 72 nt) + 18-nt Orf1
    # overlapping Orf10's 3' end on +1 / -1 strand, and ref lacks the first 9 nt of the overlap!
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS]
    tail_pad = "".join(rng.choice(sense) for _ in range(3))  # 9 nt
    g_long = g10_ext[:-3] + tail_pad + "TAA"  # 81 nt (Orf10 in iso)
    g_short = g_long[12:]  # 69 nt (Orf10 in ref; starts 12 nt later, so 12 leading ref-gap cols)
    assert len(g_short) % 3 == 0 and len(g_long) % 3 == 0

    # Trailing Orf1 starts 21 nt before g_long ends in iso (60 nt total); in ref Orf1 starts 9 nt later (51 nt)
    orf1_body = _make_orf(rng, 13)[3:]  # 36 nt
    # Make overlap region clean in frame +1 as well:
    for _ in range(50):
        mid_ov = "".join(rng.choice(sense) for _ in range(6)) + "TAA"
        g_long = g10_ext[:60] + mid_ov  # 81 nt
        # Orf1 starts at 61 (20 nt inside g_long + 37 nt after -> 57 nt)
        if "*" not in translate_dna("ATG" + g_long[64:79] + "GCT"):
            g_long = g10_ext[:60] + "GATG" + mid_ov[4:]
            if len(g_long) % 3 == 0 and "*" not in translate_dna(g_long[:-3]) and "*" not in translate_dna(g_long[61:79]):
                break
    g_short = g_long[12:]
    orf1_seq = g_long[61:] + "A" + orf1_body  # 20 + 1 + 36 = 57 nt
    orf1_ref = g_long[70:] + "A" + orf1_body  # 11 + 1 + 36 = 48 nt

    if strand == 1:
        ref_seq = u5 + g_short + orf1_ref[len(g_long[70:]) :] + u3
        iso_seq = u5 + igr_pad + g_long + orf1_seq[20:] + u3
        ref_feats = [
            FeatureSpan("CDS", len(u5), len(u5) + len(g_short), 1, {"gene": ["Orf10"]}),
            FeatureSpan("CDS", len(u5) + len(g_short) - 11, len(u5) + len(g_short) - 11 + len(orf1_ref), 1, {"gene": ["Orf1"]}),
        ]
        iso_feats = [
            FeatureSpan("CDS", len(u5) + len(igr_pad), len(u5) + len(igr_pad) + len(g_long), 1, {"gene": ["Orf10"]}),
            FeatureSpan("CDS", len(u5) + len(igr_pad) + 61, len(u5) + len(igr_pad) + 61 + len(orf1_seq), 1, {"gene": ["Orf1"]}),
        ]
    else:
        r_body = g_short + orf1_ref[len(g_long[70:]) :]
        i_body = g_long + orf1_seq[20:]
        ref_rc = reverse_complement(r_body)
        iso_rc = reverse_complement(i_body)
        ref_seq = u5 + ref_rc + u3
        iso_seq = u5 + iso_rc + igr_pad + u3
        r_tot = len(r_body)
        i_tot = len(i_body)
        ref_feats = [
            FeatureSpan("CDS", len(u5) + r_tot - len(g_short), len(u5) + r_tot, -1, {"gene": ["Orf10"]}),
            FeatureSpan("CDS", len(u5), len(u5) + len(orf1_ref), -1, {"gene": ["Orf1"]}),
        ]
        iso_feats = [
            FeatureSpan("CDS", len(u5) + i_tot - len(g_long), len(u5) + i_tot, -1, {"gene": ["Orf10"]}),
            FeatureSpan("CDS", len(u5), len(u5) + len(orf1_seq), -1, {"gene": ["Orf1"]}),
        ]

    recs = [
        ViralRecord("ref", seq=ref_seq, features=ref_feats),
        ViralRecord("iso1", seq=iso_seq, features=iso_feats),
        ViralRecord("iso2", seq=iso_seq, features=iso_feats),
    ]
    fa, gff = tmp_path / "rg.fa", tmp_path / "rg.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=recs[0],
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Orf10"],
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "rg_out",
        blocks_tsv=tmp_path / "rg.tsv",
        blocks_bed=tmp_path / "rg.bed",
        manifest=tmp_path / "rg.json",
        qc_tsv=tmp_path / "rg_qc.tsv",
    )

    vm = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", priority_genes="Orf10", manifest_path=outs["manifest"], qc_tsv_path=outs["qc_tsv"])
    vt = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", priority_genes="Orf10", blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"])
    vb = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", priority_genes="Orf10", blocks_bed_path=outs["blocks_bed"], qc_tsv_path=outs["qc_tsv"])
    vb_noqc = validate_alignment(outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", priority_genes="Orf10", blocks_bed_path=outs["blocks_bed"])

    m_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vm["per_block"]]
    t_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vt["per_block"]]
    b_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vb["per_block"]]
    assert m_iv == t_iv == b_iv
    for v_ok in (vm, vt, vb, vb_noqc):
        assert v_ok["passed"] is True
        assert v_ok["overall_consistency_pct"] == 100.0

    # Inject a lossless 1-nt frameshift in iso1 inside the leading/trailing reference-gap coding region
    aln_by_id = {r.id: r.seq for r in res.records}
    cds10 = next(b for b in vm["per_block"] if "Orf10" in b["block_name"] and b["block_type"] == "CDS")
    ref_aln = aln_by_id["ref"]
    gap_cols = [ci for ci in range(cds10["aln_start"], cds10["aln_end"]) if ref_aln[ci] == "-"]
    assert len(gap_cols) >= 6, f"Expected ref-gap coding cols in {cds10}"
    p_ins = gap_cols[len(gap_cols) // 2]
    bad_recs = []
    for r in res.records:
        sl = list(r.seq)
        sl = sl[:p_ins] + ["-", "-", "-"] + sl[p_ins:]
        if r.id == "iso1":
            sl[p_ins + 2], sl[p_ins + 3] = sl[p_ins + 3], sl[p_ins + 2]
        bad_recs.append(ViralRecord(r.id, seq="".join(sl)))
    bad_fa = tmp_path / "rg_bad.fa"
    write_fasta(bad_recs, bad_fa)

    for kw in (
        {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        vb_bad = validate_alignment(
            bad_fa,
            raw_path=fa,
            gff_path=gff,
            overlap_mode="primary",
            priority_genes="Orf10",
            min_codon_consistency=100.0,
            **kw,
        )
        assert vb_bad["lossless_ok"] is True
        assert vb_bad["passed"] is False, kw
        assert vb_bad["overall_consistency_pct"] < 100.0, kw


@pytest.mark.parametrize("strand", [1, -1])
def test_validate_blocks_bed_nucleotide_nc_overlap_boundary_and_gap_shift(
    tmp_path: Path, strand: int
) -> None:
    """
    Regression for Challenger 1 REJECT (validator.py:2311-2364):
    Under --overlap-mode nucleotide, when a coding CDS NZ BED row abuts a
    NON_CODING OVERLAP_* row on either the left or the right (on +1 or -1 strand)
    and non-reference genomes carry longer dual-coding overlap inside the
    reference-gap columns of that NON_CODING OVERLAP_* block:
      - --blocks-bed must NOT swallow those NON_CODING OVERLAP_* columns into
        the adjacent CDS block, achieving exact (block_name, aln_start, aln_end)
        parity with --manifest and --blocks-tsv (+qc and -qc);
      - a lossless 1-nt gap-shift inside either the left-adjacent or right-adjacent
        NON_CODING OVERLAP_* reference-gap columns passes at 100.0% across
        --manifest, --blocks-tsv, and --blocks-bed;
      - a lossless 1-nt frameshift inside single-frame CDS reference-gap columns
        is still rejected (passed=False) across all modes.
    """
    rng = random.Random(9105 + (0 if strand == 1 else 30))
    sense = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]

    # Build a 3-gene locus (GeneA, GeneB, GeneC) on +1 frame with staggered overlaps:
    # - GeneA ends with TAA at the end of OV_AB (18 nt total overlap possible in iso2; 12 in iso1; 6 in ref)
    # - GeneB starts at 90 (in frame +0), has 6-nt internal single-frame insertion in iso1/iso2,
    #   and overlaps GeneC at the end (18 nt possible in iso2; 12 in iso1; 6 in ref).
    # Construct valid sense codons in both overlapping frames.
    while True:
        a_head = "ATG" + "".join(rng.choice(sense) for _ in range(29))  # 90 nt (0..90)
        ov_ab_seg = "CCATGGCAA" + "GCGCAA" + "GCGTAA"  # 21 nt (positions 87..108)
        b_core1 = "GG" + "".join(rng.choice(sense) for _ in range(10))  # 32 nt (108..140)
        b_ins6 = "".join(rng.choice(sense) for _ in range(2))  # 6 nt (140..146, absent in ref)
        b_core2 = "".join(rng.choice(sense) for _ in range(16))  # 48 nt (146..194)
        ov_bc_seg = "GATGGT" + "GATGGT" + "GATGGG" + "TAA"  # 21 nt (194..215)
        c_tail = "T" + "".join(rng.choice(sense) for _ in range(25)) + "TAA"  # 79 nt (215..294)
        full_seq = a_head[:-3] + ov_ab_seg + b_core1 + b_ins6 + b_core2 + ov_bc_seg + c_tail
        if (
            "*" not in translate_dna(full_seq[0:105])
            and "*" not in translate_dna(full_seq[89:212])
            and "*" not in translate_dna(full_seq[195:291])
        ):
            break

    # Build ref, iso1, iso2 from full_seq:
    # - iso2: full_seq (GeneA 0..108, GeneB 89..215, GeneC 195..294)
    # - iso1: C->T at 99 (GeneA 0..102), keeps b_ins6, GeneC starts at 201 (201..294)
    # - ref:  C->T at 93 (GeneA 0..96), deletes b_ins6 (140..146), GeneC starts at 207 (207..294 -> shifted by -6)
    u5, u3 = _dna(rng, 20), _dna(rng, 20)
    off = len(u5)

    iso2_body = full_seq
    iso1_body_l = list(full_seq)
    iso1_body_l[99] = "T"  # GeneA stops at 102
    iso1_body = "".join(iso1_body_l)
    ref_body_l = list(full_seq)
    ref_body_l[93] = "T"  # GeneA stops at 96
    ref_body = "".join(ref_body_l[:140] + ref_body_l[146:])  # deletes 6-nt single-frame GeneB ins

    def _mk_rec(rid: str, body: str, spans: List[Tuple[str, int, int]]) -> ViralRecord:
        if strand == 1:
            return ViralRecord(
                rid,
                seq=u5 + body + u3,
                features=[FeatureSpan("CDS", off + s, off + e, 1, {"gene": [g]}) for g, s, e in spans],
            )
        rc_b = reverse_complement(body)
        blen = len(body)
        return ViralRecord(
            rid,
            seq=u5 + rc_b + u3,
            features=[
                FeatureSpan("CDS", off + blen - e, off + blen - s, -1, {"gene": [g]})
                for g, s, e in spans
            ],
        )

    ref = _mk_rec("ref", ref_body, [("GeneA", 0, 96), ("GeneB", 89, 209), ("GeneC", 201, 288)])
    iso1 = _mk_rec("iso1", iso1_body, [("GeneA", 0, 102), ("GeneB", 89, 215), ("GeneC", 201, 294)])
    iso2 = _mk_rec("iso2", iso2_body, [("GeneA", 0, 108), ("GeneB", 89, 215), ("GeneC", 195, 294)])
    recs = [ref, iso1, iso2]
    fa, gff = tmp_path / "nc_ov.fa", tmp_path / "nc_ov.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="reference",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "nc_ov_out",
        blocks_tsv=tmp_path / "nc_ov.tsv",
        blocks_bed=tmp_path / "nc_ov.bed",
        manifest=tmp_path / "nc_ov.json",
        qc_tsv=tmp_path / "nc_ov_qc.tsv",
    )

    vm = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, manifest_path=outs["manifest"], qc_tsv_path=outs["qc_tsv"],
    )
    vt = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"],
    )
    vb = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"], qc_tsv_path=outs["qc_tsv"],
    )
    vb_noqc = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"],
    )

    for v_ok in (vm, vt, vb, vb_noqc):
        assert v_ok["lossless_ok"] is True
        assert v_ok["passed"] is True
        assert v_ok["overall_consistency_pct"] == 100.0

    m_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vm["per_block"]]
    t_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vt["per_block"]]
    b_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vb["per_block"]]
    assert m_iv == t_iv == b_iv

    # Verify ref-gap columns inside NON_CODING OVERLAP_* exist adjacent to CDS_GeneB
    ov_blks = [b for b in res.blocks if b.block_type == "NON_CODING" and b.name.startswith("OVERLAP_")]
    assert len(ov_blks) == 2
    aln_by_id = {r.id: r.seq for r in res.records}
    ref_aln = aln_by_id["ref"]
    # Build alignment column spans of the two NON_CODING OVERLAP_* blocks
    cur_pos = 0
    nc_ov_spans: List[Tuple[str, int, int]] = []
    for blk in res.blocks:
        nx = cur_pos + blk.aligned_length
        if blk.block_type == "NON_CODING" and blk.name.startswith("OVERLAP_"):
            nc_ov_spans.append((blk.name, cur_pos, nx))
        cur_pos = nx

    # 1. Lossless 1-nt gap-shift inside NON_CODING OVERLAP_* reference-gap columns (left AND right)
    #    must PASS at 100.0% across --manifest, --blocks-tsv, and --blocks-bed.
    tested_nc_shifts = 0
    for _bname_nc, nc_s, nc_e in nc_ov_spans:
        ref_gap_nc = [ci for ci in range(nc_s, nc_e) if ref_aln[ci] == "-"]
        if not ref_gap_nc:
            continue
        # Find an adjacent base/gap pair inside ref_gap_nc in iso1 (or iso2)
        shifted_recs = None
        for rid_try in ("iso1", "iso2", "ref"):
            s_try = aln_by_id[rid_try]
            for k in range(ref_gap_nc[0], ref_gap_nc[-1]):
                if (s_try[k] == "-") != (s_try[k + 1] == "-"):
                    sl = list(s_try)
                    sl[k], sl[k + 1] = sl[k + 1], sl[k]
                    shifted_recs = [
                        ViralRecord(r.id, seq=("".join(sl) if r.id == rid_try else r.seq))
                        for r in res.records
                    ]
                    break
            if shifted_recs is not None:
                break
        if shifted_recs is not None:
            tested_nc_shifts += 1
            shift_fa = tmp_path / f"nc_shift_{tested_nc_shifts}.fa"
            write_fasta(shifted_recs, shift_fa)
            for kw in (
                {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
                {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
                {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
                {"blocks_bed_path": outs["blocks_bed"]},
            ):
                vs = validate_alignment(
                    shift_fa, raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
                    min_codon_consistency=100.0, **kw,
                )
                assert vs["lossless_ok"] is True
                assert vs["passed"] is True, (strand, _bname_nc, kw)
                assert vs["overall_consistency_pct"] == 100.0
    assert tested_nc_shifts == 2

    # 2. Lossless 1-nt frameshift inside single-frame CDS_GeneB ref-gap columns MUST FAIL across all modes.
    cds_b = next(b for b in vm["per_block"] if "GeneB" in b["block_name"] and b["block_type"] == "CDS")
    b_ref_gaps = [ci for ci in range(cds_b["aln_start"], cds_b["aln_end"]) if ref_aln[ci] == "-"]
    assert len(b_ref_gaps) >= 3, f"Expected single-frame ref-gap cols in {cds_b}"
    p_fs = b_ref_gaps[len(b_ref_gaps) // 2]
    fs_recs = []
    for r in res.records:
        sl = list(r.seq)
        sl = sl[:p_fs] + ["-", "-", "-"] + sl[p_fs:]
        if r.id == "iso1":
            sl[p_fs + 2], sl[p_fs + 3] = sl[p_fs + 3], sl[p_fs + 2]
        fs_recs.append(ViralRecord(r.id, seq="".join(sl)))
    fs_fa = tmp_path / "nc_ov_bad_cds.fa"
    write_fasta(fs_recs, fs_fa)
    for kw in (
        {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        vf = validate_alignment(
            fs_fa, raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
            min_codon_consistency=100.0, **kw,
        )
        assert vf["lossless_ok"] is True
        assert vf["passed"] is False, kw
        assert vf["overall_consistency_pct"] < 100.0, kw


@pytest.mark.parametrize("opp", [False, True])
def test_validate_blocks_bed_zw_nc_overlap_union_nucleotide_parity_and_gap_shift(
    tmp_path: Path, opp: bool
) -> None:
    """
    Regression for Challenger 2 Bug 1 / Reviewer 2 Finding 1 (validator.py:2504-2642):
    Under --block-mode union --overlap-mode nucleotide, when a 0-width (ZW) BED group
    contains [CDS_AccA, OVERLAP_AccA_AccB (NON_CODING), CDS_AccB] (same-strand or
    opposite-strand, with an internal 3-nt overlap indel):
      - --blocks-bed must NOT swallow the NON_CODING OVERLAP_* block into CDS_AccA,
        achieving exact (block_name, aln_start, aln_end) parity with --manifest and
        --blocks-tsv (+qc and -qc) and passing at 100.0%;
      - a lossless 1-nt gap-shift inside the ZW NON_CODING OVERLAP_* columns passes at
        100.0% across --manifest, --blocks-tsv, and --blocks-bed (+qc and -qc);
      - lossless 1-nt frameshifts inside CDS_AccA and CDS_AccB are rejected across all
        validation modes.
    """
    rng = random.Random(9201 + (17 if opp else 0))
    sense = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]
    c1 = _make_orf(rng, 27)
    c2 = _make_orf(rng, 27)
    u5, u3 = _dna(rng, 20), _dna(rng, 20)

    while True:
        if not opp:
            p_pre = "ATG" + "".join(rng.choice(sense) for _ in range(12))
            mid = "".join(rng.choice(sense) for _ in range(5))
            cand = (
                p_pre
                + "GATG"
                + mid
                + "GTTAA"
                + "A"
                + "".join(rng.choice(sense) for _ in range(12))
                + "TAA"
            )
            if "*" not in translate_dna(cand[0:60]) and "*" not in translate_dna(cand[40:100]):
                acc_a1, acc_b1 = (0, 63, 1), (40, 103, 1)
                body1 = cand
                body2 = cand[:46] + cand[49:]
                acc_a2, acc_b2 = (0, 60, 1), (40, 100, 1)
                break
        else:
            p_pre = "ATG" + "".join(rng.choice(sense) for _ in range(13))
            ov_mid = "".join(rng.choice(sense) for _ in range(5))
            cand = p_pre + "TTA" + ov_mid + "TAA" + "".join(rng.choice(sense) for _ in range(13)) + "CAT"
            if "*" not in translate_dna(cand[0:60]) and "*" not in translate_dna(
                reverse_complement(cand[45:105])
            ):
                acc_a1, acc_b1 = (0, 63, 1), (42, 105, -1)
                body1 = cand
                body2 = cand[:48] + cand[51:]
                acc_a2, acc_b2 = (0, 60, 1), (42, 102, -1)
                break

    off = len(u5) + len(c1)
    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), off, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", off, off + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    iso1 = ViralRecord(
        "iso1",
        seq=u5 + c1 + body1 + c2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), off, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", off + acc_a1[0], off + acc_a1[1], acc_a1[2], {"gene": ["AccA"]}),
            FeatureSpan("CDS", off + acc_b1[0], off + acc_b1[1], acc_b1[2], {"gene": ["AccB"]}),
            FeatureSpan("CDS", off + len(body1), off + len(body1) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )
    iso2 = ViralRecord(
        "iso2",
        seq=u5 + c1 + body2 + c2 + u3,
        features=[
            FeatureSpan("CDS", len(u5), off, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", off + acc_a2[0], off + acc_a2[1], acc_a2[2], {"gene": ["AccA"]}),
            FeatureSpan("CDS", off + acc_b2[0], off + acc_b2[1], acc_b2[2], {"gene": ["AccB"]}),
            FeatureSpan("CDS", off + len(body2), off + len(body2) + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    recs = [ref, iso1, iso2]
    fa, gff = tmp_path / "zw_ov.fa", tmp_path / "zw_ov.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "zw_ov_out",
        blocks_tsv=tmp_path / "zw_ov.tsv",
        blocks_bed=tmp_path / "zw_ov.bed",
        manifest=tmp_path / "zw_ov.json",
        qc_tsv=tmp_path / "zw_ov_qc.tsv",
    )

    vm = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, manifest_path=outs["manifest"], qc_tsv_path=outs["qc_tsv"],
    )
    vt = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"],
    )
    vb = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"], qc_tsv_path=outs["qc_tsv"],
    )
    vb_noqc = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"],
    )

    for v_ok in (vm, vt, vb, vb_noqc):
        assert v_ok["lossless_ok"] is True
        assert v_ok["passed"] is True, (opp, v_ok)
        assert v_ok["overall_consistency_pct"] == 100.0

    m_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vm["per_block"]]
    t_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vt["per_block"]]
    b_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vb["per_block"]]
    assert m_iv == t_iv == b_iv

    # Locate the ZW NON_CODING OVERLAP_* block span
    cur_pos = 0
    ov_span = None
    for blk in res.blocks:
        nx = cur_pos + blk.aligned_length
        if blk.block_type == "NON_CODING" and blk.name.startswith("OVERLAP_"):
            ov_span = (cur_pos, nx)
            break
        cur_pos = nx
    assert ov_span is not None
    ov_s, ov_e = ov_span

    # Lossless 1-nt gap-shift inside ZW NON_CODING OVERLAP_* must PASS across all modes
    iso2_seq = next(r.seq for r in res.records if r.id == "iso2")
    shifted = None
    for k in range(ov_s, ov_e - 1):
        if (iso2_seq[k] == "-") != (iso2_seq[k + 1] == "-"):
            sl = list(iso2_seq)
            sl[k], sl[k + 1] = sl[k + 1], sl[k]
            shifted = [
                ViralRecord(r.id, seq=("".join(sl) if r.id == "iso2" else r.seq))
                for r in res.records
            ]
            break
    assert shifted is not None, "Expected internal gap inside ZW NON_CODING OVERLAP_*"
    gs_fa = tmp_path / "zw_ov_gapshift.fa"
    write_fasta(shifted, gs_fa)
    for kw in (
        {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        vs = validate_alignment(
            gs_fa, raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
            min_codon_consistency=100.0, **kw,
        )
        assert vs["lossless_ok"] is True
        assert vs["passed"] is True, (opp, kw, vs)
        assert vs["overall_consistency_pct"] == 100.0

    # Lossless 1-nt frameshifts inside CDS_AccA and CDS_AccB MUST FAIL across all modes
    for gene_tok in ("AccA", "AccB"):
        blk_g = next(b for b in vm["per_block"] if gene_tok in b["block_name"])
        p_fs = (blk_g["aln_start"] + blk_g["aln_end"]) // 2
        fs_recs = []
        for r in res.records:
            sl = list(r.seq)
            sl = sl[:p_fs] + ["-", "-", "-"] + sl[p_fs:]
            if r.id == "iso1":
                sl[p_fs + 2], sl[p_fs + 3] = sl[p_fs + 3], sl[p_fs + 2]
            fs_recs.append(ViralRecord(r.id, seq="".join(sl)))
        fs_fa = tmp_path / f"zw_ov_fs_{gene_tok}.fa"
        write_fasta(fs_recs, fs_fa)
        for kw in (
            {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
            {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
        ):
            vf = validate_alignment(
                fs_fa, raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
                min_codon_consistency=100.0, **kw,
            )
            assert vf["lossless_ok"] is True
            assert vf["passed"] is False, (opp, gene_tok, kw)
            assert vf["overall_consistency_pct"] < 100.0, (opp, gene_tok, kw)


@pytest.mark.parametrize("direction", ["leading_5p", "trailing_3p"])
def test_validate_blocks_bed_zw_cds_and_nz_ref_gap_extension_parity(
    tmp_path: Path, direction: str
) -> None:
    """
    Regression for Challenger 2 Bug 2 (validator.py:2198-2203, 2504-2642):
    When a ZW CDS (CDS_AccA) precedes an NZ CDS (CDS_Core2) with a leading 5' ref-gap
    extension overlapping AccA (or symmetrically, an NZ CDS_Core1 with a trailing 3'
    ref-gap extension precedes a ZW CDS_AccA), with a 3-nt in-frame indel in the
    extension:
      - --blocks-bed achieves exact (block_name, aln_start, aln_end) parity with
        --manifest and --blocks-tsv and passes at 100.0% (+qc and -qc);
      - a lossless 1-nt frameshift inside the NZ ref-gap extension AND inside ZW CDS_AccA
        are both rejected across all modes.
    """
    rng = random.Random(9202 + (31 if direction == "trailing_3p" else 0))
    sense = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]
    u5, u3 = _dna(rng, 20), _dna(rng, 20)

    if direction == "leading_5p":
        c1 = _make_orf(rng, 27)
        c2_tail = _make_orf(rng, 27)
        while True:
            acc_head = "ATG" + "".join(rng.choice(sense) for _ in range(9))
            ov16 = "GATG" + "".join(rng.choice(sense) for _ in range(2)) + "CC" + "TAAG"
            body1 = acc_head + ov16 + c2_tail
            if "*" not in translate_dna(body1[0:42]) and "*" not in translate_dna(body1[31:124]):
                break
        body2 = body1[:34] + body1[37:]
        off = len(u5) + len(c1)
        ref = ViralRecord(
            "ref",
            seq=u5 + c1 + c2_tail + u3,
            features=[
                FeatureSpan("CDS", len(u5), off, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", off, off + len(c2_tail), 1, {"gene": ["Core2"]}),
            ],
        )
        iso1 = ViralRecord(
            "iso1",
            seq=u5 + c1 + body1 + u3,
            features=[
                FeatureSpan("CDS", len(u5), off, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", off, off + 45, 1, {"gene": ["AccA"]}),
                FeatureSpan("CDS", off + 31, off + len(body1), 1, {"gene": ["Core2"]}),
            ],
        )
        iso2 = ViralRecord(
            "iso2",
            seq=u5 + c1 + body2 + u3,
            features=[
                FeatureSpan("CDS", len(u5), off, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", off, off + 42, 1, {"gene": ["AccA"]}),
                FeatureSpan("CDS", off + 31, off + len(body2), 1, {"gene": ["Core2"]}),
            ],
        )
        ext_target_gene = "Core2"
    else:
        c1_head = "ATG" + "".join(rng.choice(sense) for _ in range(25))
        c1_ref = c1_head + "TAA"  # 81 nt in ref
        c2 = _make_orf(rng, 27)
        while True:
            # Core1_long reads through TAA->CAA at 78..81 and extends +15 nt (81..96),
            # overlapping AccA [82..127) (45 nt) in 82..96.
            cand_ext = "AATG" + "".join(rng.choice(sense) for _ in range(2)) + "CT" + "TAA"  # 4+6+2+3=15
            acc_tail = "G" + "".join(rng.choice(sense) for _ in range(9)) + "TAA"  # 31 nt -> AccA=45 nt
            body1 = c1_head + "CAA" + cand_ext + acc_tail
            c1_len_l = len(c1_head) + 3 + len(cand_ext)  # 78 + 3 + 15 = 96 nt
            acc_s = len(c1_head) + 4  # 82, frame +1
            if (
                "*" not in translate_dna(body1[0 : c1_len_l - 3])
                and "*" not in translate_dna(body1[acc_s : len(body1) - 3])
            ):
                break
        body2 = body1[: len(c1_head) + 9] + body1[len(c1_head) + 12 :]  # 3-nt del in Core1 3' ext
        ref = ViralRecord(
            "ref",
            seq=u5 + c1_ref + c2 + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(c1_ref), 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", len(u5) + len(c1_ref), len(u5) + len(c1_ref) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        off = len(u5)
        iso1 = ViralRecord(
            "iso1",
            seq=u5 + body1 + c2 + u3,
            features=[
                FeatureSpan("CDS", off, off + c1_len_l, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", off + acc_s, off + len(body1), 1, {"gene": ["AccA"]}),
                FeatureSpan("CDS", off + len(body1), off + len(body1) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        iso2 = ViralRecord(
            "iso2",
            seq=u5 + body2 + c2 + u3,
            features=[
                FeatureSpan("CDS", off, off + c1_len_l - 3, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", off + acc_s, off + len(body2), 1, {"gene": ["AccA"]}),
                FeatureSpan("CDS", off + len(body2), off + len(body2) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )
        ext_target_gene = "Core1"

    recs = [ref, iso1, iso2]
    fa, gff = tmp_path / "z2.fa", tmp_path / "z2.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "z2_out",
        blocks_tsv=tmp_path / "z2.tsv",
        blocks_bed=tmp_path / "z2.bed",
        manifest=tmp_path / "z2.json",
        qc_tsv=tmp_path / "z2_qc.tsv",
    )

    vm = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, manifest_path=outs["manifest"], qc_tsv_path=outs["qc_tsv"],
    )
    vt = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"],
    )
    vb = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"], qc_tsv_path=outs["qc_tsv"],
    )
    vb_noqc = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"],
    )

    for v_ok in (vm, vt, vb, vb_noqc):
        assert v_ok["lossless_ok"] is True
        assert v_ok["passed"] is True, (direction, v_ok)
        assert v_ok["overall_consistency_pct"] == 100.0

    m_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vm["per_block"]]
    t_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vt["per_block"]]
    b_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vb["per_block"]]
    assert m_iv == t_iv == b_iv

    # Verify ref-gap frameshift inside NZ extension AND inside ZW AccA are both rejected
    aln_by_id = {r.id: r.seq for r in res.records}
    ref_aln = aln_by_id["ref"]
    ext_blk = next(b for b in vm["per_block"] if ext_target_gene in b["block_name"])
    ext_gaps = [ci for ci in range(ext_blk["aln_start"], ext_blk["aln_end"]) if ref_aln[ci] == "-"]
    assert len(ext_gaps) >= 6, f"Expected ref-gap cols in {ext_blk}"
    acc_blk = next(b for b in vm["per_block"] if "AccA" in b["block_name"])
    for label, p_fs in (
        ("nz_ext", ext_gaps[len(ext_gaps) // 2]),
        ("zw_acc", (acc_blk["aln_start"] + acc_blk["aln_end"]) // 2),
    ):
        fs_recs = []
        for r in res.records:
            sl = list(r.seq)
            sl = sl[:p_fs] + ["-", "-", "-"] + sl[p_fs:]
            if r.id == "iso1":
                sl[p_fs + 2], sl[p_fs + 3] = sl[p_fs + 3], sl[p_fs + 2]
            fs_recs.append(ViralRecord(r.id, seq="".join(sl)))
        fs_fa = tmp_path / f"z2_fs_{label}.fa"
        write_fasta(fs_recs, fs_fa)
        for kw in (
            {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
            {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
        ):
            vf = validate_alignment(
                fs_fa, raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
                min_codon_consistency=100.0, **kw,
            )
            assert vf["lossless_ok"] is True
            assert vf["passed"] is False, (direction, label, kw)
            assert vf["overall_consistency_pct"] < 100.0, (direction, label, kw)


def test_validate_blocks_bed_nc_overlap_zw_adj_and_short_synonym_partner(tmp_path: Path) -> None:
    """
    Regression for Reviewer 2 Finding 2 (validator.py:2322-2395):
      - 2a: ZW (0-width) adjacent NON_CODING OVERLAP_* unit (adj_c1 == adj_c0) where
        iso1 carries partner-only and iso2 carries target-only inside the hole passes
        at 100.0% across --blocks-bed (+qc and -qc);
      - 2b: Short same-strand synonym partner (extends_far=False, matches_adj=False,
        fb.strand == t_strand) overlapping an NZ NON_CODING OVERLAP_* block allows a
        legitimate nucleotide gap-shift in iso2 inside the overlap hole to pass at 100.0%.
    """
    codon = "GCT"

    # Subcase A: ZW adj_row (adj_c1 == adj_c0)
    sub_a = tmp_path / "zw_adj"
    sub_a.mkdir()
    ref_a = (codon * 30) + ("-" * 8) + (codon * 14)
    iso1_a = (codon * 30) + "--" + "GCTGCT" + (codon * 14)
    iso2_a = (codon * 30) + "GCTGCT" + "--" + (codon * 14)
    raw_a = [
        ViralRecord("ref", seq=ref_a.replace("-", ""), features=[
            FeatureSpan("CDS", 0, 90, 1, {"gene": ["GeneA"]}),
            FeatureSpan("CDS", 90, 132, 1, {"gene": ["GeneB"]}),
        ]),
        ViralRecord("iso1", seq=iso1_a.replace("-", ""), features=[
            FeatureSpan("CDS", 0, 90, 1, {"gene": ["GeneA"]}),
            FeatureSpan("CDS", 90, 138, 1, {"gene": ["GeneB"]}),
        ]),
        ViralRecord("iso2", seq=iso2_a.replace("-", ""), features=[
            FeatureSpan("CDS", 0, 96, 1, {"gene": ["GeneA"]}),
            FeatureSpan("CDS", 96, 138, 1, {"gene": ["GeneB"]}),
        ]),
    ]
    fa_raw_a, gff_a, fa_aln_a, bed_a = sub_a / "r.fa", sub_a / "r.gff", sub_a / "a.fa", sub_a / "b.bed"
    write_fasta(raw_a, fa_raw_a)
    write_gff3(raw_a, gff_a)
    write_fasta([ViralRecord("ref", seq=ref_a), ViralRecord("iso1", seq=iso1_a), ViralRecord("iso2", seq=iso2_a)], fa_aln_a)
    bed_a.write_text(
        "ref\t0\t90\tCDS_GeneA_0_90\t1000\t+\tCDS\tGeneA\t.\n"
        "ref\t90\t90\tOVERLAP_GeneA_GeneB_90_90\t1000\t+\tNON_CODING\tGeneA\t.\n"
        "ref\t90\t132\tCDS_GeneB_90_132\t1000\t+\tCDS\tGeneB\t.\n",
        encoding="utf-8",
    )
    va = validate_alignment(fa_aln_a, raw_path=fa_raw_a, gff_path=gff_a, blocks_bed_path=bed_a, overlap_mode="nucleotide", min_codon_consistency=100.0)
    assert va["lossless_ok"] is True
    assert va["passed"] is True
    assert va["overall_consistency_pct"] == 100.0

    # Subcase B: short same-strand synonym partner inside NZ NON_CODING OVERLAP_*
    sub_b = tmp_path / "short_syn"
    sub_b.mkdir()
    ref_b = (codon * 30) + ("-" * 8) + (codon * 4) + (codon * 11)
    iso1_b = (codon * 30) + "-" + "GCTGCTGCT" + "-" + "GCTGCTGCT" + (codon * 11)
    iso2_b = (codon * 30) + "GC--TGCT" + (codon * 4) + (codon * 11)
    raw_b = [
        ViralRecord("ref", seq=ref_b.replace("-", ""), features=[
            FeatureSpan("CDS", 0, 90, 1, {"gene": ["GeneA"]}),
            FeatureSpan("CDS", 102, 135, 1, {"gene": ["GeneB"]}),
        ]),
        ViralRecord("iso1", seq=iso1_b.replace("-", ""), features=[
            FeatureSpan("CDS", 0, 90, 1, {"gene": ["GeneA"]}),
            FeatureSpan("CDS", 90, 99, 1, {"gene": ["B_syn"]}),
            FeatureSpan("CDS", 108, 141, 1, {"gene": ["GeneB"]}),
        ]),
        ViralRecord("iso2", seq=iso2_b.replace("-", ""), features=[
            FeatureSpan("CDS", 0, 96, 1, {"gene": ["GeneA"]}),
            FeatureSpan("CDS", 108, 141, 1, {"gene": ["GeneB"]}),
        ]),
    ]
    fa_raw_b, gff_b, fa_aln_b, bed_b = sub_b / "r.fa", sub_b / "r.gff", sub_b / "a.fa", sub_b / "b.bed"
    write_fasta(raw_b, fa_raw_b)
    write_gff3(raw_b, gff_b)
    write_fasta([ViralRecord("ref", seq=ref_b), ViralRecord("iso1", seq=iso1_b), ViralRecord("iso2", seq=iso2_b)], fa_aln_b)
    bed_b.write_text(
        "ref\t0\t90\tCDS_GeneA_0_90\t1000\t+\tCDS\tGeneA\t.\n"
        "ref\t90\t102\tOVERLAP_GeneA_GeneB_90_102\t1000\t+\tNON_CODING\tGeneA\t.\n"
        "ref\t102\t135\tCDS_GeneB_102_135\t1000\t+\tCDS\tGeneB\t.\n",
        encoding="utf-8",
    )
    vb = validate_alignment(fa_aln_b, raw_path=fa_raw_b, gff_path=gff_b, blocks_bed_path=bed_b, overlap_mode="nucleotide", min_codon_consistency=100.0)
    assert vb["lossless_ok"] is True
    assert vb["passed"] is True
    assert vb["overall_consistency_pct"] == 100.0


@pytest.mark.parametrize("case_kind", ["plus_3nt", "minus_3nt", "noindel"])
def test_validate_blocks_bed_sandwiched_zw_cds_parity_and_frameshift(
    tmp_path: Path, case_kind: str
) -> None:
    """
    Regression for R11 Bug 2 over-clamping (validator.py:2513-2560):
    When a ZW CDS (AccA, +1 or -1 strand) is sandwiched between Core1's 3' ref-gap
    extension and Core2's 5' ref-gap extension (r2_orig_3nt, r2_opp_acc, r2_noindel):
      - --blocks-bed must NOT clamp win_c1 to min(contig_r_cols), preserving M==T==B
        parity across +qc and -qc and passing at 100.0%;
      - lossless 1-nt frameshifts in ZW AccA and in NZ Core2 are rejected across all modes.
    """
    rng = random.Random(9301 + {"plus_3nt": 0, "minus_3nt": 19, "noindel": 37}[case_kind])
    sense = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]
    u5, u3 = _dna(rng, 20), _dna(rng, 20)
    c1_head = "ATG" + "".join(rng.choice(sense) for _ in range(19))
    c2_tail = "".join(rng.choice(sense) for _ in range(19)) + "TAA"

    while True:
        ext1 = "".join(rng.choice(sense) for _ in range(4)) + "TAA"
        mid = "".join(rng.choice(sense) for _ in range(8)) + "CC"
        ext2 = "".join(rng.choice(sense) for _ in range(2)) + "GCTAAA"
        body1 = c1_head + ext1 + mid + ext2 + c2_tail
        if case_kind == "minus_3nt":
            body1 = body1[:61] + "TTA" + body1[64:109] + "CAT" + body1[112:]
            acc_ok = "*" not in translate_dna(reverse_complement(body1[61:112])[:-3])
        else:
            acc_ok = "*" not in translate_dna(body1[61:109])
        if acc_ok and "*" not in translate_dna(body1[:72]) and "*" not in translate_dna(body1[101:170]):
            break

    has_del = case_kind != "noindel"
    body2 = (body1[:103] + body1[106:]) if has_del else body1
    acc_strand = -1 if case_kind == "minus_3nt" else 1
    d_nt = 3 if has_del else 0

    ref = ViralRecord(
        "ref",
        seq=u5 + c1_head + c2_tail + u3,
        features=[
            FeatureSpan("CDS", 20, 80, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 80, 140, 1, {"gene": ["Core2"]}),
        ],
    )
    iso1 = ViralRecord(
        "iso1",
        seq=u5 + body1 + u3,
        features=[
            FeatureSpan("CDS", 20, 95, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 81, 132, acc_strand, {"gene": ["AccA"]}),
            FeatureSpan("CDS", 121, 193, 1, {"gene": ["Core2"]}),
        ],
    )
    iso2 = ViralRecord(
        "iso2",
        seq=u5 + body2 + u3,
        features=[
            FeatureSpan("CDS", 20, 95, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 81, 132 - d_nt, acc_strand, {"gene": ["AccA"]}),
            FeatureSpan("CDS", 121, 193 - d_nt, 1, {"gene": ["Core2"]}),
        ],
    )

    recs = [ref, iso1, iso2]
    fa, gff = tmp_path / "r2.fa", tmp_path / "r2.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)

    res = align_genomes(
        recs,
        reference=ref,
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "r2_out",
        blocks_tsv=tmp_path / "r2.tsv",
        blocks_bed=tmp_path / "r2.bed",
        manifest=tmp_path / "r2.json",
        qc_tsv=tmp_path / "r2_qc.tsv",
    )

    vm = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, manifest_path=outs["manifest"], qc_tsv_path=outs["qc_tsv"],
    )
    vt = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"],
    )
    vb = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"], qc_tsv_path=outs["qc_tsv"],
    )
    vb_noqc = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
        min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"],
    )

    for v_ok in (vm, vt, vb, vb_noqc):
        assert v_ok["lossless_ok"] is True
        assert v_ok["passed"] is True, (case_kind, v_ok)
        assert v_ok["overall_consistency_pct"] == 100.0

    m_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vm["per_block"]]
    t_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vt["per_block"]]
    b_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vb["per_block"]]
    b2_iv = [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vb_noqc["per_block"]]
    assert m_iv == t_iv == b_iv == b2_iv

    # Negative controls: 1-nt frameshift in AccA (ZW) and in Core2 (NZ) must fail all modes
    for gene_tok in ("AccA", "Core2"):
        blk_g = next(b for b in vm["per_block"] if gene_tok in b["block_name"])
        p_fs = (blk_g["aln_start"] + blk_g["aln_end"]) // 2
        fs_recs = []
        for r in res.records:
            sl = list(r.seq)
            sl = sl[:p_fs] + ["-", "-", "-"] + sl[p_fs:]
            if r.id == "iso1":
                sl[p_fs + 2], sl[p_fs + 3] = sl[p_fs + 3], sl[p_fs + 2]
            fs_recs.append(ViralRecord(r.id, seq="".join(sl)))
        fs_fa = tmp_path / f"r2_fs_{gene_tok}.fa"
        write_fasta(fs_recs, fs_fa)
        for kw in (
            {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
            {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
        ):
            vf = validate_alignment(
                fs_fa, raw_path=fa, gff_path=gff, overlap_mode="nucleotide",
                min_codon_consistency=100.0, **kw,
            )
            assert vf["lossless_ok"] is True
            assert vf["passed"] is False, (case_kind, gene_tok, kw)
            assert vf["overall_consistency_pct"] < 100.0


def test_validate_blocks_bed_multi_row_zw_zero_length_row_not_allocated(tmp_path: Path) -> None:
    """
    Regression for Challenger 2 Failure 2 (inspect4m, validator.py:2872-3125):
    When a multi-row contiguous -1-strand ZW coding_run contains a 0-length collapsed
    block (CDS_OrfB_130_130, completely covered by OVERLAP_OrfC_OrfB_OrfA_130_130 and
    OVERLAP_OrfA_OrfB_130_130), --blocks-bed must NOT force premature splits via rem_rows
    or allocate columns to the 0-length block, passing at 100.0% while rejecting 1-nt
    frameshifts.
    """
    rng = random.Random(9302)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    core2 = reverse_complement(_make_orf(rng, 35))
    core1 = reverse_complement(_make_orf(rng, 35))
    orfd_s = reverse_complement(_make_orf(rng, 23))  # 69
    orfc_s = reverse_complement(_make_orf(rng, 45))  # 135
    orfa_s = reverse_complement(_make_orf(rng, 40))  # 120
    body = orfd_s + orfc_s + orfa_s  # 324

    ref = ViralRecord(
        "ref",
        seq=u5 + core2 + core1 + u3,
        features=[
            FeatureSpan("CDS", 25, 130, -1, {"gene": ["Core2"]}),
            FeatureSpan("CDS", 130, 235, -1, {"gene": ["Core1"]}),
        ],
    )
    car_dc = ViralRecord(
        "car_dc",
        seq=u5 + core2 + body + core1 + u3,
        features=[
            FeatureSpan("CDS", 25, 130, -1, {"gene": ["Core2"]}),
            FeatureSpan("CDS", 130, 199, -1, {"gene": ["OrfD"]}),
            FeatureSpan("CDS", 199, 334, -1, {"gene": ["OrfC"]}),
            FeatureSpan("CDS", 199, 454, -1, {"gene": ["OrfB"]}, phase=1),
            FeatureSpan("CDS", 454, 559, -1, {"gene": ["Core1"]}),
        ],
    )
    car_ba = ViralRecord(
        "car_ba",
        seq=u5 + core2 + body + core1 + u3,
        features=[
            FeatureSpan("CDS", 25, 130, -1, {"gene": ["Core2"]}),
            FeatureSpan("CDS", 199, 454, -1, {"gene": ["OrfB"]}, phase=1),
            FeatureSpan("CDS", 334, 454, -1, {"gene": ["OrfA"]}),
            FeatureSpan("CDS", 454, 559, -1, {"gene": ["Core1"]}),
        ],
    )
    raw_recs = [ref, car_dc, car_ba]
    aln_recs = [
        ViralRecord("ref", seq=u5 + core2 + ("-" * len(body)) + core1 + u3),
        ViralRecord("car_dc", seq=car_dc.seq),
        ViralRecord("car_ba", seq=car_ba.seq),
    ]
    fa, gff, aln_fa, bed = tmp_path / "r.fa", tmp_path / "r.gff", tmp_path / "a.fa", tmp_path / "b.bed"
    write_fasta(raw_recs, fa)
    write_gff3(raw_recs, gff)
    write_fasta(aln_recs, aln_fa)
    bed.write_text(
        "ref\t0\t25\t5UTR\t1000\t+\tNON_CODING\t.\t.\n"
        "ref\t25\t130\tCDS_Core2_25_130\t1000\t-\tCDS\tCore2\t.\n"
        "ref\t130\t130\tCDS_OrfD_130_130\t1000\t-\tCDS\tOrfD\t.\n"
        "ref\t130\t130\tOVERLAP_OrfC_OrfB_OrfA_130_130\t1000\t-\tCDS_OVERLAP\tOrfC\t.\n"
        "ref\t130\t130\tOVERLAP_OrfA_OrfB_130_130\t1000\t-\tCDS_OVERLAP\tOrfA\t.\n"
        "ref\t130\t130\tCDS_OrfB_130_130\t1000\t-\tCDS\tOrfB\t.\n"
        "ref\t130\t235\tCDS_Core1_130_235\t1000\t-\tCDS\tCore1\t.\n"
        "ref\t235\t260\t3UTR\t1000\t+\tNON_CODING\t.\t.\n",
        encoding="utf-8",
    )

    v = validate_alignment(
        aln_fa, raw_path=fa, gff_path=gff, blocks_bed_path=bed, overlap_mode="primary", min_codon_consistency=100.0
    )
    assert v["lossless_ok"] is True
    assert v["passed"] is True, v["errors"]
    assert v["overall_consistency_pct"] == 100.0
    assert [(b["block_name"], b["aln_start"], b["aln_end"]) for b in v["per_block"]] == [
        ("CDS_Core2_25_130", 25, 130),
        ("CDS_OrfD_130_130", 130, 199),
        ("OVERLAP_OrfC_OrfB_OrfA_130_130", 199, 334),
        ("OVERLAP_OrfA_OrfB_130_130", 334, 454),
        ("CDS_Core1_130_235", 454, 559),
    ]

    # Negative control: 1-nt frameshift in OVERLAP_OrfC_OrfB_OrfA_130_130 must fail
    fs_recs = []
    p_fs = 260
    for r in aln_recs:
        sl = list(r.seq)
        sl = sl[:p_fs] + ["-", "-", "-"] + sl[p_fs:]
        if r.id == "car_dc":
            sl[p_fs + 2], sl[p_fs + 3] = sl[p_fs + 3], sl[p_fs + 2]
        fs_recs.append(ViralRecord(r.id, seq="".join(sl)))
    fs_fa = tmp_path / "a_fs.fa"
    write_fasta(fs_recs, fs_fa)
    vf = validate_alignment(
        fs_fa, raw_path=fa, gff_path=gff, blocks_bed_path=bed, overlap_mode="primary", min_codon_consistency=100.0
    )
    assert vf["lossless_ok"] is True
    assert vf["passed"] is False
    assert any("not divisible by 3" in e for e in vf["errors"]), vf["errors"]


def test_validate_blocks_bed_5gene_unmutated_bridged_chain_primary_6modes(tmp_path: Path) -> None:
    """
    Regression for Challenger 2 Failure 2 (inspect5, validator.py:2872-3125):
    In the unmutated 5-gene bridged chain under block_mode='union', overlap_mode='primary',
    when OrfB is omitted from BED block names/priority_genes and OrfC has multiple carrier
    extents, --blocks-bed must keep CDS_OrfA (130..223), OVERLAP_OrfC_OrfA (223..261),
    CDS_OrfC (267..300), and OVERLAP_OrfC (300..409), passing 100.0% across all 6 modes
    (+qc and -qc) and rejecting 1-nt frameshifts.
    """
    rng = random.Random(9102)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    c1_s, c1_e = len(u5), len(u5) + len(c1)
    sense_codons = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]

    def _sense(n: int) -> str:
        return "".join(rng.choice(sense_codons) for _ in range(n))

    def _ov_seg(prefix_nt: str, tail_nt: str, n_mid: int, tfs: int) -> str:
        while True:
            seg = prefix_nt + "ATG" + _sense(n_mid) + tail_nt + "TAA"
            inner_s = len(prefix_nt)
            inner_sub = seg[inner_s : len(seg) - ((len(seg) - inner_s) % 3)]
            if "*" in translate_dna(seg[:-3]) or "*" in translate_dna(inner_sub):
                continue
            if tfs == 2 and seg[-4:-2] in ("TA", "TG"):
                continue
            chk = seg[inner_s:] + "GCC"
            chk = chk[: len(chk) - (len(chk) % 3)]
            if "*" not in translate_dna(chk):
                return seg

    loc = (
        "ATG"
        + _sense(15)
        + _ov_seg("G", "GG", 10, 2)
        + "C"
        + _sense(10)
        + _ov_seg("GG", "G", 10, 1)
        + "GC"
        + _sense(10)
        + _ov_seg("G", "GG", 10, 2)
        + "C"
        + _sense(10)
        + _ov_seg("GG", "G", 10, 1)
        + "GC"
        + _sense(12)
        + "TAA"
    )
    sp = {"OrfA": (0, 87), "OrfB": (49, 157), "OrfC": (120, 228), "OrfD": (190, 298), "OrfE": (261, 378)}
    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    def _p5(rid: str, n1: str, n2: str) -> ViralRecord:
        s0, e0 = sp[n1][0], sp[n2][1]
        sub = loc[s0:e0]
        return ViralRecord(
            rid,
            seq=u5 + c1 + sub + c2 + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e + sp[n1][0] - s0, c1_e + sp[n1][1] - s0, 1, {"gene": [n1]}),
                FeatureSpan("CDS", c1_e + sp[n2][0] - s0, c1_e + sp[n2][1] - s0, 1, {"gene": [n2]}),
                FeatureSpan("CDS", c1_e + len(sub), c1_e + len(sub) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )

    a_seq, c_seq, de_seq, e_seq = loc[0:87], loc[120:228], loc[190:378], loc[261:378]
    igr_ade, igr_ace1, igr_ace2 = "CCCGAT", "GATTAC", "TGACCA"
    ade_seq = a_seq + igr_ade + de_seq
    ace_seq = a_seq + igr_ace1 + c_seq + igr_ace2 + e_seq
    recs = [
        ref,
        ViralRecord(
            "car_ADE_igr",
            seq=u5 + c1 + ade_seq + c2 + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + len(a_seq), 1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ade), c1_e + len(a_seq) + len(igr_ade) + 108, 1, {"gene": ["OrfD"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ade) + 71, c1_e + len(ade_seq), 1, {"gene": ["OrfE"]}),
                FeatureSpan("CDS", c1_e + len(ade_seq), c1_e + len(ade_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        ),
        ViralRecord(
            "car_ACE_2igr",
            seq=u5 + c1 + ace_seq + c2 + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + len(a_seq), 1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ace1), c1_e + len(a_seq) + len(igr_ace1) + len(c_seq), 1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ace1) + len(c_seq) + len(igr_ace2), c1_e + len(ace_seq), 1, {"gene": ["OrfE"]}),
                FeatureSpan("CDS", c1_e + len(ace_seq), c1_e + len(ace_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        ),
        _p5("car_ab", "OrfA", "OrfB"),
        _p5("car_bc", "OrfB", "OrfC"),
        _p5("car_cd", "OrfC", "OrfD"),
        _p5("car_de", "OrfD", "OrfE"),
    ]
    fa, gff = tmp_path / "in5.fa", tmp_path / "in5.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)
    res = align_genomes(recs, reference=ref, block_mode="union", overlap_mode="primary", mafft_bin=_mafft_bin())
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out5",
        blocks_tsv=tmp_path / "b5.tsv",
        blocks_bed=tmp_path / "b5.bed",
        manifest=tmp_path / "m5.json",
        qc_tsv=tmp_path / "q5.tsv",
    )

    for kw in (
        {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        v = validate_alignment(
            outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", min_codon_consistency=100.0, **kw
        )
        assert v["lossless_ok"] is True
        assert v["passed"] is True, (kw, v["errors"])
        assert v["overall_consistency_pct"] == 100.0

    vb = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary", min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"]
    )
    b_map = {b["block_name"]: (b["aln_start"], b["aln_end"]) for b in vb["per_block"]}
    assert b_map["CDS_OrfA_130_130"] == (130, 223)
    assert b_map["OVERLAP_OrfC_OrfA_130_130"] == (223, 261)
    assert b_map["CDS_OrfC_130_130"] == (267, 300)
    assert b_map["OVERLAP_OrfC_130_130"] == (300, 409)

    # 1-nt frameshift in CDS_OrfC_130_130 must be rejected across all modes
    p_fs = (b_map["CDS_OrfC_130_130"][0] + b_map["CDS_OrfC_130_130"][1]) // 2
    fs_recs = []
    for r in res.records:
        sl = list(r.seq)
        sl = sl[:p_fs] + ["-", "-", "-"] + sl[p_fs:]
        if r.id == "car_bc":
            sl[p_fs + 2], sl[p_fs + 3] = sl[p_fs + 3], sl[p_fs + 2]
        fs_recs.append(ViralRecord(r.id, seq="".join(sl)))
    fs_fa = tmp_path / "in5_fs.fa"
    write_fasta(fs_recs, fs_fa)
    for kw in (
        {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    ):
        vf = validate_alignment(
            fs_fa, raw_path=fa, gff_path=gff, overlap_mode="primary", min_codon_consistency=100.0, **kw
        )
        assert vf["lossless_ok"] is True
        assert vf["passed"] is False, kw
        assert vf["overall_consistency_pct"] < 100.0


def test_validate_blocks_bed_zw_nc_overlap_disjoint_carriers_and_suffix_parity(tmp_path: Path) -> None:
    """
    Regression for Reviewer 1 non-blocking caveat & Challenger 2 Failure 3
    (validator.py:2659-2703, 3085-3095):
      - Subcase A (zw_lead_disjoint_ov): leading_nc_rows = [OVERLAP_Core1_AccA_60_60]
        where iso1 carries only Core1 and iso2 carries only AccA across the overlap
        must exclude the overlap columns from CDS_AccA_60_60, pass at 100.0%, allow
        a lossless gap-shift inside OVERLAP_Core1_AccA_60_60, and reject a 1-nt
        frameshift inside CDS_AccA_60_60;
      - Subcase B (z1_trail_nc_disjoint): trailing 1-col suffix_cols=1 on a single-row
        ZW CDS_AccA_95_95 before trailing_nc_rows = [OVERLAP_AccA_Core2_95_95] must NOT
        be trimmed by best_span, preserving (95, 141) parity.
    """
    # Subcase A: zw_lead_disjoint_ov
    sub_a = tmp_path / "lead_disj"
    sub_a.mkdir()
    c20 = "ATG" + "GCT" * 18 + "TAA"  # 60 nt
    c22 = "ATG" + "GCT" * 20 + "TAA"  # 66 nt
    acc54 = "ATG" + "GAA" * 16 + "TAA"  # 54 nt
    c2 = "ATG" + "GCC" * 18 + "TAA"  # 60 nt
    raw_a = [
        ViralRecord("ref", seq=c20 + c2, features=[
            FeatureSpan("CDS", 0, 60, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 60, 120, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("iso1", seq=c22 + c2, features=[
            FeatureSpan("CDS", 0, 66, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 66, 126, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("iso2", seq=c20 + "A" + acc54 + c2, features=[
            FeatureSpan("CDS", 0, 60, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 61, 115, 1, {"gene": ["AccA"]}),
            FeatureSpan("CDS", 115, 175, 1, {"gene": ["Core2"]}),
        ]),
    ]
    aln_a = [
        ViralRecord("ref", seq=c20 + "-" * 55 + c2),
        ViralRecord("iso1", seq=c22[:60] + "---" + c22[60:66] + "-" * 46 + c2),
        ViralRecord("iso2", seq=c20 + "A" + acc54 + c2),
    ]
    fa_a, gff_a, aln_fa_a, bed_a = sub_a / "r.fa", sub_a / "r.gff", sub_a / "a.fa", sub_a / "b.bed"
    write_fasta(raw_a, fa_a)
    write_gff3(raw_a, gff_a)
    write_fasta(aln_a, aln_fa_a)
    bed_a.write_text(
        "ref\t0\t60\tCDS_Core1_0_60\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t60\t60\tOVERLAP_Core1_AccA_60_60\t1000\t+\tNON_CODING\t.\t.\n"
        "ref\t60\t60\tCDS_AccA_60_60\t1000\t+\tCDS\tAccA\t.\n"
        "ref\t60\t120\tCDS_Core2_60_120\t1000\t+\tCDS\tCore2\t.\n",
        encoding="utf-8",
    )
    va = validate_alignment(aln_fa_a, raw_path=fa_a, gff_path=gff_a, blocks_bed_path=bed_a, overlap_mode="nucleotide", min_codon_consistency=100.0)
    assert va["lossless_ok"] is True
    assert va["passed"] is True, va["errors"]
    assert va["overall_consistency_pct"] == 100.0
    assert [(b["block_name"], b["aln_start"], b["aln_end"]) for b in va["per_block"]] == [
        ("CDS_Core1_0_60", 0, 60),
        ("CDS_AccA_60_60", 69, 115),
        ("CDS_Core2_60_120", 115, 175),
    ]

    # Positive lossless 1-nt gap-shift inside OVERLAP_Core1_AccA_60_60 (cols 60..69) must pass
    iso1_s = list(aln_a[1].seq)
    iso1_s[62], iso1_s[63] = iso1_s[63], iso1_s[62]
    gs_fa_a = sub_a / "a_gs.fa"
    write_fasta([aln_a[0], ViralRecord("iso1", seq="".join(iso1_s)), aln_a[2]], gs_fa_a)
    va_gs = validate_alignment(gs_fa_a, raw_path=fa_a, gff_path=gff_a, blocks_bed_path=bed_a, overlap_mode="nucleotide", min_codon_consistency=100.0)
    assert va_gs["lossless_ok"] is True
    assert va_gs["passed"] is True, va_gs["errors"]

    # Negative 1-nt frameshift inside CDS_AccA_60_60 (col 85) must fail
    fs_a = []
    for r in aln_a:
        sl = list(r.seq)
        sl = sl[:85] + ["-", "-", "-"] + sl[85:]
        if r.id == "iso2":
            sl[87], sl[88] = sl[88], sl[87]
        fs_a.append(ViralRecord(r.id, seq="".join(sl)))
    fs_fa_a = sub_a / "a_fs.fa"
    write_fasta(fs_a, fs_fa_a)
    va_fs = validate_alignment(fs_fa_a, raw_path=fa_a, gff_path=gff_a, blocks_bed_path=bed_a, overlap_mode="nucleotide", min_codon_consistency=100.0)
    assert va_fs["lossless_ok"] is True
    assert va_fs["passed"] is False
    assert va_fs["overall_consistency_pct"] < 100.0

    # Subcase B: z1_trail_nc_disjoint (1-col suffix_cols=1 at 140..141 before OVERLAP_AccA_Core2)
    sub_b = tmp_path / "trail_disj"
    sub_b.mkdir()
    c1_b = "ATG" + "GCT" * 23 + "TAA"  # 75 nt
    u5_b = "ACGT" * 5  # 20 nt -> Core1 20..95
    acc51_b = "ATG" + "GAA" * 15 + "TAA"  # 51 nt: 95..146 (45+1 before 141, 5 nt overlap 141..146)
    c2_81 = "ATG" + "GCC" * 25 + "TAA"  # 81 nt: iso2 95..176 (aln 141..222)
    raw_b = [
        ViralRecord("ref", seq=u5_b + c1_b + c2_81[6:], features=[
            FeatureSpan("CDS", 20, 95, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 95, 170, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("iso1", seq=u5_b + c1_b + acc51_b + "A" + c2_81[6:], features=[
            FeatureSpan("CDS", 20, 95, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 95, 146, 1, {"gene": ["AccA"]}),
            FeatureSpan("CDS", 147, 222, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("iso2", seq=u5_b + c1_b + c2_81, features=[
            FeatureSpan("CDS", 20, 95, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 95, 176, 1, {"gene": ["Core2"]}),
        ]),
    ]
    aln_b = [
        ViralRecord("ref", seq=u5_b + c1_b + "-" * 52 + c2_81[6:]),
        ViralRecord("iso1", seq=u5_b + c1_b + acc51_b + "A" + c2_81[6:]),
        ViralRecord("iso2", seq=u5_b + c1_b + "-" * 46 + c2_81),
    ]
    fa_b, gff_b, aln_fa_b, bed_b = sub_b / "r.fa", sub_b / "r.gff", sub_b / "a.fa", sub_b / "b.bed"
    write_fasta(raw_b, fa_b)
    write_gff3(raw_b, gff_b)
    write_fasta(aln_b, aln_fa_b)
    bed_b.write_text(
        "ref\t0\t20\t5UTR\t1000\t+\tNON_CODING\t.\t.\n"
        "ref\t20\t95\tCDS_Core1_20_95\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t95\t95\tCDS_AccA_95_95\t1000\t+\tCDS\tAccA\t.\n"
        "ref\t95\t95\tOVERLAP_AccA_Core2_95_95\t1000\t+\tNON_CODING\t.\t.\n"
        "ref\t95\t170\tCDS_Core2_95_170\t1000\t+\tCDS\tCore2\t.\n",
        encoding="utf-8",
    )
    vb = validate_alignment(aln_fa_b, raw_path=fa_b, gff_path=gff_b, blocks_bed_path=bed_b, overlap_mode="nucleotide", min_codon_consistency=100.0)
    assert vb["lossless_ok"] is True
    assert vb["passed"] is True, vb["errors"]
    assert vb["overall_consistency_pct"] == 100.0
    assert [(b["block_name"], b["aln_start"], b["aln_end"]) for b in vb["per_block"]] == [
        ("CDS_Core1_20_95", 20, 95),
        ("CDS_AccA_95_95", 95, 141),
        ("CDS_Core2_95_170", 146, 222),
    ]

    # Negative control for Subcase B: 1-nt frameshift inside CDS_AccA_95_95 must fail
    fs_b = []
    for r in aln_b:
        sl = list(r.seq)
        sl = sl[:115] + ["-", "-", "-"] + sl[115:]
        if r.id == "iso1":
            sl[117], sl[118] = sl[118], sl[117]
        fs_b.append(ViralRecord(r.id, seq="".join(sl)))
    fs_fa_b = sub_b / "b_fs.fa"
    write_fasta(fs_b, fs_fa_b)
    vb_fs = validate_alignment(fs_fa_b, raw_path=fa_b, gff_path=gff_b, blocks_bed_path=bed_b, overlap_mode="nucleotide", min_codon_consistency=100.0)
    assert vb_fs["lossless_ok"] is True
    assert vb_fs["passed"] is False
    assert vb_fs["overall_consistency_pct"] < 100.0


def test_validate_blocks_bed_fix_ab_zw_nz_excluded_fs_and_sandwiched_trailing_igr(
    tmp_path: Path,
) -> None:
    """
    Regression for R12 Fixes A & B (validator.py:2547-2815):
      - Subcase A (Reviewer 1 FS, FS3, Variant 3): when NZ-only carriers (ABSENT from ZW
        AccA) have Core2 bases inside [d_s, zw_end_d), --blocks-bed +qc/-qc must NOT
        expand ZW across [d_s, zw_end_d), rejecting compensatory 1+2-nt (FS), out-of-frame
        3-nt (FS3), and 1-nt (Variant 3) frameshifts across all 6/6 validation modes.
      - Subcase B (Reviewer 2 Finding 1 & Finding 3): when a sandwiched ZW CDS (AccA) has
        a 1-nt trailing INTERGENIC_80_80_sep_post in the same ZW group (iso1 Core2@121,
        iso2 Core2@133), clean output passes 6/6 at 100.0% (M==T==B) and a real 1-nt
        deletion frameshift at pos 125 inside AccA rejects 6/6 (including b-qc).
    """
    sense = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]

    # Subcase A: NZ-only carriers inside [d_s, zw_end_d)
    sub_a = tmp_path / "r1_sub"
    sub_a.mkdir()
    rng_a = random.Random(9401)
    u5, u3 = _dna(rng_a, 20), _dna(rng_a, 20)
    c1 = "ATG" + "".join(rng_a.choice(sense) for _ in range(18)) + "TAA"
    for _ in range(500):
        acca = "ATG" + "".join(rng_a.choice(sense) for _ in range(12)) + "TAA"
        c2_59 = "AA" + "".join(rng_a.choice(sense) for _ in range(18)) + "TAA"
        if "*" not in translate_dna(acca[29:] + c2_59[:-3]):
            break
    iso2_seq = u5 + c1 + acca[29:] + c2_59 + u3
    ref_a = ViralRecord(
        "ref",
        seq=u5 + c1 + c2_59[2:] + u3,
        features=[
            FeatureSpan("CDS", 20, 80, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 80, 137, 1, {"gene": ["Core2"]}),
        ],
    )
    iso1_a = ViralRecord(
        "iso1",
        seq=u5 + c1 + acca + c2_59 + u3,
        features=[
            FeatureSpan("CDS", 20, 80, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 80, 122, 1, {"gene": ["AccA"]}),
            FeatureSpan("CDS", 109, 181, 1, {"gene": ["Core2"]}),
        ],
    )
    iso2_a = ViralRecord(
        "iso2",
        seq=iso2_seq,
        features=[
            FeatureSpan("CDS", 20, 80, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 80, 152, 1, {"gene": ["Core2"]}),
        ],
    )
    iso3_a = ViralRecord(
        "iso3",
        seq=iso2_seq,
        features=[
            FeatureSpan("CDS", 20, 80, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 80, 152, 1, {"gene": ["Core2"]}),
        ],
    )
    recs_a = [ref_a, iso1_a, iso2_a, iso3_a]
    fa_a, gff_a = sub_a / "ra.fa", sub_a / "ra.gff"
    write_fasta(recs_a, fa_a)
    write_gff3(recs_a, gff_a)
    res_a = align_genomes(
        recs_a,
        reference=ref_a,
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
    )
    outs_a = write_alignment_outputs(
        res_a,
        recs_a,
        sub_a / "oa",
        blocks_tsv=sub_a / "ba.tsv",
        blocks_bed=sub_a / "ba.bed",
        manifest=sub_a / "ma.json",
        qc_tsv=sub_a / "qa.tsv",
    )
    modes_a = (
        {"manifest_path": outs_a["manifest"], "qc_tsv_path": outs_a["qc_tsv"]},
        {"manifest_path": outs_a["manifest"]},
        {"blocks_tsv_path": outs_a["blocks_tsv"], "qc_tsv_path": outs_a["qc_tsv"]},
        {"blocks_tsv_path": outs_a["blocks_tsv"]},
        {"blocks_bed_path": outs_a["blocks_bed"], "qc_tsv_path": outs_a["qc_tsv"]},
        {"blocks_bed_path": outs_a["blocks_bed"]},
    )
    clean_ivs = []
    for kw in modes_a:
        vc = validate_alignment(
            outs_a["fasta"], raw_path=fa_a, gff_path=gff_a, overlap_mode="nucleotide",
            min_codon_consistency=100.0, **kw,
        )
        assert vc["passed"] is True
        assert vc["overall_consistency_pct"] == 100.0
        clean_ivs.append([(b["block_name"], b["aln_start"], b["aln_end"]) for b in vc["per_block"]])
    assert all(iv == clean_ivs[0] for iv in clean_ivs)

    mutations_a = {
        "FS_1plus2": lambda s: s[:112] + "-" + s[113:116] + "--" + s[118:],
        "FS3_3nt": lambda s: s[:113] + "---" + s[116:],
        "Var3_1nt": lambda s: s[:114] + "-" + s[115:],
    }
    for m_name, mut_fn in mutations_a.items():
        m_aln = [
            ViralRecord(r.id, seq=mut_fn(r.seq) if r.id == "iso2" else r.seq)
            for r in res_a.records
        ]
        m_iso2_ungapped = m_aln[2].seq.replace("-", "")
        m_raw = [
            r
            if r.id != "iso2"
            else ViralRecord(
                "iso2",
                seq=m_iso2_ungapped,
                features=[
                    FeatureSpan("CDS", 20, 80, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 80, 80 + (len(m_iso2_ungapped) - 100), 1, {"gene": ["Core2"]}),
                ],
            )
            for r in recs_a
        ]
        m_fa, m_gff, m_afa = sub_a / f"{m_name}_r.fa", sub_a / f"{m_name}_r.gff", sub_a / f"{m_name}_a.fa"
        write_fasta(m_raw, m_fa)
        write_gff3(m_raw, m_gff)
        write_fasta(m_aln, m_afa)
        for kw in modes_a:
            vf = validate_alignment(
                m_afa, raw_path=m_fa, gff_path=m_gff, overlap_mode="nucleotide",
                min_codon_consistency=100.0, **kw,
            )
            assert vf["lossless_ok"] is True
            assert vf["passed"] is False, (m_name, kw)
            assert vf["overall_consistency_pct"] < 100.0, (m_name, kw)

    # Subcase B: sandwiched ZW with trailing 1-nt INTERGENIC + REAL_1NT_DEL_FS@125
    sub_b = tmp_path / "r2_sub"
    sub_b.mkdir()
    rng_b = random.Random(9301)
    u5_b, u3_b = _dna(rng_b, 20), _dna(rng_b, 20)
    c1_h = "ATG" + "".join(rng_b.choice(sense) for _ in range(19))
    c2_t = "".join(rng_b.choice(sense) for _ in range(19)) + "TAA"
    for _ in range(500):
        ext1 = "".join(rng_b.choice(sense) for _ in range(4)) + "TAA"
        mid = "".join(rng_b.choice(sense) for _ in range(8)) + "CC"
        ext2 = "".join(rng_b.choice(sense) for _ in range(2)) + "GCTAAA"
        body1 = c1_h + ext1 + mid + ext2 + c2_t
        if (
            "*" not in translate_dna(body1[61:109])
            and "*" not in translate_dna(body1[:72])
            and "*" not in translate_dna(body1[101:170])
        ):
            break
    ref_b = ViralRecord(
        "ref",
        seq=u5_b + c1_h + c2_t + u3_b,
        features=[
            FeatureSpan("CDS", 20, 80, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 80, 140, 1, {"gene": ["Core2"]}),
        ],
    )
    iso1_b = ViralRecord(
        "iso1",
        seq=u5_b + body1 + u3_b,
        features=[
            FeatureSpan("CDS", 20, 95, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 81, 132, 1, {"gene": ["AccA"]}),
            FeatureSpan("CDS", 121, 193, 1, {"gene": ["Core2"]}),
        ],
    )
    iso2_b = ViralRecord(
        "iso2",
        seq=u5_b + body1 + u3_b,
        features=[
            FeatureSpan("CDS", 20, 95, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 81, 132, 1, {"gene": ["AccA"]}),
            FeatureSpan("CDS", 133, 193, 1, {"gene": ["Core2"]}),
        ],
    )
    recs_b = [ref_b, iso1_b, iso2_b]
    fa_b, gff_b = sub_b / "rb.fa", sub_b / "rb.gff"
    write_fasta(recs_b, fa_b)
    write_gff3(recs_b, gff_b)
    res_b = align_genomes(
        recs_b,
        reference=ref_b,
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
    )
    outs_b = write_alignment_outputs(
        res_b,
        recs_b,
        sub_b / "ob",
        blocks_tsv=sub_b / "bb.tsv",
        blocks_bed=sub_b / "bb.bed",
        manifest=sub_b / "mb.json",
        qc_tsv=sub_b / "qb.tsv",
    )
    modes_b = (
        {"manifest_path": outs_b["manifest"], "qc_tsv_path": outs_b["qc_tsv"]},
        {"manifest_path": outs_b["manifest"]},
        {"blocks_tsv_path": outs_b["blocks_tsv"], "qc_tsv_path": outs_b["qc_tsv"]},
        {"blocks_tsv_path": outs_b["blocks_tsv"]},
        {"blocks_bed_path": outs_b["blocks_bed"], "qc_tsv_path": outs_b["qc_tsv"]},
        {"blocks_bed_path": outs_b["blocks_bed"]},
    )
    ivs_b = []
    for kw in modes_b:
        vb = validate_alignment(
            outs_b["fasta"], raw_path=fa_b, gff_path=gff_b, overlap_mode="nucleotide",
            min_codon_consistency=100.0, **kw,
        )
        assert vb["lossless_ok"] is True
        assert vb["passed"] is True, (kw, vb["errors"])
        assert vb["overall_consistency_pct"] == 100.0
        ivs_b.append([(b["block_name"], b["aln_start"], b["aln_end"]) for b in vb["per_block"]])
    assert all(iv == ivs_b[0] for iv in ivs_b)
    assert ivs_b[0] == [
        ("CDS_Core1_20_80", 20, 95),
        ("CDS_AccA_80_80", 95, 132),
        ("CDS_Core2_80_140", 133, 194),
    ]

    aln_fs_b = [
        ViralRecord(r.id, seq=(r.seq[:125] + "-" + r.seq[126:]) if r.id == "iso2" else r.seq)
        for r in res_b.records
    ]
    raw_fs_b = [
        ref_b,
        iso1_b,
        ViralRecord(
            "iso2",
            seq=aln_fs_b[2].seq.replace("-", ""),
            features=[
                FeatureSpan("CDS", 20, 95, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 81, 131, 1, {"gene": ["AccA"]}),
                FeatureSpan("CDS", 132, 192, 1, {"gene": ["Core2"]}),
            ],
        ),
    ]
    fa_fs_b, gff_fs_b, afa_fs_b = sub_b / "rb_fs.fa", sub_b / "rb_fs.gff", sub_b / "ab_fs.fa"
    write_fasta(raw_fs_b, fa_fs_b)
    write_gff3(raw_fs_b, gff_fs_b)
    write_fasta(aln_fs_b, afa_fs_b)
    for kw in modes_b:
        v_fs = validate_alignment(
            afa_fs_b, raw_path=fa_fs_b, gff_path=gff_fs_b, overlap_mode="nucleotide",
            min_codon_consistency=100.0, **kw,
        )
        assert v_fs["lossless_ok"] is True
        assert v_fs["passed"] is False, kw
        assert v_fs["overall_consistency_pct"] < 100.0, kw


def test_validate_blocks_bed_fix_c_non_intact_extent_not_truncated(tmp_path: Path) -> None:
    """
    Regression for Reviewer 2 Critical Finding 2 (DP_HIJACK_ATTACK, validator.py:3223-3232)
    and Reviewer 1 Minor Note 1 (local qc_by_ref_span scoping):
    In a multi-row ZW coding_run [CDS_OrfX_30_30, CDS_OrfY_30_30], when iso3 has intact
    shorter OrfX [30..60) and iso1 has longer frameshifted OrfX [30..74) (44 nt with '-'
    at col 66), _collect_run_gene_spans must NOT truncate OrfX's extent to [30..60), and
    an unrelated ABSENT block elsewhere in qc_tsv must not cause iso1 to be dropped.
    """
    rng = random.Random(9402)
    c1 = _make_orf(rng, 10)
    c2 = _make_orf(rng, 10)
    ox_30 = _make_orf(rng, 10)
    ox_45 = _make_orf(rng, 15)
    ox_44 = ox_45[:36] + ox_45[37:]
    oy_30 = _make_orf(rng, 10)

    ref = ViralRecord(
        "ref",
        seq=c1 + c2,
        features=[
            FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 30, 60, 1, {"gene": ["Core2"]}),
        ],
    )
    iso3 = ViralRecord(
        "iso3",
        seq=c1 + ox_30 + oy_30 + c2,
        features=[
            FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 30, 60, 1, {"gene": ["OrfX"]}),
            FeatureSpan("CDS", 60, 90, 1, {"gene": ["OrfY"]}),
            FeatureSpan("CDS", 90, 120, 1, {"gene": ["Core2"]}),
        ],
    )
    iso1 = ViralRecord(
        "iso1",
        seq=c1 + ox_44 + oy_30 + c2,
        features=[
            FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 30, 74, 1, {"gene": ["OrfX"]}),
            FeatureSpan("CDS", 74, 104, 1, {"gene": ["OrfY"]}),
            FeatureSpan("CDS", 104, 134, 1, {"gene": ["Core2"]}),
        ],
    )
    aln_recs = [
        ViralRecord("ref", seq=c1 + "-" * 75 + c2),
        ViralRecord("iso3", seq=c1 + ox_30 + "-" * 15 + oy_30 + c2),
        ViralRecord("iso1", seq=c1 + ox_45[:36] + "-" + ox_45[37:] + oy_30 + c2),
    ]
    fa, gff, afa, bed = tmp_path / "r.fa", tmp_path / "r.gff", tmp_path / "a.fa", tmp_path / "b.bed"
    qc_p = tmp_path / "qc.tsv"
    write_fasta([ref, iso3, iso1], fa)
    write_gff3([ref, iso3, iso1], gff)
    write_fasta(aln_recs, afa)
    bed.write_text(
        "ref\t0\t30\tCDS_Core1_0_30\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t30\t30\tCDS_OrfX_30_30\t1000\t+\tCDS\tOrfX\t.\n"
        "ref\t30\t30\tCDS_OrfY_30_30\t1000\t+\tCDS\tOrfY\t.\n"
        "ref\t30\t60\tCDS_Core2_30_60\t1000\t+\tCDS\tCore2\t.\n",
        encoding="utf-8",
    )
    qc_p.write_text(
        "record_id\tblock_name\tref_start\tref_end\tclassification\n"
        "iso1\tCDS_Unrelated_500_600\t500\t600\tABSENT\n",
        encoding="utf-8",
    )

    for kw in ({"blocks_bed_path": bed}, {"blocks_bed_path": bed, "qc_tsv_path": qc_p}):
        v = validate_alignment(
            afa, raw_path=fa, gff_path=gff, min_codon_consistency=100.0, **kw
        )
        assert v["lossless_ok"] is True
        assert v["passed"] is False, kw
        assert v["overall_consistency_pct"] < 100.0, kw
        orfx_blk = next(b for b in v["per_block"] if b["block_name"] == "CDS_OrfX_30_30")
        assert (orfx_blk["aln_start"], orfx_blk["aln_end"]) == (30, 75), orfx_blk


def test_validate_blocks_bed_fix_d_internal_gap_not_overtrimmed(tmp_path: Path) -> None:
    """
    Regression for Challenger 2 Major Finding (validator.py:377-380, 474-540):
    In inspect5_exact, OVERLAP_OrfC_130_130 has car_ACE_2igr/car_cd coding across 301..409
    while car_bc has 1 base at 300 followed by a 48-col internal deletion gap (301..349).
    _compute_boundary_trim_from_pos_map and _refine_edge_trims_from_cohort must NOT jump
    across car_bc's internal gap to set prefix_cols=49/52; OVERLAP_OrfC_130_130 must keep
    prefix_cols=1 (audited_cols=108 across 109 cols) and 1-nt frameshifts at col=315 and
    col=336 in car_ACE_2igr must reject 6/6 across m+qc, m-qc, t+qc, t-qc, b+qc, b-qc.
    """
    from smart_align.validator import _compute_boundary_trim_from_pos_map

    f_gap = FeatureSpan("CDS", 298, 409, 1, {"gene": ["OrfC"]})
    sm_gap = {298: 0, 299: 1, 300: 2}
    for idx, col in enumerate(range(349, 409)):
        sm_gap[col] = idx % 3
    p_direct, s_direct = _compute_boundary_trim_from_pos_map(f_gap, sm_gap, sm_gap, 300, 409)
    assert (p_direct, s_direct) == (1, 0), (p_direct, s_direct)

    rng = random.Random(9102)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    c1, c2 = _make_orf(rng, 35), _make_orf(rng, 35)
    c1_s, c1_e = len(u5), len(u5) + len(c1)
    sense_codons = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]

    def _sense(n: int) -> str:
        return "".join(rng.choice(sense_codons) for _ in range(n))

    def _ov_seg(prefix_nt: str, tail_nt: str, n_mid: int, tfs: int) -> str:
        while True:
            seg = prefix_nt + "ATG" + _sense(n_mid) + tail_nt + "TAA"
            inner_s = len(prefix_nt)
            inner_sub = seg[inner_s : len(seg) - ((len(seg) - inner_s) % 3)]
            if "*" in translate_dna(seg[:-3]) or "*" in translate_dna(inner_sub):
                continue
            if tfs == 2 and seg[-4:-2] in ("TA", "TG"):
                continue
            chk = seg[inner_s:] + "GCC"
            chk = chk[: len(chk) - (len(chk) % 3)]
            if "*" not in translate_dna(chk):
                return seg

    loc = (
        "ATG"
        + _sense(15)
        + _ov_seg("G", "GG", 10, 2)
        + "C"
        + _sense(10)
        + _ov_seg("GG", "G", 10, 1)
        + "GC"
        + _sense(10)
        + _ov_seg("G", "GG", 10, 2)
        + "C"
        + _sense(10)
        + _ov_seg("GG", "G", 10, 1)
        + "GC"
        + _sense(12)
        + "TAA"
    )
    sp = {"OrfA": (0, 87), "OrfB": (49, 157), "OrfC": (120, 228), "OrfD": (190, 298), "OrfE": (261, 378)}
    ref = ViralRecord(
        "ref",
        seq=u5 + c1 + c2 + u3,
        features=[
            FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", c1_e, c1_e + len(c2), 1, {"gene": ["Core2"]}),
        ],
    )

    def _p5(rid: str, n1: str, n2: str) -> ViralRecord:
        s0, e0 = sp[n1][0], sp[n2][1]
        sub = loc[s0:e0]
        return ViralRecord(
            rid,
            seq=u5 + c1 + sub + c2 + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e + sp[n1][0] - s0, c1_e + sp[n1][1] - s0, 1, {"gene": [n1]}),
                FeatureSpan("CDS", c1_e + sp[n2][0] - s0, c1_e + sp[n2][1] - s0, 1, {"gene": [n2]}),
                FeatureSpan("CDS", c1_e + len(sub), c1_e + len(sub) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        )

    a_seq, c_seq, de_seq, e_seq = loc[0:87], loc[120:228], loc[190:378], loc[261:378]
    igr_ade, igr_ace1, igr_ace2 = "CCCGAT", "GATTAC", "TGACCA"
    ade_seq = a_seq + igr_ade + de_seq
    ace_seq = a_seq + igr_ace1 + c_seq + igr_ace2 + e_seq
    recs = [
        ref,
        ViralRecord(
            "car_ADE_igr",
            seq=u5 + c1 + ade_seq + c2 + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + len(a_seq), 1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ade), c1_e + len(a_seq) + len(igr_ade) + 108, 1, {"gene": ["OrfD"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ade) + 71, c1_e + len(ade_seq), 1, {"gene": ["OrfE"]}),
                FeatureSpan("CDS", c1_e + len(ade_seq), c1_e + len(ade_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        ),
        ViralRecord(
            "car_ACE_2igr",
            seq=u5 + c1 + ace_seq + c2 + u3,
            features=[
                FeatureSpan("CDS", c1_s, c1_e, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", c1_e, c1_e + len(a_seq), 1, {"gene": ["OrfA"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ace1), c1_e + len(a_seq) + len(igr_ace1) + len(c_seq), 1, {"gene": ["OrfC"]}),
                FeatureSpan("CDS", c1_e + len(a_seq) + len(igr_ace1) + len(c_seq) + len(igr_ace2), c1_e + len(ace_seq), 1, {"gene": ["OrfE"]}),
                FeatureSpan("CDS", c1_e + len(ace_seq), c1_e + len(ace_seq) + len(c2), 1, {"gene": ["Core2"]}),
            ],
        ),
        _p5("car_ab", "OrfA", "OrfB"),
        _p5("car_bc", "OrfB", "OrfC"),
        _p5("car_cd", "OrfC", "OrfD"),
        _p5("car_de", "OrfD", "OrfE"),
    ]
    fa, gff = tmp_path / "in5.fa", tmp_path / "in5.gff"
    write_fasta(recs, fa)
    write_gff3(recs, gff)
    res = align_genomes(
        recs, reference=ref, block_mode="union", overlap_mode="primary", mafft_bin=_mafft_bin()
    )
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "out5",
        blocks_tsv=tmp_path / "b5.tsv",
        blocks_bed=tmp_path / "b5.bed",
        manifest=tmp_path / "m5.json",
        qc_tsv=tmp_path / "q5.tsv",
    )
    vb = validate_alignment(
        outs["fasta"], raw_path=fa, gff_path=gff, overlap_mode="primary",
        min_codon_consistency=100.0, blocks_bed_path=outs["blocks_bed"], qc_tsv_path=outs["qc_tsv"],
    )
    orfc_ov = next(b for b in vb["per_block"] if b["block_name"] == "OVERLAP_OrfC_130_130")
    assert (orfc_ov["aln_start"], orfc_ov["aln_end"]) == (300, 409)
    assert orfc_ov["audited_cols"] == 108, orfc_ov  # prefix_cols=1 (109 - 1 = 108)

    modes = (
        {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
    )
    for p_fs in (315, 336):
        fs_recs = []
        for r in res.records:
            sl = list(r.seq)
            sl = sl[:p_fs] + ["-", "-", "-"] + sl[p_fs:]
            if r.id == "car_ACE_2igr":
                sl[p_fs + 2], sl[p_fs + 3] = sl[p_fs + 3], sl[p_fs + 2]
            fs_recs.append(ViralRecord(r.id, seq="".join(sl)))
        fs_fa = tmp_path / f"in5_fs_{p_fs}.fa"
        write_fasta(fs_recs, fs_fa)
        for kw in modes:
            vf = validate_alignment(
                fs_fa, raw_path=fa, gff_path=gff, overlap_mode="primary",
                min_codon_consistency=100.0, **kw,
            )
            assert vf["lossless_ok"] is True
            assert vf["passed"] is False, (p_fs, kw)
            assert vf["overall_consistency_pct"] < 100.0, (p_fs, kw)


def test_validate_blocks_bed_fix_e_adjacent_nz_degraded_absent_zw_run(
    tmp_path: Path,
) -> None:
    """
    Regression for R14 Fix E (validator.py:3173-3180):
    When an adjacent NZ block (Core1 or Core2) is DEGRADED or ABSENT in qc_tsv immediately
    abutting a multi-row 0-width ZW coding run ([CDS_OrfX_*, CDS_OrfY_*]), strict half-open
    overlap on qc_by_ref_span must NOT poison is_clean_rec = 0 for that carrier in the ZW run:
      - PE3_v10/PE3_v11: real align_genomes + write_alignment_outputs where iso1 has DEGRADED
        Core1 (53.33% N) adjacent to [CDS_OrfX_110_110, CDS_OrfY_110_110] and a 15-nt 5'
        extension on OrfX: clean output maintains M==T==B parity at 100.0% (OrfX=(110, 155)),
        and a 1+2-nt compensatory frameshift in [110..125) rejects 6/6 (including b+qc).
      - P3: synthetic DP_HIJACK_ATTACK cohort where iso1 has ABSENT adjacent Core1 or Core2 in
        qc_tsv and a 1-nt deletion frameshift inside OrfX [60..75): b+qc rejects (passed=False)
        with CDS_OrfX_30_30=(30, 75), matching t+qc, t-qc, and b-qc.
    """
    # Part 1: PE3_v10 / PE3_v11 end-to-end real align_genomes + write_alignment_outputs
    sub_pe3 = tmp_path / "pe3"
    sub_pe3.mkdir()
    rng_p = random.Random(9501)
    u5 = _dna(rng_p, 20)
    u3 = _dna(rng_p, 20)
    sense = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]
    c0 = _make_orf(rng_p, 15)
    c1_g = _make_orf(rng_p, 15)
    c1_deg = c1_g[:10] + "N" * 24 + c1_g[34:]  # 24/45 = 53.33% N -> DEGRADED in qc_tsv
    c2_g = _make_orf(rng_p, 20)
    ox_30 = _make_orf(rng_p, 10)
    ox_45 = "ATG" + "".join(rng_p.choice(sense) for _ in range(4)) + ox_30
    oy_30 = _make_orf(rng_p, 10)

    ref_p = ViralRecord(
        "ref",
        seq=u5 + c0 + c1_g + c2_g + u3,
        features=[
            FeatureSpan("CDS", 20, 65, 1, {"gene": ["Core0"]}),
            FeatureSpan("CDS", 65, 110, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 110, 170, 1, {"gene": ["Core2"]}),
        ],
    )
    iso3_p = ViralRecord(
        "iso3",
        seq=u5 + c0 + c1_g + ox_30 + oy_30 + c2_g + u3,
        features=[
            FeatureSpan("CDS", 20, 65, 1, {"gene": ["Core0"]}),
            FeatureSpan("CDS", 65, 110, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 110, 140, 1, {"gene": ["OrfX"]}),
            FeatureSpan("CDS", 140, 170, 1, {"gene": ["OrfY"]}),
            FeatureSpan("CDS", 170, 230, 1, {"gene": ["Core2"]}),
        ],
    )
    iso1_p = ViralRecord(
        "iso1",
        seq=u5 + c0 + c1_deg + ox_45 + oy_30 + c2_g + u3,
        features=[
            FeatureSpan("CDS", 20, 65, 1, {"gene": ["Core0"]}),
            FeatureSpan("CDS", 65, 110, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 110, 155, 1, {"gene": ["OrfX"]}),
            FeatureSpan("CDS", 155, 185, 1, {"gene": ["OrfY"]}),
            FeatureSpan("CDS", 185, 245, 1, {"gene": ["Core2"]}),
        ],
    )
    recs_p = [ref_p, iso3_p, iso1_p]
    fa_p, gff_p = sub_pe3 / "r.fa", sub_pe3 / "r.gff"
    write_fasta(recs_p, fa_p)
    write_gff3(recs_p, gff_p)
    res_p = align_genomes(
        recs_p,
        reference=ref_p,
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
    )
    outs_p = write_alignment_outputs(
        res_p,
        recs_p,
        sub_pe3 / "out",
        blocks_tsv=sub_pe3 / "b.tsv",
        blocks_bed=sub_pe3 / "b.bed",
        manifest=sub_pe3 / "m.json",
        qc_tsv=sub_pe3 / "q.tsv",
    )
    modes_p = (
        {"manifest_path": outs_p["manifest"], "qc_tsv_path": outs_p["qc_tsv"]},
        {"manifest_path": outs_p["manifest"]},
        {"blocks_tsv_path": outs_p["blocks_tsv"], "qc_tsv_path": outs_p["qc_tsv"]},
        {"blocks_tsv_path": outs_p["blocks_tsv"]},
        {"blocks_bed_path": outs_p["blocks_bed"], "qc_tsv_path": outs_p["qc_tsv"]},
        {"blocks_bed_path": outs_p["blocks_bed"]},
    )
    ivs_p = []
    for kw in modes_p:
        vc = validate_alignment(
            outs_p["fasta"],
            raw_path=fa_p,
            gff_path=gff_p,
            overlap_mode="nucleotide",
            min_codon_consistency=100.0,
            **kw,
        )
        assert vc["lossless_ok"] is True
        assert vc["passed"] is True, (kw, vc["errors"])
        assert vc["overall_consistency_pct"] == 100.0
        ivs_p.append([(b["block_name"], b["aln_start"], b["aln_end"]) for b in vc["per_block"]])
    assert all(iv == ivs_p[0] for iv in ivs_p)
    orfx_clean = next(iv for iv in ivs_p[0] if iv[0] == "CDS_OrfX_110_110")
    assert orfx_clean == ("CDS_OrfX_110_110", 110, 155), orfx_clean

    # Inject compensatory 1+2-nt frameshift in iso1 inside 5' extension [110..125)
    aln_fs_p = [
        ViralRecord(
            r.id,
            seq=(r.seq[:114] + "-" + r.seq[115:118] + "--" + r.seq[120:]) if r.id == "iso1" else r.seq,
        )
        for r in res_p.records
    ]
    raw_iso1_fs = aln_fs_p[2].seq.replace("-", "")
    raw_fs_p = [
        ref_p,
        iso3_p,
        ViralRecord(
            "iso1",
            seq=raw_iso1_fs,
            features=[
                FeatureSpan("CDS", 20, 65, 1, {"gene": ["Core0"]}),
                FeatureSpan("CDS", 65, 110, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 110, 152, 1, {"gene": ["OrfX"]}),
                FeatureSpan("CDS", 152, 182, 1, {"gene": ["OrfY"]}),
                FeatureSpan("CDS", 182, 242, 1, {"gene": ["Core2"]}),
            ],
        ),
    ]
    fa_p_fs, gff_p_fs, afa_p_fs = sub_pe3 / "r_fs.fa", sub_pe3 / "r_fs.gff", sub_pe3 / "a_fs.fa"
    write_fasta(raw_fs_p, fa_p_fs)
    write_gff3(raw_fs_p, gff_p_fs)
    write_fasta(aln_fs_p, afa_p_fs)
    for kw in modes_p:
        vf = validate_alignment(
            afa_p_fs,
            raw_path=fa_p_fs,
            gff_path=gff_p_fs,
            overlap_mode="nucleotide",
            min_codon_consistency=100.0,
            **kw,
        )
        assert vf["lossless_ok"] is True
        assert vf["passed"] is False, kw
        assert vf["overall_consistency_pct"] < 100.0, kw
        orfx_fs = next(b for b in vf["per_block"] if b["block_name"] == "CDS_OrfX_110_110")
        assert (orfx_fs["aln_start"], orfx_fs["aln_end"]) == (110, 155), orfx_fs

    # Part 2: P3 (adjacent Core1 or Core2 ABSENT/DEGRADED in qc_tsv next to ZW run)
    sub_p3 = tmp_path / "p3"
    sub_p3.mkdir()
    rng3 = random.Random(9502)
    c1_3 = _make_orf(rng3, 10)
    c2_3 = _make_orf(rng3, 10)
    ox3_30 = _make_orf(rng3, 10)
    ox3_45 = _make_orf(rng3, 15)
    ox3_44 = ox3_45[:36] + ox3_45[37:]
    oy3_30 = _make_orf(rng3, 10)
    raw3 = [
        ViralRecord(
            "ref",
            seq=c1_3 + c2_3,
            features=[
                FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 30, 60, 1, {"gene": ["Core2"]}),
            ],
        ),
        ViralRecord(
            "iso3",
            seq=c1_3 + ox3_30 + oy3_30 + c2_3,
            features=[
                FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 30, 60, 1, {"gene": ["OrfX"]}),
                FeatureSpan("CDS", 60, 90, 1, {"gene": ["OrfY"]}),
                FeatureSpan("CDS", 90, 120, 1, {"gene": ["Core2"]}),
            ],
        ),
        ViralRecord(
            "iso1",
            seq=c1_3 + ox3_44 + oy3_30 + c2_3,
            features=[
                FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 30, 74, 1, {"gene": ["OrfX"]}),
                FeatureSpan("CDS", 74, 104, 1, {"gene": ["OrfY"]}),
                FeatureSpan("CDS", 104, 134, 1, {"gene": ["Core2"]}),
            ],
        ),
    ]
    aln3 = [
        ViralRecord("ref", seq=c1_3 + "-" * 75 + c2_3),
        ViralRecord("iso3", seq=c1_3 + ox3_30 + "-" * 15 + oy3_30 + c2_3),
        ViralRecord("iso1", seq=c1_3 + ox3_45[:36] + "-" + ox3_45[37:] + oy3_30 + c2_3),
    ]
    fa3, gff3, afa3 = sub_p3 / "r.fa", sub_p3 / "r.gff", sub_p3 / "a.fa"
    bed3, tsv3 = sub_p3 / "b.bed", sub_p3 / "b.tsv"
    write_fasta(raw3, fa3)
    write_gff3(raw3, gff3)
    write_fasta(aln3, afa3)
    bed3.write_text(
        "ref\t0\t30\tCDS_Core1_0_30\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t30\t30\tCDS_OrfX_30_30\t1000\t+\tCDS\tOrfX\t.\n"
        "ref\t30\t30\tCDS_OrfY_30_30\t1000\t+\tCDS\tOrfY\t.\n"
        "ref\t30\t60\tCDS_Core2_30_60\t1000\t+\tCDS\tCore2\t.\n",
        encoding="utf-8",
    )
    tsv3.write_text(
        "block_name\tblock_type\taln_start\taln_end\tstrand\tpriority_gene\tcodon_fallback\n"
        "CDS_Core1_0_30\tCDS\t0\t30\t1\tCore1\t\n"
        "CDS_OrfX_30_30\tCDS\t30\t75\t1\tOrfX\t\n"
        "CDS_OrfY_30_30\tCDS\t75\t105\t1\tOrfY\t\n"
        "CDS_Core2_30_60\tCDS\t105\t135\t1\tCore2\t\n",
        encoding="utf-8",
    )
    for adj_label, qc_line in (
        ("core1_degraded", "iso1\tCDS_Core1_0_30\t0\t30\tDEGRADED\n"),
        ("core1_absent", "iso1\tCDS_Core1_0_30\t0\t30\tABSENT\n"),
        ("core2_absent", "iso1\tCDS_Core2_30_60\t30\t60\tABSENT\n"),
    ):
        qc3 = sub_p3 / f"qc_{adj_label}.tsv"
        qc3.write_text(
            "record_id\tblock_name\tref_start\tref_end\tclassification\n"
            + qc_line
            + "iso1\tCDS_OrfX_30_30\t30\t30\tINTACT\n",
            encoding="utf-8",
        )
        for kw in (
            {"blocks_tsv_path": tsv3, "qc_tsv_path": qc3},
            {"blocks_tsv_path": tsv3},
            {"blocks_bed_path": bed3, "qc_tsv_path": qc3},
            {"blocks_bed_path": bed3},
        ):
            vp3 = validate_alignment(
                afa3, raw_path=fa3, gff_path=gff3, min_codon_consistency=100.0, **kw
            )
            assert vp3["lossless_ok"] is True
            assert vp3["passed"] is False, (adj_label, kw)
            assert vp3["overall_consistency_pct"] < 100.0, (adj_label, kw)
            orfx_p3 = next(b for b in vp3["per_block"] if b["block_name"] == "CDS_OrfX_30_30")
            assert (orfx_p3["aln_start"], orfx_p3["aln_end"]) == (30, 75), (adj_label, kw, orfx_p3)


def test_validate_blocks_bed_fix_f_internal_gap_pref2_suff2_both_strands(
    tmp_path: Path,
) -> None:
    """
    Regression for R14 Fix F (validator.py:377-390):
    _compute_boundary_trim_from_pos_map must guard BOTH pref (pref_bases == 1, 2) and suff
    (suff_bases == 1, 2) on both +1 and -1 strands against jumping across internal deletion
    gaps, and end-to-end validate_alignment (m+-qc, t+-qc, b+-qc) must reject frameshifts
    6/6 for right-edge suff_bases == 2 (+1 and -1 strands) and left-edge pref_bases == 2.
    """
    from smart_align.validator import _compute_boundary_trim_from_pos_map, _refine_edge_trims_from_cohort

    # 1. Direct _compute_boundary_trim_from_pos_map across all 4 combos (pref=1,2; suff=1,2) x (+1, -1)
    f_pos_p = FeatureSpan("CDS", 298, 409, 1, {"gene": ["Gp"]})
    sm_p1 = {298: 0, 299: 1, 300: 2}
    for idx, col in enumerate(range(349, 409)):
        sm_p1[col] = idx % 3
    assert _compute_boundary_trim_from_pos_map(f_pos_p, sm_p1, sm_p1, 300, 409) == (1, 0)

    sm_p2 = {299: 0, 300: 1}
    for idx, col in enumerate(range(350, 409)):
        sm_p2[col] = (idx + 2) % 3
    assert _compute_boundary_trim_from_pos_map(f_pos_p, sm_p2, sm_p2, 300, 409) == (2, 0)

    f_pos_s = FeatureSpan("CDS", 300, 411, 1, {"gene": ["Gs"]})
    sm_s1 = {col: (col - 300) % 3 for col in range(300, 358)}
    sm_s1[408], sm_s1[409], sm_s1[410] = 0, 1, 2
    assert _compute_boundary_trim_from_pos_map(f_pos_s, sm_s1, sm_s1, 300, 409) == (0, 1)

    sm_s2 = {col: (col - 300) % 3 for col in range(300, 358)}
    sm_s2[408], sm_s2[409] = 1, 2
    assert _compute_boundary_trim_from_pos_map(f_pos_s, sm_s2, sm_s2, 300, 409) == (0, 2)

    f_neg = FeatureSpan("CDS", 297, 411, -1, {"gene": ["Gm"]})
    sm_m_p1 = {408 - idx: idx % 3 for idx in range(57)}
    sm_m_p1[300], sm_m_p1[299], sm_m_p1[298] = 0, 1, 2
    assert _compute_boundary_trim_from_pos_map(f_neg, sm_m_p1, sm_m_p1, 300, 409) == (1, 0)

    sm_m_p2 = {408 - idx: idx % 3 for idx in range(58)}
    sm_m_p2[300], sm_m_p2[299] = 1, 2
    assert _compute_boundary_trim_from_pos_map(f_neg, sm_m_p2, sm_m_p2, 300, 409) == (2, 0)

    sm_m_s1 = {410: 0, 409: 1, 408: 2}
    for idx, col in enumerate(range(356, 299, -1)):
        sm_m_s1[col] = idx % 3
    assert _compute_boundary_trim_from_pos_map(f_neg, sm_m_s1, sm_m_s1, 300, 409) == (0, 1)

    sm_m_s2 = {409: 0, 408: 1}
    for idx, col in enumerate(range(357, 299, -1)):
        sm_m_s2[col] = (idx + 2) % 3
    assert _compute_boundary_trim_from_pos_map(f_neg, sm_m_s2, sm_m_s2, 300, 409) == (0, 2)

    # _refine_edge_trims_from_cohort with edge gap in sm0 + internal gap in cohort partner
    sm0_ref = {col: (col - 306) % 3 for col in range(306, 402)}  # edge gaps 300..306 and 402..409; 96 bases
    f0_ref = FeatureSpan("CDS", 306, 402, 1, {"gene": ["OrfG"]})
    # Cohort partner has pref_bases=2 at 300 (gap 301..304) & suff_bases=2 at 408 (gap 400..407), 99 bases total
    sm_coh = {299: 0, 300: 1, 305: 2, 408: 1, 409: 2}
    for col in range(306, 400):
        sm_coh[col] = (col - 306) % 3
    f_coh = FeatureSpan("CDS", 299, 410, 1, {"gene": ["OrfG"]})
    aln_dummy = {"r0": "A" * 420, "r1": "A" * 420}
    cds_maps_coh = {
        "r0": [(f0_ref, sm0_ref, [(306, 402, sm0_ref)])],
        "r1": [(f_coh, sm_coh, [(299, 410, sm_coh)])],
    }
    p_ref, s_ref = _refine_edge_trims_from_cohort(
        0, 0, f0_ref, sm0_ref, 300, 409,
        "CDS_OrfG_300_300", 1, 300, 300, "CDS", "OrfG",
        aln_dummy, cds_maps_coh, {}, {}, {"r0": 420, "r1": 420}, 420,
    )
    assert (p_ref, s_ref) == (2, 2), (p_ref, s_ref)

    sense = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS
    ]

    def _run_6_modes(
        sub_dir: Path,
        raw_recs: List[ViralRecord],
        aln_recs: List[ViralRecord],
        bed_txt: str,
        tsv_txt: str,
        qc_txt: str,
        manifest_blocks: List[Dict[str, object]],
    ) -> None:
        sub_dir.mkdir(parents=True, exist_ok=True)
        fa_f, gff_f, afa_f = sub_dir / "r.fa", sub_dir / "r.gff", sub_dir / "a.fa"
        bed_f, tsv_f, qc_f, man_f = (
            sub_dir / "b.bed",
            sub_dir / "b.tsv",
            sub_dir / "q.tsv",
            sub_dir / "m.json",
        )
        write_fasta(raw_recs, fa_f)
        write_gff3(raw_recs, gff_f)
        write_fasta(aln_recs, afa_f)
        bed_f.write_text(bed_txt, encoding="utf-8")
        tsv_f.write_text(tsv_txt, encoding="utf-8")
        qc_f.write_text(qc_txt, encoding="utf-8")
        man_f.write_text(
            json.dumps(
                {
                    "block_mode": "union",
                    "reference_id": "ref",
                    "transforms": {},
                    "blocks": manifest_blocks,
                }
            ),
            encoding="utf-8",
        )
        for kw in (
            {"manifest_path": man_f, "qc_tsv_path": qc_f},
            {"manifest_path": man_f},
            {"blocks_tsv_path": tsv_f, "qc_tsv_path": qc_f},
            {"blocks_tsv_path": tsv_f},
            {"blocks_bed_path": bed_f, "qc_tsv_path": qc_f},
            {"blocks_bed_path": bed_f},
        ):
            vr = validate_alignment(
                afa_f, raw_path=fa_f, gff_path=gff_f, min_codon_consistency=100.0, **kw
            )
            assert vr["lossless_ok"] is True, kw
            assert vr["passed"] is False, (sub_dir.name, kw, vr)
            assert vr["overall_consistency_pct"] < 100.0, (sub_dir.name, kw, vr)

    # 2. End-to-end 6/6 reject: Right-edge suff_bases == 2 (+1 strand)
    rng1 = random.Random(9511)
    c1_s2, c2_s2 = _make_orf(rng1, 10), _make_orf(rng1, 10)
    orf_60_p = "ATG" + "".join(rng1.choice(sense) for _ in range(18)) + "GAA"
    orf_108_p = _make_orf(rng1, 36)
    orf_107_p = orf_108_p[:75] + orf_108_p[76:]
    _run_6_modes(
        tmp_path / "suff2_plus",
        [
            ViralRecord(
                "ref",
                seq=c1_s2 + c2_s2,
                features=[
                    FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 30, 60, 1, {"gene": ["Core2"]}),
                ],
            ),
            ViralRecord(
                "car_full_fs",
                seq=c1_s2 + orf_107_p + c2_s2,
                features=[
                    FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 30, 137, 1, {"gene": ["OrfC"]}),
                    FeatureSpan("CDS", 137, 167, 1, {"gene": ["Core2"]}),
                ],
            ),
            ViralRecord(
                "car_gap",
                seq=c1_s2 + orf_60_p[:58] + "A" + c2_s2,
                features=[
                    FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 30, 90, 1, {"gene": ["OrfC"]}),
                    FeatureSpan("CDS", 89, 119, 1, {"gene": ["Core2"]}),
                ],
            ),
        ],
        [
            ViralRecord("ref", seq=c1_s2 + "-" * 110 + c2_s2),
            ViralRecord("car_full_fs", seq=c1_s2 + orf_108_p[:75] + "-" + orf_108_p[76:] + "--" + c2_s2),
            ViralRecord("car_gap", seq=c1_s2 + orf_60_p[:58] + "-" * 51 + "A" + c2_s2),
        ],
        "ref\t0\t30\tCDS_Core1_0_30\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t30\t30\tCDS_OrfC_30_30\t1000\t+\tCDS\tOrfC\t.\n"
        "ref\t30\t60\tCDS_Core2_30_60\t1000\t+\tCDS\tCore2\t.\n",
        "block_name\tblock_type\taln_start\taln_end\tstrand\tpriority_gene\tcodon_fallback\n"
        "CDS_Core1_0_30\tCDS\t0\t30\t1\tCore1\t\n"
        "CDS_OrfC_30_30\tCDS\t30\t140\t1\tOrfC\t\n"
        "CDS_Core2_30_60\tCDS\t140\t170\t1\tCore2\t\n",
        "record_id\tblock_name\tref_start\tref_end\tclassification\n"
        "ref\tCDS_OrfC_30_30\t30\t30\tABSENT\n",
        [
            {"block_name": "CDS_Core1_0_30", "block_type": "CDS", "aln_start": 0, "aln_end": 30, "strand": 1, "ref_start": 0, "ref_end": 30, "priority_gene": "Core1"},
            {"block_name": "CDS_OrfC_30_30", "block_type": "CDS", "aln_start": 30, "aln_end": 140, "strand": 1, "ref_start": 30, "ref_end": 30, "priority_gene": "OrfC", "excluded_records": {"ref": "ABSENT"}},
            {"block_name": "CDS_Core2_30_60", "block_type": "CDS", "aln_start": 140, "aln_end": 170, "strand": 1, "ref_start": 30, "ref_end": 60, "priority_gene": "Core2"},
        ],
    )

    # 3. End-to-end 6/6 reject: Right-edge suff_bases == 2 (-1 strand)
    rng2 = random.Random(9512)
    c1_m, c2_m = _make_orf(rng2, 10), _make_orf(rng2, 10)
    # In minus strand, OrfC is 3'-to-5' left-to-right; 5' start "ATG" is on the right edge (RC = "CAT").
    # Give car_gap OrfC extending 1 nt into c2_m (c2_m[0] == "A"), so at col 139 (last_ci) RC base
    # corresponds to index 1 of OrfC (p_5p=1 -> raw_suff=(3-1)%3=2), with 51-col gap 88..139!
    orf_60_m_bio = "ATG" + "".join(rng2.choice(sense) for _ in range(18)) + "TAA"
    orf_60_m_rc = reverse_complement(orf_60_m_bio)  # ends with "CAT"; if c2_m[0]=="A", force index -1 to "A"
    c2_m_a = "A" + c2_m[1:]  # starts with "A"; RC of orf_60_m_bio[0]="A" is "T" at end -> use "TTG" or force "T"
    # Easier: pick sense start/codon so orf_60_m_rc[-1] == c2_m[0] ("A"), i.e. orf_60_m_bio[0] == "T" -> "TTG" + ...
    orf_60_m_bio = "TTG" + "".join(rng2.choice(sense) for _ in range(18)) + "TAA"
    orf_60_m_rc = reverse_complement(orf_60_m_bio)  # ends with "CAA" -> last base is "A" == c2_m_a[0]
    assert orf_60_m_rc[-1] == c2_m_a[0] == "A"
    orf_108_m_bio = "ATG" + "".join(rng2.choice(sense) for _ in range(34)) + "TAA"
    orf_108_m_rc = reverse_complement(orf_108_m_bio)
    orf_107_m_rc = orf_108_m_rc[:75] + orf_108_m_rc[76:]
    _run_6_modes(
        tmp_path / "suff2_minus",
        [
            ViralRecord(
                "ref",
                seq=c1_m + c2_m_a,
                features=[
                    FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 30, 60, 1, {"gene": ["Core2"]}),
                ],
            ),
            ViralRecord(
                "car_full_fs",
                seq=c1_m + orf_107_m_rc + c2_m_a,
                features=[
                    FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 30, 137, -1, {"gene": ["OrfC"]}),
                    FeatureSpan("CDS", 137, 167, 1, {"gene": ["Core2"]}),
                ],
            ),
            ViralRecord(
                "car_gap",
                seq=c1_m + orf_60_m_rc[:58] + "A" + c2_m_a,
                features=[
                    FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 30, 90, -1, {"gene": ["OrfC"]}),
                    FeatureSpan("CDS", 89, 119, 1, {"gene": ["Core2"]}),
                ],
            ),
        ],
        [
            ViralRecord("ref", seq=c1_m + "-" * 110 + c2_m_a),
            ViralRecord("car_full_fs", seq=c1_m + orf_108_m_rc[:75] + "-" + orf_108_m_rc[76:] + "--" + c2_m_a),
            ViralRecord("car_gap", seq=c1_m + orf_60_m_rc[:58] + "-" * 51 + "A" + c2_m_a),
        ],
        "ref\t0\t30\tCDS_Core1_0_30\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t30\t30\tCDS_OrfC_30_30\t1000\t-\tCDS\tOrfC\t.\n"
        "ref\t30\t60\tCDS_Core2_30_60\t1000\t+\tCDS\tCore2\t.\n",
        "block_name\tblock_type\taln_start\taln_end\tstrand\tpriority_gene\tcodon_fallback\n"
        "CDS_Core1_0_30\tCDS\t0\t30\t1\tCore1\t\n"
        "CDS_OrfC_30_30\tCDS\t30\t140\t-1\tOrfC\t\n"
        "CDS_Core2_30_60\tCDS\t140\t170\t1\tCore2\t\n",
        "record_id\tblock_name\tref_start\tref_end\tclassification\n"
        "ref\tCDS_OrfC_30_30\t30\t30\tABSENT\n",
        [
            {"block_name": "CDS_Core1_0_30", "block_type": "CDS", "aln_start": 0, "aln_end": 30, "strand": 1, "ref_start": 0, "ref_end": 30, "priority_gene": "Core1"},
            {"block_name": "CDS_OrfC_30_30", "block_type": "CDS", "aln_start": 30, "aln_end": 140, "strand": -1, "ref_start": 30, "ref_end": 30, "priority_gene": "OrfC", "excluded_records": {"ref": "ABSENT"}},
            {"block_name": "CDS_Core2_30_60", "block_type": "CDS", "aln_start": 140, "aln_end": 170, "strand": 1, "ref_start": 30, "ref_end": 60, "priority_gene": "Core2"},
        ],
    )

    # 4. End-to-end 6/6 reject: Left-edge pref_bases == 2 (+1 strand)
    rng3 = random.Random(9513)
    c1_p2, c2_p2 = _make_orf(rng3, 10), _make_orf(rng3, 10)
    orf_144_p2 = "AT" + "G" + "".join(rng3.choice(sense) for _ in range(46)) + "TAA"
    orf_192_p2 = _make_orf(rng3, 64)
    orf_192_fs_aln = orf_192_p2[:25] + "-" + orf_192_p2[26:30] + "--" + orf_192_p2[32:] + "--"
    orf_192_fs_raw = orf_192_fs_aln.replace("-", "")
    _run_6_modes(
        tmp_path / "pref2_plus",
        [
            ViralRecord(
                "ref",
                seq=c1_p2 + c2_p2,
                features=[
                    FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 30, 60, 1, {"gene": ["Core2"]}),
                ],
            ),
            ViralRecord(
                "car_full_fs",
                seq=c1_p2 + orf_192_fs_raw + c2_p2,
                features=[
                    FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 30, 30 + len(orf_192_fs_raw), 1, {"gene": ["OrfC"]}),
                    FeatureSpan("CDS", 30 + len(orf_192_fs_raw), 60 + len(orf_192_fs_raw), 1, {"gene": ["Core2"]}),
                ],
            ),
            ViralRecord(
                "car_gap",
                seq=c1_p2 + orf_144_p2[1:] + c2_p2,
                features=[
                    FeatureSpan("CDS", 0, 30, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", 29, 29 + 144, 1, {"gene": ["OrfC"]}),
                    FeatureSpan("CDS", 29 + 144, 29 + 144 + 30, 1, {"gene": ["Core2"]}),
                ],
            ),
        ],
        [
            ViralRecord("ref", seq=c1_p2 + "-" * 194 + c2_p2),
            ViralRecord("car_full_fs", seq=c1_p2 + orf_192_fs_aln + c2_p2),
            ViralRecord("car_gap", seq=c1_p2 + orf_144_p2[1:2] + "-" * 51 + orf_144_p2[2:] + c2_p2),
        ],
        "ref\t0\t30\tCDS_Core1_0_30\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t30\t30\tCDS_OrfC_30_30\t1000\t+\tCDS\tOrfC\t.\n"
        "ref\t30\t60\tCDS_Core2_30_60\t1000\t+\tCDS\tCore2\t.\n",
        "block_name\tblock_type\taln_start\taln_end\tstrand\tpriority_gene\tcodon_fallback\n"
        "CDS_Core1_0_30\tCDS\t0\t30\t1\tCore1\t\n"
        "CDS_OrfC_30_30\tCDS\t30\t224\t1\tOrfC\t\n"
        "CDS_Core2_30_60\tCDS\t224\t254\t1\tCore2\t\n",
        "record_id\tblock_name\tref_start\tref_end\tclassification\n"
        "ref\tCDS_OrfC_30_30\t30\t30\tABSENT\n",
        [
            {"block_name": "CDS_Core1_0_30", "block_type": "CDS", "aln_start": 0, "aln_end": 30, "strand": 1, "ref_start": 0, "ref_end": 30, "priority_gene": "Core1"},
            {"block_name": "CDS_OrfC_30_30", "block_type": "CDS", "aln_start": 30, "aln_end": 224, "strand": 1, "ref_start": 30, "ref_end": 30, "priority_gene": "OrfC", "excluded_records": {"ref": "ABSENT"}},
            {"block_name": "CDS_Core2_30_60", "block_type": "CDS", "aln_start": 224, "aln_end": 254, "strand": 1, "ref_start": 30, "ref_end": 60, "priority_gene": "Core2"},
        ],
    )










