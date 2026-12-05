"""
Unit and regression tests for Smart-Align v0.2.0 R-05:
  - HyPhy/PAML-clean --per-gene-dir quarantine (FRAMESHIFT_REPAIRED, DEGRADED, PREMATURE_STOP)
  - --include-defective-per-gene CLI & API opt-in
  - All-defective cluster skipping & manifest/QC/TSV exclusion logging
  - ABSENT ('---') non-carrier preservation
  - Truncated ortholog overlap relaxation & safe edit-distance-1 fuzzy matching (OFR3 -> ORF3)
  - Locus-based synonymous gene clustering & canonical non-numeric-suffixed filenames
"""
from __future__ import annotations

import csv
import json
import random
import shutil
from pathlib import Path
from typing import Dict, List

import pytest

from smart_align import (
    AlignedBlock,
    AlignmentResult,
    FeatureSpan,
    ViralRecord,
    align_file,
    align_genomes,
    write_alignment_outputs,
    write_per_gene_msas,
)
from smart_align.cli import build_parser, find_mafft
from smart_align.cli import main as cli_main
from smart_align.codon import reverse_complement, translate_dna
from smart_align.io import write_fasta, write_gff3
from smart_align.stitcher import _edit_distance_le_1

_STOP_CODONS = {"TAA", "TAG", "TGA"}


def _mafft() -> str:
    m = find_mafft()
    if not (shutil.which(m) or Path(m).is_file()):
        pytest.skip("MAFFT binary required")
    return m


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
    codons = ["ATG"] + [rng.choice(sense) for _ in range(max(0, n_codons - (2 if include_stop else 1)))]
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
        alts = by_aa.get(translate_dna(cod), [cod])
        if rng.random() < rate and len(alts) > 1:
            out.append(rng.choice([c for c in alts if c != cod]))
        else:
            out.append(cod)
    rem = len(dna) % 3
    if rem:
        out.append(dna[-rem:])
    return "".join(out)


def _read_fasta_map(path: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur = ""
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cur = ln[1:].strip().split()[0]
            seqs[cur] = ""
        elif cur:
            seqs[cur] += ln.strip()
    return seqs


def _assert_hyphy_clean(pg_dir: Path, gene: str, strip_stops: bool = True) -> Dict[str, str]:
    nt = _read_fasta_map(pg_dir / f"{gene}.fasta")
    aa = _read_fasta_map(pg_dir / f"{gene}.aa.fasta")
    assert set(nt.keys()) == set(aa.keys())
    lengths = {len(s) for s in nt.values()}
    assert len(lengths) == 1
    nt_len = next(iter(lengths))
    assert nt_len > 0 and nt_len % 3 == 0
    assert nt_len == 3 * len(next(iter(aa.values())))
    for rid, s in nt.items():
        for pos in range(0, nt_len, 3):
            cod = s[pos : pos + 3]
            assert not ("-" in cod and cod != "---"), f"Split-codon gap '{cod}' in {gene} {rid}"
    if strip_stops:
        for rid, s_aa in aa.items():
            assert "*" not in s_aa, f"Stop '*' present in {gene}.aa.fasta for {rid}"
    else:
        for rid, s_aa in aa.items():
            ug = s_aa.replace("-", "")
            if ug:
                assert "*" not in ug[:-1], f"Internal '*' present in {gene}.aa.fasta for {rid}"
    return nt


def test_edit_distance_le_1_safe_gene_matching() -> None:
    assert _edit_distance_le_1("OFR3", "ORF3") is True
    assert _edit_distance_le_1("ofr3", "ORF3") is True
    assert _edit_distance_le_1("Spyke", "Spike") is True
    assert _edit_distance_le_1("Enevlope", "Envelope") is True

    # Must reject paralog/gene-index suffixes, digit differences, and <4-char names
    for a, b in (
        ("ORF1a", "ORF1b"),
        ("ORF3", "ORF6"),
        ("ORF3", "ORF3a"),
        ("NS4A", "NS4B"),
        ("UL10", "UL11"),
        ("NS2A", "NS3A"),
        ("ORF3", "ORF13"),
        ("Env", "Enb"),
        ("gag", "gap"),
    ):
        assert _edit_distance_le_1(a, b) is False, f"Expected False for {a!r} vs {b!r}"


def test_cli_parser_has_include_defective_per_gene_default_false() -> None:
    parser = build_parser()
    args_def = parser.parse_args(["in.gb", "-o", "out"])
    assert args_def.include_defective_per_gene is False
    args_opt = parser.parse_args(["in.gb", "-o", "out", "--include-defective-per-gene"])
    assert args_opt.include_defective_per_gene is True


def test_quarantine_frameshift_degraded_premature_stop_and_absent_retention(tmp_path: Path) -> None:
    mafft = _mafft()
    rng = random.Random(50501)
    u5, igr, u3 = _dna(rng, 20), _dna(rng, 20), _dna(rng, 20)
    orf1 = _make_orf(rng, 35, include_stop=True)  # 105 nt
    orf2 = _make_orf(rng, 30, include_stop=True)  # 90 nt

    # Build cohort:
    # - r_ref: intact G1 + G2
    # - r_ok: intact synonymous G1 + G2
    # - r_fs: 1-nt deletion in G1 (FRAMESHIFT_REPAIRED) + intact G2
    # - r_stop: internal TAA stop at codon 10 in G1 (PREMATURE_STOP) + intact G2
    # - r_deg: >=55% N + 4-nt insertion in G1 (DEGRADED) + intact G2
    # - r_abs: intact G1 + missing G2 (ABSENT)
    g1_ok = _mutate_synonymous(rng, orf1[:-3], 0.15) + "TAA"
    g1_fs = orf1[:36] + orf1[37:]
    g1_stop = orf1[:30] + "TAA" + orf1[33:]
    g1_deg = orf1[:24] + "ACGT" + ("N" * 65) + orf1[89:]
    g2_ok = _mutate_synonymous(rng, orf2[:-3], 0.15) + "TAA"

    recs = [
        ViralRecord(
            "r_ref",
            seq=u5 + orf1 + igr + orf2 + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(orf1), 1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", 40 + len(orf1), 40 + len(orf1) + len(orf2), 1, qualifiers={"gene": ["G2"]}),
            ],
        ),
        ViralRecord(
            "r_ok",
            seq=u5 + g1_ok + igr + g2_ok + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(g1_ok), 1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", 40 + len(g1_ok), 40 + len(g1_ok) + len(g2_ok), 1, qualifiers={"gene": ["G2"]}),
            ],
        ),
        ViralRecord(
            "r_fs",
            seq=u5 + g1_fs + igr + g2_ok + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(g1_fs), 1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", 40 + len(g1_fs), 40 + len(g1_fs) + len(g2_ok), 1, qualifiers={"gene": ["G2"]}),
            ],
        ),
        ViralRecord(
            "r_stop",
            seq=u5 + g1_stop + igr + g2_ok + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(g1_stop), 1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", 40 + len(g1_stop), 40 + len(g1_stop) + len(g2_ok), 1, qualifiers={"gene": ["G2"]}),
            ],
        ),
        ViralRecord(
            "r_deg",
            seq=u5 + g1_deg + igr + g2_ok + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(g1_deg), 1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", 40 + len(g1_deg), 40 + len(g1_deg) + len(g2_ok), 1, qualifiers={"gene": ["G2"]}),
            ],
        ),
        ViralRecord(
            "r_abs",
            seq=u5 + g1_ok + igr + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(g1_ok), 1, qualifiers={"gene": ["G1"]}),
            ],
        ),
    ]

    raw_fa = tmp_path / "cohort.fasta"
    raw_gff = tmp_path / "cohort.gff3"
    write_fasta(recs, raw_fa)
    write_gff3(recs, raw_gff)

    # 1. Default clean mode via CLI
    pg_clean = tmp_path / "pg_clean"
    man_clean = tmp_path / "man_clean.json"
    rc = cli_main(
        [
            str(raw_fa),
            "--gff",
            str(raw_gff),
            "-r",
            "r_ref",
            "-o",
            str(tmp_path / "aln_clean"),
            "--per-gene-dir",
            str(pg_clean),
            "--strip-stops",
            "--manifest",
            str(man_clean),
            "--mafft-path",
            mafft,
            "-t",
            "2",
        ]
    )
    assert rc == 0
    # Never write *.all.fasta directly inside per_gene_dir
    assert not list(pg_clean.glob("*.all.fasta"))

    nt_g1 = _assert_hyphy_clean(pg_clean, "G1", strip_stops=True)
    for rid in ("r_ref", "r_ok", "r_abs"):
        assert nt_g1[rid].replace("-", "") != ""
    for rid in ("r_fs", "r_stop", "r_deg"):
        assert set(nt_g1[rid]) == {"-"}, f"Expected {rid} quarantined in G1, got {nt_g1[rid]}"

    # ABSENT record r_abs in G2 stays all-gap and is NOT flagged as defective
    nt_g2 = _assert_hyphy_clean(pg_clean, "G2", strip_stops=True)
    assert set(nt_g2["r_abs"]) == {"-"}

    man = json.loads(man_clean.read_text(encoding="utf-8"))
    excl_list = man["qc_summary"]["per_gene_excluded"]
    assert man["per_gene_excluded"] == excl_list
    excl_by_id = {(e["gene"], e["record_id"]): e["reason"] for e in excl_list}
    assert excl_by_id[("G1", "r_fs")] == "FRAMESHIFT_REPAIRED"
    assert excl_by_id[("G1", "r_stop")] == "PREMATURE_STOP"
    assert excl_by_id[("G1", "r_deg")] == "DEGRADED"
    assert ("G2", "r_abs") not in excl_by_id
    assert (pg_clean / "per_gene_excluded.tsv").is_file()
    tsv_rows = list(csv.DictReader((pg_clean / "per_gene_excluded.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert {(r["gene"], r["record_id"]) for r in tsv_rows} == {("G1", "r_fs"), ("G1", "r_stop"), ("G1", "r_deg")}

    # 2. Opt-in --include-defective-per-gene via CLI restores r_fs and r_stop
    pg_inc = tmp_path / "pg_inc"
    man_inc = tmp_path / "man_inc.json"
    rc_inc = cli_main(
        [
            str(raw_fa),
            "--gff",
            str(raw_gff),
            "-r",
            "r_ref",
            "-o",
            str(tmp_path / "aln_inc"),
            "--per-gene-dir",
            str(pg_inc),
            "--strip-stops",
            "--include-defective-per-gene",
            "--manifest",
            str(man_inc),
            "--mafft-path",
            mafft,
            "-t",
            "2",
        ]
    )
    assert rc_inc == 0
    nt_g1_inc = _read_fasta_map(pg_inc / "G1.fasta")
    aa_g1_inc = _read_fasta_map(pg_inc / "G1.aa.fasta")
    assert nt_g1_inc["r_fs"].replace("-", "") != ""
    assert "*" in aa_g1_inc["r_stop"]
    man_inc_data = json.loads(man_inc.read_text(encoding="utf-8"))
    assert man_inc_data["per_gene_excluded"] == []
    assert not (pg_inc / "per_gene_excluded.tsv").exists()


def test_per_gene_aln_qc_catches_unannotated_and_paramyxo_style_frameshift(tmp_path: Path) -> None:
    """Quarantines defective sequences detected inside write_per_gene_msas align_codon_block."""
    mafft = _mafft()
    rng = random.Random(50502)
    u5, u3 = _dna(rng, 20), _dna(rng, 20)
    part1 = _make_orf(rng, 20, include_stop=False)[:-3] + "AAA"  # 60 nt
    part2 = _make_orf(rng, 20, include_stop=True)               # 60 nt
    v_joined = part1 + part2[1:]  # 119 nt (joined +1 slippage = 120 nt)
    # Unjoined 119-nt V-like CDS (triggers Case-3 frameshift repair inside write_per_gene_msas)
    v_unjoined = part1 + part2[1:]

    recs = [
        ViralRecord(
            "v_ref",
            seq=u5 + v_joined + u3,
            features=[
                FeatureSpan(
                    "CDS",
                    20,
                    20 + len(v_joined),
                    1,
                    sub_locations=[(20, 20 + len(part1)), (20 + len(part1) - 1, 20 + len(v_joined))],
                    qualifiers={"gene": ["V_gene"]},
                )
            ],
        ),
        ViralRecord(
            "v_ok",
            seq=u5 + _mutate_synonymous(rng, part1[:-3], 0.15) + "AAA" + ("ATG" + _mutate_synonymous(rng, part2[3:-3], 0.15) + "TAA")[1:] + u3,
            features=[
                FeatureSpan(
                    "CDS",
                    20,
                    20 + len(v_joined),
                    1,
                    sub_locations=[(20, 20 + len(part1)), (20 + len(part1) - 1, 20 + len(v_joined))],
                    qualifiers={"gene": ["V_gene"]},
                )
            ],
        ),
        ViralRecord(
            "v_unjoined",
            seq=u5 + v_unjoined + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(v_unjoined), 1, qualifiers={"gene": ["V_gene"]}),
            ],
        ),
    ]
    res = align_genomes(recs, reference=recs[0], mafft_bin=mafft, threads=2)
    pg_dir = tmp_path / "pg"
    write_alignment_outputs(res, recs, tmp_path / "out", per_gene_dir=pg_dir, strip_stops=True, mafft_bin=mafft)
    nt = _assert_hyphy_clean(pg_dir, "V_gene", strip_stops=True)
    assert set(nt["v_unjoined"]) == {"-"}
    assert nt["v_ref"].replace("-", "") != ""
    assert nt["v_ok"].replace("-", "") != ""
    assert any(e["record_id"] == "v_unjoined" and e["reason"] == "FRAMESHIFT_REPAIRED" for e in res.summary_report["per_gene_excluded"])


def test_all_defective_cluster_skips_writing_fasta_and_strips_all_gap_cols(tmp_path: Path) -> None:
    mafft = _mafft()
    rng = random.Random(50503)
    orf = _make_orf(rng, 25, include_stop=True)  # 75 nt
    # Synthetic AlignmentResult where all records in BadGene have premature stops,
    # and GoodGene has one defective record with a 3-nt insertion whose all-gap column must be stripped.
    bad_seq = orf[:18] + "TAA" + orf[21:]
    # Build aligned blocks directly so s2's GoodGene is tagged PREMATURE_STOP with a 3-nt insertion
    aln_r1 = orf[:30] + "---" + orf[30:] + bad_seq
    aln_r2 = orf[:30] + "GCT" + orf[30:] + bad_seq
    blk_good = AlignedBlock(
        name="CDS_GoodGene",
        block_type="CDS",
        aligned_seqs={"s1": aln_r1[:78], "s2": aln_r2[:78]},
        aligned_length=78,
        ref_start=0,
        ref_end=75,
        strand=1,
        reading_frame=0,
        metrics={
            "gene_name": "GoodGene",
            "stop_cols": [75, 76, 77],
            "qc_per_seq": {
                "s1": {"classification": "INTACT", "internal_stops": 0},
                "s2": {"classification": "PREMATURE_STOP", "internal_stops": 1},
            },
        },
    )
    blk_bad = AlignedBlock(
        name="CDS_BadGene",
        block_type="CDS",
        aligned_seqs={"s1": aln_r1[78:], "s2": aln_r2[78:]},
        aligned_length=75,
        ref_start=75,
        ref_end=150,
        strand=1,
        reading_frame=0,
        metrics={
            "gene_name": "BadGene",
            "stop_cols": [72, 73, 74],
            "qc_per_seq": {
                "s1": {"classification": "PREMATURE_STOP", "internal_stops": 1},
                "s2": {"classification": "PREMATURE_STOP", "internal_stops": 1},
            },
        },
    )
    rec_aln_1 = ViralRecord(
        "s1",
        seq=aln_r1,
        features=[
            FeatureSpan("CDS", 0, 78, 1, qualifiers={"gene": ["GoodGene"]}),
            FeatureSpan("CDS", 78, 153, 1, qualifiers={"gene": ["BadGene"]}),
        ],
    )
    rec_aln_2 = ViralRecord(
        "s2",
        seq=aln_r2,
        features=[
            FeatureSpan("CDS", 0, 78, 1, qualifiers={"gene": ["GoodGene"]}),
            FeatureSpan("CDS", 78, 153, 1, qualifiers={"gene": ["BadGene"]}),
        ],
    )
    res = AlignmentResult(
        records=[rec_aln_1, rec_aln_2],
        blocks=[blk_good, blk_bad],
        alignment_length=len(aln_r1),
        summary_report={"reference_id": "s1"},
    )
    pg_dir = tmp_path / "pg_skip"
    written = write_per_gene_msas(res, pg_dir, strip_stops=True, mafft_bin=mafft)
    assert "GoodGene.fasta" in written
    assert "BadGene.fasta" not in written
    assert not (pg_dir / "BadGene.fasta").exists()
    assert not (pg_dir / "BadGene.aa.fasta").exists()

    nt_good = _assert_hyphy_clean(pg_dir, "GoodGene", strip_stops=True)
    # s2 had 3-nt insertion; after s2 quarantine, GoodGene should have 0 all-gap codon columns (len == 72, no '---')
    assert set(nt_good["s2"]) == {"-"}
    assert "---" not in nt_good["s1"]
    assert len(nt_good["s1"]) == 72

    excl = res.summary_report["per_gene_excluded"]
    bad_entries = [e for e in excl if e["gene"] == "BadGene"]
    assert len(bad_entries) == 2
    assert all(e["cluster_skipped"] is True for e in bad_entries)


def test_truncated_ortholog_ofr3_and_5p_start_relaxation(tmp_path: Path) -> None:
    """Truncated MK796238-like OFR3 (42% of seed) joins ORF3 without dragging post-stop sequence."""
    mafft = _mafft()
    rng = random.Random(50504)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    orf3_full = _make_orf(rng, 80, include_stop=True)  # 240 nt
    # Truncated intact OFR3: first 34 codons + TAA = 105 nt (105 / 240 = 43.75% < 50%!),
    # followed by non-coding post-stop sequence with multiple frame-0 stop codons and 1-nt shift
    ofr3_trunc = orf3_full[:102] + "TAA"  # 105 nt (>30 nt, <50% of 240 nt)
    post_stop_junk = "TAATAGTGAA" + orf3_full[115:]  # has stops and 1-nt frame shift
    # Also test a truncated ortholog with generic name matching by 5' start coordinate
    trunc_5p = orf3_full[:99] + "TAA"  # 102 nt (42.5%)

    recs = [
        ViralRecord(
            "pedv_ref",
            seq=u5 + orf3_full + u3,
            features=[FeatureSpan("CDS", 25, 25 + len(orf3_full), 1, qualifiers={"gene": ["ORF3"]})],
        ),
        ViralRecord(
            "pedv_ok",
            seq=u5 + _mutate_synonymous(rng, orf3_full[:-3], 0.15) + "TAA" + u3,
            features=[FeatureSpan("CDS", 25, 25 + len(orf3_full), 1, qualifiers={"gene": ["ORF3"]})],
        ),
        ViralRecord(
            "pedv_ofr3",
            seq=u5 + ofr3_trunc + post_stop_junk + u3,
            features=[FeatureSpan("CDS", 25, 25 + len(ofr3_trunc), 1, qualifiers={"gene": ["OFR3"]})],
        ),
        ViralRecord(
            "pedv_5p",
            seq=u5 + trunc_5p + post_stop_junk[3:] + u3,
            features=[FeatureSpan("CDS", 25, 25 + len(trunc_5p), 1, qualifiers={"product": ["hypothetical protein"]})],
        ),
    ]
    res = align_genomes(recs, reference=recs[0], mafft_bin=mafft, threads=2)
    pg_dir = tmp_path / "pg_orf3"
    written = write_per_gene_msas(res, pg_dir, strip_stops=True, mafft_bin=mafft)
    nt_files = [k for k in written if k.endswith(".fasta") and not k.endswith(".aa.fasta")]
    assert nt_files == ["ORF3.fasta"], f"Expected only ORF3.fasta, got {nt_files}"
    nt = _assert_hyphy_clean(pg_dir, "ORF3", strip_stops=True)
    # Truncated intact orthologs retained at exact truncated coding length (102 nt and 99 nt after stop strip)
    assert len(nt["pedv_ofr3"].replace("-", "")) == 102
    assert len(nt["pedv_5p"].replace("-", "")) == 99


def test_locus_synonymous_clustering_canonical_names_and_distinct_isoforms(tmp_path: Path) -> None:
    """
    HAdV-C-like synonymous annotations coalesce into canonical files without numeric-suffix
    fragmentation, while distinct overlapping frames and splice isoforms remain separate.
    """
    mafft = _mafft()
    rng = random.Random(50505)
    u5, igr, u3 = _dna(rng, 20), _dna(rng, 25), _dna(rng, 20)
    # Gene1: Pol + overlapping alt-frame AltP (must stay separate!)
    # Make a short alt-frame ORF inside pol without stops (in +1 frame)
    safe_cods = ("GCT", "GCC", "ACC", "ACA", "GGA", "GGC")
    host_mid = "".join(rng.choice(safe_cods) for _ in range(30))  # 90 nt
    host = _make_orf(rng, 10, include_stop=False) + host_mid + _make_orf(rng, 10, include_stop=True)  # 150 nt
    # Gene2: E4 ORF6/7 (2 exons) + E4 ORF3 (1 exon) + E1A (2 splice isoforms)
    e4_ex1 = _make_orf(rng, 20, include_stop=False)  # 60 nt
    e4_intron = _dna(rng, 20)
    e4_ex2 = _make_orf(rng, 20, include_stop=True)   # 60 nt
    e4_orf3 = _make_orf(rng, 35, include_stop=True)  # 105 nt

    # Build 3 records with synonymous names and a truncated Early 4 ORF6/7 exon-2-only ortholog
    seq_base = u5 + host + igr + e4_ex1 + e4_intron + e4_ex2 + igr + e4_orf3 + u3
    h_s = len(u5)
    e67_1s, e67_1e = h_s + len(host) + len(igr), h_s + len(host) + len(igr) + len(e4_ex1)
    e67_2s, e67_2e = e67_1e + len(e4_intron), e67_1e + len(e4_intron) + len(e4_ex2)
    o3_s, o3_e = e67_2e + len(igr), e67_2e + len(igr) + len(e4_orf3)

    recs = [
        ViralRecord(
            "adv_ref",
            seq=seq_base,
            features=[
                FeatureSpan("CDS", h_s, h_s + len(host), 1, qualifiers={"gene": ["pol"]}),
                FeatureSpan("CDS", h_s + 31, h_s + 115, 1, qualifiers={"gene": ["AltP"]}),
                FeatureSpan(
                    "CDS",
                    e67_1s,
                    e67_2e,
                    1,
                    sub_locations=[(e67_1s, e67_1e), (e67_2s, e67_2e)],
                    qualifiers={"gene": ["E4 ORF6/7"]},
                ),
                FeatureSpan("CDS", o3_s, o3_e, 1, qualifiers={"gene": ["E4 ORF3"]}),
            ],
        ),
        ViralRecord(
            "adv_syn",
            seq=seq_base,
            features=[
                # Synonymous E2B / DNA polymerase + alt isoform E2B hypothetical
                FeatureSpan("CDS", h_s, h_s + len(host), 1, qualifiers={"gene": ["E2B"], "product": ["DNA polymerase"]}),
                FeatureSpan("CDS", h_s + 31, h_s + 115, 1, qualifiers={"gene": ["AltP"]}),
                # Generic E4 with product identifying ORF6/7 vs ORF3
                FeatureSpan(
                    "CDS",
                    e67_1s,
                    e67_2e,
                    1,
                    sub_locations=[(e67_1s, e67_1e), (e67_2s, e67_2e)],
                    qualifiers={"gene": ["E4"], "product": ["E4 orf6/7 protein"]},
                ),
                FeatureSpan("CDS", o3_s, o3_e, 1, qualifiers={"gene": ["E4"], "product": ["E4 control protein orf3"]}),
            ],
        ),
        ViralRecord(
            "adv_trunc",
            seq=seq_base,
            features=[
                FeatureSpan("CDS", h_s, h_s + len(host), 1, qualifiers={"product": ["DNA polymerase"]}),
                FeatureSpan("CDS", e67_2s, e67_2e, 1, qualifiers={"product": ["Early 4 ORF6/7 control protein"]}),
                FeatureSpan("CDS", o3_s, o3_e, 1, qualifiers={"product": ["E4 control protein orf3"]}),
            ],
        ),
    ]
    res = align_genomes(recs, reference=recs[0], overlap_mode="primary", priority_genes=["pol"], mafft_bin=mafft, threads=2)
    pg_dir = tmp_path / "pg_adeno"
    written = write_per_gene_msas(res, pg_dir, strip_stops=True, mafft_bin=mafft)
    nt_files = sorted(k for k in written if k.endswith(".fasta") and not k.endswith(".aa.fasta"))
    assert nt_files == ["AltP.fasta", "E4_ORF3.fasta", "E4_ORF6_7.fasta", "pol.fasta"], nt_files
    for g in ("AltP", "E4_ORF3", "E4_ORF6_7", "pol"):
        _assert_hyphy_clean(pg_dir, g, strip_stops=True)

    # Verify reverse-strand truncated orthologs also match 5' start within <= 15 cols
    orf_rev = _make_orf(rng, 40, include_stop=True)  # 120 nt
    rc_rev = reverse_complement(orf_rev)
    r_rev1 = ViralRecord("rev1", seq=u5 + rc_rev + u3, features=[FeatureSpan("CDS", 20, 20 + len(rc_rev), -1, qualifiers={"gene": ["RevG"]})])
    # Truncated at 3' end (genomic start + 66 -> 54 nt = 45% < 50%, matching 5' end at 20+len(rc_rev))
    r_rev2 = ViralRecord("rev2", seq=u5 + rc_rev + u3, features=[FeatureSpan("CDS", 20 + 66, 20 + len(rc_rev), -1, qualifiers={"product": ["hypothetical protein"]})])
    res_rev = align_genomes([r_rev1, r_rev2], reference=r_rev1, mafft_bin=mafft)
    pg_rev = tmp_path / "pg_rev"
    written_rev = write_per_gene_msas(res_rev, pg_rev, strip_stops=True, mafft_bin=mafft)
    nt_rev_files = [k for k in written_rev if k.endswith(".fasta") and not k.endswith(".aa.fasta")]
    assert nt_rev_files == ["RevG.fasta"]


def test_segmented_per_gene_excluded_propagates_to_manifest(tmp_path: Path) -> None:
    mafft = _mafft()
    rng = random.Random(50506)
    s1_orf = _make_orf(rng, 25, include_stop=True)
    s2_orf = _make_orf(rng, 28, include_stop=True)
    s1_stop = s1_orf[:21] + "TAA" + s1_orf[24:]
    pad1a, pad1b = _dna(rng, 25), _dna(rng, 25)
    pad2a, pad2b = _dna(rng, 25), _dna(rng, 25)
    recs = [
        ViralRecord("seg1_ref", seq=pad1a + s1_orf + pad1b, features=[FeatureSpan("CDS", 25, 25 + len(s1_orf), 1, qualifiers={"gene": ["Seg1G"]})]),
        ViralRecord("seg1_stop", seq=pad1a + s1_stop + pad1b, features=[FeatureSpan("CDS", 25, 25 + len(s1_stop), 1, qualifiers={"gene": ["Seg1G"]})]),
        ViralRecord("seg2_ref", seq=pad2a + s2_orf + pad2b, features=[FeatureSpan("CDS", 25, 25 + len(s2_orf), 1, qualifiers={"gene": ["Seg2G"]})]),
        ViralRecord("seg2_ok", seq=pad2a + _mutate_synonymous(rng, s2_orf[:-3], 0.15) + "TAA" + pad2b, features=[FeatureSpan("CDS", 25, 25 + len(s2_orf), 1, qualifiers={"gene": ["Seg2G"]})]),
    ]
    fa = tmp_path / "seg.fasta"
    gff = tmp_path / "seg.gff3"
    write_fasta(recs, fa)
    write_gff3(recs, gff)
    pg_dir = tmp_path / "pg_seg"
    man_p = tmp_path / "seg_man.json"
    res = align_file(
        fa,
        gff_file=gff,
        reference_id="seg1_ref,seg2_ref",
        output_prefix=tmp_path / "seg_out",
        segmented=True,
        per_gene_dir=pg_dir,
        strip_stops=True,
        manifest=man_p,
        mafft_bin=mafft,
        threads=2,
    )
    assert any(e["record_id"] == "seg1_stop" and e["reason"] == "PREMATURE_STOP" for e in res.summary_report["per_gene_excluded"])
    man = json.loads(man_p.read_text(encoding="utf-8"))
    assert man["qc_summary"]["per_gene_excluded_count"] >= 1
    assert any(e["record_id"] == "seg1_stop" for e in man["per_gene_excluded"])
    _assert_hyphy_clean(pg_dir / "seg1_ref", "Seg1G", strip_stops=True)
    _assert_hyphy_clean(pg_dir / "seg2_ref", "Seg2G", strip_stops=True)
