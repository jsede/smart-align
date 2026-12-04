"""Tier 2 opaque-box boundary, error & corner-case E2E tests for M4 (F13-F15: 15 tests) & M5 (F16: 5 tests)."""
from __future__ import annotations

import csv
import json
import random
import shutil
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import pytest
from tests.e2e.conftest import build_path_without
from tests.e2e.helpers import (
    SAFE_3FRAME_CODONS,
    ParsedFeature,
    ParsedRecord,
    audit_codon_consistency,
    generate_dna,
    generate_random_orf,
    generate_terminal_stop_panel,
    mutate_orf_synonymous,
    parse_fasta_independent,
    parse_nexus_sets_and_verify,
    translate_dna_independent,
    verify_blocks_bed_and_tsv,
    verify_lossless_fasta,
    verify_per_gene_dir,
    verify_qc_tsv,
    write_fasta_file,
    write_genbank_file,
    write_gff3_file,
)


def _isolated_path_without(excluded_tools: Sequence[str], work_dir: Path) -> str:
    """Wrap build_path_without and add POSIX utilities required by Homebrew mafft."""
    iso_bin = build_path_without(excluded_tools, work_dir, include_real_mafft=True)
    excluded = set(excluded_tools)
    for extra in (
        "dirname",
        "basename",
        "grep",
        "expr",
        "head",
        "tail",
        "cut",
        "wc",
        "sort",
        "uniq",
        "mv",
        "cp",
        "mkdir",
        "printf",
    ):
        if extra in excluded:
            continue
        found = shutil.which(extra)
        if found and not (iso_bin / extra).exists():
            (iso_bin / extra).symlink_to(found)
    return str(iso_bin)


def _make_multi_gene_panel(seed: int = 21400, n_seqs: int = 4, n_codons: int = 40) -> List[ParsedRecord]:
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
# F13 (Feature #14, M4): Per-Gene, NEXUS Partitions & BED/TSV Edge Cases (5)
# ------------------------------------------------------------------------------


@pytest.mark.m4
def test_t2_f14_01_per_gene_dir_sanitizes_slash_and_spaces(tmp_path: Path, run_smart_align) -> None:
    """T2-F14-01: Gene name containing '/' and spaces sanitizes cleanly in --per-gene-dir without path traversal."""
    rng = random.Random(21401)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    orf = generate_random_orf(rng, 40)
    recs: List[ParsedRecord] = []
    for i in range(3):
        g = orf if i == 0 else mutate_orf_synonymous(rng, orf, 0.15)
        if i == 2:
            g = g[:24] + g[27:]
        recs.append(
            ParsedRecord(
                f"iso_{i+1}",
                f"iso_{i+1}",
                f"iso_{i+1}",
                u5 + g + u3,
                [ParsedFeature("CDS", 30, 30 + len(g), strand=1, qualifiers={"gene": ["spike/S1 glycoprotein"]})],
            )
        )
    in_gb = write_genbank_file(tmp_path / "slash_gene.gb", recs)
    out_p = tmp_path / "out_pg"
    pg_dir = tmp_path / "genes"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--per-gene-dir", str(pg_dir)])
    assert proc.returncode == 0, proc.stderr

    verify_lossless_fasta({r.id: r.seq for r in recs}, parse_fasta_independent(Path(f"{out_p}.fasta")))
    assert not any(p.is_dir() for p in pg_dir.iterdir())
    assert not (pg_dir / "spike").exists()
    assert all("/" not in p.name for p in pg_dir.iterdir())
    parsed = verify_per_gene_dir(pg_dir, expected_genes=None, strip_stops=False)
    assert any("spike" in k.lower() and "s1" in k.lower() and "glycoprotein" in k.lower() for k in parsed)


@pytest.mark.m4
def test_t2_f14_02_per_gene_dir_stitches_ribosomal_slippage_orf1ab(tmp_path: Path, run_smart_align) -> None:
    """T2-F14-02: Ribosomal slippage ORF1ab (2 segments, 1-nt overlap) stitches into 1 full-length per-gene MSA."""
    rng = random.Random(21402)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    seg1_base = generate_random_orf(rng, 30, include_stop=False)  # 90 nt
    seg1_base = seg1_base[:-3] + "AAA"  # preserve slippage site
    seg2_base = generate_random_orf(rng, 30, include_stop=True)   # 90 nt starting ATG, ending TAA
    recs: List[ParsedRecord] = []
    for i in range(3):
        s1 = seg1_base if i == 0 else mutate_orf_synonymous(rng, seg1_base[:-3], 0.15) + "AAA"
        s2 = seg2_base if i == 0 else "ATG" + mutate_orf_synonymous(rng, seg2_base[3:], 0.15)
        if i == 2:
            s2 = s2[:24] + s2[27:]  # 3-nt codon deletion in seg2
        # 1-nt overlap between seg1[-1] ('A') and seg2[0] ('A')
        joined = s1 + s2[1:]
        p0 = len(u5)
        recs.append(
            ParsedRecord(
                f"iso_{i+1}",
                f"iso_{i+1}",
                f"iso_{i+1}",
                u5 + joined + u3,
                [
                    ParsedFeature(
                        "CDS",
                        p0,
                        p0 + len(joined),
                        strand=1,
                        sub_locations=[(p0, p0 + len(s1)), (p0 + len(s1) - 1, p0 + len(joined))],
                        qualifiers={"gene": ["ORF1ab"]},
                    )
                ],
            )
        )
    in_gb = write_genbank_file(tmp_path / "prf_pg.gb", recs)
    out_p = tmp_path / "out_prf_pg"
    pg_dir = tmp_path / "genes"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--per-gene-dir", str(pg_dir)])
    assert proc.returncode == 0, proc.stderr

    verify_lossless_fasta({r.id: r.seq for r in recs}, parse_fasta_independent(Path(f"{out_p}.fasta")))
    parsed = verify_per_gene_dir(pg_dir, expected_genes=["ORF1ab"], strip_stops=False)
    orf1ab_keys = [k for k in parsed if "orf1ab" in k.lower()]
    assert len(orf1ab_keys) == 1, f"Expected 1 stitched ORF1ab MSA, got {orf1ab_keys}"
    nt_map, aa_map = parsed[orf1ab_keys[0]]
    assert len(nt_map["iso_1"].replace("-", "")) == 180
    assert len(nt_map["iso_3"].replace("-", "")) == 177
    assert len(aa_map["iso_1"].replace("-", "")) == 60


@pytest.mark.m4
def test_t2_f14_03_strip_stops_preserves_sense_codon_on_3p_partial(tmp_path: Path, run_smart_align) -> None:
    """T2-F14-03: --strip-stops removes terminal stops on complete seqs without truncating 3'-partial sense codons."""
    recs = generate_terminal_stop_panel(random.Random(21403), genetic_code=1)
    p_feat = recs[3].features[0]
    expected_partial_orf = recs[3].seq[p_feat.start : p_feat.end]
    in_gb = write_genbank_file(tmp_path / "strip_partial.gb", recs)
    out_p = tmp_path / "out_sp"
    pg_dir = tmp_path / "genes"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--per-gene-dir", str(pg_dir), "--strip-stops"])
    assert proc.returncode == 0, proc.stderr

    parsed = verify_per_gene_dir(pg_dir, expected_genes=["TermTest"], strip_stops=True)
    nt_map, _aa_map = next(iter(parsed.values()))
    assert len(nt_map["seq1"].replace("-", "")) == 75
    assert len(nt_map["seq2"].replace("-", "")) == 90
    assert len(nt_map["seq3"].replace("-", "")) == 81
    assert nt_map["seq4_partial"].replace("-", "") == expected_partial_orf
    assert len(nt_map["seq4_partial"].replace("-", "")) == 84


@pytest.mark.m4
def test_t2_f14_04_partitions_zero_length_non_coding_abutting_cds(tmp_path: Path, run_smart_align) -> None:
    """T2-F14-04: Abutting CDSs with zero-length UTRs/IGR emit valid disjoint 1..L NEXUS charsets."""
    rng = random.Random(21404)
    orf1 = generate_random_orf(rng, 30)
    orf2 = generate_random_orf(rng, 30)
    recs: List[ParsedRecord] = []
    for i in range(3):
        g1 = orf1 if i == 0 else mutate_orf_synonymous(rng, orf1, 0.15)
        g2 = orf2 if i == 0 else mutate_orf_synonymous(rng, orf2, 0.15)
        if i == 2:
            g1 = g1[:18] + g1[21:]
        recs.append(
            ParsedRecord(
                f"iso_{i+1}",
                f"iso_{i+1}",
                f"iso_{i+1}",
                g1 + g2,
                [
                    ParsedFeature("CDS", 0, len(g1), strand=1, qualifiers={"gene": ["Gene1"]}),
                    ParsedFeature("CDS", len(g1), len(g1) + len(g2), strand=1, qualifiers={"gene": ["Gene2"]}),
                ],
            )
        )
    in_gb = write_genbank_file(tmp_path / "abut_nex.gb", recs)
    out_p = tmp_path / "out_anex"
    nex_p = tmp_path / "parts.nex"
    bed_p = tmp_path / "b.bed"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--partitions", str(nex_p), "--blocks-bed", str(bed_p), "--blocks-tsv", str(tsv_p)]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    aln_len = len(next(iter(aln.values())))
    b_rows = verify_blocks_bed_and_tsv(bed_p, tsv_p, aln_len)
    parse_nexus_sets_and_verify(nex_p, aln_len, expected_blocks=b_rows)


@pytest.mark.m4
def test_t2_f14_05_blocks_bed_and_tsv_create_missing_parent_dirs(tmp_path: Path, run_smart_align) -> None:
    """T2-F14-05: --blocks-bed and --blocks-tsv create non-existent parent directories automatically."""
    recs = _make_multi_gene_panel(seed=21405, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "dirs.gb", recs)
    out_p = tmp_path / "out_dirs"
    bed_p = tmp_path / "deep" / "bed_dir" / "b.bed"
    tsv_p = tmp_path / "deep" / "tsv_dir" / "b.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--blocks-bed", str(bed_p), "--blocks-tsv", str(tsv_p)])
    assert proc.returncode == 0, proc.stderr
    assert bed_p.is_file() and tsv_p.is_file()
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_blocks_bed_and_tsv(bed_p, tsv_p, len(next(iter(aln.values()))))


# ------------------------------------------------------------------------------
# F14 (Feature #15, M4): Accuracy Presets & Scale Mode Edge Cases (5)
# ------------------------------------------------------------------------------


@pytest.mark.m4
def test_t2_f15_01_protein_aligner_famsa_missing_binary_fails_loudly(tmp_path: Path, run_smart_align) -> None:
    """T2-F15-01: Explicit --protein-aligner famsa fails loudly when famsa is absent from PATH."""
    recs = _make_multi_gene_panel(seed=21501, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "famsa.gb", recs)
    iso_path = _isolated_path_without(["famsa"], tmp_path)
    assert shutil.which("famsa", path=iso_path) is None

    proc = run_smart_align(
        [str(in_gb), "-o", str(tmp_path / "out_famsa"), "--protein-aligner", "famsa"],
        env_overrides={"PATH": iso_path},
    )
    assert proc.returncode != 0
    assert "famsa" in (proc.stderr + proc.stdout).lower()


@pytest.mark.m4
def test_t2_f15_02_scale_mode_invalid_core_size_rejected(tmp_path: Path, run_smart_align) -> None:
    """T2-F15-02: --core-size 0 and --core-size -5 under --scale-mode are rejected cleanly."""
    recs = _make_multi_gene_panel(seed=21502, n_seqs=4)
    in_gb = write_genbank_file(tmp_path / "bad_core.gb", recs)

    for bad_val in ("0", "-5"):
        proc = run_smart_align(
            [str(in_gb), "-o", str(tmp_path / f"out_{bad_val}"), "--scale-mode", "--core-size", bad_val]
        )
        assert proc.returncode != 0
        combined = (proc.stderr + proc.stdout).lower()
        assert "core" in combined or "positive" in combined or ">= 1" in combined


@pytest.mark.m4
def test_t2_f15_03_scale_mode_non_core_6nt_insertion_preserves_lossless(tmp_path: Path, run_smart_align) -> None:
    """T2-F15-03: Novel 6-nt insertion in a non-core sequence under --scale-mode preserves 100% lossless invariant."""
    rng = random.Random(21503)
    u5, igr, u3 = generate_dna(rng, 30), generate_dna(rng, 25), generate_dna(rng, 30)
    orf1 = generate_random_orf(rng, 50)
    orf2 = generate_random_orf(rng, 40)

    recs: List[ParsedRecord] = []
    # Clade A (iso_1..iso_4): tightly related (mut_rate=0.02)
    for i in range(4):
        g1 = orf1 if i == 0 else mutate_orf_synonymous(rng, orf1, 0.02)
        g2 = orf2 if i == 0 else mutate_orf_synonymous(rng, orf2, 0.02)
        c1_s, c1_e = len(u5), len(u5) + len(g1)
        c2_s, c2_e = c1_e + len(igr), c1_e + len(igr) + len(g2)
        recs.append(
            ParsedRecord(
                f"iso_{i+1}",
                f"iso_{i+1}",
                f"iso_{i+1}",
                u5 + g1 + igr + g2 + u3,
                [
                    ParsedFeature("CDS", c1_s, c1_e, qualifiers={"gene": ["GeneA"]}),
                    ParsedFeature("CDS", c2_s, c2_e, qualifiers={"gene": ["GeneB"]}),
                ],
            )
        )
    # Clade B (iso_5..iso_7): divergent (mut_rate=0.55)
    for i in range(4, 7):
        g1 = mutate_orf_synonymous(rng, orf1, 0.55)
        g2 = mutate_orf_synonymous(rng, orf2, 0.55)
        c1_s, c1_e = len(u5), len(u5) + len(g1)
        c2_s, c2_e = c1_e + len(igr), c1_e + len(igr) + len(g2)
        recs.append(
            ParsedRecord(
                f"iso_{i+1}",
                f"iso_{i+1}",
                f"iso_{i+1}",
                u5 + g1 + igr + g2 + u3,
                [
                    ParsedFeature("CDS", c1_s, c1_e, qualifiers={"gene": ["GeneA"]}),
                    ParsedFeature("CDS", c2_s, c2_e, qualifiers={"gene": ["GeneB"]}),
                ],
            )
        )
    # iso_8 (non_core_ins): identical to iso_1 except novel 6-nt insertion "GCTGGT" at codon 20 of GeneA
    ins_g1 = orf1[:60] + "GCTGGT" + orf1[60:]
    recs.append(
        ParsedRecord(
            "non_core_ins",
            "non_core_ins",
            "non_core_ins",
            u5 + ins_g1 + igr + orf2 + u3,
            [
                ParsedFeature("CDS", len(u5), len(u5) + len(ins_g1), qualifiers={"gene": ["GeneA"]}),
                ParsedFeature(
                    "CDS",
                    len(u5) + len(ins_g1) + len(igr),
                    len(u5) + len(ins_g1) + len(igr) + len(orf2),
                    qualifiers={"gene": ["GeneB"]},
                ),
            ],
        )
    )

    in_gb = write_genbank_file(tmp_path / "scale_ins.gb", recs)
    out_p = tmp_path / "out_sins"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--scale-mode", "--core-size", "2", "--blocks-tsv", str(tsv_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    with tsv_p.open("r", encoding="utf-8") as fh:
        gene_a_row = next(r for r in csv.DictReader(fh, delimiter="\t") if "GeneA" in r["block_name"])
    ga_slice = aln["non_core_ins"][int(gene_a_row["aln_start"]) : int(gene_a_row["aln_end"])].replace("-", "")
    assert "GCTGGT" in ga_slice

    audits = audit_codon_consistency(recs, aln, tsv_p)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())

    val = run_smart_align(
        ["validate", str(f"{out_p}.fasta"), "--raw", str(in_gb), "--blocks-tsv", str(tsv_p), "--min-codon-consistency", "100"]
    )
    assert val.returncode == 0, f"{val.stdout}\n{val.stderr}"


@pytest.mark.m4
def test_t2_f15_04_scale_mode_minimum_core_size_1(tmp_path: Path, run_smart_align) -> None:
    """T2-F15-04: --scale-mode --core-size 1 runs without MAFFT single-sequence crash and stays lossless."""
    recs = _make_multi_gene_panel(seed=21504, n_seqs=5, n_codons=35)
    in_gb = write_genbank_file(tmp_path / "core1.gb", recs)
    out_p = tmp_path / "out_c1"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--scale-mode", "--core-size", "1", "--blocks-tsv", str(tsv_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, tsv_p)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


@pytest.mark.m4
def test_t2_f15_05_accuracy_invalid_preset_rejected(tmp_path: Path, run_smart_align) -> None:
    """T2-F15-05: Invalid --accuracy preset is rejected by argparse with exit 2."""
    recs = _make_multi_gene_panel(seed=21505, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "bad_acc.gb", recs)
    proc = run_smart_align([str(in_gb), "-o", str(tmp_path / "out"), "--accuracy", "invalid_preset"])
    assert proc.returncode == 2
    assert "invalid choice" in proc.stderr.lower()


# ------------------------------------------------------------------------------
# F15 (Feature #16, M4): smart-align validate Error / Negative Cases (5)
# ------------------------------------------------------------------------------


@pytest.mark.m4
def test_t2_f16_01_validate_rejects_1bp_frame_corrupted_cds_insertion(tmp_path: Path, run_smart_align) -> None:
    """T2-F16-01: smart-align validate rejects a 1-bp frame-corrupted insertion inside a CDS block."""
    recs = _make_multi_gene_panel(seed=21601, n_seqs=3)
    in_fa = write_fasta_file(tmp_path / "in.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "in.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})
    out_p = tmp_path / "out_clean"
    tsv_p = tmp_path / "b.tsv"

    assert run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--blocks-tsv", str(tsv_p)]).returncode == 0
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    with tsv_p.open("r", encoding="utf-8") as fh:
        b_rows = list(csv.DictReader(fh, delimiter="\t"))

    gene_a = next(r for r in b_rows if "GeneA" in r["block_name"])
    ins_pos = int(gene_a["aln_start"]) + 15

    corrupt_seqs = []
    for rid, seq in aln.items():
        ch = "A" if rid == "iso_2" else "-"
        corrupt_seqs.append((rid, seq[:ins_pos] + ch + seq[ins_pos:]))
    corrupt_fa = write_fasta_file(tmp_path / "corrupt.fasta", corrupt_seqs)

    # Shift GeneA aln_end/aln_length and subsequent blocks' aln_start/aln_end by +1
    shifted_rows: List[Dict[str, str]] = []
    past = False
    for r in b_rows:
        row = dict(r)
        if row["block_name"] == gene_a["block_name"]:
            row["aln_end"] = str(int(row["aln_end"]) + 1)
            row["aln_length"] = str(int(row["aln_length"]) + 1)
            past = True
        elif past:
            row["aln_start"] = str(int(row["aln_start"]) + 1)
            row["aln_end"] = str(int(row["aln_end"]) + 1)
        shifted_rows.append(row)
    b_corrupt = tmp_path / "b_corrupt.tsv"
    with b_corrupt.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(b_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(shifted_rows)

    iso2_len = len(recs[1].seq)
    corrupt_gff = tmp_path / "corrupt.gff3"
    corrupt_gff_text = in_gff.read_text(encoding="utf-8").replace(
        f"##sequence-region iso_2 1 {iso2_len}",
        f"##sequence-region iso_2 1 {iso2_len + 1}",
    )
    assert f"##sequence-region iso_2 1 {iso2_len + 1}" in corrupt_gff_text
    corrupt_gff.write_text(corrupt_gff_text, encoding="utf-8")

    val_txt = run_smart_align(
        ["validate", str(corrupt_fa), "--gff", str(corrupt_gff), "--blocks-tsv", str(b_corrupt), "--min-codon-consistency", "100"]
    )
    assert val_txt.returncode != 0

    val_json = run_smart_align(
        [
            "validate",
            str(corrupt_fa),
            "--gff",
            str(corrupt_gff),
            "--blocks-tsv",
            str(b_corrupt),
            "--min-codon-consistency",
            "100",
            "--json",
        ]
    )
    assert val_json.returncode != 0
    payload = json.loads(val_json.stdout)
    assert payload["passed"] is False
    assert any(float(b["consistency_pct"]) < 100.0 for b in payload["per_block"])


@pytest.mark.m4
def test_t2_f16_02_validate_rejects_unequal_sequence_lengths(tmp_path: Path, run_smart_align) -> None:
    """T2-F16-02: smart-align validate rejects alignment FASTA with unequal sequence lengths."""
    rng = random.Random(21602)
    s1 = generate_random_orf(rng, 30)  # 90 nt
    s2 = generate_random_orf(rng, 29)  # 87 nt
    uneven_fa = write_fasta_file(tmp_path / "uneven.fasta", [("s1", s1), ("s2", s2)])
    uneven_gff = write_gff3_file(
        tmp_path / "uneven.gff3",
        {"s1": len(s1), "s2": len(s2)},
        {
            "s1": [ParsedFeature("CDS", 0, len(s1), qualifiers={"gene": ["G1"]})],
            "s2": [ParsedFeature("CDS", 0, len(s2), qualifiers={"gene": ["G1"]})],
        },
    )

    proc = run_smart_align(["validate", str(uneven_fa), "--gff", str(uneven_gff)])
    assert proc.returncode != 0
    combined = (proc.stderr + proc.stdout).lower()
    assert any(w in combined for w in ("length", "uniform", "unequal"))


@pytest.mark.m4
def test_t2_f16_03_validate_rejects_lossless_mismatch_altered_raw(tmp_path: Path, run_smart_align) -> None:
    """T2-F16-03: smart-align validate fails when --raw differs by 1 nucleotide from aligned sequences."""
    recs = _make_multi_gene_panel(seed=21603, n_seqs=3)
    in_fa = write_fasta_file(tmp_path / "in.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "in.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})
    out_p = tmp_path / "out_v3"
    tsv_p = tmp_path / "b.tsv"

    assert run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--blocks-tsv", str(tsv_p)]).returncode == 0

    altered_seqs = []
    for r in recs:
        if r.id == "iso_2":
            flip = "T" if r.seq[5].upper() != "T" else "A"
            altered_seqs.append((r.id, r.seq[:5] + flip + r.seq[6:]))
        else:
            altered_seqs.append((r.id, r.seq))
    raw_altered = write_fasta_file(tmp_path / "raw_altered.fasta", altered_seqs)

    proc = run_smart_align(
        ["validate", str(f"{out_p}.fasta"), "--raw", str(raw_altered), "--gff", str(in_gff), "--blocks-tsv", str(tsv_p)]
    )
    assert proc.returncode != 0
    combined = (proc.stderr + proc.stdout).lower()
    assert any(w in combined for w in ("lossless", "mismatch", "iso_2"))


@pytest.mark.m4
def test_t2_f16_04_validate_rejects_out_of_range_min_codon_consistency(tmp_path: Path, run_smart_align) -> None:
    """T2-F16-04: smart-align validate rejects out-of-range --min-codon-consistency values (105 and -1)."""
    recs = _make_multi_gene_panel(seed=21604, n_seqs=3)
    in_fa = write_fasta_file(tmp_path / "in.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "in.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})
    out_p = tmp_path / "out_v4"
    tsv_p = tmp_path / "b.tsv"

    assert run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--blocks-tsv", str(tsv_p)]).returncode == 0

    for bad_thr in ("105", "-1"):
        proc = run_smart_align(
            [
                "validate",
                str(f"{out_p}.fasta"),
                "--gff",
                str(in_gff),
                "--blocks-tsv",
                str(tsv_p),
                "--min-codon-consistency",
                bad_thr,
            ]
        )
        assert proc.returncode != 0
        assert (proc.stderr + proc.stdout).strip()


@pytest.mark.m4
def test_t2_f16_05_validate_missing_alignment_or_manifest_fails_loudly(tmp_path: Path, run_smart_align) -> None:
    """T2-F16-05: smart-align validate fails loudly when alignment file or --manifest path does not exist."""
    missing_aln = tmp_path / "missing_aln.fasta"
    proc_a = run_smart_align(["validate", str(missing_aln)])
    assert proc_a.returncode != 0
    assert "missing_aln.fasta" in (proc_a.stderr + proc_a.stdout)

    recs = _make_multi_gene_panel(seed=21605, n_seqs=3)
    in_fa = write_fasta_file(tmp_path / "in.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "in.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})
    out_p = tmp_path / "out_v5"
    tsv_p = tmp_path / "b.tsv"
    assert run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--blocks-tsv", str(tsv_p)]).returncode == 0

    missing_man = tmp_path / "missing_manifest.json"
    proc_b = run_smart_align(
        ["validate", str(f"{out_p}.fasta"), "--gff", str(in_gff), "--blocks-tsv", str(tsv_p), "--manifest", str(missing_man)]
    )
    assert proc_b.returncode != 0
    assert "missing_manifest.json" in (proc_b.stderr + proc_b.stdout)


# ------------------------------------------------------------------------------
# F16 (Feature #17, M5): Union Block Architecture Edge Cases (5)
# ------------------------------------------------------------------------------


@pytest.mark.m5
def test_t2_f17_01_union_invalid_block_mode_rejected(tmp_path: Path, run_smart_align) -> None:
    """T2-F17-01: Invalid --block-mode choice is rejected by argparse with exit 2."""
    recs = _make_multi_gene_panel(seed=21701, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "bm.gb", recs)
    proc = run_smart_align([str(in_gb), "-o", str(tmp_path / "out"), "--block-mode", "bogus"])
    assert proc.returncode == 2
    assert "invalid choice" in proc.stderr.lower()


@pytest.mark.m5
def test_t2_f17_02_union_all_queries_unannotated_matches_reference(tmp_path: Path, run_smart_align) -> None:
    """T2-F17-02: --block-mode union when all queries are unannotated matches reference CDS layout losslessly."""
    recs = _make_multi_gene_panel(seed=21702, n_seqs=4)
    for r in recs[1:]:
        r.features = []
    in_gb = write_genbank_file(tmp_path / "unann_union.gb", recs)
    out_ref = tmp_path / "out_ref"
    out_uni = tmp_path / "out_uni"
    tsv_ref = tmp_path / "ref.tsv"
    tsv_uni = tmp_path / "uni.tsv"

    p_ref = run_smart_align([str(in_gb), "-r", "iso_1", "-o", str(out_ref), "--blocks-tsv", str(tsv_ref)])
    p_uni = run_smart_align(
        [str(in_gb), "-r", "iso_1", "-o", str(out_uni), "--block-mode", "union", "--blocks-tsv", str(tsv_uni)]
    )
    assert p_ref.returncode == 0, p_ref.stderr
    assert p_uni.returncode == 0, p_uni.stderr

    aln_uni = parse_fasta_independent(Path(f"{out_uni}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln_uni)
    with tsv_ref.open("r", encoding="utf-8") as fh:
        ref_cds = [r["block_name"] for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    with tsv_uni.open("r", encoding="utf-8") as fh:
        uni_cds = [r["block_name"] for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    assert uni_cds == ref_cds
    audits = audit_codon_consistency(recs, aln_uni, tsv_uni)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


@pytest.mark.m5
def test_t2_f17_03_union_strain_specific_non_homologous_orfs_at_same_locus(tmp_path: Path, run_smart_align) -> None:
    """T2-F17-03: Strain-specific non-homologous ORF_A and ORF_B at same locus stay distinct CDS blocks."""
    rng = random.Random(21703)
    u5, igr_l, igr_r, u3 = generate_dna(rng, 40), generate_dna(rng, 35), generate_dna(rng, 35), generate_dna(rng, 40)
    core1 = generate_random_orf(rng, 60)
    core2 = generate_random_orf(rng, 60)
    orf_a = generate_random_orf(rng, 40)
    orf_b = generate_random_orf(rng, 45)

    def _core_feats(c1_len: int, mid_start: int, mid_len: int, mid_name: Optional[str], c2_s: int, c2_len: int):
        fs = [ParsedFeature("CDS", len(u5), len(u5) + c1_len, strand=1, qualifiers={"gene": ["Core1"]})]
        if mid_name:
            fs.append(ParsedFeature("CDS", mid_start, mid_start + mid_len, strand=1, qualifiers={"gene": [mid_name]}))
        fs.append(ParsedFeature("CDS", c2_s, c2_s + c2_len, strand=1, qualifiers={"gene": ["Core2"]}))
        return fs

    ref_seq = u5 + core1 + igr_l + igr_r + core2 + u3
    ref_rec = ParsedRecord(
        "ref_core",
        "ref_core",
        "ref_core",
        ref_seq,
        _core_feats(len(core1), 0, 0, None, len(u5) + len(core1) + len(igr_l) + len(igr_r), len(core2)),
    )
    recs: List[ParsedRecord] = [ref_rec]
    for idx in (1, 2):
        c1 = mutate_orf_synonymous(rng, core1, 0.12)
        oa = orf_a if idx == 1 else mutate_orf_synonymous(rng, orf_a, 0.12)
        c2 = mutate_orf_synonymous(rng, core2, 0.12)
        mid_s = len(u5) + len(c1) + len(igr_l)
        c2_s = mid_s + len(oa) + len(igr_r)
        recs.append(
            ParsedRecord(
                f"strain1_{idx}",
                f"strain1_{idx}",
                f"strain1_{idx}",
                u5 + c1 + igr_l + oa + igr_r + c2 + u3,
                _core_feats(len(c1), mid_s, len(oa), "ORF_A", c2_s, len(c2)),
            )
        )
    for idx in (1, 2):
        c1 = mutate_orf_synonymous(rng, core1, 0.12)
        ob = orf_b if idx == 1 else mutate_orf_synonymous(rng, orf_b, 0.12)
        c2 = mutate_orf_synonymous(rng, core2, 0.12)
        mid_s = len(u5) + len(c1) + len(igr_l)
        c2_s = mid_s + len(ob) + len(igr_r)
        recs.append(
            ParsedRecord(
                f"strain2_{idx}",
                f"strain2_{idx}",
                f"strain2_{idx}",
                u5 + c1 + igr_l + ob + igr_r + c2 + u3,
                _core_feats(len(c1), mid_s, len(ob), "ORF_B", c2_s, len(c2)),
            )
        )

    in_gb = write_genbank_file(tmp_path / "strains_union.gb", recs)
    out_p = tmp_path / "out_su"
    qc_p = tmp_path / "qc.tsv"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align(
        [str(in_gb), "-r", "ref_core", "-o", str(out_p), "--block-mode", "union", "--qc-tsv", str(qc_p), "--blocks-tsv", str(tsv_p)]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    with tsv_p.open("r", encoding="utf-8") as fh:
        cds_rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    assert len(cds_rows) == 4, f"Expected 4 distinct CDS blocks (Core1, ORF_A, ORF_B, Core2), got {cds_rows}"

    b_a = next(r for r in cds_rows if "ORF_A" in r["block_name"])
    b_b = next(r for r in cds_rows if "ORF_B" in r["block_name"])
    assert set(aln["ref_core"][int(b_a["aln_start"]) : int(b_a["aln_end"])]) == {"-"}
    assert set(aln["ref_core"][int(b_b["aln_start"]) : int(b_b["aln_end"])]) == {"-"}
    assert set(aln["strain1_1"][int(b_b["aln_start"]) : int(b_b["aln_end"])]) == {"-"}
    assert set(aln["strain2_1"][int(b_a["aln_start"]) : int(b_a["aln_end"])]) == {"-"}

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    qc_map = {(rid, b): r["status"] for (rid, b), r in qc_rows.items()}
    audits = audit_codon_consistency(recs, aln, tsv_p, qc_statuses=qc_map)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


@pytest.mark.m5
def test_t2_f17_04_union_terminal_5p_and_3p_accessory_orfs(tmp_path: Path, run_smart_align) -> None:
    """T2-F17-04: Accessory ORFs at 5' and 3' genome termini absent in ref stay ordered without 0-coord inversion."""
    rng = random.Random(21704)
    sp1, sp2 = generate_dna(rng, 30), generate_dna(rng, 30)
    orf1 = generate_random_orf(rng, 35)
    core = generate_random_orf(rng, 60)
    orfz = generate_random_orf(rng, 35)

    ref_term = ParsedRecord(
        "ref_term",
        "ref_term",
        "ref_term",
        sp1 + core + sp2,
        [ParsedFeature("CDS", len(sp1), len(sp1) + len(core), strand=1, qualifiers={"gene": ["Core"]})],
    )
    recs: List[ParsedRecord] = [ref_term]
    for idx in (1, 2):
        o1 = orf1 if idx == 1 else mutate_orf_synonymous(rng, orf1, 0.12)
        co = mutate_orf_synonymous(rng, core, 0.12)
        oz = orfz if idx == 1 else mutate_orf_synonymous(rng, orfz, 0.12)
        c_s = len(o1) + len(sp1)
        z_s = c_s + len(co) + len(sp2)
        recs.append(
            ParsedRecord(
                f"acc_{idx}",
                f"acc_{idx}",
                f"acc_{idx}",
                o1 + sp1 + co + sp2 + oz,
                [
                    ParsedFeature("CDS", 0, len(o1), strand=1, qualifiers={"gene": ["ORF1"]}),
                    ParsedFeature("CDS", c_s, c_s + len(co), strand=1, qualifiers={"gene": ["Core"]}),
                    ParsedFeature("CDS", z_s, z_s + len(oz), strand=1, qualifiers={"gene": ["ORFZ"]}),
                ],
            )
        )

    in_gb = write_genbank_file(tmp_path / "term_union.gb", recs)
    out_p = tmp_path / "out_tu"
    qc_p = tmp_path / "qc.tsv"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align(
        [str(in_gb), "-r", "ref_term", "-o", str(out_p), "--block-mode", "union", "--qc-tsv", str(qc_p), "--blocks-tsv", str(tsv_p)]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    with tsv_p.open("r", encoding="utf-8") as fh:
        cds_rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    assert len(cds_rows) == 3
    assert "ORF1" in cds_rows[0]["block_name"]
    assert "Core" in cds_rows[1]["block_name"]
    assert "ORFZ" in cds_rows[2]["block_name"]
    for row in cds_rows:
        assert 0 <= int(row["ref_start"]) <= int(row["ref_end"])
        assert int(row["aln_start"]) < int(row["aln_end"])

    assert set(aln["ref_term"][int(cds_rows[0]["aln_start"]) : int(cds_rows[0]["aln_end"])]) == {"-"}
    assert set(aln["ref_term"][int(cds_rows[2]["aln_start"]) : int(cds_rows[2]["aln_end"])]) == {"-"}
    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    qc_map = {(rid, b): r["status"] for (rid, b), r in qc_rows.items()}
    assert any("ORF1" in r["gene"] and r["status"] == "ABSENT" for (rid, _b), r in qc_rows.items() if rid == "ref_term")
    assert any("ORFZ" in r["gene"] and r["status"] == "ABSENT" for (rid, _b), r in qc_rows.items() if rid == "ref_term")
    audits = audit_codon_consistency(recs, aln, tsv_p, qc_statuses=qc_map)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


@pytest.mark.m5
def test_t2_f17_05_union_accessory_orf_overlaps_core_with_overlap_primary(tmp_path: Path, run_smart_align) -> None:
    """T2-F17-05: Accessory ORF overlapping Core1 in +1 frame resolves cleanly under --block-mode union --overlap-mode primary."""
    rng = random.Random(21705)
    u5, u3 = generate_dna(rng, 40), generate_dna(rng, 40)
    up_core = generate_random_orf(rng, 140, include_stop=False)  # 420 bp
    shared_tail = [rng.choice(SAFE_3FRAME_CODONS) for _ in range(57)]
    fam_lookup = {
        c: fam
        for fam in (
            ("GCA", "GCC", "GCG"),
            ("CCA", "CCC", "CCG"),
            ("ACA", "ACC", "ACG"),
            ("TCA", "TCC", "TCG"),
            ("CGA", "CGC", "CGG"),
            ("GGA", "GGC", "GGG"),
        )
        for c in fam
    }
    # ref_no_acc uses GCGGCT at start of shared region (no ATG in +1 frame) and has no tail_b
    ref_shared = "GCGGCT" + "".join(shared_tail) + "TAA"
    ref_core = up_core + ref_shared
    ref_rec = ParsedRecord(
        "ref_no_acc",
        "ref_no_acc",
        "ref_no_acc",
        u5 + ref_core + u3,
        [ParsedFeature("CDS", len(u5), len(u5) + len(ref_core), strand=1, qualifiers={"gene": ["Core1"]})],
    )

    tail_b = "C" + "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(5)) + "TAA"
    recs: List[ParsedRecord] = [ref_rec]
    for idx in (1, 2, 3):
        up = mutate_orf_synonymous(rng, up_core, 0.12)
        sh = list(shared_tail)
        if idx > 1:
            for k in range(len(sh)):
                if sh[k] in fam_lookup and rng.random() < 0.25:
                    sh[k] = rng.choice([c for c in fam_lookup[sh[k]] if c != sh[k]])
        acc_shared = "GATGCC" + "".join(sh) + "TAA"
        full_coding = up + acc_shared + tail_b
        core_s = len(u5)
        core_e = core_s + len(up) + len(acc_shared)
        acc_s = core_s + len(up) + 1  # +1 frame ATG inside GAT|GCC
        acc_e = core_s + len(full_coding)
        acc_orf_seq = full_coding[len(up) + 1 :]
        assert acc_orf_seq.startswith("ATG") and len(acc_orf_seq) % 3 == 0
        assert "*" not in translate_dna_independent(acc_orf_seq[:-3]) and acc_orf_seq.endswith("TAA")
        recs.append(
            ParsedRecord(
                f"clade_acc{idx}",
                f"clade_acc{idx}",
                f"clade_acc{idx}",
                u5 + full_coding + u3,
                [
                    ParsedFeature("CDS", core_s, core_e, strand=1, qualifiers={"gene": ["Core1"]}),
                    ParsedFeature("CDS", acc_s, acc_e, strand=1, qualifiers={"gene": ["AccOverlap"]}),
                ],
            )
        )

    in_gb = write_genbank_file(tmp_path / "union_ov.gb", recs)
    out_p = tmp_path / "out_uov"
    qc_p = tmp_path / "qc.tsv"
    tsv_p = tmp_path / "b.tsv"

    proc = run_smart_align(
        [
            str(in_gb),
            "-r",
            "ref_no_acc",
            "-o",
            str(out_p),
            "--block-mode",
            "union",
            "--overlap-mode",
            "primary",
            "--priority-genes",
            "Core1",
            "--qc-tsv",
            str(qc_p),
            "--blocks-tsv",
            str(tsv_p),
        ]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    aln_len = len(next(iter(aln.values())))
    with tsv_p.open("r", encoding="utf-8") as fh:
        b_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert any(r["block_type"] == "CDS_OVERLAP" for r in b_rows)
    assert sum(int(r["aln_length"]) for r in b_rows) == aln_len

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    qc_map = {(rid, b): r["status"] for (rid, b), r in qc_rows.items()}
    audits = audit_codon_consistency(recs, aln, tsv_p, allow_overlap=True, qc_statuses=qc_map)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())
