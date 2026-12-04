"""Tier 1 opaque-box E2E tests for Milestone 1 features (F1-F5: 25 tests)."""
from __future__ import annotations

import json
import random
import re
from pathlib import Path
from typing import Dict, List

import pytest
from tests.e2e.helpers import (
    ParsedFeature,
    ParsedRecord,
    audit_codon_consistency,
    compute_pairwise_identity_naive,
    generate_complex_genbank,
    generate_dna,
    generate_overlap_panel,
    generate_random_orf,
    generate_spliced_gff3_panel,
    mutate_orf_synonymous,
    parse_fasta_independent,
    parse_gff3_independent,
    verify_geneious_zip,
    verify_gff3_and_gbk,
    verify_lossless_fasta,
    write_fasta_file,
    write_genbank_file,
    write_gff3_file,
)

from smart_align import FeatureSpan, align_genomes, parse_fasta, parse_genbank, parse_gff3

pytestmark = pytest.mark.m1


def _make_simple_gb_records(seed: int = 101, n_seqs: int = 3) -> List[ParsedRecord]:
    rng = random.Random(seed)
    u5 = generate_dna(rng, 30)
    igr = generate_dna(rng, 25)
    u3 = generate_dna(rng, 30)
    orf1 = generate_random_orf(rng, 45)
    orf2 = generate_random_orf(rng, 35)
    recs: List[ParsedRecord] = []
    for i in range(n_seqs):
        g1 = orf1 if i == 0 else mutate_orf_synonymous(rng, orf1, mut_rate=0.18)
        g2 = orf2 if i == 0 else mutate_orf_synonymous(rng, orf2, mut_rate=0.18)
        if i == n_seqs - 1:
            g1 = g1[:30] + g1[33:]  # 1-codon deletion
        seq = u5 + g1 + igr + g2 + u3
        c1_s = len(u5)
        c1_e = c1_s + len(g1)
        c2_s = c1_e + len(igr)
        c2_e = c2_s + len(g2)
        recs.append(
            ParsedRecord(
                id=f"rec_{i+1}",
                name=f"rec_{i+1}",
                description=f"Simple isolate {i+1}",
                seq=seq,
                features=[
                    ParsedFeature("CDS", c1_s, c1_e, strand=1, qualifiers={"gene": ["Gene1"]}),
                    ParsedFeature("CDS", c2_s, c2_e, strand=1, qualifiers={"gene": ["Gene2"]}),
                ],
            )
        )
    return recs


# ------------------------------------------------------------------------------
# F1 (Feature #2): Pipeline/CLI Deduplication, Flags & Validation (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f02_01_default_genbank_cli_outputs_and_lossless(tmp_path: Path, run_smart_align) -> None:
    """T1-F02-01: Valid multi-GenBank input via CLI default route produces all 5 standard files."""
    recs = _make_simple_gb_records(seed=201)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)
    out_prefix = tmp_path / "aligned_out"

    proc = run_smart_align([str(in_gb), "-o", str(out_prefix), "-t", "2"])
    assert proc.returncode == 0, f"stderr={proc.stderr}\nstdout={proc.stdout}"

    for suffix in (".fasta", ".gbk", ".gff3", ".ungapped.gff3", ".geneious"):
        assert Path(f"{out_prefix}{suffix}").exists(), f"Missing output {suffix}"

    raw_seqs = {r.id: r.seq for r in recs}
    aln_seqs = parse_fasta_independent(Path(f"{out_prefix}.fasta"))
    verify_lossless_fasta(raw_seqs, aln_seqs)
    verify_gff3_and_gbk(
        Path(f"{out_prefix}.gff3"),
        Path(f"{out_prefix}.ungapped.gff3"),
        Path(f"{out_prefix}.gbk"),
        aligned_seqs=aln_seqs,
        raw_seqs=raw_seqs,
    )
    verify_geneious_zip(
        Path(f"{out_prefix}.geneious"),
        expect_seq_tracks=False,
        expected_seq_ids=list(raw_seqs.keys()),
        expected_aln_len=len(next(iter(aln_seqs.values()))),
    )


def test_t1_f02_02_algorithm_cli_and_api_parity(tmp_path: Path, run_smart_align) -> None:
    """T1-F02-02: Explicit --algorithm localpair & genafpair via CLI and align_genomes API."""
    recs = _make_simple_gb_records(seed=202)
    raw_seqs = {r.id: r.seq for r in recs}
    in_fa = write_fasta_file(tmp_path / "in.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "in.gff3",
        {r.id: len(r.seq) for r in recs},
        {r.id: r.features for r in recs},
    )

    for algo in ("localpair", "genafpair"):
        out_p = tmp_path / f"out_{algo}"
        proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--algorithm", algo])
        assert proc.returncode == 0, proc.stderr
        aln_cli = parse_fasta_independent(Path(f"{out_p}.fasta"))
        verify_lossless_fasta(raw_seqs, aln_cli)

    sa_recs = parse_fasta(in_fa)
    gff_map = parse_gff3(in_gff)
    for r in sa_recs:
        r.features = gff_map.get(r.id, [])
    api_res = align_genomes(sa_recs, threads=2, algorithm="localpair")
    aln_api = {r.id: r.seq for r in api_res.records}
    verify_lossless_fasta(raw_seqs, aln_api)
    aln_cli_local = parse_fasta_independent(tmp_path / "out_localpair.fasta")
    assert aln_api == aln_cli_local


def test_t1_f02_03_threads_plumbing_parity(tmp_path: Path, run_smart_align) -> None:
    """T1-F02-03: Threads plumbing (-t 1 vs -t 4) produces identical lossless alignments."""
    recs = _make_simple_gb_records(seed=203)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)
    out1 = tmp_path / "out_t1"
    out4 = tmp_path / "out_t4"

    p1 = run_smart_align([str(in_gb), "-o", str(out1), "-t", "1"])
    p4 = run_smart_align([str(in_gb), "-o", str(out4), "-t", "4"])
    assert p1.returncode == 0, p1.stderr
    assert p4.returncode == 0, p4.stderr

    s1 = parse_fasta_independent(Path(f"{out1}.fasta"))
    s4 = parse_fasta_independent(Path(f"{out4}.fasta"))
    assert s1 == s4


def test_t1_f02_04_unmatched_gff_seqid_warns_and_skips(tmp_path: Path, run_smart_align) -> None:
    """T1-F02-04: Extra unmatched GFF3 seqid emits stderr warning, skips cleanly, and aligns FASTA."""
    recs = _make_simple_gb_records(seed=204, n_seqs=2)
    in_fa = write_fasta_file(tmp_path / "in.fasta", [(r.id, r.seq) for r in recs])
    seq_lens = {r.id: len(r.seq) for r in recs}
    seq_lens["extra_seq"] = 500
    feats = {r.id: r.features for r in recs}
    feats["extra_seq"] = [ParsedFeature("CDS", 10, 100, qualifiers={"gene": ["Ghost"]})]
    in_gff = write_gff3_file(tmp_path / "extra.gff3", seq_lens, feats)

    out_p = tmp_path / "out_warn"
    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr
    assert "extra_seq" in proc.stderr, f"Expected warning naming 'extra_seq' in stderr: {proc.stderr}"
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)


def test_t1_f02_05_version_and_help_surface(run_smart_align) -> None:
    """T1-F02-05: --version and --help expose M1 CLI flags cleanly."""
    pv = run_smart_align(["--version"])
    assert pv.returncode == 0
    assert "smart-align" in (pv.stdout + pv.stderr).lower()

    ph = run_smart_align(["--help"])
    assert ph.returncode == 0
    for flag in (
        "--algorithm",
        "--overlap-mode",
        "--priority-genes",
        "--skip-failed-liftover",
        "--per-seq-annotations",
        "--ungapped-genbank",
        "--report",
    ):
        assert flag in ph.stdout, f"Flag {flag} missing from --help"


# ------------------------------------------------------------------------------
# F2 (Feature #3): GFF3 Phase, Cumulative Joins, Unquoting & Parent Hierarchy (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f03_01_gff3_phase_1_stop_trap_and_indel(tmp_path: Path, run_smart_align) -> None:
    """T1-F03-01: GFF3 CDS phase=1 uses -f.phase so wrong sign hits immediate stop trap."""
    rng = random.Random(301)
    u5 = generate_dna(rng, 24)
    u3 = generate_dna(rng, 24)
    # seq[0:7] = "CATGATG" -> with phase=1 (1 prefix base 'C'), codons are ATG, ATG (valid).
    # Wrong sign (+phase=1) skips 2 bases and reads TGA (STOP!).
    body = generate_random_orf(rng, 30, include_stop=True)[3:]  # 29 codons + stop
    cds_base = "CATGATG" + body  # 1 + 6 + 87 = 94 bp (1 prefix + 31 codons)
    seq_lens: Dict[str, int] = {}
    fa_list = []
    feats = {}
    for i in range(3):
        mut_part = mutate_orf_synonymous(rng, cds_base[1:], mut_rate=0.2)
        if i == 2:
            mut_part = mut_part[:18] + mut_part[21:]  # 3-nt codon indel
        cds_seq = cds_base[0] + mut_part
        full = u5 + cds_seq + u3
        rid = f"ph1_{i+1}"
        fa_list.append((rid, full))
        seq_lens[rid] = len(full)
        feats[rid] = [ParsedFeature("CDS", len(u5), len(u5) + len(cds_seq), phase=1, qualifiers={"gene": ["Ph1"]})]

    in_fa = write_fasta_file(tmp_path / "seqs.fasta", fa_list)
    in_gff = write_gff3_file(tmp_path / "phase1.gff3", seq_lens, feats)
    out_p = tmp_path / "out_ph1"
    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--report"])
    assert proc.returncode == 0, proc.stderr

    raw_recs = [ParsedRecord(rid, rid, rid, seq, feats[rid]) for rid, seq in fa_list]
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in raw_recs}, aln)
    audits = audit_codon_consistency(raw_recs, aln, Path(f"{out_p}.geneious"))
    assert audits, "Expected codon block audit"
    for au in audits.values():
        assert au.consistent_pct == 100.0
    ug_gff = parse_gff3_independent(Path(f"{out_p}.ungapped.gff3"))
    assert ug_gff["ph1_1"][0].phase == 1


def test_t1_f03_02_gff3_phase_2_stop_trap_and_indel(tmp_path: Path, run_smart_align) -> None:
    """T1-F03-02: GFF3 CDS phase=2 (2 leading partial bases) aligns codons 100% consistently."""
    rng = random.Random(302)
    u5 = generate_dna(rng, 24)
    u3 = generate_dna(rng, 24)
    # seq[0:8] = "CTAATATG" -> phase=2 skips 2 ('CT'), reading AAT, ATG (valid).
    # Wrong sign (+phase=2) skips 1 ('C') and hits TAA (STOP!).
    body = generate_random_orf(rng, 30, include_stop=True)[3:]
    cds_base = "CTAATATG" + body  # 2 + 6 + 87 = 95 bp
    seq_lens: Dict[str, int] = {}
    fa_list = []
    feats = {}
    for i in range(3):
        mut_part = mutate_orf_synonymous(rng, cds_base[2:], mut_rate=0.2)
        if i == 2:
            mut_part = mut_part[:18] + mut_part[21:]
        cds_seq = cds_base[:2] + mut_part
        full = u5 + cds_seq + u3
        rid = f"ph2_{i+1}"
        fa_list.append((rid, full))
        seq_lens[rid] = len(full)
        feats[rid] = [ParsedFeature("CDS", len(u5), len(u5) + len(cds_seq), phase=2, qualifiers={"gene": ["Ph2"]})]

    in_fa = write_fasta_file(tmp_path / "seqs.fasta", fa_list)
    in_gff = write_gff3_file(tmp_path / "phase2.gff3", seq_lens, feats)
    out_p = tmp_path / "out_ph2"
    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--report"])
    assert proc.returncode == 0, proc.stderr

    raw_recs = [ParsedRecord(rid, rid, rid, seq, feats[rid]) for rid, seq in fa_list]
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in raw_recs}, aln)
    audits = audit_codon_consistency(raw_recs, aln, Path(f"{out_p}.geneious"))
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0
    ug_gff = parse_gff3_independent(Path(f"{out_p}.ungapped.gff3"))
    assert ug_gff["ph2_1"][0].phase == 2


def test_t1_f03_03_multi_exon_cumulative_phase(tmp_path: Path, run_smart_align) -> None:
    """T1-F03-03: Multi-exon spliced CDS (10+11+12 bp) preserves cumulative phase 0,2,0."""
    rng = random.Random(303)
    seq_lens, fa_list, gff_txt = generate_spliced_gff3_panel(
        rng, exon_lengths=(22, 23, 24), initial_phase=0, strand=1, n_seqs=3, with_codon_indel=True
    )
    in_fa = write_fasta_file(tmp_path / "spliced.fasta", fa_list)
    in_gff = tmp_path / "spliced.gff3"
    in_gff.write_text(gff_txt, encoding="utf-8")

    out_p = tmp_path / "out_spl"
    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    raw_gff = parse_gff3_independent(in_gff)
    raw_recs = [ParsedRecord(rid, rid, rid, seq, raw_gff[rid]) for rid, seq in fa_list]
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in raw_recs}, aln)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs={r.id: r.seq for r in raw_recs},
    )
    audits = audit_codon_consistency(raw_recs, aln, Path(f"{out_p}.geneious"))
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f03_04_gff3_percent_decoding_and_multivalue_attrs(tmp_path: Path, run_smart_align) -> None:
    """T1-F03-04: Percent-encoded GFF3 attrs (%3B/%2C/%3D/%25) & Dbxref=A,B decode and re-encode cleanly."""
    rng = random.Random(304)
    _lens, fa_list, gff_txt = generate_spliced_gff3_panel(
        rng, exon_lengths=(30, 30), initial_phase=0, encode_special_attrs=True, n_seqs=2
    )
    in_fa = write_fasta_file(tmp_path / "enc.fasta", fa_list)
    in_gff = tmp_path / "enc.gff3"
    in_gff.write_text(gff_txt, encoding="utf-8")

    parsed_sa = parse_gff3(in_gff)
    feat0 = parsed_sa["seq_1"][0]
    assert feat0.qualifiers["Name"][0] == "ORF1ab; polyprotein, 100%=valid"
    assert feat0.qualifiers["Dbxref"] == ["GO:0001", "PF:0002"]

    out_p = tmp_path / "out_enc"
    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    re_parsed = parse_gff3_independent(Path(f"{out_p}.gff3"))
    assert re_parsed["seq_1"][0].qualifiers["Name"][0] == "ORF1ab; polyprotein, 100%=valid"
    assert re_parsed["seq_1"][0].qualifiers["Dbxref"] == ["GO:0001", "PF:0002"]


def test_t1_f03_05_gff3_parent_hierarchy_merge(tmp_path: Path, run_smart_align) -> None:
    """T1-F03-05: GFF3 gene->mRNA->CDS Parent hierarchy merges exon CDS lines and inherits Name."""
    rng = random.Random(305)
    _lens, fa_list, gff_txt = generate_spliced_gff3_panel(
        rng, exon_lengths=(25, 26, 24), initial_phase=0, use_parent_hierarchy=True, n_seqs=3
    )
    in_fa = write_fasta_file(tmp_path / "parent.fasta", fa_list)
    in_gff = tmp_path / "parent.gff3"
    in_gff.write_text(gff_txt, encoding="utf-8")

    out_p = tmp_path / "out_par"
    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    raw_gff = parse_gff3_independent(in_gff)
    raw_recs = [ParsedRecord(rid, rid, rid, seq, raw_gff[rid]) for rid, seq in fa_list]
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in raw_recs}, aln)
    audits = audit_codon_consistency(raw_recs, aln, Path(f"{out_p}.geneious"))
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0
    assert any("SplicedGene" in k for k in audits)


# ------------------------------------------------------------------------------
# F3 (Feature #4): GenBank Parser/Writer, .geneious Hygiene & Slippage (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f04_01_genbank_url_double_slash_does_not_split(tmp_path: Path, run_smart_align) -> None:
    """T1-F04-01: GenBank /note and COMMENT containing // URLs do not split records prematurely."""
    recs = generate_complex_genbank(
        random.Random(401), include_url_double_slash=True, include_complex_locs=False, n_records=2
    )
    in_gb = write_genbank_file(tmp_path / "url_note.gb", recs)
    out_p = tmp_path / "out_url"
    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert len(aln) == 2
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    gb_text = Path(f"{out_p}.gbk").read_text(encoding="utf-8")
    assert "https://example.org/seq//v1" in gb_text


def test_t1_f04_02_genbank_header_continuation_no_leak(tmp_path: Path, run_smart_align) -> None:
    """T1-F04-02: ORGANISM/AUTHORS/TITLE lines do not leak into DEFINITION or .geneious description."""
    recs = generate_complex_genbank(
        random.Random(402), include_url_double_slash=False, include_complex_locs=False, n_records=2
    )
    in_gb = write_genbank_file(tmp_path / "hdr.gb", recs)
    out_p = tmp_path / "out_hdr"
    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    _gf, _ugf, out_gb_recs = verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs={r.id: r.seq for r in recs},
    )
    for rec in out_gb_recs:
        assert "Header Leak Trap Title" not in rec.description
        assert "Doe,J." not in rec.description
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    for desc in ga.seq_descriptions.values():
        assert "Header Leak Trap Title" not in desc
        assert "Doe,J." not in desc


def test_t1_f04_03_genbank_complex_locations_retained(tmp_path: Path, run_smart_align) -> None:
    """T1-F04-03: join(complement()), order(), 123^124, and AB1.1:1..30 are parsed and retained."""
    recs = generate_complex_genbank(
        random.Random(403), include_url_double_slash=False, include_complex_locs=True, n_records=2
    )
    in_gb = write_genbank_file(tmp_path / "complex_loc.gb", recs)

    sa_recs = parse_genbank(in_gb)
    non_source = [f for f in sa_recs[0].features if f.feature_type != "source"]
    assert len(non_source) == 5, f"Expected CDS + 4 complex misc_features, got {len(non_source)}"
    for feat in non_source:
        assert (feat.start, feat.end) != (0, 0), f"Feature dropped as (0,0): {feat}"
        if "caret_site" in feat.qualifiers.get("note", []):
            assert feat.start > 0 and feat.end == feat.start
        else:
            assert feat.end > feat.start, f"Invalid span for feature: {feat}"

    out_p = tmp_path / "out_cloc"
    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    out_gb = Path(f"{out_p}.gbk").read_text(encoding="utf-8")
    for tag in ("join_complement_loc", "order_loc", "caret_site", "remote_loc"):
        assert tag in out_gb, f"Complex feature '{tag}' lost in out.gbk"


def test_t1_f04_04_genbank_writer_formatting_and_ungapped(tmp_path: Path, run_smart_align) -> None:
    """T1-F04-04: 80-col wrapping, escaped quotes, < > joins, dynamic LOCUS date, --ungapped-genbank."""
    recs = generate_complex_genbank(
        random.Random(404),
        include_url_double_slash=False,
        include_complex_locs=False,
        include_embedded_quotes=True,
        long_qual_len=350,
        n_records=2,
    )
    # Add a partial join feature with < and >
    recs[0].features.append(
        ParsedFeature(
            "CDS",
            20,
            140,
            strand=1,
            sub_locations=[(20, 60), (90, 140)],
            is_partial_start=True,
            is_partial_end=True,
            qualifiers={"gene": ["PartJoin"]},
            raw_location="join(<21..60,91..>140)",
        )
    )
    in_gb = write_genbank_file(tmp_path / "fmt.gb", recs)
    out_p = tmp_path / "out_ungap"
    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--ungapped-genbank"])
    assert proc.returncode == 0, proc.stderr

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
        ungapped_gbk=True,
    )
    gb_txt = Path(f"{out_p}.gbk").read_text(encoding="utf-8")
    assert '""beta""' in gb_txt
    assert "<" in gb_txt and ">" in gb_txt


def test_t1_f04_05_geneious_tracks_xml_hygiene_and_geometric_slippage(tmp_path: Path, run_smart_align) -> None:
    """T1-F04-05: .geneious XML control-char strip, --per-seq-annotations opt-in, and geometric slippage."""
    slip_feat = FeatureSpan("CDS", 10, 200, strand=1, sub_locations=[(10, 100), (99, 200)], qualifiers={"gene": ["ORF_X"]})
    intron_1ab = FeatureSpan("CDS", 10, 400, strand=1, sub_locations=[(10, 100), (300, 400)], qualifiers={"gene": ["protein 1ab"]})
    assert slip_feat.has_ribosomal_slippage is True
    assert intron_1ab.has_ribosomal_slippage is False

    recs = generate_complex_genbank(
        random.Random(405),
        include_url_double_slash=False,
        include_complex_locs=False,
        include_xml_ctrl_chars=True,
        long_qual_len=40,
        n_records=2,
    )
    in_gb = write_genbank_file(tmp_path / "hyg.gb", recs)
    out_def = tmp_path / "out_def"
    out_trk = tmp_path / "out_trk"

    p_def = run_smart_align([str(in_gb), "-o", str(out_def)])
    p_trk = run_smart_align([str(in_gb), "-o", str(out_trk), "--per-seq-annotations"])
    assert p_def.returncode == 0, p_def.stderr
    assert p_trk.returncode == 0, p_trk.stderr

    verify_geneious_zip(Path(f"{out_def}.geneious"), expect_seq_tracks=False)
    verify_geneious_zip(Path(f"{out_trk}.geneious"), expect_seq_tracks=True)


# ------------------------------------------------------------------------------
# F4 (Feature #5): Overlap Codon Alignment (C5, R5) (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f05_01_overlap_mode_nucleotide_default(tmp_path: Path, run_smart_align) -> None:
    """T1-F05-01: Default --overlap-mode nucleotide treats dual-coding overlap as NON_CODING."""
    recs = generate_overlap_panel(random.Random(501), n_seqs=4)
    in_gb = write_genbank_file(tmp_path / "ov.gb", recs)
    out_p = tmp_path / "out_nuc"
    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--report"])
    assert proc.returncode == 0, proc.stderr

    verify_lossless_fasta({r.id: r.seq for r in recs}, parse_fasta_independent(Path(f"{out_p}.fasta")))
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_blocks = [b for b in ga.consensus_blocks if "OVERLAP" in b["qualifiers"].get("block_name", "")]
    assert ov_blocks, "Expected an OVERLAP consensus block"
    assert all(b["type"] == "Smart-Align: Nucleotide MSA" for b in ov_blocks)


def test_t1_f05_02_overlap_mode_primary_priority_gene(tmp_path: Path, run_smart_align) -> None:
    """T1-F05-02: --overlap-mode primary --priority-genes GeneB aligns overlap in GeneB frame."""
    recs = generate_overlap_panel(random.Random(502), n_seqs=4, with_indel=True)
    in_gb = write_genbank_file(tmp_path / "ov_pri.gb", recs)
    out_p = tmp_path / "out_pri_b"
    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--overlap-mode", "primary", "--priority-genes", "GeneB", "--report"]
    )
    assert proc.returncode == 0, proc.stderr
    assert "CDS_OVERLAP" in proc.stdout

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_blocks = [b for b in ga.consensus_blocks if "OVERLAP" in b["qualifiers"].get("block_name", "")]
    assert ov_blocks and ov_blocks[0]["type"] == "Smart-Align: Codon MSA"
    assert ov_blocks[0]["qualifiers"].get("priority_gene") == "GeneB"


def test_t1_f05_03_priority_genes_list_order_break_fix(tmp_path: Path, run_smart_align) -> None:
    """T1-F05-03: --priority-genes MissingGene,GeneB,GeneA chooses GeneB (not overwritten by GeneA)."""
    recs = generate_overlap_panel(random.Random(503), n_seqs=4)
    in_gb = write_genbank_file(tmp_path / "ov_order.gb", recs)
    out_p = tmp_path / "out_order"
    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--overlap-mode",
            "primary",
            "--priority-genes",
            "MissingGene,GeneB,GeneA",
            "--report",
        ]
    )
    assert proc.returncode == 0, proc.stderr

    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_blocks = [b for b in ga.consensus_blocks if "OVERLAP" in b["qualifiers"].get("block_name", "")]
    assert ov_blocks and ov_blocks[0]["qualifiers"].get("priority_gene") == "GeneB"
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f05_04_overlap_primary_defaults_to_longest_gene(tmp_path: Path, run_smart_align) -> None:
    """T1-F05-04: --overlap-mode primary without --priority-genes picks longer gene (GeneA 600 vs GeneB 183)."""
    recs = generate_overlap_panel(random.Random(504), n_seqs=4)
    in_gb = write_genbank_file(tmp_path / "ov_long.gb", recs)
    out_p = tmp_path / "out_long"
    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--overlap-mode", "primary", "--report"])
    assert proc.returncode == 0, proc.stderr

    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_blocks = [b for b in ga.consensus_blocks if "OVERLAP" in b["qualifiers"].get("block_name", "")]
    assert ov_blocks and ov_blocks[0]["qualifiers"].get("priority_gene") == "GeneA"
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f05_05_overlap_codon_indel_preserves_both_frames(tmp_path: Path, run_smart_align) -> None:
    """T1-F05-05: 3-nt codon indel inside CDS_OVERLAP aligns with triplet --- gap preserving both frames."""
    recs = generate_overlap_panel(random.Random(505), n_seqs=4, with_indel=True)
    in_gb = write_genbank_file(tmp_path / "ov_indel.gb", recs)
    out_p = tmp_path / "out_indel"
    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--overlap-mode", "primary", "--priority-genes", "GeneA", "--report"]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    for au in audits.values():
        assert au.consistent_pct == 100.0
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_b = next(b for b in ga.consensus_blocks if "OVERLAP" in b["qualifiers"].get("block_name", ""))
    ov_slice = aln["iso4"][ov_b["min"] - 1 : ov_b["max"]]
    assert "---" in ov_slice, "Expected 3-nt triplet gap in overlap slice for deleted codon"


# ------------------------------------------------------------------------------
# F5 (Feature #6): Liftover Error/Skip, O(N*L) Identity & Scheduling (5 cases)
# ------------------------------------------------------------------------------


def _parse_report_identities(stdout: str) -> List[tuple]:
    rows = []
    for line in stdout.splitlines():
        m = re.match(
            r"^\s*(\S+)\s+(CDS|CDS_OVERLAP|NON_CODING)\s+\d+\.\.\d+\s+\S+\s+(\d+)\s+([0-9.]+)%",
            line,
        )
        if m:
            rows.append((m.group(1), m.group(2), int(m.group(3)), float(m.group(4))))
    return rows


def test_t1_f06_01_report_onl_identity_matches_pairwise_on_wpdv(
    tmp_path: Path, wpdv_gb_path: Path, run_smart_align
) -> None:
    """T1-F06-01: --report O(N*L) identity matches exact O(N^2*L) pairwise identity on WPDV.gb."""
    out_p = tmp_path / "wpdv_out"
    proc = run_smart_align([str(wpdv_gb_path), "-o", str(out_p), "--report", "-t", "4"])
    assert proc.returncode == 0, proc.stderr

    report_rows = _parse_report_identities(proc.stdout)
    assert report_rows, f"Failed to parse report rows from stdout:\n{proc.stdout}"
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    assert len(report_rows) == len(ga.consensus_blocks)

    for (bname, _btype, blen, reported_id), cb in zip(report_rows, ga.consensus_blocks):
        c0, c1 = cb["min"] - 1, cb["max"]
        assert c1 - c0 == blen
        block_seqs = {rid: seq[c0:c1] for rid, seq in aln.items()}
        exact_id = compute_pairwise_identity_naive(block_seqs)
        assert abs(reported_id - exact_id) <= 0.15, (
            f"Identity mismatch for {bname}: reported={reported_id:.1f} vs exact={exact_id:.3f}"
        )


def test_t1_f06_02_report_identity_with_gaps_and_ambiguous_bases(tmp_path: Path, run_smart_align) -> None:
    """T1-F06-02: Identity excludes gap columns cleanly and handles N bases identically to pairwise."""
    rng = random.Random(602)
    u5 = generate_dna(rng, 25)
    u3 = generate_dna(rng, 25)
    orf = generate_random_orf(rng, 40)
    s1 = u5 + orf + u3
    s2 = u5 + mutate_orf_synonymous(rng, orf, mut_rate=0.25) + u3
    # Introduce N ambiguity and 1-codon deletion in s3
    orf3 = list(orf[:30] + orf[33:])
    for p in range(12, 18):
        orf3[p] = "N"
    s3 = u5 + "".join(orf3) + u3

    recs = [
        ParsedRecord("g1", "g1", "g1", s1, [ParsedFeature("CDS", len(u5), len(u5) + len(orf), qualifiers={"gene": ["G"]})]),
        ParsedRecord("g2", "g2", "g2", s2, []),
        ParsedRecord("g3", "g3", "g3", s3, []),
    ]
    in_fa = write_fasta_file(tmp_path / "ambig.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "ambig.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})

    out_p = tmp_path / "out_ambig"
    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--report"])
    assert proc.returncode == 0, proc.stderr

    report_rows = _parse_report_identities(proc.stdout)
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    for (bname, _btype, _blen, reported_id), cb in zip(report_rows, ga.consensus_blocks):
        block_seqs = {rid: seq[cb["min"] - 1 : cb["max"]] for rid, seq in aln.items()}
        exact_id = compute_pairwise_identity_naive(block_seqs)
        assert abs(reported_id - exact_id) <= 0.15, f"{bname}: {reported_id} vs {exact_id}"


def test_t1_f06_03_skip_failed_liftover_with_mafft_spy(tmp_path: Path, run_smart_align, mafft_spy) -> None:
    """T1-F06-03: --skip-failed-liftover excludes 1 record whose liftover MAFFT call fails."""
    rng = random.Random(603)
    u5 = generate_dna(rng, 30)
    u3 = generate_dna(rng, 30)
    orf = generate_random_orf(rng, 40)
    fail_motif = "ACGTTCGATCGATCGATCGTAGCA"
    recs = [
        ParsedRecord("ref", "ref", "ref", u5 + orf + u3, [ParsedFeature("CDS", len(u5), len(u5) + len(orf), qualifiers={"gene": ["G"]})]),
        ParsedRecord("good_q", "good_q", "good_q", u5 + mutate_orf_synonymous(rng, orf, 0.15) + u3, []),
        ParsedRecord("bad_q", "bad_q", "bad_q", fail_motif + u5 + mutate_orf_synonymous(rng, orf, 0.2) + u3, []),
    ]
    in_fa = write_fasta_file(tmp_path / "cohort.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "cohort.gff3", {r.id: len(r.seq) for r in recs}, {r.id: r.features for r in recs})

    out_p = tmp_path / "out_skip"
    proc = run_smart_align(
        [str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--skip-failed-liftover"],
        prepend_path=mafft_spy["bin_dir"],
        env_overrides={
            "SMART_ALIGN_MAFFT_SPY_LOG": str(mafft_spy["log_file"]),
            "SMART_ALIGN_MAFFT_FAIL_PATTERN": fail_motif,
        },
    )
    assert proc.returncode == 0, proc.stderr
    assert "bad_q" in (proc.stderr + proc.stdout), "Expected diagnostic naming skipped record 'bad_q'"
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert "bad_q" not in aln
    verify_lossless_fasta({"ref": recs[0].seq, "good_q": recs[1].seq}, aln)


def test_t1_f06_04_largest_first_parallel_preserves_genomic_order(tmp_path: Path, run_smart_align) -> None:
    """T1-F06-04: Largest-first parallel execution with -t 4 emits blocks in exact 5'->3' genomic order."""
    rng = random.Random(604)
    small_orfs = [generate_random_orf(rng, 25) for _ in range(5)]
    big_orf = generate_random_orf(rng, 400)
    spacers = [generate_dna(rng, 20) for _ in range(7)]

    recs: List[ParsedRecord] = []
    for i in range(3):
        parts: List[str] = []
        feats: List[ParsedFeature] = []
        pos = 0
        # 5 small CDSs then 1 large CDS at the end
        for idx, sm in enumerate(small_orfs):
            parts.append(spacers[idx])
            pos += len(spacers[idx])
            g = sm if i == 0 else mutate_orf_synonymous(rng, sm, 0.2)
            parts.append(g)
            feats.append(ParsedFeature("CDS", pos, pos + len(g), qualifiers={"gene": [f"Small{idx+1}"]}))
            pos += len(g)
        parts.append(spacers[5])
        pos += len(spacers[5])
        bg = big_orf if i == 0 else mutate_orf_synonymous(rng, big_orf, 0.2)
        parts.append(bg)
        feats.append(ParsedFeature("CDS", pos, pos + len(bg), qualifiers={"gene": ["BigEnd"]}))
        parts.append(spacers[6])
        recs.append(ParsedRecord(f"h_{i+1}", f"h_{i+1}", f"h_{i+1}", "".join(parts), feats))

    in_gb = write_genbank_file(tmp_path / "hetero.gb", recs)
    out_p = tmp_path / "out_hetero"
    proc = run_smart_align([str(in_gb), "-o", str(out_p), "-t", "4", "--report"])
    assert proc.returncode == 0, proc.stderr

    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    names = [b["qualifiers"].get("block_name", b["description"]) for b in ga.consensus_blocks]
    small1_idx = next(i for i, n in enumerate(names) if "Small1" in n)
    small5_idx = next(i for i, n in enumerate(names) if "Small5" in n)
    big_idx = next(i for i, n in enumerate(names) if "BigEnd" in n)
    assert small1_idx < small5_idx < big_idx, f"Blocks out of 5'->3' order: {names}"


def test_t1_f06_05_proportional_mafft_thread_allocation(tmp_path: Path, run_smart_align, mafft_spy) -> None:
    """T1-F06-05: With -t 8 and a large 3000-bp block, MAFFT receives --thread >= 2."""
    rng = random.Random(605)
    u5 = generate_dna(rng, 25)
    u3 = generate_dna(rng, 25)
    big_orf = generate_random_orf(rng, 1000)  # 3000 bp
    small_orf = generate_random_orf(rng, 30)  # 90 bp
    igr = generate_dna(rng, 25)

    recs: List[ParsedRecord] = []
    for i in range(3):
        if i == 0:
            b = big_orf
        else:
            # Introduce non-synonymous codon substitutions + a 3-nt indel so protein MAFFT runs
            b_mut = mutate_orf_synonymous(rng, big_orf, 0.15)
            b_cods = [b_mut[j : j + 3] for j in range(0, len(b_mut), 3)]
            b_cods[10 + i] = "GCT" if b_cods[10 + i] != "GCT" else "GAT"
            b_cods[50 + i] = "TTC" if b_cods[50 + i] != "TTC" else "AAG"
            if i == 2:
                del b_cods[100]
            b = "".join(b_cods)
        s = small_orf if i == 0 else mutate_orf_synonymous(rng, small_orf, 0.15)
        seq = u5 + b + igr + s + u3
        recs.append(
            ParsedRecord(
                f"th_{i+1}",
                f"th_{i+1}",
                f"th_{i+1}",
                seq,
                [
                    ParsedFeature("CDS", len(u5), len(u5) + len(b), qualifiers={"gene": ["BigCDS"]}),
                    ParsedFeature("CDS", len(u5) + len(b) + len(igr), len(seq) - len(u3), qualifiers={"gene": ["SmallCDS"]}),
                ],
            )
        )

    in_gb = write_genbank_file(tmp_path / "threads.gb", recs)
    out_p = tmp_path / "out_th"
    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "-t", "8"],
        prepend_path=mafft_spy["bin_dir"],
        env_overrides={"SMART_ALIGN_MAFFT_SPY_LOG": str(mafft_spy["log_file"])},
    )
    assert proc.returncode == 0, proc.stderr

    calls = [json.loads(ln) for ln in mafft_spy["log_file"].read_text(encoding="utf-8").splitlines() if ln.strip()]
    thread_vals = []
    for call in calls:
        argv = call["argv"]
        if "--thread" in argv:
            idx = argv.index("--thread")
            if idx + 1 < len(argv):
                thread_vals.append(int(argv[idx + 1]))
    assert any(tv >= 2 for tv in thread_vals), f"Expected --thread >= 2 in MAFFT calls, got {calls}"
