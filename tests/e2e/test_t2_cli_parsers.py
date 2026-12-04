"""Tier 2 opaque-box boundary, error & corner-case E2E tests for Milestone 1 (F1-F5: 25 tests)."""
from __future__ import annotations

import random
import re
import stat
from pathlib import Path
from typing import List

import pytest
from tests.e2e.helpers import (
    SAFE_3FRAME_CODONS,
    ParsedFeature,
    ParsedRecord,
    audit_codon_consistency,
    compute_pairwise_identity_naive,
    generate_complex_genbank,
    generate_dna,
    generate_dual_coding_region,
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

from smart_align import FeatureSpan, parse_genbank, parse_gff3

pytestmark = pytest.mark.m1


def _make_simple_records(seed: int = 200, n_seqs: int = 3) -> List[ParsedRecord]:
    rng = random.Random(seed)
    u5 = generate_dna(rng, 30)
    u3 = generate_dna(rng, 30)
    orf = generate_random_orf(rng, 40)
    recs: List[ParsedRecord] = []
    for i in range(n_seqs):
        g = orf if i == 0 else mutate_orf_synonymous(rng, orf, mut_rate=0.2)
        recs.append(
            ParsedRecord(
                id=f"seq_{i+1}",
                name=f"seq_{i+1}",
                description=f"Simple isolate {i+1}",
                seq=u5 + g + u3,
                features=[ParsedFeature("CDS", len(u5), len(u5) + len(g), strand=1, qualifiers={"gene": ["CoreCDS"]})],
            )
        )
    return recs


# ------------------------------------------------------------------------------
# F1 (Feature #2): Pipeline/CLI Deduplication & Validation Error/Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f02_01_missing_input_file_fails_cleanly(tmp_path: Path, run_smart_align) -> None:
    """T2-F02-01: Non-existent input path fails cleanly with exit 1 and writes no partial outputs."""
    missing = tmp_path / "does_not_exist.gb"
    out_p = tmp_path / "should_not_exist"

    proc = run_smart_align([str(missing), "-o", str(out_p)])
    assert proc.returncode == 1
    assert "does not exist" in proc.stderr.lower()
    for suffix in (".fasta", ".gbk", ".gff3", ".ungapped.gff3", ".geneious"):
        assert not Path(f"{out_p}{suffix}").exists()


def test_t2_f02_02_duplicate_record_ids_rejected(tmp_path: Path, run_smart_align) -> None:
    """T2-F02-02: Duplicate record IDs in FASTA or GenBank are rejected loudly rather than overwritten."""
    rng = random.Random(20202)
    seq1 = generate_dna(rng, 20) + generate_random_orf(rng, 30) + generate_dna(rng, 20)
    seq2 = generate_dna(rng, 20) + generate_random_orf(rng, 30) + generate_dna(rng, 20)

    dup_fa = write_fasta_file(tmp_path / "dup.fasta", [("v1", seq1), ("v1", seq2)])
    proc_fa = run_smart_align([str(dup_fa), "-o", str(tmp_path / "out_fa")])
    assert proc_fa.returncode == 1
    assert "duplicate" in proc_fa.stderr.lower() and "v1" in proc_fa.stderr

    r1 = ParsedRecord("v1", "v1", "First v1", seq1, [ParsedFeature("CDS", 20, 113, qualifiers={"gene": ["G1"]})])
    r2 = ParsedRecord("v1", "v1", "Second v1", seq2, [ParsedFeature("CDS", 20, 113, qualifiers={"gene": ["G1"]})])
    dup_gb = write_genbank_file(tmp_path / "dup.gb", [r1, r2])
    proc_gb = run_smart_align([str(dup_gb), "-o", str(tmp_path / "out_gb")])
    assert proc_gb.returncode == 1
    assert "duplicate" in proc_gb.stderr.lower() and "v1" in proc_gb.stderr


def test_t2_f02_03_empty_sequence_and_empty_file_rejected(tmp_path: Path, run_smart_align) -> None:
    """T2-F02-03: Empty sequence record or 0-record empty input file fails loudly."""
    empty_seq_fa = tmp_path / "empty_seq.fasta"
    empty_seq_fa.write_text(">v1\n\n>v2\nATGGCCAAATTTAAATAA\n", encoding="utf-8")
    proc_seq = run_smart_align([str(empty_seq_fa), "-o", str(tmp_path / "out_es")])
    assert proc_seq.returncode == 1
    assert "empty" in proc_seq.stderr.lower()

    empty_file = tmp_path / "zero_records.fasta"
    empty_file.write_text("", encoding="utf-8")
    proc_file = run_smart_align([str(empty_file), "-o", str(tmp_path / "out_ef")])
    assert proc_file.returncode == 1
    assert "no sequence records" in proc_file.stderr.lower()


def test_t2_f02_04_zero_gff_matches_and_unannotated_ref_fail(tmp_path: Path, run_smart_align) -> None:
    """T2-F02-04: Zero GFF seqid matches, unannotated chosen ref, and missing --gff all exit 1."""
    recs = _make_simple_records(seed=20204, n_seqs=2)
    in_fa = write_fasta_file(tmp_path / "seqs.fasta", [(r.id, r.seq) for r in recs])

    # (a) Zero GFF seqids match FASTA
    gff_none = write_gff3_file(
        tmp_path / "none.gff3",
        {"other_1": len(recs[0].seq)},
        {"other_1": recs[0].features},
    )
    proc_a = run_smart_align([str(in_fa), "--gff", str(gff_none), "-o", str(tmp_path / "out_a")])
    assert proc_a.returncode == 1
    assert "zero gff3 seqids match" in proc_a.stderr.lower()

    # (b) Chosen reference has 0 annotations while other sequence is annotated
    gff_partial = write_gff3_file(
        tmp_path / "partial.gff3",
        {"seq_2": len(recs[1].seq)},
        {"seq_2": recs[1].features},
    )
    proc_b = run_smart_align(
        [str(in_fa), "--gff", str(gff_partial), "-r", "seq_1", "-o", str(tmp_path / "out_b")]
    )
    assert proc_b.returncode == 1
    assert "no matching annotations" in proc_b.stderr.lower() and "seq_1" in proc_b.stderr

    # (c) Missing explicit --gff path
    proc_c = run_smart_align([str(in_fa), "--gff", str(tmp_path / "missing.gff3"), "-o", str(tmp_path / "out_c")])
    assert proc_c.returncode == 1
    assert "not found" in proc_c.stderr.lower()


def test_t2_f02_05_broken_mafft_path_and_stderr_surfacing(tmp_path: Path, run_smart_align) -> None:
    """T2-F02-05: Missing --mafft-path or failing MAFFT subprocess surfaces full stderr."""
    recs = _make_simple_records(seed=20205, n_seqs=2)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)

    proc_missing = run_smart_align([str(in_gb), "-o", str(tmp_path / "out_m"), "--mafft-path", "/nonexistent/mafft"])
    assert proc_missing.returncode == 1
    assert "/nonexistent/mafft" in proc_missing.stderr

    bad_mafft = tmp_path / "bad_mafft.sh"
    bad_mafft.write_text("#!/bin/sh\necho 'MAFFT_CUSTOM_ERR: simulated failure' >&2\nexit 1\n", encoding="utf-8")
    bad_mafft.chmod(bad_mafft.stat().st_mode | stat.S_IXUSR)

    proc_fail = run_smart_align([str(in_gb), "-o", str(tmp_path / "out_f"), "--mafft-path", str(bad_mafft)])
    assert proc_fail.returncode == 1
    assert "MAFFT_CUSTOM_ERR" in proc_fail.stderr


# ------------------------------------------------------------------------------
# F2 (Feature #3): GFF3 Phase, Unquoting & Hierarchy Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f03_01_gff3_fasta_directive_stops_parsing(tmp_path: Path, run_smart_align) -> None:
    """T2-F03-01: ##FASTA directive in GFF3 cleanly stops feature parsing without crashing."""
    recs = _make_simple_records(seed=20301, n_seqs=3)
    in_fa = write_fasta_file(tmp_path / "seqs.fasta", [(r.id, r.seq) for r in recs])
    fasta_tail = ["##FASTA"] + [f">{r.id}\n{r.seq}" for r in recs]
    in_gff = write_gff3_file(
        tmp_path / "with_fasta.gff3",
        {r.id: len(r.seq) for r in recs},
        {r.id: r.features for r in recs},
        raw_lines=fasta_tail,
    )
    out_p = tmp_path / "out_fasta_dir"

    parsed = parse_gff3(in_gff)
    assert set(parsed.keys()) == {r.id for r in recs}

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f03_02_gff3_spliced_micro_exon_cumulative_phase(tmp_path: Path, run_smart_align) -> None:
    """T2-F03-02: Spliced 2-bp micro-exon applies cumulative phase=(3 - 2%3)%3 = 1 to exon 2."""
    rng = random.Random(20302)
    seq_lens, fasta_seqs, gff_txt = generate_spliced_gff3_panel(
        rng,
        exon_lengths=(2, 28),
        initial_phase=0,
        strand=1,
        n_seqs=3,
        with_codon_indel=False,
    )
    in_fa = write_fasta_file(tmp_path / "micro.fasta", fasta_seqs)
    in_gff = tmp_path / "micro.gff3"
    in_gff.write_text(gff_txt, encoding="utf-8")
    out_p = tmp_path / "out_micro"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    raw_seqs = dict(fasta_seqs)
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )
    gff_parsed = parse_gff3_independent(in_gff)
    raw_recs = [ParsedRecord(rid, rid, rid, seq, gff_parsed[rid]) for rid, seq in fasta_seqs]
    audits = audit_codon_consistency(raw_recs, aln, Path(f"{out_p}.geneious"))
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f03_03_gff3_subcodon_phase2_cds_at_coord_1(tmp_path: Path, run_smart_align) -> None:
    """T2-F03-03: 2-nt phase=2 CDS at coord 1..2 handles prefix-only length without IndexError."""
    rng = random.Random(20303)
    spacer = generate_dna(rng, 30)
    tail = generate_dna(rng, 25)
    orf = generate_random_orf(rng, 30)
    recs: List[ParsedRecord] = []
    for i in range(3):
        g = orf if i == 0 else mutate_orf_synonymous(rng, orf, mut_rate=0.2)
        seq = "AT" + spacer + g + tail
        c_s = 2 + len(spacer)
        c_e = c_s + len(g)
        recs.append(
            ParsedRecord(
                id=f"sub_{i+1}",
                name=f"sub_{i+1}",
                description=f"Subcodon {i+1}",
                seq=seq,
                features=[
                    ParsedFeature("CDS", 0, 2, strand=1, phase=2, qualifiers={"gene": ["TinyPrefix"]}),
                    ParsedFeature("CDS", c_s, c_e, strand=1, phase=0, qualifiers={"gene": ["MainGene"]}),
                ],
            )
        )
    in_fa = write_fasta_file(tmp_path / "sub.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "sub.gff3",
        {r.id: len(r.seq) for r in recs},
        {r.id: r.features for r in recs},
    )
    out_p = tmp_path / "out_sub"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr
    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f03_04_gff3_dot_phase_and_out_of_bounds_coords(tmp_path: Path, run_smart_align) -> None:
    """T2-F03-04: GFF3 with phase='.' on CDS, end>len(seq), and inverted coords handles safely."""
    rng = random.Random(20304)
    u5 = generate_dna(rng, 24)
    u3 = generate_dna(rng, 36)
    orf = generate_random_orf(rng, 30)  # 90 bp; total len = 150 bp
    seqs: List[tuple] = []
    gff_lines = ["##gff-version 3"]
    recs: List[ParsedRecord] = []
    for i in range(3):
        g = orf if i == 0 else mutate_orf_synonymous(rng, orf, mut_rate=0.2)
        seq = u5 + g + u3
        rid = f"oob_{i+1}"
        seqs.append((rid, seq))
        gff_lines.append(f"##sequence-region {rid} 1 {len(seq)}")
        gff_lines.append(f"{rid}\tsyn\tCDS\t{len(u5) + 1}\t{len(u5) + len(g)}\t.\t+\t.\tID=cds_{rid};gene=DotCDS")
        gff_lines.append(f"{rid}\tsyn\tmisc_feature\t120\t200\t.\t+\t.\tID=oob_{rid};Note=past_end")
        gff_lines.append(f"{rid}\tsyn\tmisc_feature\t140\t130\t.\t+\t.\tID=inv_{rid};Note=inverted")
        recs.append(
            ParsedRecord(
                rid,
                rid,
                rid,
                seq,
                [ParsedFeature("CDS", len(u5), len(u5) + len(g), strand=1, phase=0, qualifiers={"gene": ["DotCDS"]})],
            )
        )
    in_fa = write_fasta_file(tmp_path / "oob.fasta", seqs)
    in_gff = tmp_path / "oob.gff3"
    in_gff.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
    out_p = tmp_path / "out_oob"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(dict(seqs), aln)
    aln_len = len(next(iter(aln.values())))
    out_feats = parse_gff3_independent(Path(f"{out_p}.gff3"))
    for rid, feats in out_feats.items():
        for feat in feats:
            assert 0 <= feat.start < feat.end <= aln_len, f"{rid}: {feat}"
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f03_05_gff3_multiparent_and_percent_encoded_attrs(tmp_path: Path, run_smart_align) -> None:
    """T2-F03-05: Multi-parent Parent=tx1,tx2 and percent-encoded Note=foo%3Bbar%2Cbaz decode and round-trip."""
    rng = random.Random(20305)
    u5 = generate_dna(rng, 24)
    u3 = generate_dna(rng, 24)
    orf = generate_random_orf(rng, 30)
    seqs: List[tuple] = []
    gff_lines = ["##gff-version 3"]
    for i in range(3):
        g = orf if i == 0 else mutate_orf_synonymous(rng, orf, mut_rate=0.2)
        seq = u5 + g + u3
        rid = f"mp_{i+1}"
        seqs.append((rid, seq))
        gff_lines.append(f"##sequence-region {rid} 1 {len(seq)}")
        c_s, c_e = len(u5) + 1, len(u5) + len(g)
        gff_lines.append(f"{rid}\tsyn\tgene\t{c_s}\t{c_e}\t.\t+\t.\tID=tx1_{rid};Name=ParentGene")
        gff_lines.append(f"{rid}\tsyn\tmRNA\t{c_s}\t{c_e}\t.\t+\t.\tID=tx2_{rid};Parent=tx1_{rid}")
        gff_lines.append(
            f"{rid}\tsyn\tCDS\t{c_s}\t{c_e}\t.\t+\t0\t"
            f"ID=cds_{rid};Parent=tx1_{rid},tx2_{rid};Note=foo%3Bbar%2Cbaz"
        )
    in_fa = write_fasta_file(tmp_path / "mp.fasta", seqs)
    in_gff = tmp_path / "mp.gff3"
    in_gff.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

    parsed = parse_gff3(in_gff)
    cds1 = next(f for f in parsed["mp_1"] if f.feature_type == "CDS")
    assert cds1.qualifiers["Parent"] == ["tx1_mp_1", "tx2_mp_1"]
    assert cds1.qualifiers["Note"] == ["foo;bar,baz"]
    assert cds1.qualifiers["Name"] == ["ParentGene"]

    out_p = tmp_path / "out_mp"
    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    out_gff = parse_gff3_independent(Path(f"{out_p}.gff3"))
    out_cds1 = next(f for f in out_gff["mp_1"] if f.feature_type == "CDS")
    assert out_cds1.qualifiers["Note"] == ["foo;bar,baz"]
    assert len(out_cds1.qualifiers["Parent"]) == 2


# ------------------------------------------------------------------------------
# F3 (Feature #4): GenBank & Geneious Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f04_01_genbank_double_slash_in_note_and_comment(tmp_path: Path, run_smart_align) -> None:
    """T2-F04-01: GenBank record with // inside /note, /product, and COMMENT URL is not split."""
    recs = generate_complex_genbank(
        random.Random(20401),
        include_url_double_slash=True,
        include_complex_locs=False,
        include_embedded_quotes=False,
        long_qual_len=0,
        n_records=1,
    )
    recs[0].features[0].qualifiers["product"] = ["https://example.org/p//2"]
    in_gb = write_genbank_file(tmp_path / "url_single.gb", recs)
    out_p = tmp_path / "out_url"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert len(aln) == 1
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    out_gbk_text = Path(f"{out_p}.gbk").read_text(encoding="utf-8")
    assert "https://example.org/seq//v1" in out_gbk_text
    assert "https://example.org/p//2" in out_gbk_text


def test_t2_f04_02_genbank_5line_join_complement_partial_order(tmp_path: Path, run_smart_align) -> None:
    """T2-F04-02: Multi-line 5-line join(complement(...)) with < > and 5-line order(...) parse and round-trip."""
    rng = random.Random(20402)
    seq_a = generate_dna(rng, 200)
    seq_b = generate_dna(rng, 200)
    join_5line = (
        "join(complement(131..>150),\n"
        "                     complement(101..120),\n"
        "                     complement(71..90),\n"
        "                     complement(41..60),\n"
        "                     complement(<11..30))"
    )
    order_5line = (
        "order(1..6,\n"
        "                     10..15,\n"
        "                     20..25,\n"
        "                     30..35,\n"
        "                     40..45)"
    )
    recs = [
        ParsedRecord(
            id="ML_1",
            name="ML_1",
            description="Multiline locs 1",
            seq=seq_a,
            features=[
                ParsedFeature(
                    "misc_feature",
                    10,
                    150,
                    strand=-1,
                    is_partial_start=True,
                    is_partial_end=True,
                    qualifiers={"note": ["five_line_join_comp"]},
                    raw_location=join_5line,
                ),
                ParsedFeature(
                    "misc_feature",
                    0,
                    45,
                    strand=1,
                    qualifiers={"note": ["five_line_order"]},
                    raw_location=order_5line,
                ),
            ],
        ),
        ParsedRecord(
            id="ML_2",
            name="ML_2",
            description="Multiline locs 2",
            seq=seq_b,
            features=[
                ParsedFeature(
                    "misc_feature",
                    10,
                    150,
                    strand=-1,
                    is_partial_start=True,
                    is_partial_end=True,
                    qualifiers={"note": ["five_line_join_comp"]},
                    raw_location=join_5line,
                ),
            ],
        ),
    ]
    in_gb = write_genbank_file(tmp_path / "multiline.gb", recs)

    parsed = parse_genbank(in_gb)
    join_feat = next(f for f in parsed[0].features if f.qualifiers.get("note") == ["five_line_join_comp"])
    assert len(join_feat.sub_locations) == 5
    assert join_feat.strand == -1
    assert join_feat.is_partial_start is True
    assert join_feat.is_partial_end is True
    order_feat = next(f for f in parsed[0].features if f.qualifiers.get("note") == ["five_line_order"])
    assert len(order_feat.sub_locations) == 5

    out_p = tmp_path / "out_ml"
    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    out_parsed = parse_genbank(Path(f"{out_p}.gbk"))
    out_join = next(f for f in out_parsed[0].features if f.qualifiers.get("note") == ["five_line_join_comp"])
    assert len(out_join.sub_locations) == 5
    assert out_join.strand == -1
    assert out_join.is_partial_start is True and out_join.is_partial_end is True
    out_order = next(f for f in out_parsed[0].features if f.qualifiers.get("note") == ["five_line_order"])
    assert len(out_order.sub_locations) == 5
    out_gbk_text = Path(f"{out_p}.gbk").read_text(encoding="utf-8")
    assert "complement(join(" in out_gbk_text
    assert "<" in out_gbk_text and ">" in out_gbk_text


def test_t2_f04_03_genbank_embedded_quotes_and_500char_qualifier(tmp_path: Path, run_smart_align) -> None:
    """T2-F04-03: Embedded quotes and 500-char qualifier wrap at <=80 cols, escape '', and round-trip."""
    recs = generate_complex_genbank(
        random.Random(20403),
        include_url_double_slash=False,
        include_complex_locs=False,
        include_embedded_quotes=True,
        long_qual_len=500,
        n_records=2,
    )
    in_gb = write_genbank_file(tmp_path / "quotes.gb", recs)
    out_p = tmp_path / "out_quotes"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )
    gbk_text = Path(f"{out_p}.gbk").read_text(encoding="utf-8")
    assert '""beta""' in gbk_text
    re_parsed = parse_genbank(Path(f"{out_p}.gbk"))
    main_cds = next(f for f in re_parsed[0].features if f.feature_type == "CDS")
    note_val = main_cds.qualifiers["note"][0]
    assert 'alpha "beta" gamma' in note_val
    assert "X" * 500 in note_val


def test_t2_f04_04_geneious_strips_xml_control_bytes(tmp_path: Path, run_smart_align) -> None:
    """T2-F04-04: Illegal XML control bytes in feature /note are stripped so .geneious parses cleanly."""
    recs = generate_complex_genbank(
        random.Random(20404),
        include_url_double_slash=False,
        include_complex_locs=False,
        include_xml_ctrl_chars=True,
        include_embedded_quotes=False,
        long_qual_len=0,
        n_records=2,
    )
    in_gb = write_genbank_file(tmp_path / "ctrl.gb", recs)
    out_p = tmp_path / "out_ctrl"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    ga = verify_geneious_zip(
        Path(f"{out_p}.geneious"),
        expected_seq_ids=[r.id for r in recs],
    )
    assert ga.aln_length > 0


def test_t2_f04_05_ribosomal_slippage_2nt_overlap_vs_3nt_gap(tmp_path: Path, run_smart_align) -> None:
    """T2-F04-05: Pure-geometry has_ribosomal_slippage detects 1-2 nt overlap/skip/shift vs 3-nt intron."""
    assert FeatureSpan("CDS", 0, 60, sub_locations=[(0, 30), (28, 60)], qualifiers={"gene": ["X"]}).has_ribosomal_slippage
    assert FeatureSpan("CDS", 0, 60, sub_locations=[(0, 30), (31, 60)], qualifiers={"gene": ["X"]}).has_ribosomal_slippage
    assert FeatureSpan("CDS", 0, 60, sub_locations=[(0, 29), (29, 60)], qualifiers={"gene": ["X"]}).has_ribosomal_slippage
    assert not FeatureSpan(
        "CDS", 0, 60, sub_locations=[(0, 30), (33, 60)], qualifiers={"gene": ["1ab"]}
    ).has_ribosomal_slippage
    assert not FeatureSpan(
        "CDS", 0, 60, sub_locations=[(0, 30), (30, 60)], qualifiers={"gene": ["1ab"]}
    ).has_ribosomal_slippage

    # Also verify CLI handles a 2-nt overlap spliced slippage CDS losslessly
    rng = random.Random(20405)
    u5 = generate_dna(rng, 24)
    u3 = generate_dna(rng, 24)
    seg1 = generate_random_orf(rng, 20, include_stop=False)  # 60 nt
    seg2 = generate_random_orf(rng, 20, include_stop=True)   # 60 nt
    recs: List[ParsedRecord] = []
    for i in range(3):
        s1 = seg1 if i == 0 else mutate_orf_synonymous(rng, seg1, mut_rate=0.15)
        s2 = seg2 if i == 0 else mutate_orf_synonymous(rng, seg2, mut_rate=0.15)
        # Join with 2-nt overlap: seg1[:-2] + (2-nt overlap inside seg2[:2]) ... make exact raw sequence:
        # Take seg1 (60 nt) + seg2[2:] (58 nt) so [0..60) and [58..118) overlap by 2 nt
        joined = s1 + s2[2:]
        p0 = len(u5)
        recs.append(
            ParsedRecord(
                id=f"prf_{i+1}",
                name=f"prf_{i+1}",
                description=f"PRF {i+1}",
                seq=u5 + joined + u3,
                features=[
                    ParsedFeature(
                        "CDS",
                        p0,
                        p0 + len(joined),
                        strand=1,
                        sub_locations=[(p0, p0 + len(s1)), (p0 + len(s1) - 2, p0 + len(joined))],
                        qualifiers={"gene": ["PRF2nt"]},
                    )
                ],
            )
        )
    in_gb = write_genbank_file(tmp_path / "prf2.gb", recs)
    out_p = tmp_path / "out_prf2"
    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr
    verify_lossless_fasta({r.id: r.seq for r in recs}, parse_fasta_independent(Path(f"{out_p}.fasta")))


# ------------------------------------------------------------------------------
# F4 (Feature #5): Overlap Codon Alignment Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f05_01_invalid_overlap_mode_rejected(tmp_path: Path, run_smart_align) -> None:
    """T2-F05-01: Invalid --overlap-mode choice is rejected by argparse with exit 2."""
    recs = _make_simple_records(seed=20501, n_seqs=2)
    in_gb = write_genbank_file(tmp_path / "in.gb", recs)
    proc = run_smart_align([str(in_gb), "-o", str(tmp_path / "out"), "--overlap-mode", "bogus"])
    assert proc.returncode == 2
    assert "invalid choice" in proc.stderr.lower()


def test_t2_f05_02_triple_overlap_all_3_frames_primary(tmp_path: Path, run_smart_align) -> None:
    """T2-F05-02: 3-frame simultaneous overlap aligns in priority GeneC frame with lossless triplet gaps."""
    rng = random.Random(20502)
    u5 = generate_dna(rng, 30)
    u3 = generate_dna(rng, 30)
    # Use SAFE_3FRAME_CODONS so all 3 frames (0, +1, +2) are stop-free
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
    base_body = generate_dual_coding_region(rng, 45)  # 135 bp, stop-free in 0, +1, +2
    body_codons = [base_body[j : j + 3] for j in range(0, len(base_body), 3)]
    # Start codon-safe prefix & tail so each gene has valid start/stop
    recs: List[ParsedRecord] = []
    for i in range(4):
        cods = list(body_codons)
        if i > 0:
            for k in range(3, len(cods) - 3):
                if cods[k] in fam_lookup and rng.random() < 0.25:
                    cods[k] = rng.choice([c for c in fam_lookup[cods[k]] if c != cods[k]])
            if i == 3:
                del cods[18]  # 3-nt codon indel in middle of triple overlap
        body = "".join(cods)
        # GeneA (frame 0): starts at 0, length multiple of 3 -> body + TAA
        # GeneB (frame +1): starts at 1 (ATG from GAT GCC), length multiple of 3 -> body[1:-2] + TAA
        # GeneC (frame +2): starts at 2 -> prefix "ATGCCA" + body -> let's embed ATG at offset 2:
        # Prepend "AT" + "G" -> "ATG" at index 0 for A? No, easier:
        # Prefix 6 bp: "ATGATG" -> index 0=ATG, index 3=ATG; wait: index 2 of "CCATGG" is "AT" + "G"!
        # Put "CA" + "ATG" + "G" = "CAATGG":
        # Wait: let GeneA start at u5 (pos 30), GeneB at pos 31, GeneC at pos 32:
        # pos 30: "A" "T" "G" -> GeneA starts at 30
        # pos 31: "T" "G" ... no. GeneA starts earlier (e.g. 24 bp upstream!), GeneB starts earlier (17 bp), GeneC starts at overlap!
        up_a = "ATG" + "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(9))  # 30 bp, frame 0
        # Overlap core starts with "CCATGG" -> at index +2 it's "ATGG.." ("ATG" in frame +2!), frame +1 has "CAT"
        # Plus 12 bp before overlap for GeneB: "GATGCC" (ATG at +1) + 2 safe codons = 12 bp
        pre_b = "GATGCC" + "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(2))  # 12 bp; GeneB starts at +1
        core = "CCATGG" + body  # frame +2 starts with ATG at index 2!
        tail = "GGACTA" + "TAA"  # 9 bp: frame 0 ends TAA; wait make GeneA/B/C all clean
        full_coding = up_a + pre_b + core + tail
        s0 = len(u5)
        ga_s, ga_e = s0, s0 + len(full_coding)
        gb_s = s0 + len(up_a) + 1
        gb_e = gb_s + ((ga_e - gb_s) // 3) * 3
        gc_s = s0 + len(up_a) + len(pre_b) + 2
        gc_e = gc_s + ((ga_e - gc_s) // 3) * 3
        recs.append(
            ParsedRecord(
                id=f"tri_{i+1}",
                name=f"tri_{i+1}",
                description=f"Triple {i+1}",
                seq=u5 + full_coding + u3,
                features=[
                    ParsedFeature("CDS", ga_s, ga_e, strand=1, qualifiers={"gene": ["GeneA"]}),
                    ParsedFeature("CDS", gb_s, gb_e, strand=1, qualifiers={"gene": ["GeneB"]}),
                    ParsedFeature("CDS", gc_s, gc_e, strand=1, qualifiers={"gene": ["GeneC"]}),
                ],
            )
        )
    in_gb = write_genbank_file(tmp_path / "triple.gb", recs)
    out_p = tmp_path / "out_tri"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--overlap-mode", "primary", "--priority-genes", "GeneC", "--report"]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_blocks = [b for b in ga.consensus_blocks if "OVERLAP" in b["qualifiers"].get("block_name", "")]
    assert ov_blocks and all("Codon" in b["type"] for b in ov_blocks)
    assert any(b["qualifiers"].get("priority_gene") == "GeneC" for b in ov_blocks)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), allow_overlap=True)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f05_03_adjacent_cds_overlap_segments_merge_cleanly(tmp_path: Path, run_smart_align) -> None:
    """T2-F05-03: Adjacent CDS_OVERLAP sub-segments with same priority gene and frame merge into one block."""
    rng = random.Random(20503)
    u5 = generate_dna(rng, 40)
    u3 = generate_dna(rng, 40)
    fam_lookup = {
        c: fam
        for fam in (
            ("GCA", "GCC", "GCG"),
            ("CCA", "CCC", "CCG"),
            ("ACA", "ACC", "ACG"),
            ("TCA", "TCC", "TCG"),
        )
        for c in fam
    }
    up_a = generate_random_orf(rng, 20, include_stop=False)  # 60 bp
    ov1 = ["GAT", "GCC"] + [rng.choice(SAFE_3FRAME_CODONS) for _ in range(28)]  # 90 bp (30 codons)
    ov2 = ["GAT", "GCC"] + [rng.choice(SAFE_3FRAME_CODONS) for _ in range(28)]  # 90 bp (30 codons)
    tail_a = generate_random_orf(rng, 20, include_stop=True)[3:]  # 57 bp + TAA = 60 bp (start at index 3 to skip ATG)
    tail_a = "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(19)) + "TAA"

    recs: List[ParsedRecord] = []
    for i in range(3):
        up = up_a if i == 0 else mutate_orf_synonymous(rng, up_a, mut_rate=0.15)
        o1 = list(ov1)
        o2 = list(ov2)
        if i > 0:
            for arr in (o1, o2):
                for k in range(2, len(arr)):
                    if arr[k] in fam_lookup and rng.random() < 0.25:
                        arr[k] = rng.choice([c for c in fam_lookup[arr[k]] if c != arr[k]])
        seq_coding = up + "".join(o1) + "".join(o2) + tail_a
        p0 = len(u5)
        ga_s, ga_e = p0, p0 + len(seq_coding)
        gb_s = p0 + len(up) + 1
        gb_e = gb_s + len(ov1) * 3
        gc_s = gb_e
        gc_e = gc_s + len(ov2) * 3
        recs.append(
            ParsedRecord(
                id=f"mrg_{i+1}",
                name=f"mrg_{i+1}",
                description=f"Merge {i+1}",
                seq=u5 + seq_coding + u3,
                features=[
                    ParsedFeature("CDS", ga_s, ga_e, strand=1, qualifiers={"gene": ["GeneA"]}),
                    ParsedFeature("CDS", gb_s, gb_e, strand=1, qualifiers={"gene": ["GeneB"]}),
                    ParsedFeature("CDS", gc_s, gc_e, strand=1, qualifiers={"gene": ["GeneC"]}),
                ],
            )
        )
    in_gb = write_genbank_file(tmp_path / "merge.gb", recs)
    out_p = tmp_path / "out_merge"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--overlap-mode", "primary", "--priority-genes", "GeneA", "--report"]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_blocks = [b for b in ga.consensus_blocks if "OVERLAP" in b["qualifiers"].get("block_name", "")]
    assert len(ov_blocks) == 1, f"Expected 1 merged CDS_OVERLAP block, got {len(ov_blocks)}: {ov_blocks}"
    assert "Codon" in ov_blocks[0]["type"]
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), allow_overlap=True)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f05_04_subcodon_1bp_overlap_handles_gracefully(tmp_path: Path, run_smart_align) -> None:
    """T2-F05-04: 1-bp overlap (TAATG) falls back to nucleotide MSA without empty-protein crash."""
    rng = random.Random(20504)
    u5 = generate_dna(rng, 30)
    u3 = generate_dna(rng, 30)
    body_a = generate_random_orf(rng, 29, include_stop=False)  # 87 bp
    body_b = generate_random_orf(rng, 30, include_stop=True)[3:]  # 87 bp (after ATG)
    recs: List[ParsedRecord] = []
    for i in range(3):
        a = body_a if i == 0 else mutate_orf_synonymous(rng, body_a, mut_rate=0.2)
        b = body_b if i == 0 else mutate_orf_synonymous(rng, body_b, mut_rate=0.2)
        # ...TAA + ATG -> 1-bp overlap: TA + A(overlap) + TG... => length = len(a) + 2 + 1 + 2 + len(b)
        coding = a + "TA" + "A" + "TG" + b
        ga_s = len(u5)
        ga_e = ga_s + len(a) + 3  # ends with TAA
        gb_s = ga_e - 1           # starts with ATG (1-bp overlap on 'A')
        gb_e = gb_s + 3 + len(b)
        recs.append(
            ParsedRecord(
                id=f"sub1_{i+1}",
                name=f"sub1_{i+1}",
                description=f"Sub1bp {i+1}",
                seq=u5 + coding + u3,
                features=[
                    ParsedFeature("CDS", ga_s, ga_e, strand=1, qualifiers={"gene": ["GeneA"]}),
                    ParsedFeature("CDS", gb_s, gb_e, strand=1, qualifiers={"gene": ["GeneB"]}),
                ],
            )
        )
    in_gb = write_genbank_file(tmp_path / "sub1.gb", recs)
    out_p = tmp_path / "out_sub1"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--overlap-mode", "primary", "--report"])
    assert proc.returncode == 0, proc.stderr
    assert "Overlap Nuc Fallback (<1 codon)" in proc.stdout

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_blocks = [b for b in ga.consensus_blocks if "OVERLAP" in b["qualifiers"].get("block_name", "")]
    assert ov_blocks and all("Nucleotide" in b["type"] for b in ov_blocks)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), allow_overlap=True)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f05_05_opposite_strand_overlap_priority_plus_strand(tmp_path: Path, run_smart_align) -> None:
    """T2-F05-05: Priority + strand gene overlapping secondary - strand gene aligns in + strand frame."""
    rng = random.Random(20505)
    u5 = generate_dna(rng, 40)
    u3 = generate_dna(rng, 40)
    up_pos = generate_random_orf(rng, 20, include_stop=False)  # 60 bp
    # Shared 120 bp (40 safe codons); tail_pos 30 bp; GeneNeg is inside GenePos on -1 strand at +1 mod 3
    shared = [rng.choice(SAFE_3FRAME_CODONS) for _ in range(40)]
    tail_pos = "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(9)) + "TAA"

    recs: List[ParsedRecord] = []
    for i in range(3):
        up = up_pos if i == 0 else mutate_orf_synonymous(rng, up_pos, mut_rate=0.15)
        sh = "".join(shared) if i == 0 else mutate_orf_synonymous(rng, "".join(shared), mut_rate=0.15)
        seq_coding = up + sh + tail_pos
        p0 = len(u5)
        gp_s = p0
        gp_e = p0 + len(seq_coding)
        gn_s = p0 + len(up) + 1  # +1 mod 3 offset relative to GenePos
        gn_e = gn_s + 120        # completely overlapped inside GenePos [40, 250)
        recs.append(
            ParsedRecord(
                id=f"opp_{i+1}",
                name=f"opp_{i+1}",
                description=f"Opp {i+1}",
                seq=u5 + seq_coding + u3,
                features=[
                    ParsedFeature("CDS", gp_s, gp_e, strand=1, qualifiers={"gene": ["GenePos"]}),
                    ParsedFeature("CDS", gn_s, gn_e, strand=-1, qualifiers={"gene": ["GeneNeg"]}),
                ],
            )
        )
    in_gb = write_genbank_file(tmp_path / "opp.gb", recs)
    out_p = tmp_path / "out_opp"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--overlap-mode", "primary", "--priority-genes", "GenePos", "--report"]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_blocks = [b for b in ga.consensus_blocks if "OVERLAP" in b["qualifiers"].get("block_name", "")]
    assert ov_blocks and all("Codon" in b["type"] for b in ov_blocks)
    assert ov_blocks[0]["qualifiers"].get("priority_gene") == "GenePos"
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), allow_overlap=True)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


# ------------------------------------------------------------------------------
# F5 (Feature #6): Liftover, Report Speed & Scheduling Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f06_01_liftover_fail_without_skip_aborts(tmp_path: Path, run_smart_align, mafft_spy) -> None:
    """T2-F06-01: MAFFT liftover failure without --skip-failed-liftover aborts loudly (no linear fallback)."""
    recs = _make_simple_records(seed=20601, n_seqs=3)
    fail_motif = "ACGTTCGATCGATCGATCGTAGCA"
    recs[2] = ParsedRecord(
        recs[2].id,
        recs[2].name,
        recs[2].description,
        recs[2].seq + fail_motif,
        [],
    )
    in_fa = write_fasta_file(tmp_path / "cohort.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "ref.gff3",
        {recs[0].id: len(recs[0].seq)},
        {recs[0].id: recs[0].features},
    )
    out_p = tmp_path / "out_abort"

    proc = run_smart_align(
        [str(in_fa), "--gff", str(in_gff), "-r", recs[0].id, "-o", str(out_p)],
        prepend_path=mafft_spy["bin_dir"],
        env_overrides={
            "SMART_ALIGN_MAFFT_SPY_LOG": str(mafft_spy["log_file"]),
            "SMART_ALIGN_MAFFT_FAIL_PATTERN": fail_motif,
        },
    )
    assert proc.returncode == 1
    assert "MAFFT_SIMULATED_LIFTOVER_FAIL" in proc.stderr
    assert not Path(f"{out_p}.fasta").exists()


def test_t2_f06_02_all_queries_fail_liftover_with_skip(tmp_path: Path, run_smart_align, mafft_spy) -> None:
    """T2-F06-02: When all non-ref queries fail liftover with --skip-failed-liftover, ref finishes cleanly."""
    recs = _make_simple_records(seed=20602, n_seqs=3)
    fail_motif = "TGCATCGATCGATCGATCGTACGT"
    for idx in (1, 2):
        recs[idx] = ParsedRecord(
            recs[idx].id,
            recs[idx].name,
            recs[idx].description,
            recs[idx].seq + fail_motif,
            [],
        )
    in_fa = write_fasta_file(tmp_path / "allfail.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "ref.gff3",
        {recs[0].id: len(recs[0].seq)},
        {recs[0].id: recs[0].features},
    )
    out_p = tmp_path / "out_skip_all"

    proc = run_smart_align(
        [str(in_fa), "--gff", str(in_gff), "-r", recs[0].id, "-o", str(out_p), "--skip-failed-liftover", "--report"],
        prepend_path=mafft_spy["bin_dir"],
        env_overrides={
            "SMART_ALIGN_MAFFT_SPY_LOG": str(mafft_spy["log_file"]),
            "SMART_ALIGN_MAFFT_FAIL_PATTERN": fail_motif,
        },
    )
    assert proc.returncode == 0, proc.stderr
    combined = proc.stderr + proc.stdout
    assert "seq_2" in combined and "seq_3" in combined
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert set(aln.keys()) == {recs[0].id}
    verify_lossless_fasta({recs[0].id: recs[0].seq}, aln)


def test_t2_f06_03_report_single_nongap_seq_block_no_zerodiv(tmp_path: Path, run_smart_align) -> None:
    """T2-F06-03: Block covered by only 1 non-gap sequence reports 100.0% without ZeroDivisionError."""
    rng = random.Random(20603)
    u5 = generate_dna(rng, 30)
    igr = generate_dna(rng, 25)
    u3 = generate_dna(rng, 30)
    core1 = generate_random_orf(rng, 30)
    extra = generate_random_orf(rng, 20)
    core2 = generate_random_orf(rng, 30)

    ref_seq = u5 + core1 + igr + extra + igr + core2 + u3
    c1_s, c1_e = len(u5), len(u5) + len(core1)
    ex_s, ex_e = c1_e + len(igr), c1_e + len(igr) + len(extra)
    c2_s, c2_e = ex_e + len(igr), ex_e + len(igr) + len(core2)
    recs = [
        ParsedRecord(
            "ref",
            "ref",
            "ref",
            ref_seq,
            [
                ParsedFeature("CDS", c1_s, c1_e, qualifiers={"gene": ["Core1"]}),
                ParsedFeature("CDS", ex_s, ex_e, qualifiers={"gene": ["ExtraCDS"]}),
                ParsedFeature("CDS", c2_s, c2_e, qualifiers={"gene": ["Core2"]}),
            ],
        )
    ]
    for i in (1, 2):
        q_c1 = mutate_orf_synonymous(rng, core1, mut_rate=0.2)
        q_c2 = mutate_orf_synonymous(rng, core2, mut_rate=0.2)
        q_seq = u5 + q_c1 + igr + q_c2 + u3
        recs.append(ParsedRecord(f"q{i}", f"q{i}", f"q{i}", q_seq, []))

    in_gb = write_genbank_file(tmp_path / "single_blk.gb", recs)
    out_p = tmp_path / "out_sb"

    proc = run_smart_align([str(in_gb), "-r", "ref", "-o", str(out_p), "--report"])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    extra_blk = next(b for b in ga.consensus_blocks if "ExtraCDS" in b["qualifiers"].get("block_name", ""))
    extra_seqs = {rid: seq[extra_blk["min"] - 1 : extra_blk["max"]] for rid, seq in aln.items()}
    naive_id = compute_pairwise_identity_naive(extra_seqs)
    assert naive_id == 100.0
    m = re.search(r"ExtraCDS[^\n]*?(\d+\.\d+)%", proc.stdout)
    assert m is not None, f"ExtraCDS row missing in report:\n{proc.stdout}"
    assert abs(float(m.group(1)) - naive_id) <= 0.1


def test_t2_f06_04_threads_zero_rejected_and_high_threads_clamped(tmp_path: Path, run_smart_align) -> None:
    """T2-F06-04: -t 0 fails loudly while -t 16 with 2 small blocks clamps safely and succeeds."""
    recs = _make_simple_records(seed=20604, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "thr.gb", recs)

    proc_zero = run_smart_align([str(in_gb), "-o", str(tmp_path / "out_t0"), "-t", "0"])
    assert proc_zero.returncode == 1
    assert "threads must be >= 1" in proc_zero.stderr.lower()

    out_16 = tmp_path / "out_t16"
    proc_16 = run_smart_align([str(in_gb), "-o", str(out_16), "-t", "16"])
    assert proc_16.returncode == 0, proc_16.stderr
    verify_lossless_fasta({r.id: r.seq for r in recs}, parse_fasta_independent(Path(f"{out_16}.fasta")))


def test_t2_f06_05_single_record_input_succeeds(tmp_path: Path, run_smart_align) -> None:
    """T2-F06-05: Single-record input (N=1) completes cleanly across alignment, exports, and --report."""
    recs = _make_simple_records(seed=20605, n_seqs=1)
    in_gb = write_genbank_file(tmp_path / "single.gb", recs)
    out_p = tmp_path / "out_n1"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--report"])
    assert proc.returncode == 0, proc.stderr

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )
    verify_geneious_zip(Path(f"{out_p}.geneious"), expected_seq_ids=list(raw_seqs.keys()))
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())
