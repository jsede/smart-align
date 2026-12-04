"""Tier 1 opaque-box E2E tests for Milestone 3 features (F9-F12: 20 tests)."""
from __future__ import annotations

import random
from pathlib import Path
from typing import Dict, List

import pytest
from tests.e2e.helpers import (
    ParsedFeature,
    ParsedRecord,
    audit_codon_consistency,
    generate_ambisense_segmented_panel,
    generate_circular_bidirectional_panel,
    generate_dna,
    generate_minus_strand_panel,
    generate_overlap_panel,
    generate_random_orf,
    mutate_orf_synonymous,
    parse_fasta_independent,
    revcomp,
    transform_record_rc,
    verify_geneious_zip,
    verify_gff3_and_gbk,
    verify_lossless_fasta,
    verify_qc_tsv,
    write_fasta_file,
    write_genbank_file,
    write_gff3_file,
)

pytestmark = pytest.mark.m3


def _transforms_from_qc(qc_rows: Dict[tuple, Dict[str, str]]) -> Dict[str, Dict[str, object]]:
    out: Dict[str, Dict[str, object]] = {}
    for (rid, _bname), row in qc_rows.items():
        if rid not in out:
            flipped = row["flipped"].strip().lower() in ("true", "1", "yes")
            rot = int(row["rotation_offset"])
            out[rid] = {"flipped": flipped, "rotation_offset": rot}
    return out


# ------------------------------------------------------------------------------
# F9 (Feature #10): Minus-Strand CDS Support (C2) (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f10_01_single_minus_strand_cds(tmp_path: Path, run_smart_align) -> None:
    """T1-F10-01: Single minus-strand CDS aligns in true 5'->3' RC codon frame with rightToLeft export."""
    recs = generate_minus_strand_panel(random.Random(1001), with_phase=False, spliced=False, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "minus_cds.gb", recs)
    out_p = tmp_path / "out_m1"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln)
    verify_qc_tsv(qc_p, expected_records=set(raw_seqs.keys()))
    verify_geneious_zip(Path(f"{out_p}.geneious"), expected_minus_genes={"RevGene"})
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f10_02_minus_strand_gff3_nonzero_phase(tmp_path: Path, run_smart_align) -> None:
    """T1-F10-02: Minus-strand CDS with GFF phase=2 strips partial bases from genomic end before RC alignment."""
    recs = generate_minus_strand_panel(random.Random(1002), with_phase=True, spliced=False, n_seqs=3)
    in_fa = write_fasta_file(tmp_path / "minus.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "minus_phase.gff3",
        {r.id: len(r.seq) for r in recs},
        {r.id: r.features for r in recs},
    )
    out_p = tmp_path / "out_mp2"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f10_03_bidirectional_plus_and_minus_genome(tmp_path: Path, run_smart_align) -> None:
    """T1-F10-03: Bidirectional genome (+FwdGene, IGR, -RevGene) codon-aligns both strands."""
    recs = generate_minus_strand_panel(random.Random(1003), bidirectional=True, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "bidir.gb", recs)
    out_p = tmp_path / "out_bidir"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"), expected_minus_genes={"RevGene"})
    for sname, anns in ga.bio_annotations.items():
        fwd_anns = [a for a in anns if "FwdGene" in a["description"]]
        assert fwd_anns and all(iv["direction"] == "leftToRight" for a in fwd_anns for iv in a["intervals"]), sname
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert len(audits) >= 2
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f10_04_minus_strand_multi_exon_spliced_cds(tmp_path: Path, run_smart_align) -> None:
    """T1-F10-04: Minus-strand multi-exon spliced CDS preserves cumulative phase across exons."""
    recs = generate_minus_strand_panel(random.Random(1004), with_phase=False, spliced=True, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "minus_join.gb", recs)
    out_p = tmp_path / "out_mspl"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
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
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f10_05_minus_strand_codon_indel_triplet_gap(tmp_path: Path, run_smart_align) -> None:
    """T1-F10-05: Minus-strand CDS 3-nt indel places exact --- triplet gap in RC orientation."""
    recs = generate_minus_strand_panel(random.Random(1005), with_codon_indel=True, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "minus_indel.gb", recs)
    out_p = tmp_path / "out_mindel"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    cds_b = next(b for b in ga.consensus_blocks if "Codon" in b["type"])
    assert "---" in aln["m_iso3"][cds_b["min"] - 1 : cds_b["max"]]
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


# ------------------------------------------------------------------------------
# F10 (Feature #11): Auto-Orientation of RC Contigs (--auto-orient) (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f11_01_auto_orient_unannotated_rc_contig(tmp_path: Path, run_smart_align) -> None:
    """T1-F11-01: --auto-orient flips unannotated RC contig and logs flipped=true in QC TSV."""
    rng = random.Random(1101)
    u5, u3 = generate_dna(rng, 40), generate_dna(rng, 40)
    orf = generate_random_orf(rng, 60)
    ref = ParsedRecord("ref", "ref", "ref", u5 + orf + u3, [ParsedFeature("CDS", len(u5), len(u5) + len(orf), qualifiers={"gene": ["G"]})])
    fwd = ParsedRecord("fwd_q", "fwd_q", "fwd_q", u5 + mutate_orf_synonymous(rng, orf, 0.15) + u3, [])
    rc_raw = revcomp(u5 + mutate_orf_synonymous(rng, orf, 0.15) + u3)
    rc_q = ParsedRecord("rc_q", "rc_q", "rc_q", rc_raw, [])

    recs = [ref, fwd, rc_q]
    in_fa = write_fasta_file(tmp_path / "rc_unann.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "ref.gff3", {"ref": len(ref.seq)}, {"ref": ref.features})
    out_p = tmp_path / "out_rc1"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "fwd_q", "rc_q"})
    tf = _transforms_from_qc(qc_rows)
    assert tf["ref"]["flipped"] is False
    assert tf["fwd_q"]["flipped"] is False
    assert tf["rc_q"]["flipped"] is True

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)


def test_t1_f11_02_auto_orient_annotated_rc_genbank(tmp_path: Path, run_smart_align) -> None:
    """T1-F11-02: --auto-orient flips annotated RC GenBank record along with + and - features."""
    base = generate_minus_strand_panel(random.Random(1102), bidirectional=True, n_seqs=3)
    rc_rec = transform_record_rc(base[2])
    recs = [base[0], base[1], rc_rec]
    in_gb = write_genbank_file(tmp_path / "rc_ann.gb", recs)
    out_p = tmp_path / "out_rc2"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    tf = _transforms_from_qc(qc_rows)
    assert tf[rc_rec.id]["flipped"] is True
    assert tf[base[0].id]["flipped"] is False

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f11_03_auto_orient_mixed_fasta_gff3(tmp_path: Path, run_smart_align) -> None:
    """T1-F11-03: FASTA + GFF3 with 2 of 5 records RC transforms annotations and aligns at 100% consistency."""
    base = generate_minus_strand_panel(random.Random(1103), bidirectional=False, n_seqs=5)
    recs = [base[0], transform_record_rc(base[1]), base[2], transform_record_rc(base[3]), base[4]]
    in_fa = write_fasta_file(tmp_path / "mixed_rc.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "mixed_rc.gff3",
        {r.id: len(r.seq) for r in recs},
        {r.id: r.features for r in recs},
    )
    out_p = tmp_path / "out_rc3"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    tf = _transforms_from_qc(verify_qc_tsv(qc_p, expected_records={r.id for r in recs}))
    assert tf["m_iso2"]["flipped"] is True and tf["m_iso4"]["flipped"] is True
    assert tf["m_iso1"]["flipped"] is False
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f11_04_auto_orient_all_forward_noop(tmp_path: Path, run_smart_align) -> None:
    """T1-F11-04: With all records forward, --auto-orient flips zero records and matches standard run."""
    recs = generate_minus_strand_panel(random.Random(1104), bidirectional=True, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "forward.gb", recs)
    out_std = tmp_path / "out_std"
    out_ao = tmp_path / "out_ao"
    qc_p = tmp_path / "qc.tsv"

    p_std = run_smart_align([str(in_gb), "-o", str(out_std)])
    p_ao = run_smart_align([str(in_gb), "-o", str(out_ao), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert p_std.returncode == 0 and p_ao.returncode == 0

    tf = _transforms_from_qc(verify_qc_tsv(qc_p, expected_records={r.id for r in recs}))
    assert all(not info["flipped"] for info in tf.values())
    assert parse_fasta_independent(Path(f"{out_std}.fasta")) == parse_fasta_independent(Path(f"{out_ao}.fasta"))


def test_t1_f11_05_auto_orient_rc_contig_with_minus_strand_ref(tmp_path: Path, run_smart_align) -> None:
    """T1-F11-05: Unannotated RC contig oriented against forward reference carrying minus-strand gene."""
    base = generate_minus_strand_panel(random.Random(1105), bidirectional=True, n_seqs=3)
    ref = base[0]
    q_fwd = ParsedRecord(base[1].id, base[1].id, "", base[1].seq, [])
    q_rc = ParsedRecord(base[2].id, base[2].id, "", revcomp(base[2].seq), [])
    recs = [ref, q_fwd, q_rc]

    in_fa = write_fasta_file(tmp_path / "rc_bidir.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "bidir.gff3", {ref.id: len(ref.seq)}, {ref.id: ref.features})
    out_p = tmp_path / "out_rc5"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    tf = _transforms_from_qc(verify_qc_tsv(qc_p, expected_records={r.id for r in recs}))
    assert tf[q_rc.id]["flipped"] is True
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


# ------------------------------------------------------------------------------
# F11 (Feature #12): Circular Genome Rotation (--circular) (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f12_01_circular_unannotated_rotated_queries(tmp_path: Path, run_smart_align) -> None:
    """T1-F12-01: --circular aligns unannotated circular genomes rotated +400/+950 bp and logs offsets."""
    panel = generate_circular_bidirectional_panel(random.Random(1201), rotation_offsets=(0, 400, 950))
    ref = panel[0]
    recs = [ref, ParsedRecord(panel[1].id, panel[1].id, "", panel[1].seq, []), ParsedRecord(panel[2].id, panel[2].id, "", panel[2].seq, [])]
    in_fa = write_fasta_file(tmp_path / "circ_unann.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(tmp_path / "ref.gff3", {ref.id: len(ref.seq)}, {ref.id: ref.features})
    out_p = tmp_path / "out_c1"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    tf = _transforms_from_qc(verify_qc_tsv(qc_p, expected_records={r.id for r in recs}))
    assert tf["circ_1"]["rotation_offset"] == 0
    assert tf["circ_2"]["rotation_offset"] != 0
    assert tf["circ_3"]["rotation_offset"] != 0

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    assert len(next(iter(aln.values()))) < len(ref.seq) + 100


def test_t1_f12_02_circular_annotated_origin_wrapping_features(tmp_path: Path, run_smart_align) -> None:
    """T1-F12-02: --circular shifts modulo coordinates on annotated wrapped features and codon-aligns 100%."""
    panel = generate_circular_bidirectional_panel(random.Random(1202), rotation_offsets=(0, 350, 1450))
    in_gb = write_genbank_file(tmp_path / "circ_ann.gb", panel)
    out_p = tmp_path / "out_c2"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    tf = _transforms_from_qc(verify_qc_tsv(qc_p, expected_records={r.id for r in panel}))
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in panel}, aln, transforms=tf)
    audits = audit_codon_consistency(panel, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f12_03_circular_genomes_with_indels(tmp_path: Path, run_smart_align) -> None:
    """T1-F12-03: Circular genomes with length indels align cleanly without wraparound duplication."""
    panel = generate_circular_bidirectional_panel(random.Random(1203), rotation_offsets=(0, 500, 1100), with_indels=True)
    in_gb = write_genbank_file(tmp_path / "circ_indel.gb", panel)
    out_p = tmp_path / "out_c3"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    tf = _transforms_from_qc(verify_qc_tsv(qc_p, expected_records={r.id for r in panel}))
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in panel}, aln, transforms=tf)
    assert len(next(iter(aln.values()))) < len(panel[0].seq) + 60


def test_t1_f12_04_circular_bidirectional_cap_split_at_origin(tmp_path: Path, run_smart_align) -> None:
    """T1-F12-04: Circular bidirectional virus (+Rep, -Cap) with origin split inside -Cap aligns 100%."""
    # Offset 1450 splits -Cap [1250..1670) right across the 1800->0 origin
    panel = generate_circular_bidirectional_panel(random.Random(1204), rotation_offsets=(0, 1450, 1500))
    in_gb = write_genbank_file(tmp_path / "circ_bidir.gb", panel)
    out_p = tmp_path / "out_c4"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    tf = _transforms_from_qc(verify_qc_tsv(qc_p, expected_records={r.id for r in panel}))
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in panel}, aln, transforms=tf)
    audits = audit_codon_consistency(panel, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert any("Cap" in k for k in audits)
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f12_05_circular_already_origin_aligned_zero_offset(tmp_path: Path, run_smart_align) -> None:
    """T1-F12-05: Circular records already aligned at origin log rotation_offset=0 and match losslessly."""
    panel = generate_circular_bidirectional_panel(random.Random(1205), rotation_offsets=(0, 0, 0))
    in_gb = write_genbank_file(tmp_path / "circ_0.gb", panel)
    out_p = tmp_path / "out_c5"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    tf = _transforms_from_qc(verify_qc_tsv(qc_p, expected_records={r.id for r in panel}))
    assert all(info["rotation_offset"] == 0 for info in tf.values())
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in panel}, aln, transforms=tf)


# ------------------------------------------------------------------------------
# F12 (Feature #13): Segmented Genomes (--segmented) (5 cases)
# ------------------------------------------------------------------------------


def _discover_segment_fastas(out_prefix: Path) -> List[Path]:
    return sorted(
        p
        for p in out_prefix.parent.glob(f"{out_prefix.name}_*.fasta")
        if not p.name.endswith(".aa.fasta")
    )


def test_t1_f13_01_segmented_2_segment_similarity_clustering(tmp_path: Path, run_smart_align) -> None:
    """T1-F13-01: --segmented clusters 2-segment arbitrary-ID contigs by similarity into per-segment outputs."""
    panel = generate_ambisense_segmented_panel(random.Random(1301), n_seg_a=3, n_seg_b=3)
    in_gb = write_genbank_file(tmp_path / "seg2.gb", panel)
    out_p = tmp_path / "out_seg"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--segmented", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    seg_fastas = _discover_segment_fastas(out_p)
    assert len(seg_fastas) == 2, f"Expected 2 per-segment FASTAs, got {seg_fastas}"

    raw_map = {r.id: r.seq for r in panel}
    seen_ids = set()
    for sf in seg_fastas:
        aln = parse_fasta_independent(sf)
        assert len(aln) == 3
        seen_ids.update(aln.keys())
        verify_lossless_fasta({k: raw_map[k] for k in aln}, aln)
        stem = sf.with_suffix("")
        audits = audit_codon_consistency(panel, aln, Path(f"{stem}.geneious"))
        assert audits
        for au in audits.values():
            assert au.consistent_pct == 100.0
    assert seen_ids == set(raw_map.keys())


def test_t1_f13_02_segmented_3_segments_one_annotated_ref_each(tmp_path: Path, run_smart_align) -> None:
    """T1-F13-02: --segmented 3-segment FASTA + GFF3 with only 1 annotated reference per segment."""
    rng = random.Random(1302)
    panel2 = generate_ambisense_segmented_panel(rng, n_seg_a=2, n_seg_b=2, annotate_refs_only=True)
    # Add 3rd segment (SegM)
    m_orf = generate_random_orf(rng, 140)
    u5, u3 = generate_dna(rng, 50), generate_dna(rng, 50)
    m1 = ParsedRecord("sample1_ctgM", "sample1_ctgM", "SegM", u5 + m_orf + u3, [ParsedFeature("CDS", len(u5), len(u5) + len(m_orf), qualifiers={"gene": ["M"]})])
    m2 = ParsedRecord("sample2_ctgM", "sample2_ctgM", "SegM", u5 + mutate_orf_synonymous(rng, m_orf, 0.15) + u3, [])
    panel = panel2 + [m1, m2]

    in_fa = write_fasta_file(tmp_path / "seg3.fasta", [(r.id, r.seq) for r in panel])
    ann_feats = {r.id: r.features for r in panel if r.features}
    ann_lens = {rid: len(next(r.seq for r in panel if r.id == rid)) for rid in ann_feats}
    in_gff = write_gff3_file(tmp_path / "seg3_refs.gff3", ann_lens, ann_feats)
    out_p = tmp_path / "out_seg3"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--segmented"])
    assert proc.returncode == 0, proc.stderr

    seg_fastas = _discover_segment_fastas(out_p)
    assert len(seg_fastas) == 3, f"Expected 3 per-segment FASTAs, got {seg_fastas}"
    raw_map = {r.id: r.seq for r in panel}
    for sf in seg_fastas:
        aln = parse_fasta_independent(sf)
        assert len(aln) == 2
        verify_lossless_fasta({k: raw_map[k] for k in aln}, aln)


def test_t1_f13_03_segmented_unequal_segment_counts(tmp_path: Path, run_smart_align) -> None:
    """T1-F13-03: --segmented handles unequal counts (4 records for SegS, 2 for SegL)."""
    panel = generate_ambisense_segmented_panel(random.Random(1303), n_seg_a=4, n_seg_b=2)
    in_gb = write_genbank_file(tmp_path / "seg_uneq.gb", panel)
    out_p = tmp_path / "out_uneq"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--segmented", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    seg_fastas = _discover_segment_fastas(out_p)
    assert len(seg_fastas) == 2
    sizes = sorted(len(parse_fasta_independent(sf)) for sf in seg_fastas)
    assert sizes == [2, 4]
    verify_qc_tsv(qc_p, expected_records={r.id for r in panel})


def test_t1_f13_04_single_segment_with_segmented_flag(tmp_path: Path, run_smart_align) -> None:
    """T1-F13-04: Single-segment dataset passed with --segmented runs cleanly and losslessly."""
    recs = generate_minus_strand_panel(random.Random(1304), bidirectional=True, n_seqs=3)
    in_gb = write_genbank_file(tmp_path / "single_seg.gb", recs)
    out_p = tmp_path / "out_s1"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--segmented"])
    assert proc.returncode == 0, proc.stderr

    seg_fastas = _discover_segment_fastas(out_p)
    aln_path = seg_fastas[0] if seg_fastas else Path(f"{out_p}.fasta")
    assert aln_path.exists()
    verify_lossless_fasta({r.id: r.seq for r in recs}, parse_fasta_independent(aln_path))


def test_t1_f13_05_segmented_with_overlap_primary_and_qc_report(tmp_path: Path, run_smart_align) -> None:
    """T1-F13-05: --segmented combined with --overlap-mode primary --qc-tsv --report across 2 segments."""
    rng = random.Random(1305)
    ov_seg = generate_overlap_panel(rng, n_seqs=3)
    for r in ov_seg:
        r.id = f"ov_{r.id}"
        r.name = r.id
    ms_seg = generate_minus_strand_panel(rng, bidirectional=True, n_seqs=3)
    for r in ms_seg:
        r.id = f"ms_{r.id}"
        r.name = r.id
    panel = ov_seg + ms_seg

    in_gb = write_genbank_file(tmp_path / "seg_ov.gb", panel)
    out_p = tmp_path / "out_segov"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--segmented", "--overlap-mode", "primary", "--qc-tsv", str(qc_p), "--report"]
    )
    assert proc.returncode == 0, proc.stderr

    seg_fastas = _discover_segment_fastas(out_p)
    assert len(seg_fastas) == 2
    raw_map = {r.id: r.seq for r in panel}
    for sf in seg_fastas:
        aln = parse_fasta_independent(sf)
        verify_lossless_fasta({k: raw_map[k] for k in aln}, aln)
    verify_qc_tsv(qc_p, expected_records=set(raw_map.keys()))
