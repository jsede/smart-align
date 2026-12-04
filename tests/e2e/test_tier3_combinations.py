"""Tier 3 opaque-box E2E tests for cross-feature pairwise combinations (T3-01 to T3-18)."""
from __future__ import annotations

import csv
import hashlib
import json
import random
from pathlib import Path
from typing import Any, Dict, List, Mapping, Tuple

import pytest
from tests.e2e.helpers import (
    ParsedFeature,
    ParsedRecord,
    audit_codon_consistency,
    generate_ambisense_segmented_panel,
    generate_circular_bidirectional_panel,
    generate_dna,
    generate_overlap_panel,
    generate_random_orf,
    generate_spliced_gff3_panel,
    generate_union_accessory_panel,
    mutate_orf_synonymous,
    parse_fasta_independent,
    parse_gff3_independent,
    parse_nexus_sets_and_verify,
    revcomp,
    transform_record_rc,
    translate_dna_independent,
    verify_blocks_bed_and_tsv,
    verify_geneious_zip,
    verify_gff3_and_gbk,
    verify_lossless_fasta,
    verify_manifest_json,
    verify_per_gene_dir,
    verify_qc_tsv,
    write_fasta_file,
    write_genbank_file,
    write_gff3_file,
)


def _transforms_from_qc(qc_rows: Mapping[Tuple[str, str], Mapping[str, str]]) -> Dict[str, Dict[str, Any]]:
    out: Dict[str, Dict[str, Any]] = {}
    for (rid, _bname), row in qc_rows.items():
        if rid not in out:
            flipped = row["flipped"].strip().lower() in ("true", "1", "yes")
            rot = int(row["rotation_offset"])
            out[rid] = {"flipped": flipped, "rotation_offset": rot}
    return out


def _qc_status_map(qc_rows: Mapping[Tuple[str, str], Mapping[str, str]]) -> Dict[Tuple[str, str], str]:
    return {(rid, bname): row["status"] for (rid, bname), row in qc_rows.items()}


def _discover_segment_fastas(out_prefix: Path) -> List[Path]:
    return sorted(
        p
        for p in out_prefix.parent.glob(f"{out_prefix.name}_*.fasta")
        if not p.name.endswith(".aa.fasta")
    )


def _build_t3_02_minus_join_styles_panel(seed: int = 3002) -> List[ParsedRecord]:
    """Build 3 isolates with both complement(join(...)) and join(complement(...),complement(...)) CDSs."""
    rng = random.Random(seed)
    orf1 = generate_random_orf(rng, 38)  # 114 bp (64 + 50; non-triplet exon boundary)
    orf2 = generate_random_orf(rng, 38)  # 114 bp (64 + 50; non-triplet exon boundary)
    sp0 = generate_dna(rng, 99)   # [0, 99)
    sp1 = generate_dna(rng, 50)   # [149, 199)
    sp2 = generate_dna(rng, 36)   # [263, 299)
    sp3 = generate_dna(rng, 50)   # [349, 399)
    sp4 = generate_dna(rng, 37)   # [463, 500)

    recs: List[ParsedRecord] = []
    for idx in range(3):
        o1 = orf1 if idx == 0 else mutate_orf_synonymous(rng, orf1, mut_rate=0.18)
        o2 = orf2 if idx == 0 else mutate_orf_synonymous(rng, orf2, mut_rate=0.18)
        if idx == 2:
            # 3-nt codon deletion in exon 2 of MinusB (orf2[64:114]) -> 47 bp exon 2, 64 bp exon 1
            o2 = o2[:75] + o2[78:]
            ma_ex2_s, ma_ex2_e = 99, 149
            ma_ex1_s, ma_ex1_e = 199, 263
            mb_ex2_s, mb_ex2_e = 299, 346
            mb_ex1_s, mb_ex1_e = 396, 460
            ma_raw = f"complement(join({ma_ex2_s + 1}..{ma_ex2_e},{ma_ex1_s + 1}..{ma_ex1_e}))"
            mb_raw = f"join(complement({mb_ex1_s + 1}..{mb_ex1_e}),complement({mb_ex2_s + 1}..{mb_ex2_e}))"
            seq = sp0 + revcomp(o1[64:114]) + sp1 + revcomp(o1[:64]) + sp2 + revcomp(o2[64:]) + sp3 + revcomp(o2[:64]) + sp4
        else:
            ma_ex2_s, ma_ex2_e = 99, 149
            ma_ex1_s, ma_ex1_e = 199, 263
            mb_ex2_s, mb_ex2_e = 299, 349
            mb_ex1_s, mb_ex1_e = 399, 463
            ma_raw = f"complement(join({ma_ex2_s + 1}..{ma_ex2_e},{ma_ex1_s + 1}..{ma_ex1_e}))"
            mb_raw = f"join(complement({mb_ex1_s + 1}..{mb_ex1_e}),complement({mb_ex2_s + 1}..{mb_ex2_e}))"
            seq = sp0 + revcomp(o1[64:114]) + sp1 + revcomp(o1[:64]) + sp2 + revcomp(o2[64:114]) + sp3 + revcomp(o2[:64]) + sp4

        feats = [
            ParsedFeature(
                "CDS",
                ma_ex2_s,
                ma_ex1_e,
                strand=-1,
                sub_locations=[(ma_ex2_s, ma_ex2_e), (ma_ex1_s, ma_ex1_e)],
                qualifiers={"gene": ["MinusA"]},
                raw_location=ma_raw,
            ),
            ParsedFeature(
                "CDS",
                mb_ex2_s,
                mb_ex1_e,
                strand=-1,
                sub_locations=[(mb_ex1_s, mb_ex1_e), (mb_ex2_s, mb_ex2_e)],
                qualifiers={"gene": ["MinusB"]},
                raw_location=mb_raw,
            ),
        ]
        recs.append(ParsedRecord(f"iso{idx + 1}", f"iso{idx + 1}", f"Minus join styles iso {idx + 1}", seq, feats))
    return recs


def _build_t3_04_anchor_stop_fs_panel(seed: int = 3004) -> List[ParsedRecord]:
    """Build 6-record panel combining Tier 1 shifted name/coords, terminal stop variants, and 4-case frameshift."""
    rng = random.Random(seed)
    utr5 = generate_dna(rng, 45)
    utr3 = generate_dna(rng, 45)
    raw_orf = generate_random_orf(rng, 80, stop_codon="TAA")
    base_orf = raw_orf[:90] + "AAAAAA" + raw_orf[96:]  # homopolymer at codon 30

    ref = ParsedRecord(
        "ref",
        "ref",
        "Reference M",
        utr5 + base_orf + utr3,
        [ParsedFeature("CDS", len(utr5), len(utr5) + len(base_orf), strand=1, qualifiers={"gene": ["M"]})],
    )

    # Tier 1: differing gene name ("membrane_protein"), +12 nt 5' extension, -6 nt 3' contraction
    t1_5p = "ATG" + generate_random_orf(rng, 3, include_stop=False)  # 12 nt
    t1_orf = t1_5p + mutate_orf_synonymous(rng, base_orf[3:-6], mut_rate=0.12) + "TAG"
    t1_seq = utr5[:-12] + t1_orf + utr3
    t1_cds_s = len(utr5) - 12
    t1_cds_e = t1_cds_s + len(t1_orf)
    assert len(t1_orf) == 246
    assert "*" not in translate_dna_independent(t1_orf[:-3], allow_partial=False)
    tier1_shifted = ParsedRecord(
        "tier1_shifted",
        "tier1_shifted",
        "Tier 1 shifted differing name",
        t1_seq,
        [ParsedFeature("CDS", t1_cds_s, t1_cds_e, strand=1, qualifiers={"gene": ["membrane_protein"]})],
    )

    # Case 1 (Boundary overrun): unannotated, stop at -6 nt + 6 nt trailing UTR inside 240-nt slice
    c1_orf = mutate_orf_synonymous(rng, base_orf[:-9], mut_rate=0.14) + "TGA" + "GACTCT"
    case1_overrun = ParsedRecord("case1_overrun", "case1_overrun", "Case 1 overrun", utr5 + c1_orf + utr3, [])

    # Case 2 (Genuine premature stop): annotated, in-frame TAG at codon 25 (index 75..78)
    c2_orf = base_orf[:75] + "TAG" + base_orf[78:]
    case2_premature = ParsedRecord(
        "case2_premature",
        "case2_premature",
        "Case 2 premature stop",
        utr5 + c2_orf + utr3,
        [ParsedFeature("CDS", len(utr5), len(utr5) + len(c2_orf), strand=1, qualifiers={"gene": ["M"]})],
    )

    # Case 3 (True 1-bp deletion): unannotated, 1-bp deletion in codon-30 homopolymer
    c3_orf = base_orf[:90] + "AAAAA" + base_orf[96:]
    case3_indel = ParsedRecord("case3_indel", "case3_indel", "Case 3 1-bp del", utr5 + c3_orf + utr3, [])

    # Case 4 (Absent gene): unannotated, random non-coding locus
    case4_absent = ParsedRecord("case4_absent", "case4_absent", "Case 4 absent", utr5 + generate_dna(rng, 120) + utr3, [])

    return [ref, tier1_shifted, case1_overrun, case2_premature, case3_indel, case4_absent]


def _build_t3_05_refine_stop_panel(seed: int = 3005) -> List[ParsedRecord]:
    """Build 3-record panel where unannotated query has a 9-nt 3' overrun past stop."""
    rng = random.Random(seed)
    utr5 = generate_dna(rng, 40)
    utr3 = generate_dna(rng, 40)
    orf = generate_random_orf(rng, 60, stop_codon="TAA")
    ref = ParsedRecord(
        "ref",
        "ref",
        "Ref",
        utr5 + orf + utr3,
        [ParsedFeature("CDS", len(utr5), len(utr5) + len(orf), strand=1, qualifiers={"gene": ["RefinedGene"]})],
    )
    q_intact = ParsedRecord(
        "q_intact",
        "q_intact",
        "Intact query",
        utr5 + mutate_orf_synonymous(rng, orf[:-3], mut_rate=0.15) + "TAG" + utr3,
        [ParsedFeature("CDS", len(utr5), len(utr5) + len(orf), strand=1, qualifiers={"gene": ["RefinedGene"]})],
    )
    overrun_seq = mutate_orf_synonymous(rng, orf[:-12], mut_rate=0.18) + "TGA" + "GACTCTGAT"
    q_overrun_9 = ParsedRecord(
        "q_overrun_9",
        "q_overrun_9",
        "Unannotated 9-nt overrun",
        utr5 + overrun_seq + utr3,
        [],
    )
    return [ref, q_intact, q_overrun_9]


def _build_t3_11_scale_panel(seed: int = 3011, n_seqs: int = 40) -> List[ParsedRecord]:
    """Build 40-genome panel with GeneA (60 cod), GeneB (45 cod), and 3-nt deletions on non-core isolates."""
    rng = random.Random(seed)
    u5 = generate_dna(rng, 30)
    igr = generate_dna(rng, 25)
    u3 = generate_dna(rng, 30)
    orf_a = generate_random_orf(rng, 60)
    orf_b = generate_random_orf(rng, 45)
    recs: List[ParsedRecord] = []
    for idx in range(n_seqs):
        ga = orf_a if idx == 0 else mutate_orf_synonymous(rng, orf_a, mut_rate=0.18)
        gb = orf_b if idx == 0 else mutate_orf_synonymous(rng, orf_b, mut_rate=0.18)
        if idx in (14, 29, 39):  # scale_15, scale_30, scale_40: 3-nt codon deletion in GeneA
            ga = ga[:45] + ga[48:]
        seq = u5 + ga + igr + gb + u3
        feats: List[ParsedFeature] = []
        if idx == 0:
            a_s, a_e = len(u5), len(u5) + len(ga)
            b_s, b_e = a_e + len(igr), a_e + len(igr) + len(gb)
            feats = [
                ParsedFeature("CDS", a_s, a_e, strand=1, qualifiers={"gene": ["GeneA"]}),
                ParsedFeature("CDS", b_s, b_e, strand=1, qualifiers={"gene": ["GeneB"]}),
            ]
        recs.append(ParsedRecord(f"scale_{idx + 1:02d}", f"scale_{idx + 1:02d}", f"Scale {idx + 1}", seq, feats))
    return recs


def _build_t3_13_union_boundary_absent_panel(seed: int = 3013) -> List[ParsedRecord]:
    """Build 6-record union panel: ref_no_orfx, 2 heterogeneously named/shifted carriers, 1 unann carrier, 2 absent."""
    rng = random.Random(seed)
    u5 = generate_dna(rng, 45)
    igr1 = generate_dna(rng, 40)
    igr2 = generate_dna(rng, 40)
    u3 = generate_dna(rng, 45)
    core1 = generate_random_orf(rng, 60)
    core2 = generate_random_orf(rng, 60)
    orfx = generate_random_orf(rng, 45)  # 135 bp

    def _core_feats(seq_len: int, c1_len: int, c2_len: int) -> List[ParsedFeature]:
        return [
            ParsedFeature("CDS", len(u5), len(u5) + c1_len, strand=1, qualifiers={"gene": ["Core1"]}),
            ParsedFeature("CDS", seq_len - len(u3) - c2_len, seq_len - len(u3), strand=1, qualifiers={"gene": ["Core2"]}),
        ]

    ref_seq = u5 + core1 + igr1 + igr2 + core2 + u3
    ref = ParsedRecord("ref_no_orfx", "ref_no_orfx", "Ref without ORFX", ref_seq, _core_feats(len(ref_seq), len(core1), len(core2)))

    c1_a = mutate_orf_synonymous(rng, core1, 0.12)
    c2_a = mutate_orf_synonymous(rng, core2, 0.12)
    ox_1 = orfx
    seq_a1 = u5 + c1_a + igr1 + ox_1 + igr2 + c2_a + u3
    ann_1 = ParsedRecord(
        "ann_1",
        "ann_1",
        "Annotated ORFx",
        seq_a1,
        _core_feats(len(seq_a1), len(c1_a), len(c2_a))
        + [ParsedFeature("CDS", len(u5) + len(c1_a) + len(igr1), len(u5) + len(c1_a) + len(igr1) + len(ox_1), strand=1, qualifiers={"gene": ["ORFx"]})],
    )

    # ann_2: heterogeneous name "hypothetical_1" + 5' shifted +1 codon (+3 nt) into igr1
    c1_b = mutate_orf_synonymous(rng, core1, 0.12)
    c2_b = mutate_orf_synonymous(rng, core2, 0.12)
    ox_2 = "ATG" + "GCT" + mutate_orf_synonymous(rng, orfx, 0.12)[3:]
    ox2_s = len(u5) + len(c1_b) + len(igr1) - 3
    seq_a2 = u5 + c1_b + igr1[:-3] + ox_2 + igr2 + c2_b + u3
    ann_2 = ParsedRecord(
        "ann_2",
        "ann_2",
        "Annotated shifted hypothetical_1",
        seq_a2,
        _core_feats(len(seq_a2), len(c1_b), len(c2_b))
        + [ParsedFeature("CDS", ox2_s, ox2_s + len(ox_2), strand=1, qualifiers={"gene": ["hypothetical_1"]})],
    )

    # unann_carrier: unannotated carrier captured by Tier 3
    c1_u = mutate_orf_synonymous(rng, core1, 0.12)
    c2_u = mutate_orf_synonymous(rng, core2, 0.12)
    ox_3 = mutate_orf_synonymous(rng, orfx, 0.12)
    unann_carrier = ParsedRecord(
        "unann_carrier",
        "unann_carrier",
        "Unannotated ORFX carrier",
        u5 + c1_u + igr1 + ox_3 + igr2 + c2_u + u3,
        [],
    )

    c1_abs = mutate_orf_synonymous(rng, core1, 0.12)
    c2_abs = mutate_orf_synonymous(rng, core2, 0.12)
    seq_abs1 = u5 + c1_abs + igr1 + igr2 + c2_abs + u3
    absent_1 = ParsedRecord(
        "absent_1",
        "absent_1",
        "Annotated absent",
        seq_abs1,
        _core_feats(len(seq_abs1), len(c1_abs), len(c2_abs)),
    )

    absent_2 = ParsedRecord(
        "absent_2",
        "absent_2",
        "Unannotated absent",
        u5 + mutate_orf_synonymous(rng, core1, 0.12) + igr1 + igr2 + mutate_orf_synonymous(rng, core2, 0.12) + u3,
        [],
    )

    return [ref, ann_1, ann_2, unann_carrier, absent_1, absent_2]


def _build_t3_16_bidir_overlap_panel(seed: int = 3016) -> List[ParsedRecord]:
    """Extend generate_overlap_panel with IGR + minus-strand RevGene + 3' UTR."""
    rng = random.Random(seed)
    base = generate_overlap_panel(rng, n_seqs=4, with_indel=True)
    igr = generate_dna(rng, 40)
    utr3 = generate_dna(rng, 40)
    rev_base = generate_random_orf(rng, 50)
    out: List[ParsedRecord] = []
    for idx, rec in enumerate(base):
        r_orf = rev_base if idx == 0 else mutate_orf_synonymous(rng, rev_base, mut_rate=0.15)
        r_rc = revcomp(r_orf)
        rev_s = len(rec.seq) + len(igr)
        rev_e = rev_s + len(r_rc)
        new_feats = list(rec.features) + [
            ParsedFeature("CDS", rev_s, rev_e, strand=-1, qualifiers={"gene": ["RevGene"]})
        ]
        out.append(
            ParsedRecord(
                rec.id,
                rec.name,
                rec.description,
                rec.seq + igr + r_rc + utr3,
                new_feats,
            )
        )
    return out


def _build_two_gene_panel(seed: int, n_seqs: int = 4) -> List[ParsedRecord]:
    """Build multi-isolate 2-CDS panel with synonymous variation, UTR SNPs, and a 3-nt indel."""
    rng = random.Random(seed)
    u5 = generate_dna(rng, 35)
    igr = generate_dna(rng, 30)
    u3 = generate_dna(rng, 35)
    orf1 = generate_random_orf(rng, 45)
    orf2 = generate_random_orf(rng, 35)
    recs: List[ParsedRecord] = []
    for idx in range(n_seqs):
        cur_u5 = u5
        if idx > 0:
            u5_list = list(u5)
            u5_list[5] = {"A": "C", "C": "G", "G": "T", "T": "A"}[u5_list[5]]
            u5_list[18] = {"A": "G", "G": "A", "C": "T", "T": "C"}[u5_list[18]]
            cur_u5 = "".join(u5_list)
        g1 = orf1 if idx == 0 else mutate_orf_synonymous(rng, orf1, mut_rate=0.18)
        g2 = orf2 if idx == 0 else mutate_orf_synonymous(rng, orf2, mut_rate=0.18)
        if idx == n_seqs - 1 and n_seqs >= 3:
            g1 = g1[:30] + g1[33:]  # 3-nt codon deletion in Gene1
        seq = cur_u5 + g1 + igr + g2 + u3
        c1_s, c1_e = len(cur_u5), len(cur_u5) + len(g1)
        c2_s, c2_e = c1_e + len(igr), c1_e + len(igr) + len(g2)
        recs.append(
            ParsedRecord(
                f"iso_{idx + 1}",
                f"iso_{idx + 1}",
                f"Two-gene isolate {idx + 1}",
                seq,
                [
                    ParsedFeature("CDS", c1_s, c1_e, strand=1, qualifiers={"gene": ["Gene1"]}),
                    ParsedFeature("CDS", c2_s, c2_e, strand=1, qualifiers={"gene": ["Gene2"]}),
                ],
            )
        )
    return recs


# ==============================================================================
# Tier 3 Pairwise Combination Tests (T3-01 .. T3-18)
# ==============================================================================


@pytest.mark.m3
def test_t3_01_minus_strand_spliced_gff3_cumulative_phase(tmp_path: Path, run_smart_align) -> None:
    """T3-01: GFF3 cumulative phase (0 -> 1 on 11+13 bp exons) combined with minus-strand spliced CDS."""
    seq_lens, fasta_seqs, gff_txt = generate_spliced_gff3_panel(
        random.Random(3001),
        exon_lengths=(11, 13),
        initial_phase=0,
        strand=-1,
        n_seqs=3,
        with_codon_indel=True,
    )
    del seq_lens
    in_fa = write_fasta_file(tmp_path / "t3_01.fasta", fasta_seqs)
    in_gff = tmp_path / "t3_01.gff3"
    in_gff.write_text(gff_txt, encoding="utf-8")
    out_p = tmp_path / "out_t3_01"
    qc_p = tmp_path / "qc_t3_01.tsv"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    raw_seqs = dict(fasta_seqs)
    gff_map = parse_gff3_independent(gff_txt)
    raw_recs = [ParsedRecord(rid, rid, rid, raw_seqs[rid], gff_map[rid]) for rid, _ in fasta_seqs]
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))

    verify_lossless_fasta(raw_seqs, aln)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )

    seq1_exons: List[Tuple[int, int, int]] = []
    for ln in Path(f"{out_p}.ungapped.gff3").read_text(encoding="utf-8").splitlines():
        if not ln or ln.startswith("#"):
            continue
        cols = ln.split("\t")
        if cols[0] == "seq_1" and cols[2] == "CDS":
            assert cols[6] == "-"
            seq1_exons.append((int(cols[3]) - 1, int(cols[4]), int(cols[7])))
    seq1_exons.sort(key=lambda x: x[0], reverse=True)
    assert [(e0 - s0, ph) for s0, e0, ph in seq1_exons] == [(11, 0), (13, 1)]

    verify_geneious_zip(Path(f"{out_p}.geneious"), expected_minus_genes={"SplicedCDS"})
    audits = audit_codon_consistency(raw_recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    assert len(audits) == 2
    assert all(au.consistent_pct == 100.0 and au.strand == -1 for au in audits.values())
    assert all(au.stop_column_ok is not False for au in audits.values())
    assert any(au.stop_column_ok is True for au in audits.values())


@pytest.mark.m3
def test_t3_02_genbank_complement_join_styles_minus_strand(tmp_path: Path, run_smart_align) -> None:
    """T3-02: GenBank complement(join(...)) and join(complement(...),complement(...)) on minus-strand CDSs."""
    recs = _build_t3_02_minus_join_styles_panel(seed=3002)
    in_gb = write_genbank_file(tmp_path / "minus_join_styles.gb", recs)
    out_p = tmp_path / "out_t3_02"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln)
    _gf, _ugf, out_gb_recs = verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )
    for rec in out_gb_recs:
        cds_by_gene = {f.gene_name: f for f in rec.features if f.feature_type == "CDS"}
        assert "MinusA" in cds_by_gene and "MinusB" in cds_by_gene
        assert cds_by_gene["MinusA"].strand == -1 and len(cds_by_gene["MinusA"].sub_locations) == 2
        assert cds_by_gene["MinusB"].strand == -1 and len(cds_by_gene["MinusB"].sub_locations) == 2

    verify_geneious_zip(Path(f"{out_p}.geneious"), expected_minus_genes={"MinusA", "MinusB"})
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    assert len(audits) == 4
    assert all(au.consistent_pct == 100.0 and au.strand == -1 for au in audits.values())


@pytest.mark.m4
def test_t3_03_overlap_primary_per_gene_and_nexus_partitions(tmp_path: Path, run_smart_align) -> None:
    """T3-03: --overlap-mode primary combined with --per-gene-dir, --partitions NEXUS, and --blocks-bed/tsv."""
    recs = generate_overlap_panel(random.Random(3003), n_seqs=4, with_indel=True)
    expected_len_iso1 = {
        f.gene_name: f.end - f.start for f in recs[0].features if f.feature_type == "CDS"
    }
    expected_len_iso4 = {
        f.gene_name: f.end - f.start for f in recs[-1].features if f.feature_type == "CDS"
    }
    in_gb = write_genbank_file(tmp_path / "overlap.gb", recs)
    out_p = tmp_path / "out_t3_03"
    pg_dir = tmp_path / "per_gene"
    nex_p = tmp_path / "parts.nex"
    tsv_p = tmp_path / "blocks.tsv"
    bed_p = tmp_path / "blocks.bed"

    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--overlap-mode",
            "primary",
            "--priority-genes",
            "GeneA",
            "--per-gene-dir",
            str(pg_dir),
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
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    b_rows = verify_blocks_bed_and_tsv(bed_p, tsv_p, aln_len)
    ov_rows = [r for r in b_rows if r["block_type"] == "CDS_OVERLAP"]
    assert ov_rows, f"Expected CDS_OVERLAP block in {b_rows}"
    parse_nexus_sets_and_verify(nex_p, aln_len, expected_blocks=b_rows)

    audits = audit_codon_consistency(recs, aln, tsv_p, allow_overlap=True)
    assert audits
    assert all(au.consistent_pct == 100.0 for au in audits.values())

    pg = verify_per_gene_dir(pg_dir, expected_genes=["GeneA", "GeneB"], strip_stops=False)
    for gname in ("GeneA", "GeneB"):
        nt_map, aa_map = next(val for k, val in pg.items() if gname.lower() in k.lower())
        assert len(nt_map["iso1"].replace("-", "")) == expected_len_iso1[gname]
        assert len(nt_map["iso4"].replace("-", "")) == expected_len_iso4[gname]
        assert nt_map["iso1"].replace("-", "").startswith("ATG")
        assert nt_map["iso1"].replace("-", "").endswith("TAA")
        assert "---" in nt_map["iso4"]
        assert "*" not in aa_map["iso1"][:-1]


@pytest.mark.m2
def test_t3_04_boundary_anchoring_terminal_stop_and_four_case_fs(tmp_path: Path, run_smart_align) -> None:
    """T3-04: Tier 1 shifted boundary anchoring + forced terminal stop column + 4-case frameshift engine."""
    recs = _build_t3_04_anchor_stop_fs_panel(seed=3004)
    in_gb = write_genbank_file(tmp_path / "t3_04.gb", recs)
    out_p = tmp_path / "out_t3_04"
    qc_p = tmp_path / "qc_t3_04.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})

    def _cds_rows(rid: str) -> List[Dict[str, str]]:
        return [row for (r, _b), row in qc_rows.items() if r == rid and row["status"] != "NON_CODING"]

    assert any(r["status"] == "INTACT" and int(r["internal_stops"]) == 0 for r in _cds_rows("tier1_shifted"))
    assert any(r["status"] in ("OVERRUN_TRIMMED", "INTACT") and int(r["frameshift_count"]) == 0 for r in _cds_rows("case1_overrun"))
    assert any(r["status"] == "PREMATURE_STOP" and int(r["internal_stops"]) >= 1 for r in _cds_rows("case2_premature"))
    assert any(r["status"] == "FRAMESHIFT" and int(r["frameshift_count"]) >= 1 for r in _cds_rows("case3_indel"))
    assert any(r["status"] in ("ABSENT", "DEGRADED") for r in _cds_rows("case4_absent"))

    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    cds_b = next(b for b in ga.consensus_blocks if "Codon" in b["type"])
    stop_start = cds_b["max"] - 3
    assert aln["ref"][stop_start : cds_b["max"]] == "TAA"
    assert aln["tier1_shifted"][stop_start : cds_b["max"]] == "TAG"
    assert aln["case1_overrun"][stop_start : cds_b["max"]] == "TGA"
    assert aln["case2_premature"][stop_start : cds_b["max"]] == "TAA"

    audits = audit_codon_consistency(
        recs,
        aln,
        Path(f"{out_p}.geneious"),
        qc_statuses=_qc_status_map(qc_rows),
        exclude_statuses=frozenset({"ABSENT", "DEGRADED", "FRAMESHIFT"}),
        check_stop_column=False,
    )
    assert audits
    assert all(au.consistent_pct == 100.0 for au in audits.values())


@pytest.mark.m2
def test_t3_05_refine_boundaries_trims_overrun_to_stop_column(tmp_path: Path, run_smart_align) -> None:
    """T3-05: --refine-boundaries trims 9-nt unannotated 3' overrun back to forced aligned stop column."""
    recs = _build_t3_05_refine_stop_panel(seed=3005)
    in_gb = write_genbank_file(tmp_path / "refine_stop.gb", recs)
    out_p = tmp_path / "out_t3_05"
    qc_p = tmp_path / "qc_t3_05.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--refine-boundaries", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "q_intact", "q_overrun_9"})
    q_cds = [row for (rid, _b), row in qc_rows.items() if rid == "q_overrun_9" and row["status"] != "NON_CODING"]
    assert q_cds and all(int(r["internal_stops"]) == 0 and int(r["frameshift_count"]) == 0 for r in q_cds)

    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    cds_b = next(b for b in ga.consensus_blocks if "Codon" in b["type"])
    assert aln["ref"][cds_b["max"] - 3 : cds_b["max"]] == "TAA"
    assert aln["q_intact"][cds_b["max"] - 3 : cds_b["max"]] == "TAG"
    assert aln["q_overrun_9"][cds_b["max"] - 3 : cds_b["max"]] == "TGA"
    trailing_ungapped = aln["q_overrun_9"][cds_b["max"] :].replace("-", "")
    assert trailing_ungapped.startswith("GACTCTGAT")

    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0
        assert au.stop_column_ok is True


@pytest.mark.m4
def test_t3_06_auto_orient_plus_circular_joint_recovery(tmp_path: Path, run_smart_align) -> None:
    """T3-06: --auto-orient + --circular jointly recover canonical origin and log transforms in --manifest."""
    panel = generate_circular_bidirectional_panel(
        random.Random(3006),
        rotation_offsets=(0, 400, 950, 1450),
        genome_len=1800,
    )
    recs = [panel[0], transform_record_rc(panel[1]), panel[2], transform_record_rc(panel[3])]
    in_gb = write_genbank_file(tmp_path / "circ_rc_joint.gb", recs)
    out_p = tmp_path / "out_t3_06"
    qc_p = tmp_path / "qc_t3_06.tsv"
    man_p = tmp_path / "manifest_t3_06.json"
    tsv_p = tmp_path / "blocks_t3_06.tsv"

    proc = run_smart_align(
        [
            str(in_gb),
            "-r",
            "circ_1",
            "-o",
            str(out_p),
            "--auto-orient",
            "--circular",
            "--qc-tsv",
            str(qc_p),
            "--manifest",
            str(man_p),
            "--blocks-tsv",
            str(tsv_p),
        ]
    )
    assert proc.returncode == 0, proc.stderr

    man = verify_manifest_json(
        man_p,
        input_paths=[in_gb],
        output_paths=[Path(f"{out_p}.fasta"), Path(f"{out_p}.gbk")],
        expected_reference="circ_1",
    )
    tf = man["transforms"]
    assert tf["circ_1"]["flipped"] is False and tf["circ_1"]["rotation_offset"] == 0
    assert tf["circ_3"]["flipped"] is False and tf["circ_3"]["rotation_offset"] != 0
    assert tf["circ_2"]["flipped"] is True and tf["circ_2"]["rotation_offset"] != 0
    assert tf["circ_4"]["flipped"] is True and tf["circ_4"]["rotation_offset"] != 0

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    qc_tf = _transforms_from_qc(qc_rows)
    for rid in ("circ_1", "circ_2", "circ_3", "circ_4"):
        assert qc_tf[rid]["flipped"] == tf[rid]["flipped"]
        assert qc_tf[rid]["rotation_offset"] == tf[rid]["rotation_offset"]

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln, transforms=tf)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )
    audits = audit_codon_consistency(recs, aln, tsv_p, transforms=tf, check_stop_column=True)
    assert len(audits) == 2
    assert all(au.consistent_pct == 100.0 for au in audits.values())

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
    assert val.returncode == 0, f"validate failed:\n{val.stdout}\n{val.stderr}"


@pytest.mark.m3
def test_t3_07_auto_orient_gff3_phased_spliced_cds(tmp_path: Path, run_smart_align) -> None:
    """T3-07: --auto-orient flips RC contigs carrying GFF3 phase=2 spliced CDSs preserving cumulative phases."""
    _lens, fasta_seqs, gff_txt = generate_spliced_gff3_panel(
        random.Random(3007),
        exon_lengths=(25, 28),
        initial_phase=2,
        strand=1,
        n_seqs=4,
        with_codon_indel=True,
    )
    gff_map = parse_gff3_independent(gff_txt)
    base_recs = [ParsedRecord(rid, rid, rid, seq, gff_map[rid]) for rid, seq in fasta_seqs]
    recs = [
        base_recs[0],
        transform_record_rc(base_recs[1]),
        base_recs[2],
        transform_record_rc(base_recs[3]),
    ]
    in_fa = write_fasta_file(tmp_path / "rc_phased.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "rc_phased.gff3",
        {r.id: len(r.seq) for r in recs},
        {r.id: r.features for r in recs},
    )
    out_p = tmp_path / "out_t3_07"
    qc_p = tmp_path / "qc_t3_07.tsv"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    tf = _transforms_from_qc(qc_rows)
    assert tf["seq_1"]["flipped"] is False and tf["seq_3"]["flipped"] is False
    assert tf["seq_2"]["flipped"] is True and tf["seq_4"]["flipped"] is True

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln, transforms=tf)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )

    for rid in ("seq_1", "seq_2", "seq_3", "seq_4"):
        rows: List[Tuple[int, int]] = []
        for ln in Path(f"{out_p}.ungapped.gff3").read_text(encoding="utf-8").splitlines():
            if not ln or ln.startswith("#"):
                continue
            cols = ln.split("\t")
            if cols[0] == rid and cols[2] == "CDS":
                assert cols[6] == "+"
                rows.append((int(cols[3]), int(cols[7])))
        rows.sort(key=lambda x: x[0])
        assert [ph for _s, ph in rows] == [2, 1], f"Unexpected phases for {rid}: {rows}"

    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf, check_stop_column=True)
    assert audits
    assert all(au.consistent_pct == 100.0 for au in audits.values())


@pytest.mark.m3
def test_t3_08_circular_minus_strand_origin_spanning_cap(tmp_path: Path, run_smart_align) -> None:
    """T3-08: --circular unwraps annotated & unannotated origin-spanning minus-strand Cap ORF cleanly."""
    recs = generate_circular_bidirectional_panel(
        random.Random(3008),
        rotation_offsets=(0, 1450, 1550, 1500),
        genome_len=1800,
        with_indels=True,
    )
    recs[3].features = []  # unannotated origin-spanning -Cap query
    in_gb = write_genbank_file(tmp_path / "circ_cap_origin.gb", recs)
    out_p = tmp_path / "out_t3_08"
    qc_p = tmp_path / "qc_t3_08.tsv"

    proc = run_smart_align([str(in_gb), "-r", "circ_1", "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    tf = _transforms_from_qc(qc_rows)
    assert tf["circ_1"]["rotation_offset"] == 0
    for rid in ("circ_2", "circ_3", "circ_4"):
        assert tf[rid]["rotation_offset"] != 0

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln, transforms=tf)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )

    ga = verify_geneious_zip(Path(f"{out_p}.geneious"), expected_minus_genes={"Cap"})
    cap_blocks = [b for b in ga.consensus_blocks if "Codon" in b["type"] and b["direction"] == "rightToLeft"]
    assert len(cap_blocks) == 1, f"Expected single contiguous Cap coding block, got {cap_blocks}"

    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf, check_stop_column=True)
    assert any("Cap" in k for k in audits)
    for au in audits.values():
        assert au.consistent_pct == 100.0
        assert au.unannotated_frame_ok is not False


@pytest.mark.m3
def test_t3_09_segmented_with_auto_orient_rc_contigs(tmp_path: Path, run_smart_align) -> None:
    """T3-09: --segmented + --auto-orient clusters and orients annotated and unannotated RC contigs per segment."""
    base = generate_ambisense_segmented_panel(random.Random(3009), n_seg_a=4, n_seg_b=4)
    recs: List[ParsedRecord] = []
    for rec in base:
        if rec.id.startswith("sample2_") or rec.id.startswith("sample4_"):
            rc_r = transform_record_rc(rec)
            if rec.id.startswith("sample4_"):
                rc_r.features = []  # unannotated RC contig
            recs.append(rc_r)
        else:
            recs.append(rec)

    in_gb = write_genbank_file(tmp_path / "seg_rc.gb", recs)
    out_p = tmp_path / "out_t3_09"
    qc_p = tmp_path / "qc_t3_09.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--segmented", "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    seg_fastas = _discover_segment_fastas(out_p)
    assert len(seg_fastas) == 2, f"Expected 2 segment FASTAs, got {seg_fastas}"

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    tf = _transforms_from_qc(qc_rows)
    for rid in ("sample2_ctgA", "sample4_ctgA", "sample2_ctgB", "sample4_ctgB"):
        assert tf[rid]["flipped"] is True
    for rid in ("sample1_ctgA", "sample3_ctgA", "sample1_ctgB", "sample3_ctgB"):
        assert tf[rid]["flipped"] is False

    raw_map = {r.id: r.seq for r in recs}
    partitioned_ids: List[set] = []
    for sf in seg_fastas:
        aln = parse_fasta_independent(sf)
        partitioned_ids.append(set(aln.keys()))
        verify_lossless_fasta({k: raw_map[k] for k in aln}, aln, transforms=tf)
        stem = sf.with_suffix("")
        audits = audit_codon_consistency(recs, aln, Path(f"{stem}.geneious"), transforms=tf)
        assert len(audits) == 2
        for au in audits.values():
            assert au.consistent_pct == 100.0
            assert au.unannotated_frame_ok is not False

    assert set(map(frozenset, partitioned_ids)) == {
        frozenset({f"sample{i}_ctgA" for i in range(1, 5)}),
        frozenset({f"sample{i}_ctgB" for i in range(1, 5)}),
    }


@pytest.mark.m4
def test_t3_10_segmented_per_gene_partitions_and_manifest(tmp_path: Path, run_smart_align) -> None:
    """T3-10: --segmented exports per-segment NEXUS partitions, stop-stripped per-gene MSAs, and unified manifest."""
    recs = generate_ambisense_segmented_panel(random.Random(3010), n_seg_a=3, n_seg_b=3)
    in_gb = write_genbank_file(tmp_path / "seg_down.gb", recs)
    out_p = tmp_path / "out_t3_10"
    pg_dir = tmp_path / "genes_t3_10"
    nex_p = tmp_path / "parts_t3_10.nex"
    man_p = tmp_path / "manifest_t3_10.json"

    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--segmented",
            "--per-gene-dir",
            str(pg_dir),
            "--strip-stops",
            "--partitions",
            str(nex_p),
            "--manifest",
            str(man_p),
        ]
    )
    assert proc.returncode == 0, proc.stderr

    seg_fastas = _discover_segment_fastas(out_p)
    assert len(seg_fastas) == 2
    raw_map = {r.id: r.seq for r in recs}

    seg_lens: Dict[str, int] = {}
    for sf in seg_fastas:
        aln = parse_fasta_independent(sf)
        seg_lens[sf.stem] = len(next(iter(aln.values())))
        verify_lossless_fasta({k: raw_map[k] for k in aln}, aln)
        audits = audit_codon_consistency(recs, aln, Path(f"{sf.with_suffix('')}.geneious"))
        assert len(audits) == 2
        assert all(au.consistent_pct == 100.0 for au in audits.values())

    nex_files = sorted(nex_p.parent.glob(f"{nex_p.stem}_*{nex_p.suffix}"))
    if not nex_files and nex_p.exists():
        nex_files = [nex_p]
    assert len(nex_files) == 2, f"Expected 2 per-segment NEXUS files, got {nex_files}"
    for sf in seg_fastas:
        seg_tag = sf.stem[len(out_p.name) + 1 :]
        nf = next((p for p in nex_files if seg_tag in p.stem), None)
        assert nf is not None, f"No NEXUS partition file matching segment '{seg_tag}' in {nex_files}"
        parse_nexus_sets_and_verify(nf, seg_lens[sf.stem])

    sub_dirs = sorted(d for d in pg_dir.iterdir() if d.is_dir())
    if sub_dirs:
        found_genes: set = set()
        for sd in sub_dirs:
            parsed = verify_per_gene_dir(sd, strip_stops=True)
            found_genes.update(k.lower() for k in parsed)
        for eg in ("gpc", "np", "z", "l"):
            assert any(eg == k or k.endswith(f"_{eg}") or eg in k.split("_") for k in found_genes)
    else:
        verify_per_gene_dir(pg_dir, expected_genes=["GPC", "NP", "Z", "L"], strip_stops=True)

    man = verify_manifest_json(man_p, input_paths=[in_gb], output_paths=seg_fastas)
    assert len(man["transforms"]) == 6
    man_text = json.dumps(man)
    assert "sample1_ctgA" in man_text and "sample1_ctgB" in man_text


@pytest.mark.m4
def test_t3_11_scale_mode_with_partitions_and_per_gene_strip_stops(
    tmp_path: Path, run_smart_align, mafft_spy
) -> None:
    """T3-11: --scale-mode --core-size 10 with --partitions, --per-gene-dir --strip-stops, and validate."""
    recs = _build_t3_11_scale_panel(seed=3011, n_seqs=40)
    in_gb = write_genbank_file(tmp_path / "scale40.gb", recs)
    out_p = tmp_path / "out_t3_11"
    nex_p = tmp_path / "parts_t3_11.nex"
    pg_dir = tmp_path / "genes_t3_11"
    tsv_p = tmp_path / "blocks_t3_11.tsv"
    bed_p = tmp_path / "blocks_t3_11.bed"

    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--scale-mode",
            "--core-size",
            "10",
            "--partitions",
            str(nex_p),
            "--per-gene-dir",
            str(pg_dir),
            "--strip-stops",
            "--blocks-tsv",
            str(tsv_p),
            "--blocks-bed",
            str(bed_p),
        ],
        prepend_path=mafft_spy["bin_dir"],
        env_overrides={"SMART_ALIGN_MAFFT_SPY_LOG": str(mafft_spy["log_file"])},
    )
    assert proc.returncode == 0, proc.stderr

    calls = [json.loads(ln) for ln in mafft_spy["log_file"].read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert any("--add" in c["argv"] and "--keeplength" in c["argv"] for c in calls), (
        f"Expected --add --keeplength in MAFFT calls, got {calls}"
    )

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert len(aln) == 40
    aln_len = len(next(iter(aln.values())))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)

    b_rows = verify_blocks_bed_and_tsv(bed_p, tsv_p, aln_len)
    parse_nexus_sets_and_verify(nex_p, aln_len, expected_blocks=b_rows)
    pg = verify_per_gene_dir(pg_dir, expected_genes=["GeneA", "GeneB"], strip_stops=True)
    for gname, (nt_map, _aa_map) in pg.items():
        assert len(nt_map) == 40, f"Expected 40 sequences in per-gene {gname}"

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
def test_t3_12_accuracy_high_with_overlap_primary(tmp_path: Path, run_smart_align, mafft_spy) -> None:
    """T3-12: --accuracy high (L-INS-i --localpair) combined with --overlap-mode primary."""
    recs = generate_overlap_panel(random.Random(3012), n_seqs=4, with_indel=True)
    alt_sense = ("GCT", "GGT", "GTT")
    for idx, rec in enumerate(recs[1:]):
        seq_list = list(rec.seq)
        # 3 SNPs in utr5 [0, 40) so non-coding MSA is non-identical
        for pos in (3, 12, 24):
            seq_list[pos] = {"A": "C", "C": "G", "G": "T", "T": "A"}[seq_list[pos]]
        # Non-synonymous sense codons in GeneA upstream [40, 460) so protein MSA is non-identical
        seq_list[55:58] = list(alt_sense[idx])
        seq_list[85:88] = list(alt_sense[(idx + 1) % 3])
        rec.seq = "".join(seq_list)

    in_gb = write_genbank_file(tmp_path / "ov_high.gb", recs)
    out_p = tmp_path / "out_t3_12"
    tsv_p = tmp_path / "blocks_t3_12.tsv"

    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--accuracy",
            "high",
            "--overlap-mode",
            "primary",
            "--priority-genes",
            "GeneA",
            "--blocks-tsv",
            str(tsv_p),
        ],
        prepend_path=mafft_spy["bin_dir"],
        env_overrides={"SMART_ALIGN_MAFFT_SPY_LOG": str(mafft_spy["log_file"])},
    )
    assert proc.returncode == 0, proc.stderr

    calls = [json.loads(ln) for ln in mafft_spy["log_file"].read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert any("--localpair" in c["argv"] and "--amino" in c["argv"] for c in calls), (
        f"Expected --localpair for protein block MSA, got {calls}"
    )
    assert any("--localpair" in c["argv"] and "--amino" not in c["argv"] for c in calls), (
        f"Expected --localpair for non-coding block MSA, got {calls}"
    )

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    ov_blocks = [b for b in ga.consensus_blocks if "Overlap" in b["description"] or b["qualifiers"].get("priority_gene")]
    assert ov_blocks
    assert all(b["type"] == "Smart-Align: Codon MSA" for b in ov_blocks)
    assert any(b["qualifiers"].get("priority_gene") == "GeneA" for b in ov_blocks)

    audits = audit_codon_consistency(recs, aln, tsv_p, allow_overlap=True)
    assert audits
    assert all(au.consistent_pct == 100.0 for au in audits.values())


@pytest.mark.m5
def test_t3_13_union_mode_tier1_tier3_boundary_anchoring_and_absent(tmp_path: Path, run_smart_align) -> None:
    """T3-13: --block-mode union clusters Tier 1 shifted orthologs, captures Tier 3 unannotated carrier, flags ABSENT."""
    recs = _build_t3_13_union_boundary_absent_panel(seed=3013)
    in_gb = write_genbank_file(tmp_path / "union_3tier.gb", recs)
    out_p = tmp_path / "out_t3_13"
    qc_p = tmp_path / "qc_t3_13.tsv"
    tsv_p = tmp_path / "blocks_t3_13.tsv"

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
    assert len(cds_rows) == 3, f"Expected Core1 + 1 accessory CDS + Core2, got {cds_rows}"
    acc_block = cds_rows[1]
    acc_name = acc_block["block_name"]
    c0, c1 = int(acc_block["aln_start"]), int(acc_block["aln_end"])
    for rid in ("ref_no_orfx", "absent_1", "absent_2"):
        assert set(aln[rid][c0:c1]) == {"-"}, f"Expected pure gaps in accessory block for {rid}"

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    for rid in ("ref_no_orfx", "absent_1", "absent_2"):
        assert qc_rows[(rid, acc_name)]["status"] == "ABSENT"
    for rid in ("ann_1", "ann_2", "unann_carrier"):
        assert qc_rows[(rid, acc_name)]["status"] == "INTACT"
        assert int(qc_rows[(rid, acc_name)]["internal_stops"]) == 0

    audits = audit_codon_consistency(
        recs,
        aln,
        tsv_p,
        qc_statuses=_qc_status_map(qc_rows),
        check_stop_column=True,
    )
    assert len(audits) == 3
    for au in audits.values():
        assert au.consistent_pct == 100.0
        assert au.unannotated_frame_ok is not False


@pytest.mark.m5
def test_t3_14_union_mode_minus_strand_accessory_orf(tmp_path: Path, run_smart_align) -> None:
    """T3-14: --block-mode union creates minus-strand accessory CDS block absent in reference."""
    recs = generate_union_accessory_panel(random.Random(3014), bidirectional=True)
    in_gb = write_genbank_file(tmp_path / "union_minus.gb", recs)
    out_p = tmp_path / "out_t3_14"
    qc_p = tmp_path / "qc_t3_14.tsv"
    tsv_p = tmp_path / "blocks_t3_14.tsv"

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
    minus_rows = [r for r in cds_rows if int(r["strand"]) == -1]
    assert len(minus_rows) == 1, f"Expected 1 minus-strand accessory CDS row, got {cds_rows}"
    orfb_row = minus_rows[0]
    c0, c1 = int(orfb_row["aln_start"]), int(orfb_row["aln_end"])
    assert set(aln["ref_no_orfx"][c0:c1]) == {"-"}

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    assert qc_rows[("ref_no_orfx", orfb_row["block_name"])]["status"] == "ABSENT"
    verify_geneious_zip(Path(f"{out_p}.geneious"), expected_minus_genes={"ORF_B"})

    audits = audit_codon_consistency(
        recs,
        aln,
        tsv_p,
        qc_statuses=_qc_status_map(qc_rows),
        check_stop_column=True,
    )
    assert audits[orfb_row["block_name"]].strand == -1
    assert all(au.consistent_pct == 100.0 for au in audits.values())


@pytest.mark.m4
def test_t3_15_skip_failed_liftover_qc_tsv_and_manifest(tmp_path: Path, run_smart_align, mafft_spy) -> None:
    """T3-15: --skip-failed-liftover excludes failing query, logs in QC TSV + manifest, and remaining records validate."""
    base_recs = _build_two_gene_panel(seed=3015, n_seqs=3)
    id_map = ["ref", "good_1", "good_2"]
    for rec, new_id in zip(base_recs, id_map):
        rec.id = new_id
        rec.name = new_id

    fail_motif = "ACGTTCGATCGATCGATCGTAGCA"
    bad_seq = fail_motif + base_recs[0].seq[len(fail_motif) :]
    bad_q = ParsedRecord("bad_q", "bad_q", "Failing query", bad_seq, [])
    cohort = base_recs + [bad_q]

    in_fa = write_fasta_file(tmp_path / "cohort.fasta", [(r.id, r.seq) for r in cohort])
    in_gff = write_gff3_file(
        tmp_path / "cohort.gff3",
        {r.id: len(r.seq) for r in base_recs},
        {r.id: r.features for r in base_recs},
    )
    out_p = tmp_path / "out_t3_15"
    qc_p = tmp_path / "qc_t3_15.tsv"
    man_p = tmp_path / "manifest_t3_15.json"
    tsv_p = tmp_path / "blocks_t3_15.tsv"

    proc = run_smart_align(
        [
            str(in_fa),
            "--gff",
            str(in_gff),
            "-o",
            str(out_p),
            "--skip-failed-liftover",
            "--qc-tsv",
            str(qc_p),
            "--manifest",
            str(man_p),
            "--blocks-tsv",
            str(tsv_p),
        ],
        prepend_path=mafft_spy["bin_dir"],
        env_overrides={
            "SMART_ALIGN_MAFFT_SPY_LOG": str(mafft_spy["log_file"]),
            "SMART_ALIGN_MAFFT_FAIL_PATTERN": fail_motif,
        },
    )
    assert proc.returncode == 0, proc.stderr
    assert "bad_q" in (proc.stderr + proc.stdout)

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert set(aln.keys()) == {"ref", "good_1", "good_2"}
    verify_lossless_fasta({r.id: r.seq for r in base_recs}, aln)

    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "good_1", "good_2"})
    bad_rows = [row for (rid, _b), row in qc_rows.items() if rid == "bad_q"]
    if bad_rows:
        assert all(r["status"] in ("SKIPPED", "LIFTOVER_FAILED") for r in bad_rows)

    man = verify_manifest_json(man_p, input_paths=[in_fa, in_gff], output_paths=[Path(f"{out_p}.fasta")])
    assert "bad_q" in json.dumps(man), f"Expected skipped record 'bad_q' logged in manifest: {man}"

    good_raw = write_fasta_file(tmp_path / "good_raw.fasta", [(r.id, r.seq) for r in base_recs])
    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--gff",
            str(in_gff),
            "--raw",
            str(good_raw),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
        ]
    )
    assert val.returncode == 0, f"validate failed:\n{val.stdout}\n{val.stderr}"


@pytest.mark.m3
def test_t3_16_geneious_minus_strand_and_overlap_primary(tmp_path: Path, run_smart_align) -> None:
    """T3-16: .geneious export reflects Smart-Align: Codon MSA on CDS_OVERLAP and rightToLeft on minus-strand CDS."""
    recs = _build_t3_16_bidir_overlap_panel(seed=3016)
    in_gb = write_genbank_file(tmp_path / "bidir_overlap.gb", recs)
    out_p = tmp_path / "out_t3_16"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--overlap-mode", "primary", "--priority-genes", "GeneA"])
    assert proc.returncode == 0, proc.stderr

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln)

    ga = verify_geneious_zip(
        Path(f"{out_p}.geneious"),
        expect_seq_tracks=False,
        expected_seq_ids=list(raw_seqs.keys()),
        expected_aln_len=len(next(iter(aln.values()))),
        expected_minus_genes={"RevGene"},
    )
    ov_blocks = [b for b in ga.consensus_blocks if "Overlap" in b["description"] or b["qualifiers"].get("priority_gene")]
    assert ov_blocks
    assert all(b["type"] == "Smart-Align: Codon MSA" for b in ov_blocks)
    assert any(b["qualifiers"].get("priority_gene") == "GeneA" for b in ov_blocks)

    for sname, anns in ga.bio_annotations.items():
        for gname, expected_dir in (("GeneA", "leftToRight"), ("GeneB", "leftToRight"), ("RevGene", "rightToLeft")):
            matched = [a for a in anns if gname in a["description"]]
            assert matched, f"Missing {gname} annotation on {sname}"
            assert all(iv["direction"] == expected_dir for a in matched for iv in a["intervals"])

    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), allow_overlap=True)
    assert audits
    assert all(au.consistent_pct == 100.0 for au in audits.values())
    assert any(au.strand == -1 for au in audits.values())


@pytest.mark.m4
def test_t3_17_algorithm_localpair_recorded_in_manifest(tmp_path: Path, run_smart_align, mafft_spy) -> None:
    """T3-17: --algorithm localpair passes --localpair to MAFFT and logs algorithm + SHA-256 digests in manifest."""
    recs = _build_two_gene_panel(seed=3017, n_seqs=4)
    in_gb = write_genbank_file(tmp_path / "alg_localpair.gb", recs)
    out_p = tmp_path / "out_t3_17"
    man_p = tmp_path / "manifest_t3_17.json"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--algorithm", "localpair", "--manifest", str(man_p)],
        prepend_path=mafft_spy["bin_dir"],
        env_overrides={"SMART_ALIGN_MAFFT_SPY_LOG": str(mafft_spy["log_file"])},
    )
    assert proc.returncode == 0, proc.stderr

    calls = [json.loads(ln) for ln in mafft_spy["log_file"].read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert any("--localpair" in c["argv"] for c in calls), f"Expected --localpair in MAFFT calls, got {calls}"

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)

    out_files = [
        Path(f"{out_p}.fasta"),
        Path(f"{out_p}.gbk"),
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.geneious"),
    ]
    man = verify_manifest_json(man_p, input_paths=[in_gb], output_paths=out_files)
    cli_args = man["cli_args"]
    if isinstance(cli_args, dict):
        assert cli_args.get("algorithm") == "localpair"
    else:
        assert "localpair" in cli_args

    out_digests = set(man["checksums"]["outputs"].values())
    for check_f in (Path(f"{out_p}.fasta"), Path(f"{out_p}.gbk")):
        assert hashlib.sha256(check_f.read_bytes()).hexdigest() in out_digests


@pytest.mark.m4
def test_t3_18_corrupted_alignment_pinpointed_by_validate_with_blocks_tsv(
    tmp_path: Path, run_smart_align
) -> None:
    """T3-18: Lossless frame-shifted column swap in Gene2 is pinpointed by smart-align validate --blocks-tsv."""
    rng = random.Random(3018)
    u5, igr, u3 = generate_dna(rng, 30), generate_dna(rng, 30), generate_dna(rng, 30)
    orf1 = generate_random_orf(rng, 40)
    orf2 = generate_random_orf(rng, 40)
    recs: List[ParsedRecord] = []
    for idx in range(4):
        g1 = orf1 if idx == 0 else mutate_orf_synonymous(rng, orf1, mut_rate=0.18)
        g2 = orf2 if idx == 0 else mutate_orf_synonymous(rng, orf2, mut_rate=0.18)
        if idx == 1:
            g2 = g2[:42] + g2[45:]  # 3-nt codon deletion at codon 14 of Gene2 in iso_2
        seq = u5 + g1 + igr + g2 + u3
        c1_s, c1_e = len(u5), len(u5) + len(g1)
        c2_s, c2_e = c1_e + len(igr), c1_e + len(igr) + len(g2)
        recs.append(
            ParsedRecord(
                f"iso_{idx + 1}",
                f"iso_{idx + 1}",
                f"Validate pinpoint {idx + 1}",
                seq,
                [
                    ParsedFeature("CDS", c1_s, c1_e, strand=1, qualifiers={"gene": ["Gene1"]}),
                    ParsedFeature("CDS", c2_s, c2_e, strand=1, qualifiers={"gene": ["Gene2"]}),
                ],
            )
        )

    in_gb = write_genbank_file(tmp_path / "val_pin.gb", recs)
    out_p = tmp_path / "out_t3_18"
    tsv_p = tmp_path / "blocks_t3_18.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--blocks-tsv", str(tsv_p)])
    assert proc.returncode == 0, proc.stderr

    clean_val = run_smart_align(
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
    assert clean_val.returncode == 0, f"Baseline validate failed:\n{clean_val.stdout}\n{clean_val.stderr}"

    with tsv_p.open("r", encoding="utf-8") as fh:
        cds_rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    assert len(cds_rows) == 2
    g1_row, g2_row = cds_rows[0], cds_rows[1]
    b1_name, b2_name = g1_row["block_name"], g2_row["block_name"]
    c0, c1 = int(g2_row["aln_start"]), int(g2_row["aln_end"])

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    iso2 = list(aln["iso_2"])
    gap_idx = "".join(iso2[c0:c1]).find("---")
    assert gap_idx >= 0, f"Expected '---' gap inside Gene2 [{c0}, {c1}) for iso_2"
    k = c0 + gap_idx
    assert k + 3 < c1 and iso2[k + 3] != "-"
    iso2[k + 2], iso2[k + 3] = iso2[k + 3], iso2[k + 2]  # preserves exact ungapped sequence & length!
    aln["iso_2"] = "".join(iso2)

    corrupted_fa = write_fasta_file(tmp_path / "corrupted.fasta", list(aln.items()))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)

    val_json = run_smart_align(
        [
            "validate",
            str(corrupted_fa),
            "--raw",
            str(in_gb),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
            "--json",
        ]
    )
    assert val_json.returncode != 0
    payload = json.loads(val_json.stdout)
    assert payload["passed"] is False
    assert payload["lossless_ok"] is True

    def _extract_pct(entry: Mapping[str, Any]) -> float:
        for key in ("consistent_pct", "consistency_pct", "codon_consistency_pct"):
            if key in entry:
                return float(entry[key])
        raise AssertionError(f"No consistency percentage key found in per_block entry: {entry}")

    g1_blk = next(b for b in payload["per_block"] if b1_name in json.dumps(b))
    g2_blk = next(b for b in payload["per_block"] if b2_name in json.dumps(b))
    assert _extract_pct(g1_blk) == 100.0
    assert _extract_pct(g2_blk) < 100.0

    val_text = run_smart_align(
        [
            "validate",
            str(corrupted_fa),
            "--raw",
            str(in_gb),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
        ]
    )
    assert val_text.returncode != 0
    assert b2_name in (val_text.stdout + val_text.stderr)
