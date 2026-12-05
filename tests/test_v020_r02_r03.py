"""
Permanent unit and regression tests for Smart-Align v0.2.0 M2 deliverables:
- R-03: Joint split-codon boundary coupling across continuous CDS | CDS_OVERLAP seams
- R-02 (aligner part): Micro-overlap (<3 nt) Case-4 DEGRADED exemption
"""
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from smart_align import align_genomes, validate_alignment, write_alignment_outputs
from smart_align.aligner import (
    align_all_blocks_parallel,
    align_codon_block,
    reconcile_split_codon_seams,
)
from smart_align.codon import reverse_complement
from smart_align.liftover import PairwiseLiftover
from smart_align.models import AlignedBlock, FeatureSpan, GenomeBlock, ViralRecord
from smart_align.stitcher import stitch_alignment


class TestR03SplitCodonBoundaryCoupling(unittest.TestCase):
    def test_r03_hbv_style_split_codon_seam_plus_strand_and_refine_boundaries(self):
        # Continuous Gene P spanning CDS_P_part1 | OVERLAP_P_S (+1 strand),
        # where a Genotype-D-like query shifts the PreS1 start by 3 nt (or 2 nt via liftover),
        # creating sfx=2 / pfx=1 vs modal sfx=1 / pfx=2 across the seam.
        p_head = "ATGGCTAAATTTGGGCCCAAATTTGGGCCC"  # 30 nt (10 codons)
        # Seam codon: "CAG" (codon 11) + "CAT" (codon 12 split as C | AT)
        # In PreS1 (frame +2 vs P): starts at "ATG" after "C" (i.e. AT + G + ...):
        # S start at pos 6 + 34 = 40: "ATGGGT..."
        p_body_part1 = p_head + "CAG" + "C"  # 34 nt -> ends with C (sfx=1)
        s_insert_33 = "ATGGGAGGTTGGATAGCAAAACCTCGCAAAGGCAT"  # 35 nt: AT + 33 nt PreS1 N-term
        p_tail_ov = "GGGGCTAAAGCTAAATAA"  # 18 nt (6 codons, ends at TAA)

        ref_cds_p = p_body_part1 + s_insert_33 + p_tail_ov  # 34 + 35 + 18 = 87 nt (29 codons)
        ref_seq = "AAAAAA" + ref_cds_p + "CCCCCC"
        ref = ViralRecord(
            id="ref",
            seq=ref_seq,
            features=[
                FeatureSpan("CDS", 6, 6 + len(ref_cds_p), strand=1, qualifiers={"gene": ["P"]}),
                FeatureSpan("CDS", 6 + len(p_body_part1), 6 + len(ref_cds_p), strand=1, qualifiers={"gene": ["S"]}),
            ],
        )
        q_norm = ViralRecord(
            id="q_norm",
            seq="AAAAAA" + p_body_part1.replace("TTT", "TTC") + s_insert_33 + p_tail_ov + "CCCCCC",
            features=[
                FeatureSpan("CDS", 6, 6 + len(ref_cds_p), strand=1, qualifiers={"gene": ["P"]}),
                FeatureSpan("CDS", 6 + len(p_body_part1), 6 + len(ref_cds_p), strand=1, qualifiers={"gene": ["S"]}),
            ],
        )
        # Genotype-D-like unannotated genome lacking the 33-nt PreS1 N-terminal insert
        # ("AT" + 30 nt + "CAT" -> here delete "GGGAGGTTGGATAGCAAAACCTCGCAAAGGCAT" 33 nt, keeping "AT" -> "CAT"?)
        # Keep exact Genotype D structure: P has "...CAGC" + "AT" + "GGGGC..." (Wait: in HBV Genotype D,
        # C-AT is deleted or PreS1 starts 33 nt later; with shifted liftover landing 2 nt earlier inside CAG -> CA | G)
        genod_p = p_head + "CAGC" + "AT" + p_tail_ov  # 30 + 4 + 2 + 18 = 54 nt (18 codons)
        q_genod = ViralRecord(
            id="q_genod",
            seq="AAAAAA" + genod_p + "CCCCCC",
            features=[
                FeatureSpan("CDS", 6, 6 + len(genod_p), strand=1, qualifiers={"gene": ["P"]}),
            ],
        )

        # Simulate liftover shifting the P_part1 | OVERLAP_P_S seam 2 nt left into CAG (pos 40 -> pos 38)
        orig_map_pos = PairwiseLiftover.map_ref_position
        seam_bp_ref = 6 + len(p_body_part1)  # 40

        def shifted_lo(self_lo, ref_pos):
            if self_lo.query_seq == q_genod.seq and ref_pos == seam_bp_ref:
                return seam_bp_ref - 2  # splits CAG as CA (sfx=2) | G (pfx=1)
            return orig_map_pos(self_lo, ref_pos)

        for refine_flag in (False, True):
            with patch.object(PairwiseLiftover, "map_ref_position", shifted_lo):
                res = align_genomes(
                    [ref, q_norm, q_genod],
                    reference=ref,
                    overlap_mode="primary",
                    priority_genes=["P", "S"],
                    refine_boundaries=refine_flag,
                    threads=1,
                )

            # Verify 100% lossless
            for rec_in, rec_aln in zip([ref, q_norm, q_genod], res.records):
                self.assertEqual(rec_aln.seq.replace("-", ""), rec_in.seq)

            # Verify seam blocks have coupled tgt_sfx + tgt_pfx == 3 and 0 1-nt gaps
            p1_blk = next(b for b in res.blocks if "P" in b.name and b.block_type == "CDS")
            ov_blk = next(b for b in res.blocks if b.block_type == "CDS_OVERLAP")
            self.assertEqual(p1_blk.metrics["suffix_cols"] + ov_blk.metrics["prefix_cols"], 3)
            self.assertEqual(p1_blk.metrics["suffix_cols"], 1)
            self.assertEqual(ov_blk.metrics["prefix_cols"], 2)

            for rid in ("ref", "q_norm", "q_genod"):
                p1_tail = p1_blk.aligned_seqs[rid][-1:]
                ov_head = ov_blk.aligned_seqs[rid][:2]
                seam_cod = p1_tail + ov_head
                # Either all 3 bases intact or a complete 3-nt gap '---', never a 1-nt/2-nt gap
                self.assertTrue(
                    seam_cod == "---" or "-" not in seam_cod,
                    f"Split-codon gap at seam for {rid} (refine={refine_flag}): {seam_cod!r}",
                )

            with tempfile.TemporaryDirectory() as tmpdir:
                prefix = Path(tmpdir) / "hbv_plus"
                outs = write_alignment_outputs(
                    res,
                    [ref, q_norm, q_genod],
                    output_prefix=prefix,
                    qc_tsv=Path(tmpdir) / "qc.tsv",
                    blocks_tsv=Path(tmpdir) / "blocks.tsv",
                    manifest=Path(tmpdir) / "manifest.json",
                )
                val = validate_alignment(
                    alignment_path=outs["fasta"],
                    gff_path=outs["gff3"],
                    blocks_tsv_path=outs["blocks_tsv"],
                    qc_tsv_path=outs["qc_tsv"],
                    manifest_path=outs["manifest"],
                )
                self.assertTrue(val["passed"], f"Validation failed (refine={refine_flag}): {val['per_block']}")
                self.assertEqual(val["overall_consistency_pct"], 100.0)

    def test_r03_minus_strand_split_codon_seam(self):
        # Continuous Gene P on -1 strand spanning OVERLAP_P_S (genomic left, bio 3') | CDS_P_part1 (genomic right, bio 5')
        p_5p_bio = "ATGGCTAAATTTGGGCCCAAATTTGGGCCCCAGC"  # 34 nt (ends with C -> bio sfx=1)
        s_ins_bio = "ATGGGAGGTTGGATAGCAAAACCTCGCAAAGGCAT"  # 35 nt (starts with AT)
        p_3p_bio = "GGGGCTAAAGCTAAATAA"  # 18 nt
        p_full_bio = p_5p_bio + s_ins_bio + p_3p_bio  # 87 nt
        s_full_bio = s_ins_bio + p_3p_bio  # 53 nt

        ref_core_fwd = reverse_complement(p_full_bio)  # 87 nt
        ref_seq = "AAAAAA" + ref_core_fwd + "CCCCCC"
        # In genomic forward: S (bio 3' -> 5') is at [6, 6 + 53), P is at [6, 6 + 87)
        s_gen_end = 6 + len(s_full_bio)  # 59
        ref = ViralRecord(
            id="ref",
            seq=ref_seq,
            features=[
                FeatureSpan("CDS", 6, 6 + len(p_full_bio), strand=-1, qualifiers={"gene": ["P"]}),
                FeatureSpan("CDS", 6, s_gen_end, strand=-1, qualifiers={"gene": ["S"]}),
            ],
        )
        q_norm = ViralRecord(
            id="q_norm",
            seq="AAAAAA" + reverse_complement(p_5p_bio.replace("TTT", "TTC") + s_ins_bio + p_3p_bio) + "CCCCCC",
            features=[
                FeatureSpan("CDS", 6, 6 + len(p_full_bio), strand=-1, qualifiers={"gene": ["P"]}),
                FeatureSpan("CDS", 6, s_gen_end, strand=-1, qualifiers={"gene": ["S"]}),
            ],
        )
        genod_bio = p_5p_bio + "AT" + p_3p_bio  # 54 nt
        q_genod = ViralRecord(
            id="q_genod",
            seq="AAAAAA" + reverse_complement(genod_bio) + "CCCCCC",
            features=[
                FeatureSpan("CDS", 6, 6 + len(genod_bio), strand=-1, qualifiers={"gene": ["P"]}),
            ],
        )

        # Genomic seam on ref is at s_gen_end = 59. On q_genod (bio len 54), bio 3' part (P_3p + AT) is 20 nt -> genomic 6+20 = 26.
        # Shift liftover by +2 nt (genomic right = biological 5' left inside CAG -> splits CAG as CA | G in bio 5'->3')
        orig_map_pos = PairwiseLiftover.map_ref_position

        def shifted_lo_minus(self_lo, ref_pos):
            if self_lo.query_seq == q_genod.seq and ref_pos == s_gen_end:
                return 26 + 2
            return orig_map_pos(self_lo, ref_pos)

        for refine_flag in (False, True):
            with patch.object(PairwiseLiftover, "map_ref_position", shifted_lo_minus):
                res = align_genomes(
                    [ref, q_norm, q_genod],
                    reference=ref,
                    overlap_mode="primary",
                    priority_genes=["P", "S"],
                    refine_boundaries=refine_flag,
                    threads=1,
                )

            for rec_in, rec_aln in zip([ref, q_norm, q_genod], res.records):
                self.assertEqual(rec_aln.seq.replace("-", ""), rec_in.seq)

            ov_blk = next(b for b in res.blocks if b.block_type == "CDS_OVERLAP")
            p1_blk = next(b for b in res.blocks if "P" in b.name and b.block_type == "CDS")
            self.assertEqual(ov_blk.strand, -1)
            self.assertEqual(p1_blk.strand, -1)
            self.assertEqual(ov_blk.metrics["suffix_cols"] + p1_blk.metrics["prefix_cols"], 3)
            self.assertEqual(ov_blk.metrics["suffix_cols"], 2)
            self.assertEqual(p1_blk.metrics["prefix_cols"], 1)

            for rid in ("ref", "q_norm", "q_genod"):
                seam_cod = ov_blk.aligned_seqs[rid][-2:] + p1_blk.aligned_seqs[rid][:1]
                self.assertTrue(
                    seam_cod == "---" or "-" not in seam_cod,
                    f"Minus-strand split-codon gap at seam for {rid} (refine={refine_flag}): {seam_cod!r}",
                )

            with tempfile.TemporaryDirectory() as tmpdir:
                prefix = Path(tmpdir) / "hbv_minus"
                outs = write_alignment_outputs(
                    res,
                    [ref, q_norm, q_genod],
                    output_prefix=prefix,
                    qc_tsv=Path(tmpdir) / "qc.tsv",
                    blocks_tsv=Path(tmpdir) / "blocks.tsv",
                    manifest=Path(tmpdir) / "manifest.json",
                )
                val = validate_alignment(
                    alignment_path=outs["fasta"],
                    gff_path=outs["gff3"],
                    blocks_tsv_path=outs["blocks_tsv"],
                    qc_tsv_path=outs["qc_tsv"],
                    manifest_path=outs["manifest"],
                )
                self.assertTrue(val["passed"], f"Minus-strand validation failed (refine={refine_flag}): {val['per_block']}")
                self.assertEqual(val["overall_consistency_pct"], 100.0)

    def test_r03_excludes_slippage_and_preserves_degraded_lossless(self):
        # 1. Ribosomal slippage joint (sub_idx 0 -> 1 with has_ribosomal_slippage=True) MUST NOT be reconciled
        prf_feat = FeatureSpan(
            "CDS",
            0,
            24,
            strand=1,
            sub_locations=[(0, 13), (12, 24)],
            qualifiers={"gene": ["ORF1ab"], "ribosomal_slippage": ["true"]},
        )
        b_left_prf = GenomeBlock(
            name="CDS_ORF1ab_part1_0_13",
            block_type="CDS",
            strand=1,
            reading_frame=0,
            ref_start=0,
            ref_end=13,
            sequences={"r1": "ATGGCTAAATTTC", "r2": "ATGGCTAAATTAA"},
            seq_coords={"r1": (0, 13), "r2": (0, 13)},
            seq_frames={"r1": 0, "r2": 0},
            metadata={"feat_idx": 0, "sub_idx": 0, "gene": "ORF1ab", "feature": prf_feat},
        )
        b_right_prf = GenomeBlock(
            name="CDS_ORF1ab_part2_13_24",
            block_type="CDS",
            strand=1,
            reading_frame=2,
            ref_start=13,
            ref_end=24,
            sequences={"r1": "ATGGCTAAATGA", "r2": "ATGGCTAAATGA"},
            seq_coords={"r1": (12, 24), "r2": (12, 24)},  # 1-nt PRF overlap
            seq_frames={"r1": 2, "r2": 2},
            metadata={"feat_idx": 0, "sub_idx": 1, "gene": "ORF1ab", "feature": prf_feat},
        )
        aln_prf = align_all_blocks_parallel([b_left_prf, b_right_prf], threads=1)
        self.assertEqual(aln_prf[0].aligned_seqs["r1"].replace("-", ""), b_left_prf.sequences["r1"])
        self.assertEqual(aln_prf[1].aligned_seqs["r1"].replace("-", ""), b_right_prf.sequences["r1"])
        self.assertEqual(b_left_prf.seq_coords["r1"], (0, 13))
        self.assertEqual(b_right_prf.seq_coords["r1"], (12, 24))

        # 2. DEGRADED / ABSENT / is_split_gene carriers across a continuous seam stay 100% lossless
        #    and continuous 3-nt split-codon deletions ('-' + '--') remain mod-3 clean.
        feat_p = FeatureSpan("CDS", 0, 25, strand=1, qualifiers={"gene": ["P"]})
        left_b = GenomeBlock(
            name="CDS_P_part1_0_13",
            block_type="CDS",
            strand=1,
            reading_frame=0,
            ref_start=0,
            ref_end=13,
            sequences={
                "ref": "ATGGCTAAATTTC",      # 13 nt (sfx=1 'C')
                "shifted": "ATGGCTAAATTTCA",  # 14 nt (sfx=2 'CA')
                "del_cod": "ATGGCTAAA",      # 9 nt (3-nt deletion spanning TTT? No: 3 codons ATG GCT AAA)
                "deg": ("N" * 10) + "CCCC",  # 14 nt DEGRADED (pct_n >= 50%)
                "abs": "",
            },
            seq_coords={"ref": (0, 13), "shifted": (0, 14), "del_cod": (0, 9), "deg": (0, 14), "abs": (0, 0)},
            seq_frames={"ref": 0, "shifted": 0, "del_cod": 0, "deg": 0, "abs": 0},
            metadata={
                "feat_idx": 0,
                "sub_idx": 0,
                "gene": "P",
                "feature": feat_p,
                "boundary_info": {
                    "ref": {"tier": "REFERENCE", "own_cds_matched": True, "is_3p_partial": True},
                    "shifted": {"tier": "LIFTOVER", "own_cds_matched": False, "is_3p_partial": True},
                    "del_cod": {"tier": "OWN_CDS", "own_cds_matched": True, "is_3p_partial": True},
                    "deg": {"tier": "LIFTOVER", "own_cds_matched": False, "is_3p_partial": True},
                    "abs": {"tier": "LIFTOVER", "own_cds_matched": False, "is_3p_partial": True},
                },
            },
        )
        right_b = GenomeBlock(
            name="OVERLAP_P_S_13_25",
            block_type="CDS_OVERLAP",
            strand=1,
            reading_frame=1,  # pfx=2
            ref_start=13,
            ref_end=25,
            sequences={
                "ref": "ATGGGGCCCTAA",       # 12 nt (pfx=2 'AT')
                "shifted": "TGGGGCCCTAA",    # 11 nt (pfx=1 'T')
                "del_cod": "GGGCCCTAA",      # 9 nt (pfx=0, deleted CAT -> C|AT)
                "deg": ("N" * 10) + "CC",    # 12 nt DEGRADED
                "abs": "",
            },
            seq_coords={"ref": (13, 25), "shifted": (14, 25), "del_cod": (9, 18), "deg": (14, 26), "abs": (0, 0)},
            seq_frames={"ref": 1, "shifted": 2, "del_cod": 0, "deg": 1, "abs": 0},
            metadata={
                "feat_idx": 0,
                "priority_sub_idx": 0,
                "gene": "P",
                "priority_gene": "P",
                "overlapping_genes": ["P", "S"],
                "feature": feat_p,
                "boundary_info": {
                    "ref": {"tier": "REFERENCE", "own_cds_matched": True},
                    "shifted": {"tier": "LIFTOVER", "own_cds_matched": False},
                    "del_cod": {"tier": "OWN_CDS", "own_cds_matched": True},
                    "deg": {"tier": "LIFTOVER", "own_cds_matched": False},
                    "abs": {"tier": "LIFTOVER", "own_cds_matched": False},
                },
            },
        )

        orig_totals = {k: left_b.sequences[k] + right_b.sequences[k] for k in left_b.sequences}
        aln_blks = align_all_blocks_parallel([left_b, right_b], threads=1)
        for k, expected in orig_totals.items():
            got = aln_blks[0].aligned_seqs[k].replace("-", "") + aln_blks[1].aligned_seqs[k].replace("-", "")
            self.assertEqual(got, expected, f"Lossless mismatch for {k}")

        self.assertEqual(aln_blks[0].metrics["suffix_cols"], 1)
        c4_head = [c for c in aln_blks[1].metrics["case4_insertion_cols"] if c < aln_blks[1].metrics["prefix_cols"]]
        self.assertEqual(aln_blks[1].metrics["prefix_cols"] - len(c4_head), 2)
        non_c4_start = len(c4_head)
        self.assertEqual(
            aln_blks[0].aligned_seqs["shifted"][-1:] + aln_blks[1].aligned_seqs["shifted"][non_c4_start:non_c4_start + 2],
            "CAT",
        )
        # del_cod deleted the entire codon 'TTT' or 'CAT' without leaving a 1-nt gap at the seam
        seam_del = aln_blks[0].aligned_seqs["del_cod"][-1:] + aln_blks[1].aligned_seqs["del_cod"][non_c4_start:non_c4_start + 2]
        self.assertIn(seam_del, ("---", "CAT", "TTT"))
        # shifted metadata updated consistently
        self.assertEqual(left_b.seq_coords["shifted"], (0, 13))
        self.assertEqual(right_b.seq_coords["shifted"], (13, 25))
        self.assertEqual(right_b.seq_frames["shifted"], 1)
        self.assertEqual(aln_blks[0].metrics["qc_per_seq"]["shifted"]["seq_end"], 13)
        self.assertEqual(aln_blks[1].metrics["qc_per_seq"]["shifted"]["seq_start"], 13)

    def test_r03_stitch_alignment_standalone_fallback_hook(self):
        # Directly call stitch_alignment() with AlignedBlocks only (no GenomeBlocks)
        b_left = AlignedBlock(
            name="CDS_P_part1_0_10",
            block_type="CDS",
            strand=1,
            reading_frame=0,
            ref_start=0,
            ref_end=10,
            aligned_seqs={
                "ref": "ATGGCTAAAC-",
                "qry": "ATGGCTAAACA",
            },
            aligned_length=11,
            metrics={
                "gene_name": "P",
                "prefix_cols": 0,
                "suffix_cols": 2,
                "case4_insertion_cols": [],
                "stop_cols": [],
                "qc_per_seq": {
                    "ref": {"classification": "INTACT", "boundary_source": "REFERENCE", "seq_start": 0, "seq_end": 10},
                    "qry": {"classification": "INTACT", "boundary_source": "LIFTOVER", "seq_start": 0, "seq_end": 11},
                },
            },
        )
        b_right = AlignedBlock(
            name="OVERLAP_P_S_10_18",
            block_type="CDS_OVERLAP",
            strand=1,
            reading_frame=1,
            ref_start=10,
            ref_end=18,
            aligned_seqs={
                "ref": "ATGGGTAA",
                "qry": "-TGGGTAA",
            },
            aligned_length=8,
            metrics={
                "gene_name": "P",
                "priority_gene": "P",
                "prefix_cols": 2,
                "suffix_cols": 0,
                "case4_insertion_cols": [],
                "stop_cols": [5, 6, 7],
                "has_terminal_stop_col": True,
                "qc_per_seq": {
                    "ref": {"classification": "INTACT", "boundary_source": "REFERENCE", "seq_start": 10, "seq_end": 18},
                    "qry": {"classification": "INTACT", "boundary_source": "LIFTOVER", "seq_start": 11, "seq_end": 18},
                },
            },
        )
        recs = [
            ViralRecord("ref", seq="ATGGCTAAACATGGGGAA".replace("GGGAA", "GGGTAA")[:18]),
            ViralRecord("qry", seq="ATGGCTAAACATGGGGAA".replace("GGGAA", "GGGTAA")[:18]),
        ]
        # Actual concatenated ungapped sequences:
        recs[0].seq = "ATGGCTAAACAT" + "GGGTAA"
        recs[1].seq = "ATGGCTAAACAT" + "GGGTAA"

        res = stitch_alignment([b_left, b_right], recs, verify_lossless=True, project_annotations=False)
        self.assertEqual(b_left.metrics["suffix_cols"], 1)
        self.assertEqual(b_right.metrics["prefix_cols"], 2)
        self.assertEqual(res.records[0].seq, "ATGGCTAAACAT" + "GGGTAA")
        self.assertEqual(res.records[1].seq, "ATGGCTAAACAT" + "GGGTAA")
        self.assertEqual(b_left.metrics["qc_per_seq"]["qry"]["seq_end"], 10)
        self.assertEqual(b_right.metrics["qc_per_seq"]["qry"]["seq_start"], 10)

        # Standalone direct call smoke check
        reconcile_split_codon_seams(None, [b_left, b_right])
        self.assertEqual(b_left.metrics["suffix_cols"], 1)
        self.assertEqual(b_right.metrics["prefix_cols"], 2)


class TestR02MicroOverlapExemption(unittest.TestCase):
    def test_r02_1nt_and_2nt_micro_overlap_intact_routing(self):
        # 1-nt reference CDS_OVERLAP alongside an aberrant expanded sequence (>= 3 nt)
        blk_1nt = GenomeBlock(
            name="OVERLAP_S_ORF3_24812_24813",
            block_type="CDS_OVERLAP",
            strand=1,
            reading_frame=2,
            ref_start=24812,
            ref_end=24813,  # 1 nt micro-overlap
            sequences={
                "ref": "A",
                "q1": "A",
                "q_aberrant": "ATGAAACCCGGGTTTAAATAG",
                "empty": "",
            },
            metadata={
                "priority_gene": "S",
                "overlapping_genes": ["S", "ORF3"],
                "boundary_info": {
                    "ref": {"tier": "REFERENCE", "own_cds_matched": True},
                    "q1": {"tier": "OWN_CDS", "own_cds_matched": True},
                    "q_aberrant": {"tier": "LIFTOVER", "own_cds_matched": False},
                    "empty": {"tier": "LIFTOVER", "own_cds_matched": False},
                },
            },
        )
        res_1 = align_codon_block(blk_1nt, threads=1)
        self.assertEqual(res_1.metrics.get("codon_fallback"), "no_complete_codons")
        self.assertEqual(res_1.metrics["qc_per_seq"]["ref"]["classification"], "INTACT")
        self.assertEqual(res_1.metrics["qc_per_seq"]["q1"]["classification"], "INTACT")
        self.assertEqual(res_1.metrics["qc_per_seq"]["q_aberrant"]["classification"], "DEGRADED")
        self.assertEqual(res_1.metrics["qc_per_seq"]["empty"]["classification"], "ABSENT")
        for rid, raw in blk_1nt.sequences.items():
            self.assertEqual(res_1.aligned_seqs[rid].replace("-", ""), raw)

        # 2-nt reference CDS_OVERLAP (normal cohort)
        blk_2nt = GenomeBlock(
            name="OVERLAP_A_B_100_102",
            block_type="CDS_OVERLAP",
            strand=1,
            reading_frame=1,
            ref_start=100,
            ref_end=102,  # 2 nt micro-overlap
            sequences={"ref": "AT", "q1": "GT", "empty": ""},
            metadata={
                "priority_gene": "A",
                "overlapping_genes": ["A", "B"],
                "boundary_info": {
                    "ref": {"tier": "REFERENCE", "own_cds_matched": True},
                    "q1": {"tier": "OWN_CDS", "own_cds_matched": True},
                    "empty": {"tier": "LIFTOVER", "own_cds_matched": False},
                },
            },
        )
        res_2 = align_codon_block(blk_2nt, threads=1)
        self.assertEqual(res_2.metrics.get("codon_fallback"), "no_complete_codons")
        self.assertEqual(res_2.metrics["qc_per_seq"]["ref"]["classification"], "INTACT")
        self.assertEqual(res_2.metrics["qc_per_seq"]["q1"]["classification"], "INTACT")
        self.assertEqual(res_2.metrics["qc_per_seq"]["empty"]["classification"], "ABSENT")
        self.assertEqual(res_2.metrics["degraded_sequences"], [])

    def test_r02_cds_all_n_default_ref_coords_not_misclassified(self):
        # Blocks with default ref_start=0, ref_end=0 and long N-rich sequences MUST still route to all_case4
        blk_n = GenomeBlock(
            name="CDS_ALL_N",
            block_type="CDS",
            reading_frame=0,
            sequences={
                "n1": ("N" * 30) + "ATG" + ("N" * 30),
                "n2": ("N" * 35) + "ATG" + ("N" * 25),
            },
        )
        res_n = align_codon_block(blk_n, threads=1)
        self.assertEqual(res_n.metrics.get("codon_fallback"), "all_case4")
        self.assertEqual(res_n.metrics["qc_per_seq"]["n1"]["classification"], "DEGRADED")
        self.assertEqual(res_n.metrics["qc_per_seq"]["n2"]["classification"], "DEGRADED")
        self.assertEqual(set(res_n.metrics["degraded_sequences"]), {"n1", "n2"})
