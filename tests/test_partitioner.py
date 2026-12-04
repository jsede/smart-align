"""
Unit and regression tests for GenomePartitioner (phase, cumulative joins, and C5/R5 overlaps).
"""
import tempfile
import unittest
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

from smart_align import align_genomes, load_input_records
from smart_align.codon import translate_dna
from smart_align.io import write_geneious
from smart_align.models import FeatureSpan, ViralRecord
from smart_align.partitioner import GenomePartitioner


class TestPartitioner(unittest.TestCase):
    def test_canonical_multi_gene_partitioning(self):
        # Genome:
        # 0..30: 5' UTR (len 30)
        # 30..90: CDS 1 (len 60, 20 codons)
        # 90..110: Intergenic (len 20)
        # 110..200: CDS 2 (len 90, 30 codons)
        # 200..250: 3' UTR (len 50)
        seq1 = "A" * 30 + "ATG" * 20 + "G" * 20 + "ATG" * 30 + "T" * 50
        feat1 = FeatureSpan(
            feature_type="CDS",
            start=30,
            end=90,
            qualifiers={"gene": ["Gene1"]},
        )
        feat2 = FeatureSpan(
            feature_type="CDS",
            start=110,
            end=200,
            qualifiers={"gene": ["Gene2"]},
        )
        rec1 = ViralRecord(id="ref", seq=seq1, features=[feat1, feat2])
        rec2 = ViralRecord(id="query", seq=seq1)

        partitioner = GenomePartitioner([rec1, rec2], reference=rec1)
        blocks = partitioner.build_blocks()

        # Should produce: 5UTR, CDS_Gene1, INTERGENIC, CDS_Gene2, 3UTR
        self.assertEqual(len(blocks), 5)
        self.assertEqual(blocks[0].name, "5UTR")
        self.assertEqual(blocks[0].block_type, "NON_CODING")
        self.assertEqual(blocks[0].ref_start, 0)
        self.assertEqual(blocks[0].ref_end, 30)

        self.assertEqual(blocks[1].block_type, "CDS")
        self.assertEqual(blocks[1].metadata["gene"], "Gene1")
        self.assertEqual(blocks[1].ref_start, 30)
        self.assertEqual(blocks[1].ref_end, 90)

        self.assertEqual(blocks[2].block_type, "NON_CODING")
        self.assertEqual(blocks[2].ref_start, 90)
        self.assertEqual(blocks[2].ref_end, 110)

        self.assertEqual(blocks[3].block_type, "CDS")
        self.assertEqual(blocks[3].metadata["gene"], "Gene2")
        self.assertEqual(blocks[3].ref_start, 110)
        self.assertEqual(blocks[3].ref_end, 200)

        self.assertEqual(blocks[4].name, "3UTR")
        self.assertEqual(blocks[4].block_type, "NON_CODING")
        self.assertEqual(blocks[4].ref_start, 200)
        self.assertEqual(blocks[4].ref_end, 250)

    def test_ribosomal_slippage_block_splitting(self):
        # Slippage: join(30..90, 89..150)
        seq = "A" * 30 + "ATG" * 20 + "G" * 60 + "T" * 30
        feat_1ab = FeatureSpan(
            feature_type="CDS",
            start=30,
            end=150,
            qualifiers={"gene": ["RdRp1ab"], "ribosomal_slippage": ["true"]},
            sub_locations=[(30, 90), (89, 150)],
        )
        rec = ViralRecord(id="ref", seq=seq, features=[feat_1ab])

        partitioner = GenomePartitioner([rec], reference=rec)
        blocks = partitioner.build_blocks()

        # Breakpoints: 0, 30, 89, 90, 150, len(seq)
        # Should contain CDS block for 30..90 and CDS block for 90..150
        block_names = [b.name for b in blocks]
        self.assertTrue(any("5UTR" in n for n in block_names))
        self.assertTrue(any("part1" in n for n in block_names))
        self.assertTrue(any("part2" in n for n in block_names))

    def test_gff_phase_1_and_2_frame_math_and_codon_alignment(self):
        # phase=1 -> skip 1 leading nt (reading_frame == 2); phase=2 -> skip 2 leading nt (reading_frame == 1)
        seq1_p1 = "AAA" + "G" + "ATGCTTGCTTAA" + "TTT"
        seq2_p1 = "AAA" + "C" + "ATGTTAGCCTAA" + "TTT"
        f_p1 = FeatureSpan("CDS", 3, 16, phase=1, qualifiers={"gene": ["P1"]})
        r1 = ViralRecord("r1", seq=seq1_p1, features=[f_p1])
        r2 = ViralRecord("r2", seq=seq2_p1)
        p1 = GenomePartitioner([r1, r2], reference=r1)
        b_p1 = p1.build_blocks()
        cds_p1 = next(b for b in b_p1 if b.block_type == "CDS")
        self.assertEqual(cds_p1.reading_frame, 2)
        res_p1 = align_genomes([r1, r2], reference=r1, threads=1)
        self.assertEqual(res_p1.records[0].seq.replace("-", ""), seq1_p1)
        self.assertNotIn("-", res_p1.records[0].seq[3:16])

        seq1_p2 = "AAA" + "GG" + "ATGCTTGCTTAA" + "TTT"
        seq2_p2 = "AAA" + "CC" + "ATGTTAGCCTAA" + "TTT"
        f_p2 = FeatureSpan("CDS", 3, 17, phase=2, qualifiers={"gene": ["P2"]})
        r3 = ViralRecord("r3", seq=seq1_p2, features=[f_p2])
        r4 = ViralRecord("r4", seq=seq2_p2)
        p2 = GenomePartitioner([r3, r4], reference=r3)
        b_p2 = p2.build_blocks()
        cds_p2 = next(b for b in b_p2 if b.block_type == "CDS")
        self.assertEqual(cds_p2.reading_frame, 1)
        res_p2 = align_genomes([r3, r4], reference=r3, threads=1)
        self.assertEqual(res_p2.records[0].seq.replace("-", ""), seq1_p2)
        self.assertNotIn("-", res_p2.records[0].seq[3:17])

    def test_cumulative_phase_spliced_and_non_mult3_slippage(self):
        # Exon 1: [0, 10) len 10, phase=0 -> leaves 1 nt -> Exon 2: [20, 32) needs seg_phase=2 -> reading_frame=1
        f_splice = FeatureSpan(
            "CDS",
            0,
            32,
            phase=0,
            sub_locations=[(0, 10), (20, 32)],
            qualifiers={"gene": ["Spliced"]},
        )
        rec = ViralRecord("s", seq="A" * 40, features=[f_splice])
        blocks = GenomePartitioner([rec], reference=rec).build_blocks()
        part1 = next(b for b in blocks if "part1" in b.name)
        part2 = next(b for b in blocks if "part2" in b.name)
        self.assertEqual(part1.reading_frame, 0)
        self.assertEqual(part2.reading_frame, 1)

        # Tiny Exon 1: [0, 1) len 1, phase=2 -> Exon 2: [10, 20) needs seg_phase=1 -> reading_frame=2
        f_tiny = FeatureSpan(
            "CDS",
            0,
            20,
            phase=2,
            sub_locations=[(0, 1), (10, 20)],
            qualifiers={"gene": ["Tiny"]},
        )
        rec_t = ViralRecord("t", seq="A" * 25, features=[f_tiny])
        blocks_t = GenomePartitioner([rec_t], reference=rec_t).build_blocks()
        part2_t = next(b for b in blocks_t if "part2" in b.name)
        self.assertEqual(part2_t.reading_frame, 2)

        # Non-multiple-of-3 slippage [(0, 10), (9, 30)] phase=0 -> part2 starts physically at 10 with frame_s=9, seg_phase=2
        # fr = (10 - 9 - 2) % 3 = 2
        f_slip = FeatureSpan(
            "CDS",
            0,
            30,
            phase=0,
            sub_locations=[(0, 10), (9, 30)],
            qualifiers={"gene": ["Slip"], "ribosomal_slippage": ["true"]},
        )
        rec_s = ViralRecord("sl", seq="A" * 35, features=[f_slip])
        blocks_s = GenomePartitioner([rec_s], reference=rec_s).build_blocks()
        part2_s = next(b for b in blocks_s if "part2" in b.name)
        self.assertEqual(part2_s.reading_frame, 2)

    def test_overlap_priority_selection_and_merging(self):
        # GeneA (0..300, frame 0) overlaps GeneB (100..250, frame 1) and GeneC (250..299, frame 2)
        seq = ("ATG" * 100)
        fa = FeatureSpan("CDS", 0, 300, qualifiers={"product": ["polyprotein A"], "note": ["GeneA"]})
        fb = FeatureSpan("CDS", 100, 250, qualifiers={"gene": ["GeneB"]})
        fc = FeatureSpan("CDS", 250, 299, qualifiers={"gene": ["GeneC"]})
        rec = ViralRecord("ov", seq=seq, features=[fa, fb, fc])

        # Priority ["GeneA", "GeneB"] must pick GeneA (at s=100, GeneA codon pos is 100 % 3 == 1), NOT GeneB!
        # And adjacent overlaps [100,250) + [250,299) under GeneA must merge into one CDS_OVERLAP block!
        p_ab = GenomePartitioner([rec], reference=rec, overlap_mode="primary", priority_genes=["GeneA", "GeneB"])
        b_ab = p_ab.build_blocks()
        ov_ab = [b for b in b_ab if b.block_type == "CDS_OVERLAP"]
        self.assertEqual(len(ov_ab), 1)
        self.assertEqual((ov_ab[0].ref_start, ov_ab[0].ref_end), (100, 299))
        self.assertEqual(ov_ab[0].reading_frame, 1)
        self.assertEqual(ov_ab[0].metadata["priority_gene"], "polyprotein A")
        self.assertEqual(ov_ab[0].metadata["overlapping_genes"], ["polyprotein A", "GeneB", "GeneC"])

        # Flip priority to ["GeneB", "GeneA"] -> picks GeneB for [100,250) (frame 0) and GeneA for [250,299) (frame 1)
        # Adjacent CDS_OVERLAP blocks with DIFFERENT priority genes must NOT merge!
        p_ba = GenomePartitioner([rec], reference=rec, overlap_mode="primary", priority_genes=["GeneB", "GeneA"])
        b_ba = p_ba.build_blocks()
        ov_ba = [b for b in b_ba if b.block_type == "CDS_OVERLAP"]
        self.assertEqual(len(ov_ba), 2)
        self.assertEqual(ov_ba[0].reading_frame, 0)
        self.assertEqual(ov_ba[0].metadata["priority_gene"], "GeneB")
        self.assertEqual(ov_ba[1].reading_frame, 1)
        self.assertEqual(ov_ba[1].metadata["priority_gene"], "polyprotein A")

        # Default fallback (priority_genes=None) selects longest CDS (GeneA)
        p_def = GenomePartitioner([rec], reference=rec, overlap_mode="primary")
        b_def = p_def.build_blocks()
        ov_def = [b for b in b_def if b.block_type == "CDS_OVERLAP"]
        self.assertEqual(len(ov_def), 1)
        self.assertEqual(ov_def[0].reading_frame, 1)

        # CDS and CDS_OVERLAP must NEVER merge into each other
        types = [b.block_type for b in b_ab]
        self.assertEqual(types, ["CDS", "CDS_OVERLAP", "CDS"])

    def test_overlap_codon_alignment_end_to_end(self):
        # Overlapping GeneA (0..30, frame 0) and GeneB (7..25, starts at GeneA codon pos 7%3=1)
        # Synonymous variants in GeneA frame: CTT/TTA/CTG (L) and GCT/GCC/GCA (A)
        s1 = "ATGGCC" + "ATGCTTGCTGCTAAACCC" + "AAATAA"
        s2 = "ATGGCC" + "ATGTTAGCGGCGAAACCC" + "AAATAA"
        fa = FeatureSpan("CDS", 0, 30, qualifiers={"gene": ["GeneA"]})
        fb = FeatureSpan("CDS", 7, 25, qualifiers={"gene": ["GeneB"]})
        r1 = ViralRecord("v1", seq=s1, features=[fa, fb])
        r2 = ViralRecord("v2", seq=s2)

        res = align_genomes(
            [r1, r2],
            reference=r1,
            overlap_mode="primary",
            priority_genes=["GeneA"],
            threads=1,
        )
        self.assertGreaterEqual(res.summary_report["num_overlap_blocks"], 1)
        ov_blk = next(b for b in res.blocks if b.block_type == "CDS_OVERLAP")
        self.assertEqual(ov_blk.reading_frame, 1)
        self.assertEqual((ov_blk.metrics or {}).get("priority_gene"), "GeneA")
        self.assertNotIn("-", ov_blk.aligned_seqs["v1"])
        self.assertNotIn("-", ov_blk.aligned_seqs["v2"])
        self.assertEqual(res.records[0].seq.replace("-", ""), s1)
        self.assertEqual(res.records[1].seq.replace("-", ""), s2)

        with tempfile.TemporaryDirectory() as tmpdir:
            g_path = Path(tmpdir) / "ov.geneious"
            write_geneious(res.records, g_path, aligned_blocks=res.blocks)
            with zipfile.ZipFile(g_path, "r") as zf:
                root = ET.fromstring(zf.read(zf.namelist()[0]))
            cons_types = [a.findtext("type") for a in root.findall(".//annotationsOnConsensus/annotation")]
            self.assertIn("Smart-Align: Codon MSA", cons_types)

    def test_real_data_wpdv_and_aus_cov_phase_and_overlap_primary(self):
        # 1. WPDV primary overlap mode (default longest + explicit GP5a priority)
        wpdv_recs, ref_nc = load_input_records("examples/public/WPDV.gb", reference_id="NC_026811")
        res_wpdv_pri = align_genomes(wpdv_recs, reference=ref_nc, overlap_mode="primary", threads=4)
        self.assertGreater(res_wpdv_pri.summary_report["num_overlap_blocks"], 0)
        for orig, aln in zip(wpdv_recs, res_wpdv_pri.records):
            self.assertEqual(aln.seq.replace("-", ""), orig.seq)

        # GP5/GP5a overlap block in NC_026811 should select GP5 (frame 1) by default and GP5a (frame 0) if prioritized
        gp5_ov_def = next(
            b for b in res_wpdv_pri.blocks
            if b.block_type == "CDS_OVERLAP" and "glycoprotein 5a" in (b.metrics or {}).get("overlapping_genes", [])
        )
        self.assertEqual(gp5_ov_def.reading_frame, 1)

        p_gp5a = GenomePartitioner(
            wpdv_recs,
            reference=ref_nc,
            overlap_mode="primary",
            priority_genes=["GP5a"],
            threads=4,
        )
        b_gp5a = p_gp5a.build_blocks()
        gp5a_ov = next(
            b for b in b_gp5a
            if b.block_type == "CDS_OVERLAP" and "glycoprotein 5a" in b.metadata.get("overlapping_genes", [])
        )
        self.assertEqual(gp5a_ov.reading_frame, 0)

        # 2. Public Nobeco OK067319 ORF1b (phase=2) & primary overlap mode
        nobeco_recs, ref_ok = load_input_records(
            "examples/public/Nobeco.fasta",
            gff_file="examples/public/Nobeco.gff",
            reference_id="OK067319",
        )
        orf1b = next(f for f in ref_ok.get_cds_features() if "ORF1b" in f.gene_name)
        self.assertEqual(orf1b.phase, 2)

        res_nobeco = align_genomes(nobeco_recs, reference=ref_ok, overlap_mode="primary", threads=4)
        self.assertGreater(res_nobeco.summary_report["num_overlap_blocks"], 0)
        for orig, aln in zip(nobeco_recs, res_nobeco.records):
            self.assertEqual(aln.seq.replace("-", ""), orig.seq)

        # Verify OK067319 ORF1b block has reading_frame == 1 (from phase=2) and 0 internal stops in OK067319
        orf1b_blk = next(
            b for b in res_nobeco.blocks
            if b.block_type == "CDS" and "ORF1b" in b.name
        )
        self.assertEqual(orf1b_blk.reading_frame, 1)
        ok_ungapped_slice = orf1b_blk.aligned_seqs["OK067319"].replace("-", "")[2:]
        aa_ok = translate_dna(ok_ungapped_slice, allow_partial=False)
        self.assertEqual(aa_ok[:-1].count("*"), 0)


if __name__ == "__main__":
    unittest.main()

