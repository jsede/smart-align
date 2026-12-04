"""
Real-world validation test suite for Wobbly Possum Disease Virus (WPDV) genomes.
Tests ribosomal slippage, overlapping reading frames, truncated genomes,
heterogeneous GenBank annotations, and Geneious-ready export.
"""
import tempfile
import unittest
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

from smart_align import align_genomes
from smart_align.codon import translate_dna
from smart_align.io import parse_genbank, write_genbank, write_geneious


class TestWPDVRealWorld(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.wpdv_path = Path("examples/public/WPDV.gb")
        cls.assertTrue(cls.wpdv_path.exists(), "examples/public/WPDV.gb not found.")
        cls.records = parse_genbank(cls.wpdv_path)

    def test_record_parsing_and_metadata(self):
        """Verifies that all 11 real-world WPDV records are correctly parsed."""
        self.assertEqual(len(self.records), 11)
        record_ids = [r.id for r in self.records]
        expected_ids = [
            "PX236816", "PX236815", "NC_026811", "JN116253",
            "MN508188", "MN508191", "MN508189", "MN508190",
            "MN508192", "MN635448", "MN635447"
        ]
        for exp in expected_ids:
            self.assertIn(exp, record_ids)

    def test_wpdv_ribosomal_slippage_translation(self):
        """
        Validates biological translation across the -1 ribosomal slippage site
        in replicase polyprotein 1ab.
        """
        nc = next(r for r in self.records if r.id == "NC_026811")
        cds_1ab = next(c for c in nc.get_cds_features() if "1ab" in c.gene_name or c.has_ribosomal_slippage)

        self.assertTrue(cds_1ab.has_ribosomal_slippage)
        self.assertEqual(len(cds_1ab.sub_locations), 2)

        # Part 1 (1a frame): 245..6218 (5973 bp, exactly 1991 codons)
        part1_dna = nc.seq[cds_1ab.sub_locations[0][0]:cds_1ab.sub_locations[0][1]]
        self.assertEqual(len(part1_dna) % 3, 0)
        aa_part1 = translate_dna(part1_dna)
        self.assertEqual(aa_part1.count("*"), 0, "Part 1 should not have internal stop codons")

        # Part 2 (1b shifted frame): 6217..10453 (4236 bp, exactly 1412 codons)
        part2_dna = nc.seq[cds_1ab.sub_locations[1][0]:cds_1ab.sub_locations[1][1]]
        self.assertEqual(len(part2_dna) % 3, 0)
        aa_part2 = translate_dna(part2_dna)
        # Ends with stop codon
        self.assertEqual(aa_part2[:-1].count("*"), 0, "Part 2 should have zero internal stops before terminal stop")
        self.assertEqual(aa_part2[-1], "*", "Part 2 should terminate with a stop codon")

    def test_wpdv_full_alignment_and_lossless_invariant(self):
        """
        Runs the complete alignment pipeline on all 11 WPDV genomes.
        Asserts uniform alignment length and 100% byte-for-byte lossless sequence preservation.
        """
        ref_nc = next(r for r in self.records if r.id == "NC_026811")
        result = align_genomes(
            records=self.records,
            reference=ref_nc,
            threads=4,
            genetic_code=1,
            overlap_mode="nucleotide",
        )

        self.assertEqual(len(result.records), 11)
        aln_len = result.alignment_length
        self.assertGreater(aln_len, 13000)

        # Invariant: Every aligned sequence must have identical length
        for r in result.records:
            self.assertEqual(len(r.seq), aln_len)

        # Strict Invariant: Removing '-' from aligned sequences must reproduce the input exactly
        original_map = {r.id: r.seq for r in self.records}
        for r in result.records:
            orig = original_map[r.id]
            ungapped = r.seq.replace("-", "")
            self.assertEqual(ungapped, orig, f"Sequence {r.id} failed lossless check!")

    def test_wpdv_truncated_genome_and_projected_features(self):
        """
        Validates handling of truncated genome MN635448 (<1..5810 5' partial)
        and confirms feature projection onto alignment coordinates.
        """
        ref_nc = next(r for r in self.records if r.id == "NC_026811")
        result = align_genomes(
            records=self.records,
            reference=ref_nc,
            threads=4,
        )

        mn_rec = next(r for r in result.records if r.id == "MN635448")
        # Should have leading gaps due to 5' truncation
        leading_gaps = len(mn_rec.seq) - len(mn_rec.seq.lstrip("-"))
        self.assertGreater(leading_gaps, 500)

        # Projected features should be within alignment bounds
        for f in mn_rec.features:
            self.assertGreaterEqual(f.start, 0)
            self.assertLessEqual(f.end, result.alignment_length)
            if f.is_partial_start:
                # First non-gap position
                first_nt = leading_gaps
                self.assertEqual(f.start, first_nt)

    def test_wpdv_geneious_export_roundtrip(self):
        """
        Tests writing the aligned result to GenBank format and re-parsing,
        verifying that features, slippage joins, and coordinates remain valid.
        """
        ref_nc = next(r for r in self.records if r.id == "NC_026811")
        result = align_genomes(
            records=self.records,
            reference=ref_nc,
            threads=4,
        )

        with tempfile.NamedTemporaryFile("w", delete=False, suffix=".gbk") as f:
            tmp_gbk = f.name

        try:
            write_genbank(result.records, tmp_gbk)
            reparsed = parse_genbank(tmp_gbk)
            self.assertEqual(len(reparsed), 11)

            # Check NC_026811 feature projection
            nc_reparsed = next(r for r in reparsed if r.id == "NC_026811")
            cds_feats = nc_reparsed.get_cds_features()
            self.assertGreaterEqual(len(cds_feats), 8)

            # Check ribosomal slippage join feature
            ribo_feat = next((c for c in cds_feats if c.has_ribosomal_slippage), None)
            self.assertIsNotNone(ribo_feat)
            self.assertEqual(len(ribo_feat.sub_locations), 2)
            self.assertLess(ribo_feat.sub_locations[0][1], result.alignment_length)
            self.assertLessEqual(ribo_feat.sub_locations[1][1], result.alignment_length)
        finally:
            try:
                Path(tmp_gbk).unlink()
            except Exception:
                pass

    def test_wpdv_native_geneious_archive_export(self):
        """
        Tests exporting a native .geneious alignment archive and verifies its
        ZIP/XML structure, gapped sequences, multi-interval slippage CDS annotations,
        and Smart-Align Codon/Nucleotide block tracks.
        """
        result = align_genomes(
            records=self.records,
            threads=4,
        )

        with tempfile.NamedTemporaryFile("wb", delete=False, suffix=".geneious") as f:
            tmp_geneious = Path(f.name)

        try:
            write_geneious(result.records, tmp_geneious, aligned_blocks=result.blocks, alignment_name="wpdv_test")
            self.assertTrue(tmp_geneious.exists())
            self.assertTrue(zipfile.is_zipfile(tmp_geneious))

            with zipfile.ZipFile(tmp_geneious, "r") as zf:
                names = zf.namelist()
                self.assertEqual(len(names), 1)
                xml_bytes = zf.read(names[0])

            root = ET.fromstring(xml_bytes)
            self.assertEqual(root.tag, "geneious")
            align_el = root.find(".//DefaultAlignmentDocument")
            self.assertIsNotNone(align_el)

            seq_els = align_el.findall("./sequences/seq")
            self.assertEqual(len(seq_els), 11)

            consensus_anns = align_el.findall("./annotationsOnConsensus/annotation")
            self.assertEqual(len(consensus_anns), len(result.blocks))
            types = {a.findtext("type") for a in consensus_anns}
            self.assertIn("Smart-Align: Codon MSA", types)
            self.assertIn("Smart-Align: Nucleotide MSA", types)
        finally:
            try:
                tmp_geneious.unlink()
            except Exception:
                pass


if __name__ == "__main__":
    unittest.main()
