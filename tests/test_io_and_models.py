"""
Regression tests for GenBank, GFF3, Geneious I/O (C3, C4) and FeatureSpan slippage geometry.
"""
import tempfile
import unittest
import warnings
import xml.etree.ElementTree as ET
import zipfile
from datetime import datetime
from pathlib import Path

from smart_align.io import (
    parse_genbank,
    parse_gff3,
    parse_location_string,
    write_genbank,
    write_geneious,
    write_gff3,
)
from smart_align.models import AlignedBlock, FeatureSpan, ViralRecord


class TestGenBankParserAndWriter(unittest.TestCase):
    def test_url_double_slash_in_note_does_not_split_record(self):
        gb_text = (
            "LOCUS       TEST1             12 bp    RNA     linear   VRL 01-JAN-2025\n"
            "DEFINITION  Test virus with URL in note.\n"
            "ACCESSION   TEST1\n"
            "VERSION     TEST1.1\n"
            "FEATURES             Location/Qualifiers\n"
            "     CDS             1..12\n"
            '                     /gene="Rep"\n'
            '                     /note="reference https://example.org/path//subpath"\n'
            "ORIGIN\n"
            "        1 atggccaatt ga\n"
            "//\n"
        )
        records = parse_genbank(gb_text)
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0].id, "TEST1")
        self.assertEqual(records[0].seq, "ATGGCCAATTGA")
        cds = records[0].get_cds_features()
        self.assertEqual(len(cds), 1)
        self.assertIn("https://example.org/path//subpath", cds[0].qualifiers["note"][0])

    def test_definition_continuation_isolation(self):
        gb_text = (
            "LOCUS       DEF1              12 bp    RNA     linear   VRL 01-JAN-2025\n"
            "DEFINITION  First line of definition\n"
            "            second line of definition.\n"
            "ACCESSION   DEF1\n"
            "SOURCE      Test organism\n"
            "  ORGANISM  Test organism\n"
            "            Viruses; Riboviria; Orthornavirae.\n"
            "REFERENCE   1  (bases 1 to 12)\n"
            "  AUTHORS   Doe,J.\n"
            "            Smith,A.\n"
            "  TITLE     Some long paper title\n"
            "            spanning multiple lines\n"
            "  JOURNAL   Submitted (01-JAN-2025)\n"
            "COMMENT     ##Assembly-Data-START##\n"
            "            Assembly Method :: Megahit\n"
            "            ##Assembly-Data-END##\n"
            "FEATURES             Location/Qualifiers\n"
            "     CDS             1..12\n"
            '                     /gene="G1"\n'
            "ORIGIN\n"
            "        1 atggccaatt ga\n"
            "//\n"
        )
        records = parse_genbank(gb_text)
        self.assertEqual(
            records[0].description,
            "First line of definition second line of definition.",
        )
        self.assertNotIn("Viruses;", records[0].description)
        self.assertNotIn("Assembly", records[0].description)
        self.assertEqual(records[0].metadata.get("organism"), "Test organism")

    def test_wpdv_real_descriptions_have_no_header_leak(self):
        records = parse_genbank(Path("examples/public/WPDV.gb"))
        self.assertEqual(len(records), 11)
        for rec in records:
            self.assertNotIn("Viruses;", rec.description)
            self.assertNotIn("##Assembly-Data", rec.description)

    def test_parse_location_string_complex_expressions(self):
        # join(complement(..), complement(..)) == complement(join(..))
        s1, e1, st1, _, _, subs1 = parse_location_string(
            "join(complement(500..800),complement(100..400))"
        )
        s2, e2, st2, _, _, subs2 = parse_location_string(
            "complement(join(100..400,500..800))"
        )
        self.assertEqual((s1, e1, st1, subs1), (99, 800, -1, [(99, 400), (499, 800)]))
        self.assertEqual((s2, e2, st2, subs2), (99, 800, -1, [(99, 400), (499, 800)]))

        # order() and complement(order())
        s, e, st, _, _, subs = parse_location_string("order(1..50,100..150)")
        self.assertEqual((s, e, st, subs), (0, 150, 1, [(0, 50), (99, 150)]))
        s, e, st, _, _, subs = parse_location_string("complement(order(1..50,100..150))")
        self.assertEqual((s, e, st, subs), (0, 150, -1, [(0, 50), (99, 150)]))

        # bond() and inter-base site 123^124
        s, e, st, _, _, subs = parse_location_string("bond(10..20,30..40)")
        self.assertEqual((s, e, st, subs), (9, 40, 1, [(9, 20), (29, 40)]))
        s, e, st, _, _, subs = parse_location_string("123^124")
        self.assertEqual((s, e, st, subs), (123, 123, 1, [(123, 123)]))

        # Remote accessions
        s, e, st, _, _, subs = parse_location_string("AB1.1:1..50")
        self.assertEqual((s, e, st, subs), (0, 50, 1, [(0, 50)]))
        s, e, st, _, _, subs = parse_location_string("join(AB1.1:1..50,100..200)")
        self.assertEqual((s, e, st, subs), (0, 200, 1, [(0, 50), (99, 200)]))

    def test_multiline_location_and_remote_warning_in_parse_genbank(self):
        gb_text = (
            "LOCUS       LOC1             300 bp    RNA     linear   VRL 01-JAN-2025\n"
            "DEFINITION  Multi-line location test.\n"
            "ACCESSION   LOC1\n"
            "VERSION     LOC1.1\n"
            "FEATURES             Location/Qualifiers\n"
            "     CDS             complement(join(<1..50,\n"
            "                     100..>200))\n"
            '                     /gene="NegGene"\n'
            "                     /codon_start=1\n"
            "     CDS             join(REMOTE99.1:1..30,\n"
            "                     40..90)\n"
            '                     /gene="RemGene"\n'
            "ORIGIN\n"
            + "        1 " + ("atg" * 100) + "\n"
            "//\n"
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            records = parse_genbank(gb_text)
        self.assertTrue(any("REMOTE99.1" in str(w.message) for w in caught))
        cds = records[0].get_cds_features()
        self.assertEqual(len(cds), 2)
        neg = cds[0]
        self.assertEqual(neg.strand, -1)
        self.assertTrue(neg.is_partial_start)
        self.assertTrue(neg.is_partial_end)
        self.assertEqual(neg.sub_locations, [(0, 50), (99, 200)])

    def test_write_genbank_dynamic_date_wrapping_quotes_partials_and_ungapped(self):
        months = ("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC")
        now = datetime.now()
        expected_date = f"{now.day:02d}-{months[now.month - 1]}-{now.year:04d}"

        long_note = 'Long "quoted" prose note ' + ("word " * 25) + "end"
        long_trans = "M" + ("ACDEFGHIKLMNPQRSTVWY" * 4)
        feat_join = FeatureSpan(
            feature_type="CDS",
            start=0,
            end=21,
            strand=1,
            is_partial_start=True,
            is_partial_end=True,
            sub_locations=[(0, 9), (12, 21)],
            qualifiers={"gene": ["Split"], "note": [long_note], "translation": [long_trans], "codon_start": ["1"]},
        )
        feat_site = FeatureSpan(
            feature_type="misc_feature",
            start=6,
            end=6,
            strand=1,
            qualifiers={"note": ["cleavage site"]},
        )
        # Aligned sequence with gaps: ATGGCC---AAATTTTTTGGG (len 21, ungapped len 18)
        rec = ViralRecord(
            id="GB1",
            seq="ATGGCC---AAATTTTTTGGG",
            features=[feat_join, feat_site],
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            gbk_aligned = Path(tmpdir) / "aligned.gbk"
            gbk_ungapped = Path(tmpdir) / "ungapped.gbk"
            write_genbank([rec], gbk_aligned)
            write_genbank([rec], gbk_ungapped, ungapped=True)

            raw_text = gbk_aligned.read_text(encoding="utf-8")
            self.assertIn(expected_date, raw_text)
            self.assertNotIn("28-OCT-2026", raw_text)
            self.assertIn("/codon_start=1\n", raw_text)
            self.assertIn('""quoted""', raw_text)
            self.assertIn("join(<1..9,13..>21)", raw_text)
            self.assertIn("6^7", raw_text)
            for line in raw_text.splitlines():
                self.assertLessEqual(len(line), 80, f"Line exceeds 80 chars: {line}")

            reparsed = parse_genbank(gbk_aligned)
            rep_cds = reparsed[0].get_cds_features()[0]
            self.assertTrue(rep_cds.is_partial_start)
            self.assertTrue(rep_cds.is_partial_end)
            self.assertEqual(rep_cds.sub_locations, [(0, 9), (12, 21)])
            self.assertEqual(rep_cds.qualifiers["note"][0], long_note)
            self.assertEqual(rep_cds.qualifiers["translation"][0], long_trans)
            self.assertEqual(rep_cds.phase, 0)

            rep_site = next(f for f in reparsed[0].features if f.feature_type == "misc_feature")
            self.assertEqual((rep_site.start, rep_site.end), (6, 6))

            # Ungapped GenBank output strips '-' and re-projects coordinates
            ungapped_reparsed = parse_genbank(gbk_ungapped)
            self.assertEqual(ungapped_reparsed[0].seq, "ATGGCCAAATTTTTTGGG")
            self.assertNotIn("-", ungapped_reparsed[0].seq)
            ug_cds = ungapped_reparsed[0].get_cds_features()[0]
            self.assertEqual(ug_cds.sub_locations, [(0, 6), (9, 18)])

    def test_write_genbank_ungapped_omits_gap_only_features_and_preserves_valid_sites(self):
        rec = ViralRecord(
            id="GAP1",
            seq="---ATG---CCC---",
            features=[
                FeatureSpan("CDS", 3, 12, qualifiers={"gene": ["G_real"]}),
                FeatureSpan("CDS", 0, 3, qualifiers={"gene": ["G_gap_start"]}),
                FeatureSpan("CDS", 6, 9, qualifiers={"gene": ["G_gap_mid"]}),
                FeatureSpan("CDS", 12, 15, qualifiers={"gene": ["G_gap_end"]}),
                FeatureSpan(
                    "CDS",
                    0,
                    12,
                    sub_locations=[(0, 3), (3, 6), (9, 12)],
                    qualifiers={"gene": ["G_join_with_gap"]},
                ),
                FeatureSpan("misc_feature", 6, 6, qualifiers={"note": ["valid_site"]}),
                FeatureSpan("misc_feature", 0, 0, qualifiers={"note": ["start_site_oob"]}),
                FeatureSpan("misc_feature", 15, 15, qualifiers={"note": ["end_site_oob"]}),
            ],
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            gb_out = Path(tmpdir) / "ungapped.gbk"
            write_genbank([rec], gb_out, ungapped=True)
            raw = gb_out.read_text(encoding="utf-8")
            self.assertNotIn("6^7", raw)
            self.assertNotIn("1^2", raw)
            self.assertNotIn("G_gap_start", raw)
            self.assertNotIn("G_gap_mid", raw)
            self.assertNotIn("G_gap_end", raw)
            self.assertNotIn("start_site_oob", raw)
            self.assertNotIn("end_site_oob", raw)
            self.assertIn("join(1..3,4..6)", raw)
            self.assertIn("3^4", raw)

            reparsed = parse_genbank(gb_out)
            self.assertEqual(reparsed[0].seq, "ATGCCC")
            genes = [f.gene_name for f in reparsed[0].get_cds_features()]
            self.assertEqual(genes, ["G_real", "G_join_with_gap"])
            self.assertEqual(reparsed[0].get_cds_features()[1].sub_locations, [(0, 3), (3, 6)])
            sites = [f for f in reparsed[0].features if f.feature_type == "misc_feature"]
            self.assertEqual(len(sites), 1)
            self.assertEqual((sites[0].start, sites[0].end), (3, 3))

    def test_parse_genbank_ignores_post_features_sections(self):
        gb_text = (
            "LOCUS       POST1             12 bp    RNA     linear   VRL 01-JAN-2025\n"
            "DEFINITION  Post-FEATURES section test.\n"
            "ACCESSION   POST1\n"
            "FEATURES             Location/Qualifiers\n"
            "     CDS             1..12\n"
            '                     /gene="G1"\n'
            '                     /note="true"\n'
            "BASE COUNT       3 a      3 c      3 g      3 t\n"
            "CONTIG      join(1..6,\n"
            "            7..12)\n"
            "ORIGIN\n"
            "        1 atggccaatt ga\n"
            "//\n"
        )
        records = parse_genbank(gb_text)
        self.assertEqual(records[0].seq, "ATGGCCAATTGA")
        cds = records[0].get_cds_features()
        self.assertEqual(len(cds), 1)
        self.assertEqual(cds[0].qualifiers["note"], ["true"])

    def test_write_genbank_qualifier_newline_boolean_and_long_url_roundtrip(self):
        long_url = (
            "https://very-long-domain.example.com/path/to/very/long/resource/index.html?param=1234567890"
        )
        rec = ViralRecord(
            id="QUAL1",
            seq="ATGGCCAAATGA",
            features=[
                FeatureSpan(
                    feature_type="CDS",
                    start=0,
                    end=12,
                    qualifiers={
                        "gene": ["G1"],
                        "ribosomal_slippage": ["true"],
                        "note": [
                            long_url,
                            'He said "quoted" text',
                            "true",
                            "line1\nline2",
                            f"See {long_url}",
                        ],
                    },
                )
            ],
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            gb_out = Path(tmpdir) / "qual.gbk"
            write_genbank([rec], gb_out)
            raw = gb_out.read_text(encoding="utf-8")
            for line in raw.splitlines():
                self.assertLessEqual(len(line), 80, f"Line exceeds 80 chars: {line}")
            self.assertNotIn('\nline2"', raw)
            self.assertIn('/note="true"\n', raw)
            self.assertIn("/ribosomal_slippage\n", raw)

            reparsed = parse_genbank(gb_out)
            cds = reparsed[0].get_cds_features()[0]
            self.assertEqual(cds.qualifiers["ribosomal_slippage"], ["true"])
            self.assertEqual(
                cds.qualifiers["note"],
                [
                    long_url,
                    'He said "quoted" text',
                    "true",
                    "line1 line2",
                    f"See {long_url}",
                ],
            )

    def test_write_geneious_control_char_strip_and_opt_in_per_seq_annotations(self):
        rec = ViralRecord(
            id="SEQ\x001",
            description="Desc\x07with\x1bctrl",
            seq="ATGGCCAAATGA",
            features=[
                FeatureSpan(
                    feature_type="CDS",
                    start=0,
                    end=12,
                    qualifiers={"gene": ["G\x081"]},
                )
            ],
        )
        blocks = [
            AlignedBlock(
                name="OVERLAP_G1_G2_0_12",
                block_type="CDS_OVERLAP",
                aligned_seqs={"SEQ\x001": "ATGGCCAAATGA"},
                aligned_length=12,
                metrics={"priority_gene": "G1", "overlapping_genes": ["G1", "G2"]},
            ),
            AlignedBlock(
                name="OVERLAP_SHORT_0_2",
                block_type="CDS_OVERLAP",
                aligned_seqs={"SEQ\x001": "AT"},
                aligned_length=2,
                metrics={"codon_fallback": "no_complete_codons"},
            ),
        ]

        with tempfile.TemporaryDirectory() as tmpdir:
            g_default = Path(tmpdir) / "default.geneious"
            g_perseq = Path(tmpdir) / "perseq.geneious"
            write_geneious([rec], g_default, aligned_blocks=blocks)
            write_geneious([rec], g_perseq, aligned_blocks=blocks, per_seq_annotations=True)

            with zipfile.ZipFile(g_default, "r") as zf:
                root_def = ET.fromstring(zf.read(zf.namelist()[0]))
            seq_anns_def = root_def.findall(".//sequences/seq/sequenceAnnotations/annotation")
            seq_ann_types_def = [a.findtext("type") for a in seq_anns_def]
            self.assertIn("CDS", seq_ann_types_def)
            self.assertNotIn("Smart-Align: Codon MSA", seq_ann_types_def)

            cons_anns = root_def.findall(".//annotationsOnConsensus/annotation")
            self.assertEqual(len(cons_anns), 2)
            self.assertEqual(cons_anns[0].findtext("type"), "Smart-Align: Codon MSA")
            self.assertEqual(cons_anns[1].findtext("type"), "Smart-Align: Nucleotide MSA")

            with zipfile.ZipFile(g_perseq, "r") as zf:
                root_per = ET.fromstring(zf.read(zf.namelist()[0]))
            seq_ann_types_per = [
                a.findtext("type")
                for a in root_per.findall(".//sequences/seq/sequenceAnnotations/annotation")
            ]
            self.assertIn("Smart-Align: Codon MSA", seq_ann_types_per)


class TestGFF3AndSlippageGeometry(unittest.TestCase):
    def test_gff3_fasta_stop_percent_decoding_multivalue_and_parent_hierarchy(self):
        gff_text = (
            "##gff-version 3\n"
            "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1;Name=Spike%2C%20S1\n"
            "chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=mrna1;Parent=g1\n"
            "chr1\tsrc\tCDS\t1\t10\t.\t+\t0\tParent=mrna1;note=a%3Bb%3Dc%25;Dbxref=DB:1,DB:2\n"
            "chr1\tsrc\tCDS\t51\t55\t.\t+\t2\tParent=mrna1\n"
            "chr1\tsrc\tCDS\t81\t86\t.\t+\t0\tParent=mrna1\n"
            "##FASTA\n"
            ">chr1\n"
            + ("A" * 100) + "\n"
        )
        parsed = parse_gff3(gff_text)
        self.assertIn("chr1", parsed)
        feats = parsed["chr1"]
        cds_list = [f for f in feats if f.feature_type == "CDS"]
        self.assertEqual(len(cds_list), 1)
        cds = cds_list[0]
        self.assertEqual(cds.sub_locations, [(0, 10), (50, 55), (80, 86)])
        self.assertEqual(cds.phase, 0)
        self.assertEqual(cds.gene_name, "Spike, S1")
        self.assertEqual(cds.qualifiers["note"], ["a;b=c%"])
        self.assertEqual(cds.qualifiers["Dbxref"], ["DB:1", "DB:2"])

        with tempfile.TemporaryDirectory() as tmpdir:
            out_gff = Path(tmpdir) / "roundtrip.gff3"
            rec = ViralRecord(id="chr1", seq="A" * 100, features=feats)
            write_gff3([rec], out_gff)
            written = out_gff.read_text(encoding="utf-8")
            cds_lines = [ln for ln in written.splitlines() if "\tCDS\t" in ln]
            self.assertEqual(len(cds_lines), 3)
            self.assertEqual([ln.split("\t")[7] for ln in cds_lines], ["0", "2", "0"])
            self.assertIn("%25", written)
            self.assertIn("%3B", written)
            self.assertIn("%2C", written)

            reparsed = parse_gff3(out_gff)
            rep_cds = [f for f in reparsed["chr1"] if f.feature_type == "CDS"][0]
            self.assertEqual(rep_cds.sub_locations, [(0, 10), (50, 55), (80, 86)])
            self.assertEqual(rep_cds.phase, 0)
            self.assertEqual(rep_cds.qualifiers["note"], ["a;b=c%"])
            self.assertEqual(rep_cds.qualifiers["Dbxref"], ["DB:1", "DB:2"])
            # Parent remapping points to valid mRNA ID in output
            mrna_id = [f for f in reparsed["chr1"] if f.feature_type == "mRNA"][0].qualifiers["ID"][0]
            self.assertEqual(rep_cds.qualifiers["Parent"], [mrna_id])

    def test_gff3_minus_strand_and_out_of_order_cumulative_phase(self):
        # Minus strand 2-exon CDS: 5'-most exon is 51..60 (len 10, phase=0),
        # leaving 1 nt -> 3'-exon 11..15 (len 5) must have phase=2!
        # Provide lines in ascending genomic order (3' exon first, 5' exon second).
        gff_text = (
            "##gff-version 3\n"
            "neg1\tsrc\tCDS\t11\t15\t.\t-\t2\tID=neg_cds;gene=Rev\n"
            "neg1\tsrc\tCDS\t51\t60\t.\t-\t0\tID=neg_cds;gene=Rev\n"
        )
        parsed = parse_gff3(gff_text)
        cds = parsed["neg1"][0]
        self.assertEqual(cds.strand, -1)
        self.assertEqual(cds.sub_locations, [(10, 15), (50, 60)])
        self.assertEqual(cds.phase, 0)

        with tempfile.TemporaryDirectory() as tmpdir:
            out_gff = Path(tmpdir) / "neg.gff3"
            # Put alignment gaps inside exon 50..60 to test ungapped segment phase length
            gapped_seq = ("A" * 50) + "AT-G" + ("A" * 6) + ("T" * 10)
            # Adjust sub_location to cover the gap (50..61 has 10 ungapped bases)
            cds.sub_locations = [(10, 15), (50, 61)]
            write_gff3([ViralRecord(id="neg1", seq=gapped_seq, features=[cds])], out_gff)
            lines = [ln for ln in out_gff.read_text().splitlines() if "\tCDS\t" in ln]
            self.assertEqual([ln.split("\t")[7] for ln in lines], ["2", "0"])

    def test_has_ribosomal_slippage_pure_geometry(self):
        # 1-nt and 2-nt overlap without "1ab" in name -> True
        f_ov1 = FeatureSpan("CDS", 0, 200, sub_locations=[(0, 100), (99, 200)], qualifiers={"gene": ["pol"]})
        f_ov2 = FeatureSpan("CDS", 0, 200, sub_locations=[(0, 100), (98, 200)], qualifiers={"gene": ["pol"]})
        self.assertTrue(f_ov1.has_ribosomal_slippage)
        self.assertTrue(f_ov2.has_ribosomal_slippage)

        # +1/+2 skip -> True
        f_skip1 = FeatureSpan("CDS", 0, 200, sub_locations=[(0, 99), (100, 200)], qualifiers={"gene": ["pol"]})
        self.assertTrue(f_skip1.has_ribosomal_slippage)

        # Abutting frame shift vs exact multiple-of-3 abutting
        f_abut_shift = FeatureSpan("CDS", 0, 200, sub_locations=[(0, 100), (100, 200)], phase=0)
        f_abut_inframe = FeatureSpan("CDS", 0, 198, sub_locations=[(0, 99), (99, 198)], phase=0)
        self.assertTrue(f_abut_shift.has_ribosomal_slippage)
        self.assertFalse(f_abut_inframe.has_ribosomal_slippage)

        # Large intron gap (even named "1ab") -> False
        f_intron = FeatureSpan(
            "CDS",
            0,
            800,
            sub_locations=[(0, 100), (500, 800)],
            qualifiers={"gene": ["ORF1ab"]},
        )
        self.assertFalse(f_intron.has_ribosomal_slippage)

        # Real datasets: WPDV (9 joined True, 2 single-seg False) & Nobeco (9 joined True, 1 split False)
        wpdv_recs = parse_genbank(Path("examples/public/WPDV.gb"))
        wpdv_1ab = [
            f.has_ribosomal_slippage
            for r in wpdv_recs
            for f in r.get_cds_features()
            if "1ab" in f.gene_name
        ]
        self.assertEqual(sum(wpdv_1ab), 9)
        self.assertEqual(len(wpdv_1ab) - sum(wpdv_1ab), 2)

        nobeco_gff = parse_gff3(Path("examples/public/Nobeco.gff"))
        nobeco_joined = [
            f.has_ribosomal_slippage
            for feats in nobeco_gff.values()
            for f in feats
            if f.feature_type == "CDS" and len(f.sub_locations) > 1
        ]
        self.assertEqual(len(nobeco_joined), 9)
        self.assertTrue(all(nobeco_joined))

    def test_gff3_polycistronic_cds_sharing_parent_not_merged(self):
        gff_text = (
            "##gff-version 3\n"
            "seq1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=poly1\n"
            "seq1\tsrc\tCDS\t1\t30\t.\t+\t0\tID=cdsA;Parent=poly1;product=ProteinA\n"
            "seq1\tsrc\tCDS\t40\t99\t.\t+\t0\tID=cdsB;Parent=poly1;product=ProteinB\n"
            "seq2\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=poly2\n"
            "seq2\tsrc\tCDS\t1\t30\t.\t+\t0\tID=cds1;Parent=poly2\n"
            "seq2\tsrc\tCDS\t40\t99\t.\t+\t0\tID=cds2;Parent=poly2\n"
            "seq3\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=poly3\n"
            "seq3\tsrc\tCDS\t1\t30\t.\t+\t0\tParent=poly3;locus_tag=LOC_1\n"
            "seq3\tsrc\tCDS\t40\t99\t.\t+\t0\tParent=poly3;locus_tag=LOC_2\n"
            "seq4\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=poly4\n"
            "seq4\tsrc\tCDS\t1\t30\t.\t+\t0\tParent=poly4;gene_name=ORF1\n"
            "seq4\tsrc\tCDS\t40\t99\t.\t+\t0\tParent=poly4;gene_name=ORF2\n"
        )
        parsed = parse_gff3(gff_text)
        cds1 = [f for f in parsed["seq1"] if f.feature_type == "CDS"]
        self.assertEqual(len(cds1), 2)
        self.assertEqual(cds1[0].qualifiers["ID"], ["cdsA"])
        self.assertEqual(cds1[0].qualifiers["product"], ["ProteinA"])
        self.assertEqual(cds1[1].qualifiers["ID"], ["cdsB"])
        self.assertEqual(cds1[1].qualifiers["product"], ["ProteinB"])

        cds2 = [f for f in parsed["seq2"] if f.feature_type == "CDS"]
        self.assertEqual(len(cds2), 2)

        cds3 = [f for f in parsed["seq3"] if f.feature_type == "CDS"]
        self.assertEqual(len(cds3), 2)

        cds4 = [f for f in parsed["seq4"] if f.feature_type == "CDS"]
        self.assertEqual(len(cds4), 2)


if __name__ == "__main__":
    unittest.main()
