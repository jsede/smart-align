"""
End-to-end integration tests for Smart-Align.
"""
import tempfile
import unittest
from pathlib import Path

from smart_align import align_file, align_genomes
from smart_align.io import parse_genbank
from smart_align.models import FeatureSpan, ViralRecord


class TestEndToEnd(unittest.TestCase):
    def test_synonymous_codon_alignment(self):
        """
        Tests that coding regions with synonymous substitutions align based on
        amino acid homology rather than nucleotide mismatches.
        """
        # Leucine can be CTT or TTA or CTG
        # Sequence 1: ATG (M) CTT (L) GCT (A) TAA (*)
        # Sequence 2: ATG (M) TTA (L) GCC (A) TAA (*)
        # Sequence 3: ATG (M) CTG (L) GCA (A) TAA (*)
        seq1 = "AAATTT" + "ATGCTTGCTTAA" + "GGGCCC"
        seq2 = "AAATTT" + "ATGTTAGCCTAA" + "GGGCCC"
        seq3 = "AAATTT" + "ATGCTGGCATAA" + "GGGCCC"

        feat = FeatureSpan(
            feature_type="CDS",
            start=6,
            end=18,
            qualifiers={"gene": ["Polyprotein"]},
        )
        r1 = ViralRecord(id="v1", seq=seq1, features=[feat])
        r2 = ViralRecord(id="v2", seq=seq2)
        r3 = ViralRecord(id="v3", seq=seq3)

        result = align_genomes([r1, r2, r3], reference=r1, threads=2)

        self.assertEqual(len(result.records), 3)
        # Because amino acids are identical (M L A *), there should be zero internal gaps in the CDS!
        cds_aln1 = result.records[0].seq[6:18]
        cds_aln2 = result.records[1].seq[6:18]
        cds_aln3 = result.records[2].seq[6:18]

        self.assertNotIn("-", cds_aln1)
        self.assertNotIn("-", cds_aln2)
        self.assertNotIn("-", cds_aln3)

        # Lossless check
        self.assertEqual(result.records[0].seq.replace("-", ""), seq1)
        self.assertEqual(result.records[1].seq.replace("-", ""), seq2)
        self.assertEqual(result.records[2].seq.replace("-", ""), seq3)

    def test_fasta_and_gff3_workflow(self):
        """
        Tests reading FASTA + GFF3 files and producing .fasta, .gbk, and .gff3 outputs.
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            tmp_path = Path(tmp_dir)
            fasta_in = tmp_path / "cohort.fasta"
            gff_in = tmp_path / "cohort.gff3"
            out_prefix = tmp_path / "aligned_cohort"

            seq_ref = "TTT" + "ATGGCCAAATGA" + "AAA"
            seq_qry = "TTT" + "ATGGCTAAGTGA" + "AAA"

            with open(fasta_in, "w") as f:
                f.write(f">ref_virus\n{seq_ref}\n>qry_virus\n{seq_qry}\n")

            with open(gff_in, "w") as f:
                f.write("##gff-version 3\n")
                f.write("ref_virus\tsmart-align\tCDS\t4\t15\t.\t+\t0\tID=CDS1;gene=Core\n")

            # Run align_file
            res = align_file(
                input_file=fasta_in,
                gff_file=gff_in,
                output_prefix=out_prefix,
                threads=2,
            )
            self.assertEqual(res.records[0].seq.replace("-", ""), seq_ref)

            # Check outputs exist
            self.assertTrue((tmp_path / "aligned_cohort.geneious").exists())
            self.assertTrue((tmp_path / "aligned_cohort.fasta").exists())
            self.assertTrue((tmp_path / "aligned_cohort.gbk").exists())
            self.assertTrue((tmp_path / "aligned_cohort.gff3").exists())
            self.assertTrue((tmp_path / "aligned_cohort.ungapped.gff3").exists())

            # Verify reparsing
            gbk_reparsed = parse_genbank(tmp_path / "aligned_cohort.gbk")
            self.assertEqual(len(gbk_reparsed), 2)
            ref_gbk = next(r for r in gbk_reparsed if r.id == "ref_virus")
            self.assertEqual(len(ref_gbk.get_cds_features()), 1)
            self.assertEqual(ref_gbk.get_cds_features()[0].gene_name, "Core")


if __name__ == "__main__":
    unittest.main()
