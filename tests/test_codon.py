"""
Unit tests for codon translation and back-translation.
"""
import unittest

from smart_align.aligner import align_codon_block
from smart_align.codon import (
    GENETIC_CODE_TABLES,
    STOP_CODONS_BY_TABLE,
    align_codons_with_gaps,
    back_translate_codons,
    get_stop_codons,
    is_stop_codon,
    translate_codon,
    translate_dna,
)
from smart_align.models import GenomeBlock


class TestCodon(unittest.TestCase):
    def test_translate_codon_standard(self):
        self.assertEqual(translate_codon("ATG"), "M")
        self.assertEqual(translate_codon("TAA"), "*")
        self.assertEqual(translate_codon("TAG"), "*")
        self.assertEqual(translate_codon("TGA"), "*")
        self.assertEqual(translate_codon("TTT"), "F")
        self.assertEqual(translate_codon("TTC"), "F")
        self.assertEqual(translate_codon("GGG"), "G")

    def test_translate_codon_iupac(self):
        # 4-fold degenerate families
        self.assertEqual(translate_codon("CTN"), "L")
        self.assertEqual(translate_codon("CTA"), "L")
        self.assertEqual(translate_codon("CTG"), "L")
        self.assertEqual(translate_codon("CCN"), "P")
        self.assertEqual(translate_codon("ACN"), "T")
        self.assertEqual(translate_codon("GTN"), "V")
        self.assertEqual(translate_codon("GGN"), "G")
        # 2-fold degenerate
        self.assertEqual(translate_codon("AAR"), "K")  # AAA / AAG -> K
        self.assertEqual(translate_codon("AAY"), "N")  # AAT / AAC -> N
        self.assertEqual(translate_codon("GAR"), "E")  # GAA / GAG -> E
        self.assertEqual(translate_codon("NNN"), "X")
        # Non-IUPAC gap/unknown chars in 4-fold or other positions must return X
        self.assertEqual(translate_codon("CT-"), "X")
        self.assertEqual(translate_codon("GG-"), "X")
        self.assertEqual(translate_codon("-TG"), "X")

    def test_translate_dna(self):
        seq = "ATGGCCAATTGA"
        # M A N *
        self.assertEqual(translate_dna(seq), "MAN*")

    def test_back_translate_lossless(self):
        dna = "ATGGCCAATTGA"
        # Suppose MSA aligned protein with gaps: M - A N - *
        prot_aln = "M-AN-*"
        aligned_dna = back_translate_codons(prot_aln, dna)
        self.assertEqual(aligned_dna, "ATG---GCCAAT---TGA")
        self.assertEqual(aligned_dna.replace("-", ""), dna)

    def test_align_codons_with_gaps(self):
        prot_msa = {
            "seq1": "M-A",
            "seq2": "MYA",
        }
        dna_seqs = {
            "seq1": "ATGGCG",
            "seq2": "ATGTATGCG",
        }
        aln_dna, max_len = align_codons_with_gaps(prot_msa, dna_seqs)
        self.assertEqual(aln_dna["seq1"], "ATG---GCG")
        self.assertEqual(aln_dna["seq2"], "ATGTATGCG")
        self.assertEqual(max_len, 9)
        self.assertEqual(aln_dna["seq1"].replace("-", ""), dna_seqs["seq1"])
        self.assertEqual(aln_dna["seq2"].replace("-", ""), dna_seqs["seq2"])

    def test_all_27_ncbi_genetic_codes_and_ambiguities(self):
        from Bio.Data import CodonTable

        self.assertEqual(set(GENETIC_CODE_TABLES.keys()), set(CodonTable.unambiguous_dna_by_id.keys()))
        for tid, bio_tbl in CodonTable.unambiguous_dna_by_id.items():
            self.assertEqual(set(get_stop_codons(tid)), set(bio_tbl.stop_codons))
            self.assertEqual(STOP_CODONS_BY_TABLE[tid], set(bio_tbl.stop_codons))
            for codon, expected_aa in bio_tbl.forward_table.items():
                self.assertEqual(translate_codon(codon, table=tid), expected_aa)
            for stop_c in bio_tbl.stop_codons:
                self.assertTrue(is_stop_codon(stop_c, table=tid))
                if stop_c not in bio_tbl.forward_table:
                    self.assertEqual(translate_codon(stop_c, table=tid), "*")

        # Specific table overrides & 4-fold degeneracy checks
        self.assertEqual(translate_codon("TGA", table=2), "W")
        self.assertEqual(translate_codon("AGA", table=2), "*")
        self.assertEqual(translate_codon("AGG", table=2), "*")
        self.assertEqual(translate_codon("ATA", table=2), "M")
        self.assertEqual(translate_codon("TGA", table=4), "W")
        self.assertEqual(translate_dna("ATGGCTAGATGA", table=2), "MA*W")
        self.assertEqual(translate_codon("CTN", table=3), "T")  # Yeast mito CTN -> T, not L
        self.assertEqual(translate_codon("TCN", table=22), "X")  # TCA is stop in table 22
        self.assertEqual(translate_codon("TTG", table=11), "L")

        # IUPAC stop detection protects NNN / TAN while accepting TAR
        self.assertTrue(is_stop_codon("TAR", table=1, allow_ambiguous=True))
        self.assertFalse(is_stop_codon("TAR", table=1, allow_ambiguous=False))
        self.assertFalse(is_stop_codon("TAN", table=1, allow_ambiguous=True))
        self.assertFalse(is_stop_codon("NNN", table=1, allow_ambiguous=True))

        # Unsupported genetic code raises ValueError
        for bad_table in (0, 7, 99):
            with self.assertRaises(ValueError):
                translate_codon("ATG", table=bad_table)
            with self.assertRaises(ValueError):
                translate_dna("ATG", table=bad_table)
            with self.assertRaises(ValueError):
                get_stop_codons(bad_table)

    def test_terminal_stop_column_enforcement_h4(self):
        # Mixed C-terminal lengths, TAA vs TGA, stop-less partial CDS, and NNN trailing codon
        blk = GenomeBlock(
            name="CDS_H4",
            block_type="CDS",
            reading_frame=0,
            sequences={
                "short_taa": "ATGGCTAAATAA",            # M A K * (12 nt)
                "long_tga": "ATGGCTAAAAAAGGGTGA",       # M A K K G * (18 nt)
                "no_stop": "ATGGCTAAA",                 # M A K (9 nt, no stop)
                "nnn_tail": "ATGGCTAAANNN",             # M A K X (12 nt, NNN is NOT a stop)
            },
        )
        res = align_codon_block(blk, threads=1)
        stop_cols = res.metrics["stop_cols"]
        self.assertEqual(len(stop_cols), 3)
        self.assertTrue(res.metrics["has_terminal_stop_col"])
        self.assertEqual(res.metrics["prefix_cols"], 0)
        self.assertEqual(res.metrics["suffix_cols"], 0)

        def _extract_stop(rid: str) -> str:
            return "".join(res.aligned_seqs[rid][c] for c in stop_cols)

        # TAA and TGA land in exact same forced stop_cols; no_stop & nnn_tail get ---
        self.assertEqual(_extract_stop("short_taa"), "TAA")
        self.assertEqual(_extract_stop("long_tga"), "TGA")
        self.assertEqual(_extract_stop("no_stop"), "---")
        self.assertEqual(_extract_stop("nnn_tail"), "---")
        for rid, raw in blk.sequences.items():
            self.assertEqual(res.aligned_seqs[rid].replace("-", ""), raw)

    def test_terminal_stop_unique_seq_fast_path_and_prefix_suffix(self):
        # Single unique sequence with reading_frame=1 (2-nt prefix) and 1-nt suffix -> no terminal stop
        blk_no_stop = GenomeBlock(
            name="CDS_OV",
            block_type="CDS_OVERLAP",
            reading_frame=1,
            sequences={"a": "CCATGGCTAAAT", "b": "CCATGGCTAAAT"},
        )
        res_ns = align_codon_block(blk_no_stop, threads=1)
        self.assertEqual(res_ns.metrics["prefix_cols"], 2)
        self.assertEqual(res_ns.metrics["suffix_cols"], 1)
        self.assertEqual(res_ns.metrics["stop_cols"], [])
        self.assertFalse(res_ns.metrics["has_terminal_stop_col"])
        self.assertIn("a", res_ns.protein_seqs)
        self.assertIn("a", res_ns.metrics["qc_per_seq"])

        # Single unique sequence ending in stop codon populates stop_cols and protein_seqs
        blk_stop = GenomeBlock(
            name="CDS_SINGLE",
            block_type="CDS",
            reading_frame=0,
            sequences={"a": "ATGGCTAAATGA", "b": "ATGGCTAAATGA"},
        )
        res_st = align_codon_block(blk_stop, threads=1)
        self.assertEqual(res_st.metrics["stop_cols"], [9, 10, 11])
        self.assertTrue(res_st.metrics["has_terminal_stop_col"])
        self.assertEqual(res_st.protein_seqs["a"], "MAK*")
        self.assertEqual(res_st.aligned_seqs["a"], "ATGGCTAAATGA")


if __name__ == "__main__":
    unittest.main()
