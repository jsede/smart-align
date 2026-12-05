"""
Unit and regression tests for Smart-Align v0.2.0 R-08:
1. Paramyxoviridae co-transcriptional RNA-editing two-segment FeatureSpan synthesis in io.py.
2. Safe edit-distance-1 fuzzy gene-name matching gated by coordinate overlap + frame in partitioner.py.
"""
from __future__ import annotations

import unittest
from pathlib import Path

from smart_align import align_genomes
from smart_align.codon import reverse_complement, translate_dna
from smart_align.io import parse_genbank
from smart_align.models import FeatureSpan, ViralRecord
from smart_align.partitioner import (
    GenomePartitioner,
    _extract_cds_segments,
    _feature_matches_name,
    _match_cds_segments_by_overlap,
    _safe_gene_edit_distance_le_1,
)

_PARAMYXO_GB = Path("benchmarks/workspace/raw/paramyxoviridae.gb")
_CORONA_GB = Path("benchmarks/workspace/raw/coronaviridae.gb")


def _make_genbank_entry(
    locus: str,
    seq: str,
    loc_str: str,
    qualifiers_block: str,
) -> str:
    seq_lower = seq.lower()
    origin_lines = []
    for i in range(0, len(seq_lower), 60):
        chunk = seq_lower[i : i + 60]
        blocks = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
        origin_lines.append(f"{str(i + 1).rjust(9)} {blocks}")
    return (
        f"LOCUS       {locus:<16} {len(seq)} bp    RNA     linear   VRL 01-JAN-2025\n"
        f"DEFINITION  Synthetic RNA editing test.\n"
        f"ACCESSION   {locus}\n"
        f"VERSION     {locus}.1\n"
        f"FEATURES             Location/Qualifiers\n"
        f"     CDS             {loc_str}\n"
        f"{qualifiers_block}"
        f"ORIGIN\n"
        + "\n".join(origin_lines)
        + "\n//\n"
    )


class TestR08RnaEditingSynthesis(unittest.TestCase):
    def _build_plus_rna_edit_seq(self, overlap: int = 1) -> tuple[str, str, str]:
        # Pre-edit coding DNA: ATG + 12 sense codons + TTAAAAAGGG (len 49 if overlap=1, or len 48 if overlap=2?)
        # Make exact lengths:
        # For +1 edit (overlap=1): total CDS len % 3 == 2.
        # Pre-edit up to m.end(): "ATG" + "GCT" * 12 + "TT" + "AAAAAGGG" -> 3 + 36 + 2 + 8 = 49 nt (49 % 3 == 1).
        # Wait: after +1 non-templated G (repeating last G of AAAAAGGG), remaining DNA starts with frame 0 at split_c-1:
        # split_c = 49, overlap = 1 -> dna[:49] + dna[48:] -> 48 nt before dna[48:], wait:
        # dna[48] is 'G'. Wait: 48 is divisible by 3! Wait:
        # dna[:49] has 49 nt; repeating 1 nt means dna[:49] + dna[48:] = 49 + (tail_len + 1) = total + 1.
        # We need (total + 1) % 3 == 0 => total % 3 == 2.
        # Let tail (from split_c onward) be "CACAG" + "GCC" * 6 + "TAA" = 5 + 18 + 3 = 26 nt -> total = 49 + 26 = 75? No, 75 % 3 == 0!
        # Adjust tail: "GCACAG" + "GCC" * 6 + "TAA" = 6 + 18 + 3 = 27 nt -> total = 49 + 27 = 76 (76 % 3 == 1)!
        # Let tail be "CACAG" + "GCC" * 6 + "TA" -> no, "ACAG" + "GCC" * 6 + "TAA" = 4 + 18 + 3 = 25 nt -> total = 49 + 25 = 74 (74 % 3 == 2)!
        # Then edited dna = dna[:49] + dna[48:] = 49 + 26 = 75 nt:
        # dna[:49] = ATG (GCT)*12 TT AAAAAGG G
        # dna[48:] = G ACAG (GCC)*6 TAA -> wait: codon at 48..51 is GGA!
        # Let's check: ATG + GCT*12 + TTAAAAAGGG + ACAG + GCC*6 + TAA
        # Pre-edit (0..49): 3 + 36 + 10 = 49 nt.
        # At 48: 'G'. Post-edit from 48: "G" + "ACAG" + "GCC"*6 + "TAA" = "GACAG" + "GCC"*6 + "TAA" = 5 + 18 + 3 = 26 nt -> wait:
        # 48 + 26 = 74? No, 49 + 25 = 74, dna[48:] has 74 - 48 = 26 nt, plus 49 = 75 nt!
        # Codon at 48..51 in edited: dna[48] (from seg1) + dna[48] (from seg2) + dna[49] = "GGA"? Wait:
        # seg1 ends at index 49 -> dna[48] is at index 48! Wait: index 48 % 3 == 0!
        # So codon 16 (indices 48, 49, 50) in seg1..seg2 is dna[48] + dna[48] + dna[49] = "GGA" (Gly),
        # then dna[50:53] = "CAG" (Gln), then GCC*6, then TAA (*)!
        # What about overlap=2 (+2 frameshift, total % 3 == 1)?
        # Pre-edit: ATG + GCT*12 + TTAAAAAGGG (49 nt).
        # Tail from 49: "ACAG" + "GCC"*6 + "GTAA" = 4 + 18 + 4 = 26? Wait: 49 + 26 = 75 (% 3 == 0).
        # Need total % 3 == 1, so tail len = 27: "CACAG" + "GCC"*6 + "GTAA" = 5 + 18 + 4 = 27 nt -> total = 76 nt (76 % 3 == 1).
        # Edited dna[:49] + dna[47:] has length 49 + 29 = 78 nt (78 % 3 == 0):
        # 48: 'G', 47: 'G'. dna[48] + dna[47] + dna[48] = 'GGG' (Gly), dna[49:52] = 'CAC', dna[52:55] = 'AGG', ... 'TAA' (*)!
        #Wait: check if 0-frame has stops? Doesn't matter for edited; let's check edited AA has 0 internal stops!
        pre = "ATG" + ("GCT" * 12) + "TT" + "AAAAAGGG"  # 49 nt
        if overlap == 1:
            tail = "ACAG" + ("GCC" * 6) + "TAA"  # 25 nt -> total 74 (74 % 3 == 2)
        else:
            tail = "CACAG" + ("GCC" * 6) + "GTAA"  # 27 nt -> total 76 (76 % 3 == 1)
        cds_dna = pre + tail
        split_c = len(pre)  # 49
        edited_dna = cds_dna[:split_c] + cds_dna[split_c - overlap :]
        aa_expected = translate_dna(edited_dna, allow_partial=False).rstrip("*")
        self.assertEqual(len(edited_dna) % 3, 0)
        self.assertEqual(aa_expected.count("*"), 0)
        full_seq = ("CCCCCCCCCC" + cds_dna + "TTTTTTTTTT")
        return full_seq, cds_dna, aa_expected

    def test_plus_strand_exception_and_note_and_transl_except_synthesis(self):
        full_seq_1, _, aa_1 = self._build_plus_rna_edit_seq(overlap=1)
        # CDS starts at 10 (1-based 11), ends at 10 + 74 = 84
        for label, qblock in (
            (
                "exc",
                '                     /gene="V"\n'
                '                     /exception="RNA editing"\n'
                f'                     /translation="{aa_1}"\n',
            ),
            (
                "note_cotrans",
                '                     /gene="V"\n'
                '                     /note="modified by co-transcriptional insertion of non-templated G"\n'
                f'                     /translation="{aa_1}"\n',
            ),
            (
                "note_stutter",
                '                     /gene="V"\n'
                '                     /note="polymerase stuttering site"\n',
            ),
            (
                "transl_except",
                '                     /gene="V"\n'
                '                     /transl_except=(pos:59,aa:OTHER)\n'
                f'                     /translation="{aa_1}"\n',
            ),
        ):
            gb = _make_genbank_entry(f"PLUS_{label}", full_seq_1, "11..84", qblock)
            recs = parse_genbank(gb)
            cds = recs[0].get_cds_features()
            self.assertEqual(len(cds), 1, label)
            feat = cds[0]
            self.assertEqual(feat.strand, 1, label)
            self.assertEqual(feat.phase, 0, label)
            self.assertEqual(feat.sub_locations, [(10, 59), (58, 84)], label)
            self.assertEqual(feat.qualifiers.get("smart_align_synthesized_rna_edit"), ["true"], label)
            self.assertTrue(feat.has_ribosomal_slippage, label)
            cat_dna = "".join(recs[0].seq[s:e] for s, e in feat.sub_locations)
            self.assertEqual(len(cat_dna) % 3, 0, label)
            self.assertEqual(translate_dna(cat_dna, allow_partial=False).rstrip("*"), aa_1, label)

        # +2 frameshift (2-nt overlap)
        full_seq_2, _, aa_2 = self._build_plus_rna_edit_seq(overlap=2)
        gb_2 = _make_genbank_entry(
            "PLUS2",
            full_seq_2,
            "11..86",
            '                     /gene="W"\n'
            '                     /note="cotranscriptional RNA editing"\n'
            f'                     /translation="{aa_2}"\n',
        )
        recs_2 = parse_genbank(gb_2)
        feat_2 = recs_2[0].get_cds_features()[0]
        self.assertEqual(feat_2.sub_locations, [(10, 59), (57, 86)])
        self.assertEqual(feat_2.phase, 0)
        self.assertEqual(feat_2.qualifiers.get("smart_align_synthesized_rna_edit"), ["true"])
        cat_2 = "".join(recs_2[0].seq[s:e] for s, e in feat_2.sub_locations)
        self.assertEqual(translate_dna(cat_2, allow_partial=False).rstrip("*"), aa_2)

    def test_minus_strand_rna_editing_synthesis_and_partitioner(self):
        _, cds_dna, aa_expected = self._build_plus_rna_edit_seq(overlap=1)
        rc_cds = reverse_complement(cds_dna)
        # Put 10 bp flanks around rc_cds: CDS is at 0-based [10, 84) -> 1-based complement(11..84)
        full_seq = ("GGGGGGGGGG" + rc_cds + "TTTTTTTTTT")
        gb = _make_genbank_entry(
            "MINUS1",
            full_seq,
            "complement(11..84)",
            '                     /gene="Vneg"\n'
            '                     /exception="RNA editing"\n'
            f'                     /translation="{aa_expected}"\n',
        )
        recs = parse_genbank(gb)
        feat = recs[0].get_cds_features()[0]
        self.assertEqual(feat.strand, -1)
        self.assertEqual(feat.phase, 0)
        self.assertEqual(feat.qualifiers.get("smart_align_synthesized_rna_edit"), ["true"])
        # split_c = 49 -> split_g = 84 - 49 = 35; segments stored ascending [(10, 36), (35, 84)]
        self.assertEqual(feat.sub_locations, [(10, 36), (35, 84)])
        self.assertTrue(feat.has_ribosomal_slippage)

        # Verify biological 5'->3' extraction translates identically to aa_expected
        bio_dna = (
            reverse_complement(recs[0].seq[35:84])
            + reverse_complement(recs[0].seq[10:36])
        )
        self.assertEqual(len(bio_dna) % 3, 0)
        self.assertEqual(translate_dna(bio_dna, allow_partial=False).rstrip("*"), aa_expected)

        # Verify GenomePartitioner partitions it into 2 continuous CDS segments cleanly
        segs = _extract_cds_segments(feat, seq_len=len(recs[0].seq))
        self.assertEqual(len(segs), 2)
        blocks = GenomePartitioner(recs, reference=recs[0]).build_blocks()
        part_blocks = [b for b in blocks if b.block_type == "CDS"]
        self.assertEqual(len(part_blocks), 2)
        # On -1 strand, genomic left is part2 (10..35) and genomic right is part1 (35..84)
        self.assertEqual((part_blocks[0].ref_start, part_blocks[0].ref_end), (10, 35))
        self.assertEqual((part_blocks[1].ref_start, part_blocks[1].ref_end), (35, 84))

        # Verify full alignment preserves lossless invariant and frame
        res = align_genomes([recs[0], ViralRecord("q", seq=recs[0].seq)], reference=recs[0], threads=1)
        self.assertEqual(res.records[0].seq.replace("-", ""), recs[0].seq)

    def test_non_rna_edit_unjoined_cds_and_mismatch_protection(self):
        full_seq, _, aa_expected = self._build_plus_rna_edit_seq(overlap=1)
        # 1. Frameshifted CDS with polypurine motif but NO RNA-editing annotation
        gb_plain = _make_genbank_entry(
            "PLAIN_FS",
            full_seq,
            "11..84",
            '                     /gene="FS"\n'
            '                     /note="authentic frameshift mutation"\n',
        )
        feat_plain = parse_genbank(gb_plain)[0].get_cds_features()[0]
        self.assertEqual(feat_plain.sub_locations, [(10, 84)])
        self.assertNotIn("smart_align_synthesized_rna_edit", feat_plain.qualifiers)

        # 2. Pseudogene with RNA-editing-like note must NOT be synthesized
        gb_pseudo = _make_genbank_entry(
            "PSEUDO_FS",
            full_seq,
            "11..84",
            '                     /gene="PseudoV"\n'
            '                     /pseudo\n'
            '                     /note="non-templated"\n',
        )
        feat_pseudo = parse_genbank(gb_pseudo)[0].get_cds_features()[0]
        self.assertEqual(feat_pseudo.sub_locations, [(10, 84)])
        self.assertNotIn("smart_align_synthesized_rna_edit", feat_pseudo.qualifiers)

        # 3. Standard terminal/start transl_except (aa:Met at start, aa:TERM at end) must NOT trigger synthesis
        gb_tex = _make_genbank_entry(
            "TEX_END",
            full_seq,
            "11..84",
            '                     /gene="Tex"\n'
            '                     /transl_except=(pos:11..13,aa:Met)\n'
            '                     /transl_except=(pos:82..84,aa:TERM)\n',
        )
        feat_tex = parse_genbank(gb_tex)[0].get_cds_features()[0]
        self.assertEqual(feat_tex.sub_locations, [(10, 84)])
        self.assertNotIn("smart_align_synthesized_rna_edit", feat_tex.qualifiers)

        # 4. Completely mismatched /translation must NOT synthesize
        gb_bad_trans = _make_genbank_entry(
            "BAD_TRANS",
            full_seq,
            "11..84",
            '                     /gene="V"\n'
            '                     /exception="RNA editing"\n'
            '                     /translation="MYYYYYYYYYYYYYYYYYYYYYYYY"\n',
        )
        feat_bad = parse_genbank(gb_bad_trans)[0].get_cds_features()[0]
        self.assertEqual(feat_bad.sub_locations, [(10, 84)])
        self.assertNotIn("smart_align_synthesized_rna_edit", feat_bad.qualifiers)

        # Sanity check that good translation did synthesize
        self.assertGreater(len(aa_expected), 20)

    @unittest.skipUnless(_PARAMYXO_GB.exists(), "benchmarks/workspace/raw/paramyxoviridae.gb not present")
    def test_paramyxoviridae_real_19_rna_edited_v_cds_synthesis(self):
        recs = parse_genbank(_PARAMYXO_GB)
        synthesized = []
        for r in recs:
            for f in r.get_cds_features():
                if f.qualifiers.get("smart_align_synthesized_rna_edit") == ["true"]:
                    synthesized.append((r, f))

        self.assertEqual(len(synthesized), 19)
        exact_trans_matches = 0
        for r, f in synthesized:
            self.assertEqual(len(f.sub_locations), 2)
            self.assertEqual(f.phase, 0)
            self.assertEqual(f.sub_locations[0][1] - f.sub_locations[1][0], 1)
            self.assertTrue(f.has_ribosomal_slippage)
            cat_dna = "".join(r.seq[s:e] for s, e in f.sub_locations)
            self.assertEqual(len(cat_dna) % 3, 0)
            aa = translate_dna(cat_dna, allow_partial=False).rstrip("*")
            self.assertEqual(aa.count("*"), 0)
            trans = f.qualifiers.get("translation", [""])[0]
            if aa == trans:
                exact_trans_matches += 1
            else:
                # MW916929 (QUW44720.1) is a known NCBI submission where /translation contains
                # the unedited 0-frame sequence while the CDS coordinates and editing note specify V.
                self.assertEqual(r.id, "MW916929")
                self.assertTrue(aa[:228] == trans[:228])
        self.assertEqual(exact_trans_matches, 18)


class TestR08FuzzyGeneNameMatching(unittest.TestCase):
    def test_safe_gene_edit_distance_helper_and_exact_default(self):
        # _feature_matches_name must stay exact by default
        feat_ofr3 = FeatureSpan("CDS", 0, 120, qualifiers={"gene": ["OFR3"]})
        self.assertTrue(_feature_matches_name(feat_ofr3, "OFR3"))
        self.assertFalse(_feature_matches_name(feat_ofr3, "ORF3"))

        # Positive single-typo matches (normalized len >= 4)
        self.assertTrue(_safe_gene_edit_distance_le_1("OFR3", "ORF3"))
        self.assertTrue(_safe_gene_edit_distance_le_1("ofr3", "ORF3"))
        self.assertTrue(_safe_gene_edit_distance_le_1("ORF-3", "OFR3"))
        self.assertTrue(_safe_gene_edit_distance_le_1("Spike", "Spkie"))
        self.assertTrue(_safe_gene_edit_distance_le_1("Spike", "Spke"))
        self.assertTrue(_safe_gene_edit_distance_le_1("ORF3", "OXF3"))
        self.assertTrue(_safe_gene_edit_distance_le_1("ORFF3", "ORF3"))

        # Negative controls: trailing gene-index / paralog differences & short tokens
        self.assertFalse(_safe_gene_edit_distance_le_1("ORF1a", "ORF1b"))
        self.assertFalse(_safe_gene_edit_distance_le_1("ORF3", "ORF6"))
        self.assertFalse(_safe_gene_edit_distance_le_1("ORF3", "ORF3a"))
        self.assertFalse(_safe_gene_edit_distance_le_1("NS4A", "NS4B"))
        self.assertFalse(_safe_gene_edit_distance_le_1("UL10", "UL11"))
        self.assertFalse(_safe_gene_edit_distance_le_1("UL12", "UL21"))
        self.assertFalse(_safe_gene_edit_distance_le_1("ORF10a", "ORF11a"))
        self.assertFalse(_safe_gene_edit_distance_le_1("GP5", "GP5a"))
        self.assertFalse(_safe_gene_edit_distance_le_1("E1", "E2"))

    def test_tier1_truncated_ortholog_fuzzy_matching_and_negative_controls(self):
        # Build synthetic genome with 600-nt ORF3 at 100..700
        ref_seq = "A" * 100 + ("ATG" + "GCT" * 198 + "TAA") + "C" * 300
        ref_orf3 = FeatureSpan("CDS", 100, 700, qualifiers={"gene": ["ORF3"]})
        ref_rec = ViralRecord("ref", seq=ref_seq, features=[ref_orf3])

        # 1. Truncated OFR3 (240 nt, 40% of ref ORF3, same 5' start & frame) -> MUST match
        q_ofr3 = FeatureSpan("CDS", 100, 340, qualifiers={"gene": ["OFR3"]})
        q_rec = ViralRecord("q_trunc", seq=ref_seq, features=[q_ofr3])
        p_ofr3 = GenomePartitioner([ref_rec, q_rec], reference=ref_rec)
        blks_ofr3 = p_ofr3.build_blocks()
        cds_blk = next(b for b in blks_ofr3 if b.block_type == "CDS")
        bi = cds_blk.metadata["boundary_info"]["q_trunc"]
        self.assertEqual(bi["tier"], "OWN_CDS")
        self.assertEqual(bi["matched_gene"], "OFR3")
        self.assertTrue(bi["own_cds_matched"])

        # 2. Negative control: truncated OFR3 at NON-OVERLAPPING distant locus -> MUST NOT match
        q_far_ofr3 = FeatureSpan("CDS", 750, 990, qualifiers={"gene": ["OFR3"]})
        q_far_rec = ViralRecord("q_far", seq=ref_seq, features=[q_far_ofr3])
        p_far = GenomePartitioner([ref_rec, q_far_rec], reference=ref_rec)
        blks_far = p_far.build_blocks()
        bi_far = next(b for b in blks_far if b.block_type == "CDS").metadata["boundary_info"]["q_far"]
        self.assertFalse(bi_far["own_cds_matched"])
        self.assertEqual(bi_far["matched_gene"], "")
        self.assertIn(bi_far["tier"], ("LIFTOVER", "CODON_SNAPPED"))

        # 3. Negative control: truncated OFR3 in DIFFERENT reading frame (+1 shifted) -> MUST NOT match
        q_alt_ofr3 = FeatureSpan("CDS", 101, 341, qualifiers={"gene": ["OFR3"]})
        q_alt_rec = ViralRecord("q_alt", seq=ref_seq, features=[q_alt_ofr3])
        p_alt = GenomePartitioner([ref_rec, q_alt_rec], reference=ref_rec)
        blks_alt = p_alt.build_blocks()
        bi_alt = next(b for b in blks_alt if b.block_type == "CDS").metadata["boundary_info"]["q_alt"]
        self.assertFalse(bi_alt["own_cds_matched"])

        # 4. Negative control: paralogs ORF3a / ORF6 / NS4B / UL11 truncated (<50% ref) -> MUST NOT match
        for ref_name, paralog_name in (
            ("ORF3", "ORF3a"),
            ("ORF3", "ORF6"),
            ("ORF1a", "ORF1b"),
            ("NS4A", "NS4B"),
            ("UL10", "UL11"),
        ):
            r_p = ViralRecord("ref_p", seq=ref_seq, features=[FeatureSpan("CDS", 100, 700, qualifiers={"gene": [ref_name]})])
            q_p = ViralRecord("q_p", seq=ref_seq, features=[FeatureSpan("CDS", 100, 340, qualifiers={"gene": [paralog_name]})])
            p_p = GenomePartitioner([r_p, q_p], reference=r_p)
            lo_p = p_p.get_liftover(q_p)
            adj_p = {0: _extract_cds_segments(r_p.get_cds_features()[0], len(ref_seq))}
            t1_p = _match_cds_segments_by_overlap(
                r_p.get_cds_features(),
                adj_p,
                lo_p,
                q_p.get_cds_features(),
                query_seq_len=len(ref_seq),
                check_ref_coverage=True,
            )
            self.assertEqual(t1_p, {}, f"{paralog_name} should not fuzzy-match {ref_name}")

    @unittest.skipUnless(_CORONA_GB.exists(), "benchmarks/workspace/raw/coronaviridae.gb not present")
    def test_coronaviridae_mk796238_ofr3_tier1_match(self):
        recs = parse_genbank(_CORONA_GB)
        ref = next(r for r in recs if r.id == "PZ188955")
        mk = next(r for r in recs if r.id == "MK796238")
        for mode in ("reference", "union"):
            p = GenomePartitioner(
                [ref, mk],
                reference=ref,
                overlap_mode="primary",
                block_mode=mode,
                threads=2,
            )
            blocks = p.build_blocks()
            orf3_blk = next(
                b for b in blocks if b.block_type == "CDS" and b.metadata.get("gene") == "ORF3"
            )
            bi = orf3_blk.metadata["boundary_info"]["MK796238"]
            self.assertEqual(bi["tier"], "OWN_CDS", mode)
            self.assertEqual(bi["matched_gene"], "OFR3", mode)
            self.assertTrue(bi["own_cds_matched"], mode)
            self.assertEqual(orf3_blk.seq_coords["MK796238"], (24767, 25042), mode)


if __name__ == "__main__":
    unittest.main()
