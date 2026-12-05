"""
Unit and regression tests for Smart-Align v0.2.0 M2 deliverables:
  - R-01: PRF-aware ORF1a / ORF1ab boundary splitting and PRF-seam validation
  - R-02 (partitioner part): Bounded CDS_OVERLAP expansion and spacer decoupling
  - R-04: Validator Case-4 metadata precedence, same-strand only, alt-frame CDS guard
  - R-07: Elimination of false NON_COLLINEAR warnings while preserving true rearrangements
"""
from __future__ import annotations

import json
import random
import tempfile
import unittest
from pathlib import Path
from typing import Dict, List, Tuple

from smart_align import align_genomes, write_alignment_outputs
from smart_align.liftover import PairwiseLiftover
from smart_align.models import FeatureSpan, GenomeBlock, ViralRecord
from smart_align.partitioner import (
    GenomePartitioner,
    _detect_non_collinear_for_block,
    _extract_cds_segments,
    _match_cds_segments_by_overlap,
)
from smart_align.validator import _audit_coding_block, _raw_codon_pos_maps, validate_alignment

_STOP_CODONS = {"TAA", "TAG", "TGA"}


def _make_orf_nt(seed: int, n_codons: int, *, with_start: bool = True, with_stop: bool = False) -> str:
    rng = random.Random(seed)
    sense_codons = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if (a + b + c) not in _STOP_CODONS
    ]
    out: List[str] = []
    for i in range(n_codons):
        if i == 0 and with_start:
            out.append("ATG")
        elif i == n_codons - 1 and with_stop:
            out.append("TAA")
        else:
            out.append(rng.choice(sense_codons))
    return "".join(out)


def _make_noncoding_nt(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _mutate_synonymous_or_snv(seq: str, positions: List[int], sub_map: Dict[str, str]) -> str:
    chars = list(seq)
    for pos in positions:
        if 0 <= pos < len(chars):
            chars[pos] = sub_map.get(chars[pos], chars[pos])
    return "".join(chars)


def _reverse_complement(seq: str) -> str:
    comp = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(comp)[::-1]


def _make_prf_genome_parts(seed: int) -> Tuple[str, str, int, int]:
    """
    Constructs a clean synthetic coronavirus-like genome fragment with:
      - 5' UTR (30 nt)
      - ORF1ab_part1 (180 nt = 60 codons, start ATG)
      - -1 PRF slippage overlap (1 nt at the boundary, plus clean -1 frame ORF1ab_part2 of 210 nt = 70 codons with stop TAA)
      - 0-frame ORF1a tail extending 36 nt past the slippage site before a 0-frame stop (TAA) inside part2!
    Wait: we build part2's first 36 nt explicitly so BOTH:
      - -1 frame (ORF1ab_part2, offset by +2 from part1 end) has 0 stops
      - 0 frame (ORF1a tail continuing directly from part1) has 11 sense codons + TAA at +36 nt!
    Returns (full_seq, 0_based_parts_info...).
    """
    rng = random.Random(seed)
    utr5 = _make_noncoding_nt(seed + 1, 30)
    # part1 ends at 30 + 180 = 210. Slippery site overlap at index 209..210 (part2 starts at 209).
    p1 = _make_orf_nt(seed + 2, 60, with_start=True, with_stop=False)  # 180 nt
    # Build tail+part2 region starting at local idx 0 (= genomic 210), overlapped by 1 nt (p1[-1] is genomic 209):
    # Suppose p1[-1] == "C". Then part2's first codon is "C" + b1 + b2.
    # For 0-frame ORF1a tail (starting at genomic 210): triplets are (t0,t1,t2), (t3,t4,t5), ... (36 nt = 12 codons, last is TAA).
    # For -1 frame ORF1ab_part2 (starting at genomic 209 = p1[-1]): triplets are (p1[-1],t0,t1), (t2,t3,t4), ...
    # Pick 33 bases + TAA for ORF1a tail so neither 0-frame nor -1-frame has premature stops!
    prev_base = p1[-1]
    tail_bases: List[str] = []
    # Pick 11 codons for 0-frame, terminating at codon 12 = TAA
    # Notice codon k in -1 frame is (last_base_of_prev_0f, c0, c1) -> avoid TAA/TAG/TGA!
    for _k in range(11):
        for _ in range(200):
            c_0 = rng.choice(["A", "C", "G", "T"])
            c_1 = rng.choice(["A", "C", "G", "T"])
            c_2 = rng.choice(["C", "G", "A", "T"])
            cod0 = c_0 + c_1 + c_2
            cod_m1 = prev_base + c_0 + c_1
            if cod0 not in _STOP_CODONS and cod_m1 not in _STOP_CODONS:
                tail_bases.append(cod0)
                prev_base = c_2
                break
        else:
            raise AssertionError("Failed to find dual-frame clean codon")
    # 12th 0-frame codon is TAA -> last base of 11th codon + TA must not be stop:
    # Make 11th codon end with 'C' so -1 frame codon is 'CTA' (Leu, non-stop!).
    c_0, c_1, c_2 = "G", "C", "C"
    tail_bases[-1] = c_0 + c_1 + c_2  # GCC (0-frame ok); prev-1 checks handled below:
    # Ensure previous base + GC isn't stop (A/G/T + GC cannot be TAA/TAG/TGA since middle is G and last is C)
    # Force 12th 0-frame codon = "TAA": -1 frame gets 'CTA' (non-stop), and remaining base 'A' starts next -1 frame codon!
    tail_seq = "".join(tail_bases) + "TAA"  # 36 nt; -1 frame has consumed prev_base + 35 nt, leaving 1 base ('A')!
    # Complete that codon with "GC" -> "AGC" (Ser, non-stop), then 58 clean -1-frame codons ending with TAA!
    p2_rest = "GC" + _make_orf_nt(seed + 3, 58, with_start=False, with_stop=True)
    utr3 = _make_noncoding_nt(seed + 4, 30)
    full_seq = utr5 + p1 + tail_seq + p2_rest + utr3
    p1_s, p1_e = 30, 210
    p2_s, p2_e = 209, 30 + len(p1) + len(tail_seq) + len(p2_rest)
    # Check 0 premature stops in p1, orf1a, p2
    assert (p1_e - p1_s) % 3 == 0
    assert (p2_e - p2_s) % 3 == 0
    return full_seq, tail_seq, p1_s, p1_e, p2_s, p2_e


class TestR01PRFAndValidation(unittest.TestCase):
    def test_match_cds_prefers_joined_prf_over_single_segment_orf1a(self):
        ref_seq, _tail, p1_s, p1_e, p2_s, p2_e = _make_prf_genome_parts(101)
        ref_orf1ab = FeatureSpan(
            "CDS",
            p1_s,
            p2_e,
            strand=1,
            sub_locations=[(p1_s, p1_e), (p2_s, p2_e)],
            qualifiers={"gene": ["ORF1ab"], "ribosomal_slippage": [""]},
        )
        # Query carries BOTH joined ORF1ab AND single-segment ORF1a whose 3' end runs 36 nt longer
        # (higher 1D span overlap with segment 0 alone, simulating MK796238).
        qry_orf1a = FeatureSpan(
            "CDS",
            p1_s,
            p1_e + 36,
            strand=1,
            sub_locations=[(p1_s, p1_e + 36)],
            qualifiers={"gene": ["ORF1a"]},
        )
        qry_orf1ab = FeatureSpan(
            "CDS",
            p1_s,
            p2_e,
            strand=1,
            sub_locations=[(p1_s, p1_e), (p2_s, p2_e)],
            qualifiers={"gene": ["ORF1ab"], "ribosomal_slippage": [""]},
        )
        ref_subs = {0: _extract_cds_segments(ref_orf1ab, seq_len=len(ref_seq))}
        matched_map = _match_cds_segments_by_overlap(
            ref_cds_features=[ref_orf1ab],
            ref_adj_subs=ref_subs,
            lo=PairwiseLiftover(ref_seq, ref_seq),
            query_features=[qry_orf1a, qry_orf1ab],
            query_seq_len=len(ref_seq),
        )
        self.assertIn((0, 0), matched_map)
        self.assertIn((0, 1), matched_map)
        self.assertIs(matched_map[(0, 0)][0], qry_orf1ab)
        self.assertIs(matched_map[(0, 1)][0], qry_orf1ab)

    def test_prf_union_splits_orf1a_tail_and_snaps_drifted_join(self):
        ref_seq, _tail, p1_s, p1_e, p2_s, p2_e = _make_prf_genome_parts(202)
        ref = ViralRecord(
            id="ref_pedv",
            seq=ref_seq,
            features=[
                FeatureSpan(
                    "CDS",
                    p1_s,
                    p2_e,
                    strand=1,
                    sub_locations=[(p1_s, p1_e), (p2_s, p2_e)],
                    qualifiers={"gene": ["ORF1ab"], "ribosomal_slippage": [""]},
                )
            ],
        )
        # qry_1a_only: annotated ONLY as single-segment ORF1a extending +36 nt past PRF slippage
        qry_1a_only = ViralRecord(
            id="qry_pv524657",
            seq=_mutate_synonymous_or_snv(ref_seq, [40], {"A": "G", "G": "A", "C": "T", "T": "C"}),
            features=[
                FeatureSpan(
                    "CDS",
                    p1_s,
                    p1_e + 36,
                    strand=1,
                    sub_locations=[(p1_s, p1_e + 36)],
                    qualifiers={"gene": ["ORF1a"]},
                )
            ],
        )
        # qry_drifted_prf: annotated with joined ORF1ab whose submitter slippage join drifted +12 nt!
        qry_drifted = ViralRecord(
            id="qry_drifted",
            seq=_mutate_synonymous_or_snv(ref_seq, [45], {"A": "G", "G": "A", "C": "T", "T": "C"}),
            features=[
                FeatureSpan(
                    "CDS",
                    p1_s,
                    p2_e,
                    strand=1,
                    sub_locations=[(p1_s, p1_e + 12), (p2_s + 12, p2_e)],
                    qualifiers={"gene": ["ORF1ab"], "ribosomal_slippage": [""]},
                )
            ],
        )
        # qry_both: annotated with BOTH ORF1ab and ORF1a
        qry_both = ViralRecord(
            id="qry_mk",
            seq=ref_seq,
            features=[
                FeatureSpan(
                    "CDS",
                    p1_s,
                    p1_e + 36,
                    strand=1,
                    sub_locations=[(p1_s, p1_e + 36)],
                    qualifiers={"gene": ["ORF1a"]},
                ),
                FeatureSpan(
                    "CDS",
                    p1_s,
                    p2_e,
                    strand=1,
                    sub_locations=[(p1_s, p1_e), (p2_s, p2_e)],
                    qualifiers={"gene": ["ORF1ab"], "ribosomal_slippage": [""]},
                ),
            ],
        )

        recs = [ref, qry_1a_only, qry_drifted, qry_both]
        res = align_genomes(
            recs,
            reference=ref,
            block_mode="union",
            overlap_mode="primary",
            auto_orient=False,
        )
        # 1) Lossless round-trip check
        aln_by_id = {rec.id: rec.seq for rec in res.records}
        for r in recs:
            self.assertEqual(aln_by_id[r.id].replace("-", ""), r.seq)

        # 2) ORF1ab_part1 MUST NOT be stretched to p1_e + 36 on qry_pv524657 or +12 on qry_drifted
        p1_blks = [b for b in res.blocks if "ORF1ab_part1" in b.name]
        self.assertTrue(p1_blks)
        for pb in p1_blks:
            qc_per_seq = pb.metrics.get("qc_per_seq", {})
            for r in recs:
                qs = qc_per_seq[r.id]["seq_start"]
                qe = qc_per_seq[r.id]["seq_end"]
                self.assertLessEqual(qe, p1_e)
                self.assertEqual((qe - qs) % 3, 0)

        # 3) Write outputs and validate: PRF seam must pass validation at 100% consistency!
        with tempfile.TemporaryDirectory() as tmpd:
            out_dir = Path(tmpd)
            outputs = write_alignment_outputs(
                res,
                recs,
                out_dir / "aln",
                qc_tsv=out_dir / "qc.tsv",
                blocks_tsv=out_dir / "blocks.tsv",
                manifest=out_dir / "manifest.json",
            )
            val = validate_alignment(
                outputs["fasta"],
                blocks_tsv_path=outputs["blocks_tsv"],
                qc_tsv_path=outputs["qc_tsv"],
                manifest_path=outputs["manifest"],
                gff_path=outputs["gff3"],
            )
            val_gbk = validate_alignment(
                outputs["gbk"],
                blocks_tsv_path=outputs["blocks_tsv"],
                qc_tsv_path=outputs["qc_tsv"],
                manifest_path=outputs["manifest"],
            )
            self.assertTrue(val["passed"], val)
            self.assertTrue(val_gbk["passed"], val_gbk)

    def test_validator_exempts_1nt_prf_seam_gap_but_catches_real_internal_frameshift(self):
        # Directly audit two blocks splitting a multi-segment ribosomal_slippage ORF1ab
        # where ref has a 1-nt PRF overlap (c_split-1..c_split) and query submitter drifted
        # its join by 1 nt leaving a 1-nt gap at the block edge.
        c_part1 = _make_orf_nt(301, 5, with_start=True, with_stop=False)  # 15 nt (0..15)
        c_part2 = _make_orf_nt(302, 5, with_start=False, with_stop=True)  # 15 nt (14..29 if overlap 1)
        # Build 30-col alignment split into part1 [0..15] and part2 [15..30]:
        # Make seq_ref continuous without gap; seq_q has 1-nt gap at col 14 (last col of part1)
        # while its joined ORF1ab has join(0..14, 13..29) (1-nt PRF overlap!).
        seq_ref = c_part1 + "T" + c_part2[:-1]  # len 30
        # At col 15: part2 in ref uses cols [14..29) or [15..30)
        seq_q = c_part1[:14] + "-" + "T" + c_part2[:-1]  # len 30; col 14 is '-'
        f_ref = FeatureSpan(
            "CDS",
            0,
            30,
            strand=1,
            sub_locations=[(0, 15), (14, 29)],
            qualifiers={"gene": ["ORF1ab"], "ribosomal_slippage": [""]},
        )
        f_q_prf = FeatureSpan(
            "CDS",
            0,
            30,
            strand=1,
            sub_locations=[(0, 14), (13, 29)],
            qualifiers={"gene": ["ORF1ab"], "ribosomal_slippage": [""]},
        )
        from smart_align.validator import _gapped_codon_pos_maps

        m_ref, ps_ref = _gapped_codon_pos_maps(f_ref, seq_ref)
        m_q, ps_q = _gapped_codon_pos_maps(f_q_prf, seq_q)
        cds_maps = {
            "ref": [(f_ref, m_ref, ps_ref)],
            "qry": [(f_q_prf, m_q, ps_q)],
        }
        blk_p1 = {
            "block_name": "CDS_ORF1ab_part1_0_15",
            "block_type": "CDS",
            "strand": 1,
            "aln_start": 0,
            "aln_end": 15,
            "prefix_cols": 0,
            "suffix_cols": 0,
            "case4_insertion_cols": [],
            "priority_gene": "ORF1ab",
            "_has_case4_meta": True,
        }
        audit_p1 = _audit_coding_block(
            blk_p1,
            aln_seqs={"ref": seq_ref, "qry": seq_q},
            cds_maps_by_id=cds_maps,
            qc_by_bname={},
            qc_by_ref_span={},
            aln_len=30,
            manifest_ref_id="ref",
        )
        self.assertIsNotNone(audit_p1)
        self.assertEqual(audit_p1["consistency_pct"], 100.0, audit_p1)

        # Positive control: a 1-nt gap inside the middle of a NON-slippage CDS (col 7) MUST fail!
        seq_fs = c_part1[:7] + "-" + c_part1[8:] + "T" + c_part2[:-1]
        f_non_prf = FeatureSpan("CDS", 0, 30, strand=1, sub_locations=[(0, 30)], qualifiers={"gene": ["ORF1a"]})
        m_fs, ps_fs = _gapped_codon_pos_maps(f_non_prf, seq_fs)
        f_ref_1a = FeatureSpan("CDS", 0, 30, strand=1, sub_locations=[(0, 30)], qualifiers={"gene": ["ORF1a"]})
        m_ref_1a, ps_ref_1a = _gapped_codon_pos_maps(f_ref_1a, seq_ref)
        audit_fs = _audit_coding_block(
            {
                "block_name": "CDS_ORF1a_0_30",
                "block_type": "CDS",
                "strand": 1,
                "aln_start": 0,
                "aln_end": 30,
                "prefix_cols": 0,
                "suffix_cols": 0,
                "case4_insertion_cols": [],
                "priority_gene": "ORF1a",
                "_has_case4_meta": True,
            },
            aln_seqs={"ref": seq_ref, "qry": seq_fs},
            cds_maps_by_id={
                "ref": [(f_ref_1a, m_ref_1a, ps_ref_1a)],
                "qry": [(f_non_prf, m_fs, ps_fs)],
            },
            qc_by_bname={},
            qc_by_ref_span={},
            aln_len=30,
            manifest_ref_id="ref",
        )
        self.assertIsNotNone(audit_fs)
        self.assertLess(audit_fs["consistency_pct"], 100.0)


class TestR02BoundedOverlapExpansion(unittest.TestCase):
    def _build_overlap_vs_truncated_records(self) -> List[ViralRecord]:
        # Reference: GeneA (20..80, 60 nt) overlaps GeneB (62..122, 60 nt) by 18 nt (62..80)!
        # GeneA in frame 0 on +1, GeneB in frame +1 (started at 62 = 2 mod 3 vs 20) -> CDS_OVERLAP!
        rng = random.Random(404)
        sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in _STOP_CODONS]
        utr5 = _make_noncoding_nt(401, 20)
        geneA_only = "ATG" + "".join(rng.choice(sense) for _ in range(13))  # 42 nt -> [20..62)
        # Overlap [62..80): 18 nt. GeneA frame needs 5 codons + TAA = 18 nt; GeneB frame (+2 shift) starts with ATG at 62!
        # Wait: 62 = 20 + 42 (mod 3 == 0 in A). For GeneB (starting at 62), 62 % 3 == 20 % 3 == 0 -> SAME frame!
        # To make DIFFERENT frame for CDS_OVERLAP, let GeneB start at 63 (63..123, 60 nt; overlap 63..80 = 17 nt)!
        # Build [62..80) = "CAT" + "GGCTTTAA" ... wait: at 62:
        #   idx 62..65 = "ATG" (in A, ATG = Met); idx 63 = 'T' -> start B at 64: "G..." -> use "AAATGG" -> 62..64='AA', 64..67='ATG'!
        # Put overlap [64..80) = 16 nt:
        # In A: [62..65)=GAA, [65..68)=ATG (64='A','T','G' at 64..67 -> wait 62='A',63='A',64='A',65='T',66='G': B starts at 64!)
        # Actually easy: A=[20..80) (60 nt, stop TAA at 77..80). B=[64..124) (60 nt, ATG at 64..67, +2 relative to A -> frame diff!).
        # Pick codons at [62..80) so A (at 62,65,68,71,74,77) has 5 sense + TAA, and B (at 64,67,70,73,76,79) starts ATG and has no stop!
        # Write exact 18 nt for [62..80):
        # Positions relative to 62:
        # 0..3: G C A  (A: GCA)
        # 3..6: T G C  (A: TGC) -> B starts at +2 = "ATG" (pos 2,3,4 = A T G -> YES!)
        # 6..9: C G C  (A: CGC) -> B pos 5,6,7 = C C G (Pro)
        # 9..12: A T C (A: ATC) -> B pos 8,9,10 = C A T (His)
        # 12..15: G G C (A: GGC) -> B pos 11,12,13 = C G G (Arg)
        # 15..18: T A A (A: TAA!) -> B pos 14,15,16 = C T A (Leu), pos 17.. = A ...
        ov18 = "GCATGCCGCATCGGCTAA"
        assert len(ov18) == 18
        assert ov18[2:5] == "ATG"
        assert ov18[-3:] == "TAA"
        b_tail = "GC" + _make_orf_nt(402, 13, with_start=False, with_stop=True) + _make_noncoding_nt(403, 20)
        # Verify B length = 16 (at [64..80)) + 2 + 39 = 57 nt (19 codons), ends with TAA!
        b_s = 64
        b_e = 64 + 16 + 2 + 39
        ref_seq = utr5 + geneA_only + ov18 + b_tail
        ref = ViralRecord(
            id="ref_ov",
            seq=ref_seq,
            features=[
                FeatureSpan("CDS", 20, 80, strand=1, qualifiers={"gene": ["GeneA"]}),
                FeatureSpan("CDS", b_s, b_e, strand=1, qualifiers={"gene": ["GeneB"]}),
            ],
        )

        # Truncated query: GeneA stops 15 nt early (at 20 + 42 = 62 -> stop TAA at 59..62),
        # leaving a 20-nt non-coding spacer [62..82) before GeneB starts at 82!
        geneA_trunc = "ATG" + "".join(rng.choice(sense) for _ in range(12)) + "TAA"  # 42 nt -> [20..62)
        spacer = _make_noncoding_nt(405, 20)  # [62..82)
        geneB_only = ov18[2:] + b_tail  # starts at 82 with ATG!
        qry_seq = utr5 + geneA_trunc + spacer + geneB_only
        qry = ViralRecord(
            id="qry_trunc",
            seq=qry_seq,
            features=[
                FeatureSpan("CDS", 20, 62, strand=1, qualifiers={"gene": ["GeneA"]}),
                FeatureSpan("CDS", 82, 82 + (b_e - b_s), strand=1, qualifiers={"gene": ["GeneB"]}),
            ],
        )
        return [ref, qry]

    def test_cdsoverlap_decouples_into_noncoding_spacer_without_expanding(self):
        recs = self._build_overlap_vs_truncated_records()
        ref, qry = recs
        for bmode in ("reference", "union"):
            with self.subTest(block_mode=bmode):
                res = align_genomes(
                    recs,
                    reference=ref,
                    block_mode=bmode,
                    overlap_mode="primary",
                    auto_orient=False,
                )
                # 1) 100% lossless round-trip
                aln_by_id = {rec.id: rec.seq for rec in res.records}
                for r in recs:
                    self.assertEqual(aln_by_id[r.id].replace("-", ""), r.seq)

                # 2) CDS_OVERLAP MUST NOT expand across the 20-nt spacer on qry_trunc!
                ov_blks = [b for b in res.blocks if b.block_type == "CDS_OVERLAP"]
                self.assertEqual(len(ov_blks), 1, [b.name for b in res.blocks])
                ov_b = ov_blks[0]
                ov_qc = ov_b.metrics["qc_per_seq"]
                self.assertEqual((ov_qc[qry.id]["seq_start"], ov_qc[qry.id]["seq_end"]), (82, 82))
                self.assertEqual(ov_b.aligned_seqs[qry.id].replace("-", ""), "")
                self.assertEqual(ov_b.aligned_seqs[ref.id].replace("-", ""), ref.seq[64:80])

                # 3) A 0-ref-len NON_CODING spacer block must carry qry_trunc's 20-nt spacer (62, 82)
                sp_blks = [
                    b
                    for b in res.blocks
                    if b.block_type == "NON_CODING"
                    and b.ref_start == b.ref_end
                    and "_sep_int_" in b.name
                ]
                self.assertEqual(len(sp_blks), 1, [b.name for b in res.blocks])
                self.assertEqual(sp_blks[0].aligned_seqs[qry.id].replace("-", ""), qry.seq[62:82])
                self.assertEqual(sp_blks[0].aligned_seqs[ref.id].replace("-", ""), "")

                # 4) Full validator check passes!
                with tempfile.TemporaryDirectory() as tmpd:
                    td = Path(tmpd)
                    outputs = write_alignment_outputs(
                        res,
                        recs,
                        td / "aln",
                        qc_tsv=td / "qc.tsv",
                        blocks_tsv=td / "blocks.tsv",
                        manifest=td / "manifest.json",
                    )
                    val = validate_alignment(
                        outputs["gbk"],
                        blocks_tsv_path=outputs["blocks_tsv"],
                        qc_tsv_path=outputs["qc_tsv"],
                        manifest_path=outputs["manifest"],
                    )
                    self.assertTrue(val["passed"], val)

    def test_overlap_mode_nucleotide_preserves_direct_noncoding_routing(self):
        recs = self._build_overlap_vs_truncated_records()
        ref, qry = recs
        part = GenomePartitioner(recs, reference=ref, overlap_mode="nucleotide")
        blocks = part.build_blocks()
        ov_nc_blks = [b for b in blocks if b.metadata.get("overlapping_genes")]
        self.assertEqual(len(ov_nc_blks), 1)
        self.assertEqual(ov_nc_blks[0].block_type, "NON_CODING")
        self.assertEqual(ov_nc_blks[0].seq_coords[qry.id], (62, 82))


class TestR04ValidatorHardening(unittest.TestCase):
    def test_explicit_empty_case4_meta_and_legacy_isolated_col_guard(self):
        # Construct an alignment with 2 intact sequences ("ATG---CCC") and 1 DEGRADED record ("ATGA--CCC")
        # in a 9-col CDS body (mod 3 == 0), so `cand_c4_cols = [3]` IS triggered in heuristic fallback.
        # With _has_case4_meta=True and case4_insertion_cols="", heuristic MUST NOT remove col 3
        # (keeping coding_width = 9, mod 3 -> passed=True).
        # With legacy 15-col blocks.tsv (NO case4_insertion_cols column -> _has_case4_meta=False),
        # heuristic MUST NOT invent an isolated 1-col Case-4 error on a non-shifted mod-3 body (coding_width = 9 -> passed=True).
        with tempfile.TemporaryDirectory() as tmpd:
            td = Path(tmpd)
            aln_fa = td / "aln.fasta"
            aln_fa.write_text(
                ">ref\nATG---CCC\n>q1\nATG---CCC\n>qdeg\nATGA--CCC\n",
                encoding="utf-8",
            )
            gff = td / "ann.gff3"
            gff.write_text(
                "##gff-version 3\n"
                "ref\tSmartAlign\tCDS\t1\t9\t.\t+\t0\tID=c1;gene=Nef\n"
                "q1\tSmartAlign\tCDS\t1\t9\t.\t+\t0\tID=c2;gene=Nef\n",
                encoding="utf-8",
            )
            qc = td / "qc.tsv"
            qc.write_text(
                "record_id\tblock_name\tgene_name\tref_start\tref_end\tclassification\tboundary_source\n"
                "ref\tCDS_Nef_0_9\tNef\t0\t6\tINTACT\tREFERENCE\n"
                "q1\tCDS_Nef_0_9\tNef\t0\t6\tINTACT\tOWN_CDS\n"
                "qdeg\tCDS_Nef_0_9\tNef\t0\t6\tDEGRADED\tLIFTOVER\n",
                encoding="utf-8",
            )

            # A) 16-col blocks.tsv with explicit empty case4_insertion_cols = ""
            bt_explicit = td / "blocks_explicit.tsv"
            bt_explicit.write_text(
                "block_name\tblock_type\tstrand\taln_start\taln_end\tprefix_cols\tsuffix_cols\tcase4_insertion_cols\tpriority_gene\tcodon_fallback\n"
                "CDS_Nef_0_9\tCDS\t1\t0\t9\t0\t0\t\tNef\t\n",
                encoding="utf-8",
            )
            val_exp = validate_alignment(
                aln_fa, gff_path=gff, blocks_tsv_path=bt_explicit, qc_tsv_path=qc
            )
            self.assertTrue(val_exp["passed"], val_exp)
            self.assertTrue(val_exp["per_block"][0]["coding_width_ok"])
            self.assertEqual(val_exp["per_block"][0]["consistent_cols"], 6)

            # B) Legacy blocks.tsv WITHOUT case4_insertion_cols column (_has_case4_meta=False):
            # uncompensated 1-nt Case-4 base fails as coding_width=8, while a clean 3-nt Case-4 codon passes.
            bt_legacy = td / "blocks_legacy.tsv"
            bt_legacy.write_text(
                "block_name\tblock_type\tstrand\taln_start\taln_end\tprefix_cols\tsuffix_cols\tpriority_gene\tcodon_fallback\n"
                "CDS_Nef_0_9\tCDS\t1\t0\t9\t0\t0\tNef\t\n",
                encoding="utf-8",
            )
            val_leg_uncomp = validate_alignment(
                aln_fa, gff_path=gff, blocks_tsv_path=bt_legacy, qc_tsv_path=qc
            )
            self.assertFalse(val_leg_uncomp["passed"], val_leg_uncomp)

            aln_fa_c4_3 = td / "aln_c4_3.fasta"
            aln_fa_c4_3.write_text(
                ">ref\nATG---CCC\n>q1\nATG---CCC\n>qdeg\nATGAAACCC\n",
                encoding="utf-8",
            )
            val_leg = validate_alignment(
                aln_fa_c4_3, gff_path=gff, blocks_tsv_path=bt_legacy, qc_tsv_path=qc
            )
            self.assertTrue(val_leg["passed"], val_leg)
            self.assertTrue(val_leg["per_block"][0]["coding_width_ok"])
            self.assertEqual(val_leg["per_block"][0]["consistent_cols"], 6)

            # C) Manifest JSON with explicit empty "case4_insertion_cols": []
            man = td / "manifest.json"
            man.write_text(
                json.dumps(
                    {
                        "reference_id": "ref",
                        "blocks": [
                            {
                                "block_name": "CDS_Nef_0_9",
                                "block_type": "CDS",
                                "strand": 1,
                                "aln_start": 0,
                                "aln_end": 9,
                                "prefix_cols": 0,
                                "suffix_cols": 0,
                                "case4_insertion_cols": [],
                                "priority_gene": "Nef",
                                "codon_fallback": "",
                            }
                        ],
                    }
                ),
                encoding="utf-8",
            )
            val_man = validate_alignment(
                aln_fa, gff_path=gff, manifest_path=man, qc_tsv_path=qc
            )
            self.assertTrue(val_man["passed"], val_man)
            self.assertTrue(val_man["per_block"][0]["coding_width_ok"])
            self.assertEqual(val_man["per_block"][0]["consistent_cols"], 6)

    def test_same_strand_only_no_opposite_strand_cds_fallback(self):
        # Record q_opp has ONLY a -1 strand CDS overlapping a +1 strand CDS block.
        # Validator MUST NOT match q_opp's -1 strand CDS and pollute colpos!
        seq_len = 30
        s_ref = _make_orf_nt(501, 10, with_start=True, with_stop=True)
        # Put an out-of-frame opposite-strand feature on q_opp (e.g. phase shifted)
        f_plus = FeatureSpan("CDS", 0, seq_len, strand=1, qualifiers={"gene": ["G1"]})
        f_minus = FeatureSpan("CDS", 1, seq_len, strand=-1, qualifiers={"gene": ["G_opp"]})
        m_plus, ps_plus = _raw_codon_pos_maps(f_plus, s_ref)
        m_minus, ps_minus = _raw_codon_pos_maps(f_minus, s_ref)
        audit = _audit_coding_block(
            {
                "block_name": "CDS_G1_0_30",
                "block_type": "CDS",
                "strand": 1,
                "aln_start": 0,
                "aln_end": seq_len,
                "prefix_cols": 0,
                "suffix_cols": 0,
                "case4_insertion_cols": [],
                "priority_gene": "G1",
                "_has_case4_meta": True,
            },
            aln_seqs={"ref": s_ref, "q_opp": s_ref},
            cds_maps_by_id={
                "ref": [(f_plus, m_plus, ps_plus)],
                "q_opp": [(f_minus, m_minus, ps_minus)],
            },
            qc_by_bname={},
            qc_by_ref_span={},
            aln_len=seq_len,
            manifest_ref_id="ref",
        )
        self.assertIsNotNone(audit)
        self.assertEqual(audit["consistency_pct"], 100.0)
        self.assertEqual(audit["discordant"], {})

    def test_unanchored_cds_skips_alternative_frame_splice_isoform(self):
        # 120-nt +1 strand CDS_Nef block: ref has Nef [0..120).
        # Query q_iso has boundary_source=LIFTOVER and carries NO Nef, only a tiny 18-nt
        # same-strand splice isoform exon "Tat" overlapping [0..18) in frame +1 (pos shifted by 1!).
        # Validator must skip auditing Tat as Nef on q_iso (both with qc.tsv and without qc.tsv),
        # while catching a true OWN_CDS frameshift mutation!
        s_ref = _make_orf_nt(601, 40, with_start=True, with_stop=True)
        with tempfile.TemporaryDirectory() as tmpd:
            td = Path(tmpd)
            aln_fa = td / "aln.fasta"
            aln_fa.write_text(f">ref\n{s_ref}\n>q_iso\n{s_ref}\n", encoding="utf-8")
            gff = td / "ann.gff3"
            gff.write_text(
                "##gff-version 3\n"
                "ref\tSmartAlign\tCDS\t1\t120\t.\t+\t0\tID=c_nef;gene=Nef\n"
                "q_iso\tSmartAlign\tCDS\t2\t19\t.\t+\t0\tID=c_tat;gene=Tat\n",
                encoding="utf-8",
            )
            bt = td / "blocks.tsv"
            bt.write_text(
                "block_name\tblock_type\tstrand\taln_start\taln_end\tprefix_cols\tsuffix_cols\tcase4_insertion_cols\tpriority_gene\tcodon_fallback\n"
                "CDS_Nef_0_120\tCDS\t1\t0\t120\t0\t0\t\tNef\t\n",
                encoding="utf-8",
            )
            qc_lo = td / "qc_lo.tsv"
            qc_lo.write_text(
                "record_id\tblock_name\tgene_name\tref_start\tref_end\tclassification\tboundary_source\n"
                "ref\tCDS_Nef_0_120\tNef\t0\t120\tINTACT\tREFERENCE\n"
                "q_iso\tCDS_Nef_0_120\t\t0\t120\tINTACT\tLIFTOVER\n",
                encoding="utf-8",
            )
            val_with_qc = validate_alignment(
                aln_fa, gff_path=gff, blocks_tsv_path=bt, qc_tsv_path=qc_lo
            )
            self.assertTrue(val_with_qc["passed"], val_with_qc)

            val_no_qc = validate_alignment(aln_fa, gff_path=gff, blocks_tsv_path=bt)
            self.assertTrue(val_no_qc["passed"], val_no_qc)

            # Negative control: if q_iso WAS OWN_CDS-anchored in qc.tsv, the frame mismatch IS flagged!
            qc_own = td / "qc_own.tsv"
            qc_own.write_text(
                "record_id\tblock_name\tgene_name\tref_start\tref_end\tclassification\tboundary_source\n"
                "ref\tCDS_Nef_0_120\tNef\t0\t120\tINTACT\tREFERENCE\n"
                "q_iso\tCDS_Nef_0_120\tTat\t0\t120\tINTACT\tOWN_CDS\n",
                encoding="utf-8",
            )
            val_own = validate_alignment(
                aln_fa, gff_path=gff, blocks_tsv_path=bt, qc_tsv_path=qc_own
            )
            self.assertFalse(val_own["passed"])


class TestR07EliminateFalseNonCollinear(unittest.TestCase):
    def test_collapsed_unmatched_block_never_fires_anchor_outside_resolved_span(self):
        ref_seq = _make_noncoding_nt(701, 200)
        q_seq = ref_seq[:80] + ref_seq[140:]  # middle [80..140) deleted
        rec_q = ViralRecord(id="q_del", seq=q_seq, features=[])
        blk = GenomeBlock(
            name="OVERLAP_33K_22K_80_140",
            block_type="CDS_OVERLAP",
            ref_start=80,
            ref_end=140,
            strand=1,
            metadata={"gene": "33K", "overlapping_genes": ["33K", "22K"], "priority_gene": "33K"},
        )
        # Even if an unverified candidate anchor span were passed alongside own_matched=False,
        # _detect_non_collinear_for_block must ignore it and return False!
        is_nc, reason = _detect_non_collinear_for_block(
            rec=rec_q,
            block=blk,
            qs=80,
            qe=80,
            own_matched=False,
            is_split_gene=False,
            lacks_pri_union=False,
            tier_label="ABSENT_COLLAPSED",
            lo_ident=0.0,
            ref_blk_seq=ref_seq[80:140],
            own_anchor_span=(10, 70),
            mafft_bin="mafft",
        )
        self.assertFalse(is_nc, reason)

    def test_overrun_flank_within_ref_len_plus_150_not_flagged_as_displaced(self):
        # Reference block [200..260) (ref_len_b = 60).
        # Query collapses blk at (200, 200), while a duplicated/overrun copy of ref_blk_seq sits 120 nt
        # upstream at [80..140) inside flank_buf = 60 + 150 = 210 nt -> must NOT falsely fire!
        blk_seq = _make_noncoding_nt(702, 60)
        flank_l = _make_noncoding_nt(703, 80) + blk_seq + _make_noncoding_nt(704, 60)  # len 200, blk_seq at 80..140
        flank_r = _make_noncoding_nt(705, 80)
        rec_q = ViralRecord(id="q_ov", seq=flank_l + flank_r, features=[])
        blk = GenomeBlock(
            name="OVERLAP_33K_22K_200_260",
            block_type="CDS_OVERLAP",
            ref_start=200,
            ref_end=260,
            strand=1,
            metadata={"gene": "33K"},
        )
        is_nc, reason = _detect_non_collinear_for_block(
            rec=rec_q,
            block=blk,
            qs=200,
            qe=200,
            own_matched=False,
            is_split_gene=False,
            lacks_pri_union=False,
            tier_label="ABSENT_COLLAPSED",
            lo_ident=0.0,
            ref_blk_seq=blk_seq,
            own_anchor_span=None,
            mafft_bin="mafft",
        )
        self.assertFalse(is_nc, reason)

    def test_misannotated_opposite_strand_gene_without_rc_homology_not_flagged(self):
        # Reference CDS "pTP" on -1 strand; query record carries an unrelated +1 strand CDS
        # mislabeled gene="pTP" without reverse-complement sequence homology.
        ref_seq = _make_orf_nt(710, 40, with_start=True, with_stop=True)  # 120 nt
        unrelated_q = _make_orf_nt(711, 40, with_start=True, with_stop=True)
        rec_q = ViralRecord(
            id="q_mislabeled",
            seq=unrelated_q,
            features=[FeatureSpan("CDS", 0, 120, strand=1, qualifiers={"gene": ["pTP"]})],
        )
        blk = GenomeBlock(
            name="CDS_pTP_0_120",
            block_type="CDS",
            ref_start=0,
            ref_end=120,
            strand=-1,
            metadata={"gene": "pTP"},
        )
        is_nc, reason = _detect_non_collinear_for_block(
            rec=rec_q,
            block=blk,
            qs=0,
            qe=120,
            own_matched=False,
            is_split_gene=False,
            lacks_pri_union=False,
            tier_label="LIFTOVER",
            lo_ident=15.0,
            ref_blk_seq=ref_seq,
            own_anchor_span=None,
            mafft_bin="mafft",
        )
        self.assertFalse(is_nc, reason)

    def test_true_inversion_and_true_translocation_positive_controls(self):
        # 1) True opposite-strand inversion WITH RC homology -> MUST still fire opposite_strand_cds_match!
        ref_seq = _make_orf_nt(720, 40, with_start=True, with_stop=True)
        rc_seq = _reverse_complement(ref_seq)
        rec_inv = ViralRecord(
            id="q_true_inv",
            seq=rc_seq,
            features=[FeatureSpan("CDS", 0, 120, strand=-1, qualifiers={"gene": ["InvGene"]})],
        )
        blk_inv = GenomeBlock(
            name="CDS_InvGene_0_120",
            block_type="CDS",
            ref_start=0,
            ref_end=120,
            strand=1,
            metadata={"gene": "InvGene"},
        )
        is_nc_inv, reason_inv = _detect_non_collinear_for_block(
            rec=rec_inv,
            block=blk_inv,
            qs=0,
            qe=120,
            own_matched=False,
            is_split_gene=False,
            lacks_pri_union=False,
            tier_label="LIFTOVER",
            lo_ident=20.0,
            ref_blk_seq=ref_seq,
            own_anchor_span=None,
            mafft_bin="mafft",
        )
        self.assertTrue(is_nc_inv, reason_inv)
        self.assertIn(
            reason_inv,
            ("opposite_strand_cds_match", "opposite_strand_homology", "partial_gene_inversion"),
        )
        # Collapsed span (qs==qe) with true inverted CDS elsewhere still fires opposite_strand_cds_match:
        is_nc_inv_col, reason_inv_col = _detect_non_collinear_for_block(
            rec=rec_inv,
            block=blk_inv,
            qs=0,
            qe=0,
            own_matched=False,
            is_split_gene=False,
            lacks_pri_union=False,
            tier_label="ABSENT_COLLAPSED",
            lo_ident=0.0,
            ref_blk_seq=ref_seq,
            own_anchor_span=None,
            mafft_bin="mafft",
        )
        self.assertTrue(is_nc_inv_col, reason_inv_col)
        self.assertEqual(reason_inv_col, "opposite_strand_cds_match")

        # 2) True short-genome translocation across an intact intervening coding block -> MUST still fire!
        gene_a = _make_orf_nt(730, 50, with_start=True, with_stop=True)  # 150 nt
        gene_b = _make_orf_nt(731, 40, with_start=True, with_stop=True)  # 120 nt
        gene_c = _make_orf_nt(732, 40, with_start=True, with_stop=True)  # 120 nt
        sp1 = _make_noncoding_nt(733, 30)
        sp2 = _make_noncoding_nt(734, 30)
        ref_tr = ViralRecord(
            id="ref_tr",
            seq=gene_a + sp1 + gene_b + sp2 + gene_c,
            features=[
                FeatureSpan("CDS", 0, 150, strand=1, qualifiers={"gene": ["GeneA"]}),
                FeatureSpan("CDS", 180, 300, strand=1, qualifiers={"gene": ["GeneB"]}),
                FeatureSpan("CDS", 330, 450, strand=1, qualifiers={"gene": ["GeneC"]}),
            ],
        )
        # Translocated query: GeneA .. sp1 .. GeneC .. sp2 .. GeneB (unannotated!)
        qry_tr = ViralRecord(
            id="qry_tr",
            seq=gene_a + sp1 + gene_c + sp2 + gene_b,
            features=[],
        )
        part = GenomePartitioner([ref_tr, qry_tr], reference=ref_tr)
        blocks = part.build_blocks()
        self.assertTrue(
            any(
                b.metadata.get("boundary_info", {}).get("qry_tr", {}).get("non_collinear")
                for b in blocks
            )
        )


if __name__ == "__main__":
    unittest.main()
