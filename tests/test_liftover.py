"""
Unit tests for liftover and coordinate mapping.
"""
import os
import stat
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from smart_align import align_genomes
from smart_align.liftover import LiftoverError, PairwiseLiftover, liftover_features
from smart_align.models import FeatureSpan, ViralRecord


class TestLiftover(unittest.TestCase):
    def test_identical_sequence_liftover(self):
        seq = "ATGGCCAATTGACGT"
        lo = PairwiseLiftover(seq, seq)
        self.assertEqual(lo.map_ref_position(0), 0)
        self.assertEqual(lo.map_ref_position(6), 6)
        self.assertEqual(lo.map_ref_span(3, 9), (3, 9))

    def test_liftover_with_insertion_deletion(self):
        # Ref:   atggccaa---ttga
        # Query: atggccgggaattga
        ref = "ATGGCCAATTGA"
        query = "ATGGCCGGGAATTGA"
        lo = PairwiseLiftover(ref, query)
        # Ref 0..6 (ATGGCC) maps to Query 0..6 (atggcc)
        self.assertEqual(lo.map_ref_span(0, 6), (0, 6))
        # Ref 8..12 (TTGA) maps to Query 11..15 (ttga) after insertion
        self.assertEqual(lo.map_ref_span(8, 12), (11, 15))

    def test_liftover_features(self):
        ref_feat = FeatureSpan(
            feature_type="CDS",
            start=0,
            end=6,
            strand=1,
            qualifiers={"gene": ["test_gene"]},
        )
        ref = ViralRecord(id="ref", seq="ATGGCCAATTGA", features=[ref_feat])
        query = ViralRecord(id="query", seq="ATGGCCGGGAATTGA")

        lifted = liftover_features(ref, query)
        self.assertEqual(len(lifted), 1)
        self.assertEqual(lifted[0].gene_name, "test_gene")
        self.assertEqual(lifted[0].start, 0)
        self.assertEqual(lifted[0].end, 6)

    def test_liftover_raises_on_mafft_failure_or_missing_binary(self):
        lo_missing = PairwiseLiftover("ATGGCCAATTGA", "ATGGCCGGGAATTGA", mafft_bin="/nonexistent/mafft_xyz")
        with self.assertRaises(LiftoverError) as ctx_missing:
            lo_missing._align()
        self.assertTrue(ctx_missing.exception.is_missing_binary)

        with tempfile.TemporaryDirectory() as tmpdir:
            bad_mafft = Path(tmpdir) / "bad_mafft.sh"
            bad_mafft.write_text("#!/bin/sh\necho 'BOOM_STDERR' >&2\nexit 3\n", encoding="utf-8")
            os.chmod(bad_mafft, os.stat(bad_mafft).st_mode | stat.S_IEXEC)

            lo_fail = PairwiseLiftover("ATGGCCAATTGA", "ATGGCCGGGAATTGA", mafft_bin=str(bad_mafft))
            with self.assertRaises(LiftoverError) as ctx_fail:
                lo_fail._align()
            self.assertFalse(ctx_fail.exception.is_missing_binary)
            self.assertIn("BOOM_STDERR", str(ctx_fail.exception))

    def test_skip_failed_liftover_preserves_lossless_invariant_and_reports_skipped(self):
        ref = ViralRecord(
            id="ref",
            seq="TTTATGGCCAAATGA",
            features=[FeatureSpan("CDS", 3, 15, qualifiers={"gene": ["G1"]})],
        )
        good_q = ViralRecord(id="good", seq="TTTATGGCTAAATGA")
        bad_q = ViralRecord(id="bad_seq", seq="TTTATGGGCAAATGA")

        # Missing binary must STILL fail even when skip_failed_liftover=True
        with self.assertRaises(LiftoverError):
            align_genomes(
                [ref, good_q],
                reference=ref,
                mafft_bin="/nonexistent/mafft_xyz",
                skip_failed_liftover=True,
            )

        orig_align = PairwiseLiftover._align

        def flaky_align(self_lo):
            if self_lo.query_seq == bad_q.seq:
                raise LiftoverError("simulated query failure", stderr="simulated query stderr")
            return orig_align(self_lo)

        with patch.object(PairwiseLiftover, "_align", flaky_align):
            with self.assertWarns(UserWarning) as cm:
                res = align_genomes(
                    [ref, good_q, bad_q],
                    reference=ref,
                    skip_failed_liftover=True,
                )

        self.assertIn("bad_seq", str(cm.warning))
        self.assertEqual([r.id for r in res.records], ["ref", "good"])
        self.assertEqual(res.records[0].seq.replace("-", ""), ref.seq)
        self.assertEqual(res.records[1].seq.replace("-", ""), good_q.seq)
        skipped = res.summary_report.get("skipped_records", [])
        self.assertEqual(len(skipped), 1)
        self.assertEqual(skipped[0]["id"], "bad_seq")


if __name__ == "__main__":
    unittest.main()
