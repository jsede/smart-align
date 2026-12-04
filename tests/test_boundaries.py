"""
Unit and regression tests for M2 3-Tier Boundary Anchoring (C1, R1) and --refine-boundaries.
"""
import io
import os
import stat
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import patch

from smart_align import align_genomes
from smart_align.cli import main as cli_main
from smart_align.liftover import PairwiseLiftover, parse_miniprot_gff3, run_miniprot_boundary_transfer
from smart_align.models import ExternalToolError, FeatureSpan, ViralRecord
from smart_align.partitioner import GenomePartitioner


class TestThreeTierBoundaries(unittest.TestCase):
    def test_tier1_own_cds_mismatched_gene_names_and_liftover_drift(self):
        # Reference has CDS "S" (21..60); query has orthologous CDS "spike glycoprotein CDS"
        # shifted by an insertion/deletion in 5' UTR + simulated liftover drift.
        cds_ref = "ATGGCTAAATTTGGGCCCAAATTTGGGCCCAAATAA"  # 36 nt (12 codons)
        ref = ViralRecord(
            id="ref",
            seq="AAAAAAAATTTTTTTTCCCCC" + cds_ref + "GGGGGGGGGG",
            features=[FeatureSpan("CDS", 21, 57, qualifiers={"gene": ["S"]})],
        )
        # Query has 9-nt UTR deletion and 6-nt C-terminal extension before its own stop
        cds_qry_ext = "ATGGCCAAATTCGGGCCGAAATTCGGGCCGAAAGGGAAATGA"  # 42 nt
        qry = ViralRecord(
            id="qry",
            seq="AAAAAATTTTCC" + cds_qry_ext + "GGGGGGGGGG",
            features=[FeatureSpan("CDS", 12, 54, qualifiers={"product": ["spike glycoprotein CDS"]})],
        )

        # Simulate liftover drifting 5' by +11 nt and 3' by +4 nt relative to own CDS
        orig_map_pos = PairwiseLiftover.map_ref_position
        orig_map_span = PairwiseLiftover.map_ref_span

        def drifting_map_pos(self_lo, ref_pos):
            pos = orig_map_pos(self_lo, ref_pos)
            if self_lo.query_seq == qry.seq:
                if ref_pos == 21:
                    return 23  # +11 nt drift from own start 12
                if ref_pos == 57:
                    return 58  # +4 nt drift past own stop 54
            return pos

        def drifting_map_span(self_lo, rs, re_):
            if self_lo.query_seq == qry.seq and (rs, re_) == (21, 57):
                return 14, 56  # still overlaps qry (12, 54) >= 50%
            return orig_map_span(self_lo, rs, re_)

        with patch.object(PairwiseLiftover, "map_ref_position", drifting_map_pos), patch.object(
            PairwiseLiftover, "map_ref_span", drifting_map_span
        ):
            res = align_genomes([ref, qry], reference=ref, threads=1)

        qc_qry = next(r for r in res.qc_records if r["record_id"] == "qry" and r["block_type"] == "CDS")
        self.assertEqual(qc_qry["boundary_source"], "OWN_CDS")
        self.assertEqual(qc_qry["seq_start"], 12)
        self.assertEqual(qc_qry["seq_end"], 54)
        self.assertEqual(qc_qry["boundary_delta_5p"], 0)
        self.assertEqual(qc_qry["boundary_delta_3p"], 0)
        self.assertEqual(qc_qry["liftover_delta_5p"], 11)
        self.assertEqual(qc_qry["liftover_delta_3p"], 4)
        self.assertEqual(qc_qry["classification"], "INTACT")
        self.assertEqual(qc_qry["frameshift_count"], 0)
        self.assertEqual(res.records[1].seq.replace("-", ""), qry.seq)

    def test_tier1_overlap_to_gap_inversion_joined_cds_and_absent_collapse(self):
        # Reference: GeneA (10..40, frame 0) overlaps GeneB (35..65, frame 2),
        # plus an accessory GeneX (75..120) between GeneB and GeneC (130..160).
        # Query: GeneA (10..40) and GeneB (45..75) have a 5-bp intergenic spacer (overlap-to-gap inversion!),
        # and GeneX is ABSENT (only 6 bp spacer between GeneB 75 and GeneC 81).
        gA = "ATG" + "GCC" * 8 + "TAA"          # 30 nt
        gB_ov = "ATGGCT" + "AAA" * 7 + "TGA"   # 30 nt
        gX = "ATG" + "TTT" * 13 + "TAG"        # 45 nt
        gC = "ATG" + "GGG" * 8 + "TAA"         # 30 nt

        # Construct ref with 5-bp overlap between gA (10..40) and gB (35..65)
        ref_seq = ("A" * 10) + gA[:25] + "ATGAT" + gB_ov[5:] + ("C" * 10) + gX + ("G" * 10) + gC + ("T" * 10)
        # Note: ref len = 10 + 25 + 5 + 25 + 10 + 45 + 10 + 30 + 10 = 170
        ref_feats = [
            FeatureSpan("CDS", 10, 40, qualifiers={"gene": ["GeneA"]}),
            FeatureSpan("CDS", 35, 65, qualifiers={"gene": ["GeneB"]}),
            FeatureSpan("CDS", 75, 120, qualifiers={"gene": ["GeneX"]}),
            FeatureSpan("CDS", 130, 160, qualifiers={"gene": ["GeneC"]}),
        ]
        ref = ViralRecord("ref", seq=ref_seq, features=ref_feats)

        # Query has 5-bp gap between GeneA (10..40) and GeneB (45..75), and NO GeneX (6 bp spacer 75..81 -> GeneC 81..111)
        qry_seq = ("A" * 10) + gA + "TCACT" + gB_ov + "CCCCCC" + gC + ("T" * 10)
        qry_feats = [
            FeatureSpan("CDS", 10, 40, qualifiers={"gene": ["GeneA"]}),
            FeatureSpan("CDS", 45, 75, qualifiers={"gene": ["GeneB"]}),
            FeatureSpan("CDS", 81, 111, qualifiers={"gene": ["GeneC"]}),
        ]
        qry = ViralRecord("qry", seq=qry_seq, features=qry_feats)

        p = GenomePartitioner([ref, qry], reference=ref, overlap_mode="nucleotide", threads=1)
        blocks = p.build_blocks()

        # Verify strict monotonicity & 100% lossless slicing
        prev_end = 0
        rebuilt = []
        for b in blocks:
            qs, qe = b.seq_coords["qry"]
            self.assertEqual(qs, prev_end)
            self.assertGreaterEqual(qe, qs)
            prev_end = qe
            rebuilt.append(b.sequences["qry"])
        self.assertEqual(prev_end, len(qry.seq))
        self.assertEqual("".join(rebuilt), qry.seq)

        # GeneA ends cleanly at 40, OVERLAP holds 40..45 spacer, GeneB starts cleanly at 45 with seq_frames=0!
        blk_a = next(b for b in blocks if "GeneA" in b.name and b.block_type == "CDS")
        blk_ov = next(b for b in blocks if "OVERLAP" in b.name)
        blk_b = next(b for b in blocks if "GeneB" in b.name and b.block_type == "CDS")
        blk_x = next(b for b in blocks if "GeneX" in b.name and b.block_type == "CDS")

        self.assertEqual(blk_a.seq_coords["qry"], (10, 40))
        self.assertEqual(blk_ov.seq_coords["qry"], (40, 45))
        self.assertEqual(blk_b.seq_coords["qry"], (45, 75))
        self.assertEqual(blk_b.seq_frames["qry"], 0)
        # GeneX collapsed cleanly to 0 nt in qry
        self.assertEqual(blk_x.sequences["qry"], "")

        res = align_genomes([ref, qry], reference=ref, overlap_mode="nucleotide", threads=1)
        qc_b = next(r for r in res.qc_records if r["record_id"] == "qry" and "GeneB" in r["block_name"])
        qc_x = next(r for r in res.qc_records if r["record_id"] == "qry" and "GeneX" in r["block_name"])
        self.assertEqual(qc_b["classification"], "INTACT")
        self.assertEqual(qc_x["classification"], "ABSENT")
        self.assertEqual(res.records[1].seq.replace("-", ""), qry.seq)

    def test_tier1_joined_spliced_cds_matching(self):
        ex1 = "ATGGCCAAAG"       # 10 nt (phase 0 -> leaves 1 nt -> ex2 phase 2)
        ex2 = "GGCTAAATTTAAAT"   # 14 nt -> total 24 nt (8 codons)
        ref_seq = ("A" * 10) + ex1 + ("C" * 10) + ex2 + ("T" * 10)
        qry_seq = ("A" * 15) + ex1 + ("C" * 12) + ex2 + ("T" * 10)
        ref_f = FeatureSpan("CDS", 10, 44, phase=0, sub_locations=[(10, 20), (30, 44)], qualifiers={"gene": ["Splice"]})
        qry_f = FeatureSpan("CDS", 15, 51, phase=0, sub_locations=[(15, 25), (37, 51)], qualifiers={"product": ["Spliced ORF"]})
        ref = ViralRecord("ref", seq=ref_seq, features=[ref_f])
        qry = ViralRecord("qry", seq=qry_seq, features=[qry_f])

        res = align_genomes([ref, qry], reference=ref, threads=1)
        p1_qc = next(r for r in res.qc_records if r["record_id"] == "qry" and "part1" in r["block_name"])
        p2_qc = next(r for r in res.qc_records if r["record_id"] == "qry" and "part2" in r["block_name"])
        self.assertEqual(p1_qc["boundary_source"], "OWN_CDS")
        self.assertEqual(p2_qc["boundary_source"], "OWN_CDS")
        self.assertEqual((p1_qc["seq_start"], p1_qc["seq_end"]), (15, 25))
        self.assertEqual((p2_qc["seq_start"], p2_qc["seq_end"]), (37, 51))
        self.assertEqual(res.records[1].seq.replace("-", ""), qry.seq)

    def test_tier2_miniprot_mock_auto_fallback_and_missing_fail_fast(self):
        cds = "ATGGCCAAATTTGGGCCCAAATTTGGGAAATGA"  # 33 nt
        ref = ViralRecord("ref", seq="AAAAATTTTT" + cds + "CCCCC", features=[FeatureSpan("CDS", 10, 43, qualifiers={"gene": ["G1"]})])
        qry = ViralRecord("qry", seq="AAAAATTTTT" + cds + "CCCCC")  # unannotated!

        # 1. Explicit miniprot missing raises ExternalToolError(is_missing_binary=True) & CLI returns 1
        with self.assertRaises(ExternalToolError) as ctx_mp:
            align_genomes([ref, qry], reference=ref, boundary_engine="miniprot", miniprot_bin="/nonexistent/miniprot_xyz")
        self.assertTrue(ctx_mp.exception.is_missing_binary)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fa = tmp / "in.fasta"
            gff = tmp / "in.gff3"
            fa.write_text(f">ref\n{ref.seq}\n>qry\n{qry.seq}\n", encoding="utf-8")
            gff.write_text("##gff-version 3\nref\tsrc\tCDS\t11\t43\t.\t+\t0\tID=c1;gene=G1\n", encoding="utf-8")
            stderr_buf = io.StringIO()
            with redirect_stderr(stderr_buf):
                rc = cli_main([
                    str(fa), "--gff", str(gff), "-o", str(tmp / "out_fail"),
                    "--boundary-engine", "miniprot", "--miniprot-path", "/nonexistent/miniprot_xyz",
                ])
            self.assertEqual(rc, 1)
            self.assertIn("Error:", stderr_buf.getvalue())

            # 2. --boundary-engine auto silently falls back when miniprot absent
            with patch("smart_align.liftover.resolve_executable", return_value=None):
                res_auto = align_genomes([ref, qry], reference=ref, boundary_engine="auto", threads=1)
                self.assertEqual(res_auto.records[1].seq.replace("-", ""), qry.seq)

            # 3. Mock miniprot executable (--gff-only) transfers Tier 2 boundaries
            fake_mp = tmp / "fake_miniprot.sh"
            fake_mp.write_text(
                "#!/bin/sh\n"
                "cat <<'EOF'\n"
                "##gff-version 3\n"
                "qry\tminiprot\tmRNA\t11\t43\t180\t+\t.\tID=MP0001;Rank=1;Identity=1.0000;Target=ref_cds_0 1 10\n"
                "qry\tminiprot\tCDS\t11\t43\t180\t+\t0\tParent=MP0001;Rank=1;Identity=1.0000;Target=ref_cds_0 1 10\n"
                "EOF\n",
                encoding="utf-8",
            )
            os.chmod(fake_mp, os.stat(fake_mp).st_mode | stat.S_IEXEC)

            # Direct parser check
            parsed_mp = parse_miniprot_gff3(
                "qry\tminiprot\tmRNA\t11\t43\t180\t+\t.\tID=M1;Rank=1;Identity=0.95;Target=ref_cds_0 1 10\n"
                "qry\tminiprot\tCDS\t11\t43\t180\t+\t0\tParent=M1\n"
            )
            self.assertIn(("qry", "ref_cds_0"), parsed_mp)
            self.assertEqual((parsed_mp[("qry", "ref_cds_0")].start, parsed_mp[("qry", "ref_cds_0")].end), (10, 43))

            res_mp = align_genomes(
                [ref, qry],
                reference=ref,
                boundary_engine="miniprot",
                miniprot_bin=str(fake_mp),
                threads=1,
            )
            qc_mp = next(r for r in res_mp.qc_records if r["record_id"] == "qry")
            self.assertEqual(qc_mp["boundary_source"], "MINIPROT")
            self.assertEqual((qc_mp["seq_start"], qc_mp["seq_end"]), (10, 43))
            self.assertEqual(qc_mp["boundary_delta_5p"], "NA")

    def test_tier3_codon_snapped_liftover_start_and_stop(self):
        # Unannotated query where raw liftover drifts 3 nt upstream of ATG and 6 nt past TGA stop
        cds = "ATGGCTAAATTTGGGCCCAAATTTGGGAAATGA"
        ref = ViralRecord("ref", seq="AAAAATTTTT" + cds + "CCCCCGGGGG", features=[FeatureSpan("CDS", 10, 43, qualifiers={"gene": ["G1"]})])
        qry = ViralRecord("qry", seq="AAAAATTTTT" + cds + "CCCCCGGGGG")

        orig_map_pos = PairwiseLiftover.map_ref_position

        def drifted_lo(self_lo, ref_pos):
            if self_lo.query_seq == qry.seq:
                if ref_pos == 10:
                    return 7   # 3 nt before ATG
                if ref_pos == 43:
                    return 49  # 6 nt past TGA
            return orig_map_pos(self_lo, ref_pos)

        with patch.object(PairwiseLiftover, "map_ref_position", drifted_lo):
            p = GenomePartitioner([ref, qry], reference=ref, boundary_engine="liftover", threads=1)
            blocks = p.build_blocks()
            cds_b = next(b for b in blocks if b.block_type == "CDS")
            self.assertEqual(cds_b.seq_coords["qry"], (10, 43))
            self.assertEqual(cds_b.metadata["boundary_info"]["qry"]["tier"], "CODON_SNAPPED")
            self.assertEqual("".join(b.sequences["qry"] for b in blocks), qry.seq)

    def test_refine_boundaries_pass2_reconciles_overrun_and_underrun(self):
        # Unannotated query whose liftover overshoots stop by 6 nt (when Tier 3 is bypassed or simulated)
        # and another query whose liftover stops 3 nt short of TGA in 3' UTR.
        cds_ref = "ATGGCTAAATTTGGGCCCAAATTTGGGAAATAA"  # 33 nt
        cds_ov = "ATGGCTAAATTTGGGCCCAAATTTGGGAAATGA"   # 33 nt
        ref = ViralRecord("ref", seq="AAAAAA" + cds_ref + "CCCCCC", features=[FeatureSpan("CDS", 6, 39, qualifiers={"gene": ["G1"]})])
        qry_ov = ViralRecord("qry_ov", seq="AAAAAA" + cds_ov + "CCCCCC")

        # Patch _snap_codon_boundaries to leave raw drifted coords so Pass 2 demonstrates real refinement
        orig_map_pos = PairwiseLiftover.map_ref_position
        qry_und = ViralRecord("qry_und", seq="AAAAAA" + "ATGGCCAAATTTGGGCCCAAATTTGGGAAATGA" + "CCCCCC")

        def drifted2(self_lo, ref_pos):
            if self_lo.query_seq == qry_ov.seq and ref_pos == 39:
                return 45  # +6 nt overrun past TGA
            if self_lo.query_seq == qry_und.seq and ref_pos == 39:
                return 36  # 3 nt underrun (stops before TGA at 36..39)
            return orig_map_pos(self_lo, ref_pos)

        with patch.object(PairwiseLiftover, "map_ref_position", drifted2), patch.object(
            GenomePartitioner, "_snap_codon_boundaries", lambda *args, **kwargs: None
        ):
            res = align_genomes([ref, qry_ov, qry_und], reference=ref, refine_boundaries=True, threads=1)

        qc_ov = next(r for r in res.qc_records if r["record_id"] == "qry_ov")
        qc_und = next(r for r in res.qc_records if r["record_id"] == "qry_und")
        self.assertEqual((qc_ov["seq_start"], qc_ov["seq_end"]), (6, 39))
        self.assertIn("REFINED_STOP", qc_ov["boundary_source"])
        self.assertEqual(qc_ov["overrun_trimmed_nt"], 6)
        self.assertEqual((qc_und["seq_start"], qc_und["seq_end"]), (6, 39))
        self.assertIn("REFINED_STOP", qc_und["boundary_source"])
        self.assertEqual(res.records[1].seq.replace("-", ""), qry_ov.seq)
        self.assertEqual(res.records[2].seq.replace("-", ""), qry_und.seq)

    def test_miniprot_passes_gff_and_gff_only_and_ignores_extra_paf_cols(self):
        # 1. parse_miniprot_gff3 skips non-mRNA/CDS lines and slices cols[:9] safely
        mixed = (
            "##gff-version 3\n"
            "qry\tminiprot\tPAF_HIT\t1\t33\t180\t+\t.\tc1\tc2\tc3\tc4\tc5\n"
            "qry\tminiprot\tmRNA\t11\t43\t180\t+\t.\tID=M1;Rank=1;Identity=0.98;Target=ref_cds_0 1 10\textra1\textra2\n"
            "qry\tminiprot\tCDS\t11\t43\t180\t+\t0\tParent=M1\textra_col\n"
        )
        parsed = parse_miniprot_gff3(mixed)
        self.assertIn(("qry", "ref_cds_0"), parsed)
        self.assertEqual((parsed[("qry", "ref_cds_0")].start, parsed[("qry", "ref_cds_0")].end), (10, 43))

        # 2. run_miniprot_boundary_transfer passes both --gff and --gff-only
        cds = "ATGGCCAAATTTGGGCCCAAATTTGGGAAATGA"
        ref = ViralRecord("ref", seq="AAAAATTTTT" + cds + "CCCCC", features=[FeatureSpan("CDS", 10, 43, qualifiers={"gene": ["G1"]})])
        qry = ViralRecord("qry", seq="AAAAATTTTT" + cds + "CCCCC")
        seen_cmds = []

        class _Proc:
            stdout = (
                "qry\tminiprot\tmRNA\t11\t43\t180\t+\t.\tID=M1;Rank=1;Identity=1.0;Target=ref_cds_0 1 10\n"
                "qry\tminiprot\tCDS\t11\t43\t180\t+\t0\tParent=M1\n"
            )
            stderr = ""

        def fake_run(cmd, context=""):
            seen_cmds.append(list(cmd))
            return _Proc()

        with patch("smart_align.liftover.run_external_command", side_effect=fake_run):
            hits = run_miniprot_boundary_transfer(ref, [qry], miniprot_bin="/usr/bin/miniprot", threads=2)
        self.assertIn(("qry", 0), hits)
        self.assertEqual(len(seen_cmds), 1)
        self.assertIn("--gff", seen_cmds[0])
        self.assertIn("--gff-only", seen_cmds[0])

    def test_tier3_upstream_stop_guard_preserves_frameshifted_3p_and_snaps_genuine_truncation(self):
        # 30-codon CDS where a 1-bp deletion at codon 9 shifts codons 9..22 without hitting a stop
        # until a spurious out-of-frame TAA at qe - 21 (inside Tier 3's [-30, 0] snap window).
        # Tier 3 must NOT snap back to the spurious stop, while a genuine in-frame C-terminal
        # truncation (ending 6 nt early at an in-frame TGA) MUST still snap cleanly.
        head_codons = ["ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT"]
        mid_codons = [
            "CAC", "GCC", "GAC", "AAG", "GGC", "CAC", "GAG", "CAG",
            "CGC", "AGC", "ACC", "GTC",
        ]
        tail_codons = ["AAA", "TTC", "CTA", "ACT", "AAG", "GGC", "CAT", "GAA", "CAG", "TAA"]
        ref_cds = "".join(head_codons + mid_codons + tail_codons)
        # Delete 1 nt ('C') at codon 8 ('CAC' -> 'AC'): shifted frame hits TAA at -21 from qe
        fs_cds = "".join(head_codons) + "AC" + "".join(mid_codons[1:] + tail_codons)
        # Genuine C-terminal truncation: replace codon 28 ('GAA') with 'TGA' and keep 6 nt overrun in 3' UTR
        trunc_cds = "".join(head_codons + mid_codons + tail_codons[:7]) + "TGA"

        utr5 = "AAAAACCCCC"
        utr3 = "GGGGGGGGGGTTTTT"
        ref = ViralRecord("ref", seq=utr5 + ref_cds + utr3, features=[FeatureSpan("CDS", len(utr5), len(utr5) + len(ref_cds), qualifiers={"gene": ["G1"]})])
        qry_fs = ViralRecord("qry_fs", seq=utr5 + fs_cds + utr3)
        qry_trunc = ViralRecord("qry_trunc", seq=utr5 + trunc_cds + "CAGCAGTAA" + utr3[9:])

        orig_map_pos = PairwiseLiftover.map_ref_position

        def drifted(self_lo, ref_pos):
            if self_lo.query_seq == qry_trunc.seq and ref_pos == len(utr5) + len(ref_cds):
                # Liftover overshoots trunc_cds TGA by 6 nt
                return len(utr5) + len(trunc_cds) + 6
            return orig_map_pos(self_lo, ref_pos)

        with patch.object(PairwiseLiftover, "map_ref_position", drifted):
            res = align_genomes([ref, qry_fs, qry_trunc], reference=ref, boundary_engine="liftover", threads=1)

        qc_fs = next(r for r in res.qc_records if r["record_id"] == "qry_fs")
        qc_tr = next(r for r in res.qc_records if r["record_id"] == "qry_trunc")
        self.assertEqual(qc_fs["classification"], "FRAMESHIFT_REPAIRED")
        self.assertGreaterEqual(qc_fs["frameshift_count"], 1)
        self.assertEqual((qc_fs["seq_start"], qc_fs["seq_end"]), (len(utr5), len(utr5) + len(fs_cds)))
        self.assertEqual(qc_tr["classification"], "INTACT")
        self.assertEqual((qc_tr["seq_start"], qc_tr["seq_end"]), (len(utr5), len(utr5) + len(trunc_cds)))
        self.assertEqual(res.records[1].seq.replace("-", ""), qry_fs.seq)
        self.assertEqual(res.records[2].seq.replace("-", ""), qry_trunc.seq)

    def test_tier3_downstream_stop_guard_and_late_3p_frameshift_preservation(self):
        codons = [
            "GCT", "GCC", "GCA", "GCG", "GAT", "GAC", "GAA", "GAG", "TTT", "TTC",
            "GGT", "GGC", "CAT", "CAC", "ATT", "ATC", "AAA", "AAG", "CTT", "CTC",
            "AAT", "AAC", "CCT", "CCA", "CAA", "CAG", "CGT", "CGC", "TCT", "TCC",
            "ACT", "ACC", "GTT", "GTC", "TAT", "TAC",
        ]
        # 1. Defect 1: 900-nt CDS with -45 nt 1-bp deletion bordering 3' UTR with TAA at +7 nt
        body = "".join(codons[(i * 7) % len(codons)] for i in range(298))
        utr5 = "ACGT" * 15
        cds = "ATG" + body + "TAA"
        utr3 = "ATGCTAAGCTGACGCTGAC" + "GCAGCC" * 10
        ref = ViralRecord(
            "ref",
            seq=utr5 + cds + utr3,
            features=[FeatureSpan("CDS", len(utr5), len(utr5) + len(cds), 1, qualifiers={"gene": ["G1"]})],
        )
        del_pos = len(utr5) + len(cds) - 45
        qry_del45 = ViralRecord("qry_del45", seq=ref.seq[:del_pos] + ref.seq[del_pos + 1:])
        res_d1 = align_genomes([ref, qry_del45], reference=ref, threads=1)
        qc_d1 = next(r for r in res_d1.qc_records if r["record_id"] == "qry_del45")
        self.assertEqual(qc_d1["classification"], "FRAMESHIFT_REPAIRED")
        self.assertGreaterEqual(qc_d1["frameshift_count"], 1)
        self.assertEqual(qc_d1["boundary_source"], "LIFTOVER")
        self.assertEqual(qc_d1["seq_nt_len"], 899)
        self.assertEqual(res_d1.records[1].seq.replace("-", ""), qry_del45.seq)

        # Genuine 3' underrun (-7 nt short of true stop) must still snap via downstream_stop
        qry_und = ViralRecord("qry_und", seq=utr5 + cds + utr3)
        orig_map_pos = PairwiseLiftover.map_ref_position

        def underrun_lo(self_lo, ref_pos):
            if self_lo.query_seq == qry_und.seq and ref_pos == len(utr5) + len(cds):
                return len(utr5) + len(cds) - 7
            return orig_map_pos(self_lo, ref_pos)

        with patch.object(PairwiseLiftover, "map_ref_position", underrun_lo):
            res_und = align_genomes([ref, qry_und], reference=ref, boundary_engine="liftover", threads=1)
        qc_und = next(r for r in res_und.qc_records if r["record_id"] == "qry_und")
        self.assertEqual(qc_und["classification"], "INTACT")
        self.assertEqual(qc_und["boundary_source"], "CODON_SNAPPED")
        self.assertEqual((qc_und["seq_start"], qc_und["seq_end"]), (len(utr5), len(utr5) + len(cds)))

        # 2. Defect 2: 900-nt CDS with 1-bp insertion at -27 nt creating spurious TAA at -24 nt
        cds2 = "ATG" + "".join(codons[(i * 7) % len(codons)] for i in range(291)) + "AAAGCTGACGTC" + "TGGTACCACTTT" + "TAA"
        ref2 = ViralRecord(
            "ref2",
            seq=utr5 + cds2 + "GCAGCC" * 10,
            features=[FeatureSpan("CDS", len(utr5), len(utr5) + len(cds2), 1, qualifiers={"gene": ["G1"]})],
        )
        ins_p2 = len(utr5) + len(cds2) - 27
        q_stop = ViralRecord("q_stop", seq=ref2.seq[:ins_p2] + "T" + ref2.seq[ins_p2:])
        q_caa = ViralRecord(
            "q_caa",
            seq=ref2.seq[:ins_p2] + "T" + ref2.seq[ins_p2:len(utr5) + len(cds2) - 3] + "CAA" + ref2.seq[len(utr5) + len(cds2):],
        )
        res_d2 = align_genomes([ref2, q_stop, q_caa], reference=ref2, threads=1)
        for rid in ("q_stop", "q_caa"):
            qc = next(r for r in res_d2.qc_records if r["record_id"] == rid)
            self.assertEqual(qc["classification"], "FRAMESHIFT_REPAIRED", f"{rid}: {qc}")
            self.assertGreaterEqual(qc["frameshift_count"], 1)
        self.assertEqual(res_d2.records[1].seq.replace("-", ""), q_stop.seq)
        self.assertEqual(res_d2.records[2].seq.replace("-", ""), q_caa.seq)

    def test_split_gene_detection_ignores_single_spliced_feature(self):
        # A single multi-exon spliced query CDS covering >=80% of a single-exon ref CDS must
        # never be classified as OWN_CDS_SPLIT (Fix D: requires >=2 distinct FeatureSpan objects).
        ex1 = "ATGGCCAAAGGT"
        ex2 = "TTCCCAAAGGGTAAATGA"
        intron = "ACGT"
        ref_cds = ex1 + ex2
        ref = ViralRecord("ref", seq="AAAA" + ref_cds + "TTTT", features=[FeatureSpan("CDS", 4, 4 + len(ref_cds), qualifiers={"gene": ["G1"]})])
        qry = ViralRecord(
            "qry",
            seq="AAAA" + ex1 + intron + ex2 + "TTTT",
            features=[FeatureSpan("CDS", 4, 4 + len(ex1) + len(intron) + len(ex2), sub_locations=[(4, 4 + len(ex1)), (4 + len(ex1) + len(intron), 4 + len(ex1) + len(intron) + len(ex2))], qualifiers={"gene": ["G1"]})],
        )
        p = GenomePartitioner([ref, qry], reference=ref, threads=1)
        blocks = p.build_blocks()
        cds_blk = next(b for b in blocks if b.block_type == "CDS")
        binfo_q = cds_blk.metadata["boundary_info"]["qry"]
        self.assertFalse(binfo_q["is_split_gene"])
        self.assertNotEqual(binfo_q["tier"], "OWN_CDS_SPLIT")

    def test_late_3p_frameshifts_with_mod3_length_not_truncated_by_spurious_stop(self):
        # Fix C2: Late 3' frameshifts whose net lifted length happens to be 0 mod 3 must not be
        # skipped by Tier 3 upstream_stop Guards 3/4 or Case 1's DP pre-check.
        from smart_align.aligner import align_codon_block
        from smart_align.models import GenomeBlock

        codons40 = [
            "ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT", "CAC", "GAT",
            "GAA", "AAC", "CAG", "CGT", "AGC", "ACC", "GTT", "ATC", "ATG", "TTC",
            "CTG", "CCG", "AAG", "GGC", "TGG", "TAT", "CAC", "GAT", "GAA", "AAC",
            "CTA", "AAA", "TGG", "TAT", "TTC", "CAC", "GAT", "TGG", "TTC", "TAA",
        ]
        cds40 = "".join(codons40)
        utr5 = "ACGT" * 15
        utr3 = "GCAGCC" * 10
        ref = ViralRecord(
            "ref",
            seq=utr5 + cds40 + utr3,
            features=[FeatureSpan("CDS", len(utr5), len(utr5) + len(cds40), 1, qualifiers={"gene": ["G1"]})],
        )

        # 1. q_late_double_mod3: 1-bp del at -30 nt (spurious TAA at -27 nt inside Tier 3 window) + 2-bp del at -6 nt
        p1 = len(utr5) + 30 * 3
        p2 = len(utr5) + 38 * 3
        q_dm3 = ViralRecord("q_late_double_mod3", seq=ref.seq[:p1] + ref.seq[p1 + 1:p2] + ref.seq[p2 + 2:])
        # 2. q_late_del1_utr_ins1: 1-bp del at -30 nt (spurious TAA at -27 nt) + 1-bp ins at 3' UTR boundary
        end_cds = len(utr5) + len(cds40)
        q_du = ViralRecord("q_late_del1_utr_ins1", seq=ref.seq[:p1] + ref.seq[p1 + 1:end_cds] + "G" + ref.seq[end_cds:])
        # 3. Genuine C-terminal truncation (authentic TGA at -15 nt + 4 nt UTR overrun) must still snap
        trunc_cds = "".join(codons40[:34]) + "TGA"
        q_trunc = ViralRecord("q_trunc1_ov4", seq=utr5 + trunc_cds + "ACGTTTAGCC" + utr3[10:])

        # Direct align_codon_block check
        blk = GenomeBlock(
            name="CDS_LATE_MOD3",
            block_type="CDS",
            reading_frame=0,
            metadata={"boundary_info": {"ref": {"tier": "REFERENCE"}}},
            sequences={
                "ref": cds40,
                "q_late_double_mod3": q_dm3.seq[len(utr5):len(utr5) + len(cds40) - 3],
                "q_late_del1_utr_ins1": q_du.seq[len(utr5):len(utr5) + len(cds40)],
            },
        )
        dres = align_codon_block(blk, threads=1)
        for qid in ("q_late_double_mod3", "q_late_del1_utr_ins1"):
            self.assertEqual(dres.metrics["qc_per_seq"][qid]["classification"], "FRAMESHIFT_REPAIRED")
            self.assertGreaterEqual(dres.metrics["qc_per_seq"][qid]["frameshifts"], 2)

        # E2E align_genomes check
        res_e2e = align_genomes([ref, q_dm3, q_du], reference=ref, threads=1)
        qc_map = {r["record_id"]: r for r in res_e2e.qc_records}
        for qid in ("q_late_double_mod3", "q_late_del1_utr_ins1"):
            self.assertEqual(qc_map[qid]["classification"], "FRAMESHIFT_REPAIRED")
            self.assertGreaterEqual(qc_map[qid]["frameshift_count"], 2)
            self.assertEqual(qc_map[qid]["boundary_source"], "LIFTOVER")
        self.assertEqual(res_e2e.records[1].seq.replace("-", ""), q_dm3.seq)
        self.assertEqual(res_e2e.records[2].seq.replace("-", ""), q_du.seq)

        # Genuine truncation with 4-nt overrun (drifted liftover) still snaps via CODON_SNAPPED
        orig_map_pos = PairwiseLiftover.map_ref_position

        def trunc_drifted(self_lo, ref_pos):
            if self_lo.query_seq == q_trunc.seq and ref_pos == end_cds:
                return len(utr5) + len(trunc_cds) + 4
            return orig_map_pos(self_lo, ref_pos)

        with patch.object(PairwiseLiftover, "map_ref_position", trunc_drifted):
            res_tr = align_genomes([ref, q_trunc], reference=ref, boundary_engine="liftover", threads=1)
        qc_tr = next(r for r in res_tr.qc_records if r["record_id"] == "q_trunc1_ov4")
        self.assertEqual(qc_tr["classification"], "INTACT")
        self.assertEqual(qc_tr["boundary_source"], "CODON_SNAPPED")
        self.assertEqual((qc_tr["seq_start"], qc_tr["seq_end"]), (len(utr5), len(utr5) + len(trunc_cds)))
        self.assertEqual(res_tr.records[1].seq.replace("-", ""), q_trunc.seq)


if __name__ == "__main__":
    unittest.main()
