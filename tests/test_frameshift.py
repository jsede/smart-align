"""
Unit and regression tests for M2 4-Case Frameshift-Aware CDS Engine (H1, R4).
"""
import io
import os
import random
import stat
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from smart_align import align_genomes
from smart_align.aligner import align_codon_block
from smart_align.cli import main as cli_main
from smart_align.codon import translate_dna
from smart_align.models import ExternalToolError, FeatureSpan, GenomeBlock, ViralRecord


class TestFourCaseFrameshiftEngine(unittest.TestCase):
    def test_case1_boundary_overrun_trimmed_and_lossless(self):
        # Reference CDS = 10 codons + TAA (33 nt). Overrun sequences have 4 nt and 9 nt tails past TGA.
        body = "ATGGCTAAATTTGGGCCCAAATTTGGGAAA"
        blk = GenomeBlock(
            name="CDS_OV",
            block_type="CDS",
            reading_frame=0,
            sequences={
                "ref": body + "TAA",
                "ov4": body + "TGA" + "ACGT",
                "ov9": body + "TGA" + "ACGTACGTA",
            },
        )
        res = align_codon_block(blk, threads=1)
        self.assertEqual(res.metrics["frameshifted_sequences"], [])
        self.assertEqual(set(res.metrics["overrun_sequences"]), {"ov4", "ov9"})
        self.assertEqual(res.metrics["overrun_tails"]["ov4"], "ACGT")
        self.assertEqual(res.metrics["overrun_tails"]["ov9"], "ACGTACGTA")
        self.assertEqual(res.metrics["suffix_cols"], 9)
        stop_cols = res.metrics["stop_cols"]
        self.assertEqual(len(stop_cols), 3)
        self.assertEqual("".join(res.aligned_seqs["ref"][c] for c in stop_cols), "TAA")
        self.assertEqual("".join(res.aligned_seqs["ov4"][c] for c in stop_cols), "TGA")
        self.assertEqual("".join(res.aligned_seqs["ov9"][c] for c in stop_cols), "TGA")
        self.assertEqual(res.metrics["qc_per_seq"]["ov4"]["classification"], "BOUNDARY_TRIMMED")
        self.assertEqual(res.metrics["qc_per_seq"]["ov4"]["overrun_nt"], 4)
        self.assertEqual(res.metrics["qc_per_seq"]["ov9"]["overrun_nt"], 9)
        for rid, raw in blk.sequences.items():
            self.assertEqual(res.aligned_seqs[rid].replace("-", ""), raw)

    def test_case2_premature_stop_kept_codon_aligned(self):
        # Genuine in-frame nonsense mutation at codon 5 (AAA -> TAA) in a 12-codon gene
        ref_seq = "ATGGCTAAATTTGGGCCCAAATTTGGGCCCAAATAA"
        pstop_seq = "ATGGCTAAATTTTAGCCCAAATTTGGGCCCAAATGA"  # codon 5 is TAG
        blk = GenomeBlock(
            name="CDS_PSTOP",
            block_type="CDS",
            reading_frame=0,
            sequences={"ref": ref_seq, "pstop": pstop_seq},
        )
        res = align_codon_block(blk, threads=1)
        self.assertEqual(res.metrics["frameshifted_sequences"], [])
        self.assertEqual(res.metrics["premature_stop_sequences"], ["pstop"])
        self.assertEqual(res.metrics["qc_per_seq"]["pstop"]["classification"], "PREMATURE_STOP")
        self.assertEqual(res.metrics["qc_per_seq"]["pstop"]["internal_stops"], 1)
        # Codon column alignment preserved exactly; original TAG preserved
        self.assertEqual(res.aligned_length, 36)
        self.assertEqual(res.aligned_seqs["pstop"][12:15], "TAG")
        self.assertEqual(res.aligned_seqs["pstop"].replace("-", ""), pstop_seq)

    def test_case3_frameshift_repaired_builtin_1bp_and_2bp_indels(self):
        # 24-codon conserved CDS (diverse AAs so BLOSUM62 DP aligns unambiguously)
        codons = [
            "ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT",
            "CAC", "GAT", "GAA", "AAC", "CAG", "CGT", "AGC", "ACC",
            "GTT", "ATC", "ATG", "TTC", "CTG", "CCG", "AAG", "TGA",
        ]
        ref_seq = "".join(codons)
        # 1-bp deletion at codon 8 (drop 'T' from 'TAT' -> 'AT')
        del1_seq = "".join(codons[:7]) + "AT" + "".join(codons[8:])
        # 2-bp deletion at codon 10 (drop 'GA' from 'GAT' -> 'T')
        del2_seq = "".join(codons[:9]) + "T" + "".join(codons[10:])
        # 1-bp insertion after codon 6 (insert 'A' before 'TGG')
        ins1_seq = "".join(codons[:6]) + "A" + "".join(codons[6:])
        # 2-bp insertion after codon 12 (insert 'GT' before 'CAG')
        ins2_seq = "".join(codons[:12]) + "GT" + "".join(codons[12:])

        blk = GenomeBlock(
            name="CDS_FS_ALL",
            block_type="CDS",
            reading_frame=0,
            sequences={
                "ref1": ref_seq,
                "ref2": ref_seq,
                "del1": del1_seq,
                "del2": del2_seq,
                "ins1": ins1_seq,
                "ins2": ins2_seq,
            },
        )
        res = align_codon_block(blk, threads=1)
        self.assertEqual(set(res.metrics["frameshifted_sequences"]), {"del1", "del2", "ins1", "ins2"})
        # Entire alignment preserves triplet column structure (length multiple of 3)
        self.assertEqual(res.aligned_length % 3, 0)
        for rid, aa_aln in res.protein_seqs.items():
            self.assertEqual(len(aa_aln) * 3, res.aligned_length, f"protein_seqs length mismatch for {rid}")
        stop_cols = res.metrics["stop_cols"]
        self.assertEqual(len(stop_cols), 3)
        for rid, raw in blk.sequences.items():
            self.assertEqual(res.aligned_seqs[rid].replace("-", ""), raw)
            # Every sequence ends cleanly at stop_cols with TGA
            self.assertEqual("".join(res.aligned_seqs[rid][c] for c in stop_cols), "TGA")
            if rid not in ("ref1", "ref2"):
                qc = res.metrics["qc_per_seq"][rid]
                self.assertEqual(qc["classification"], "FRAMESHIFT_REPAIRED")
                self.assertGreaterEqual(qc["frameshifts"], 1)

    def test_case3_macse_backend_mock_and_missing_fail_fast(self):
        codons = [
            "ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT",
            "CAC", "GAT", "GAA", "AAC", "CAG", "CGT", "AGC", "ACC",
            "GTT", "ATC", "ATG", "TTC", "CTG", "CCG", "AAG", "TGA",
        ]
        ref_seq = "".join(codons)
        del1_seq = "".join(codons[:7]) + "AT" + "".join(codons[8:])

        ref_rec = ViralRecord("ref", seq=ref_seq, features=[FeatureSpan("CDS", 0, len(ref_seq), qualifiers={"gene": ["G1"]})])
        qry_rec = ViralRecord("qry", seq=ref_seq)  # clean! 0 frameshifts in dataset

        # 1. Missing macse fails fast upfront even when 0 sequences are frameshifted!
        with self.assertRaises(ExternalToolError) as ctx_m:
            align_genomes(
                [ref_rec, qry_rec],
                reference=ref_rec,
                frameshift_backend="macse",
                macse_bin="/nonexistent/macse_xyz",
                threads=1,
            )
        self.assertTrue(ctx_m.exception.is_missing_binary)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fa = tmp / "in.fasta"
            gff = tmp / "in.gff3"
            fa.write_text(f">ref\n{ref_seq}\n>qry\n{ref_seq}\n", encoding="utf-8")
            gff.write_text(f"##gff-version 3\nref\tsrc\tCDS\t1\t{len(ref_seq)}\t.\t+\t0\tID=c1;gene=G1\n", encoding="utf-8")
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                rc = cli_main([
                    str(fa), "--gff", str(gff), "-o", str(tmp / "out_fail"),
                    "--frameshift-backend", "macse", "--macse-path", "/nonexistent/macse_xyz",
                ])
            self.assertEqual(rc, 1)
            self.assertIn("Error:", err_buf.getvalue())

            # 2. Working mock macse executable (outputs '!' frameshift markers converted to '-')
            fake_macse = tmp / "fake_macse.sh"
            repaired_del1 = "".join(codons[:7]) + "AT!" + "".join(codons[8:])
            fake_macse.write_text(
                "#!/bin/sh\n"
                "OUT_NT=''\n"
                "OUT_AA=''\n"
                "while [ $# -gt 0 ]; do\n"
                "  case \"$1\" in\n"
                "    -out_NT) OUT_NT=\"$2\"; shift 2;;\n"
                "    -out_AA) OUT_AA=\"$2\"; shift 2;;\n"
                "    *) shift;;\n"
                "  esac\n"
                "done\n"
                f"printf '>ref\\n{ref_seq}\\n>del1\\n{repaired_del1}\\n' > \"$OUT_NT\"\n"
                "printf '>ref\\nMAKFGPWYHDEQRSATVIMFLPK*\\n>del1\\nMAKFGPW!HDEQRSATVIMFLPK*\\n' > \"$OUT_AA\"\n",
                encoding="utf-8",
            )
            os.chmod(fake_macse, os.stat(fake_macse).st_mode | stat.S_IEXEC)

            blk = GenomeBlock(
                name="CDS_MACSE",
                block_type="CDS",
                reading_frame=0,
                sequences={"ref": ref_seq, "del1": del1_seq},
            )
            res = align_codon_block(blk, frameshift_backend="macse", macse_bin=str(fake_macse), threads=1)
            self.assertNotIn("!", res.aligned_seqs["del1"])
            self.assertEqual(res.aligned_seqs["del1"], "".join(codons[:7]) + "AT-" + "".join(codons[8:]))
            self.assertEqual(res.aligned_seqs["del1"].replace("-", ""), del1_seq)
            self.assertEqual(res.metrics["qc_per_seq"]["del1"]["classification"], "FRAMESHIFT_REPAIRED")
            self.assertEqual(res.metrics["qc_per_seq"]["del1"]["frameshifts"], 1)

            # 3. Failing macse surfaces stderr cleanly
            bad_macse = tmp / "bad_macse.sh"
            bad_macse.write_text("#!/bin/sh\necho 'MACSE_BOOM_STDERR' >&2\nexit 2\n", encoding="utf-8")
            os.chmod(bad_macse, os.stat(bad_macse).st_mode | stat.S_IEXEC)
            with self.assertRaises(ExternalToolError) as ctx_err:
                align_codon_block(blk, frameshift_backend="macse", macse_bin=str(bad_macse), threads=1)
            self.assertIn("MACSE_BOOM_STDERR", str(ctx_err.exception))

    def test_case4_absent_and_degraded_never_wrong_frame_aligned(self):
        # Emulate AUS CoV ORFx:
        # - intact ref (579 nt)
        # - empty_rec ("") -> ABSENT
        # - pv683367_27nt ("ACATTCCTACTCTCCTACCAGTGAAAG", 27 nt, 1 stop in f0, 0 stops in f1!) -> ABSENT
        # - nonhom_stub (60 nt unrelated stop-containing or non-homologous fragment) -> ABSENT
        # - high_n_frag (150 nt mostly Ns with stops) -> DEGRADED
        codons = [
            "ATG", "ATT", "TTC", "CTG", "ATC", "TTT", "CTG", "CTG",
            "TGC", "GTG", "AGC", "AGC", "GTG", "AGC", "ACC", "TTC",
            "AGC", "ATT", "AGC", "GTG", "CTG", "CGC", "CAG", "TGC",
            "AAC", "AAC", "ACC", "TGC", "ACC", "AGC", "GCC", "GAT",
            "CTG", "TAT", "TGC", "CCG", "GTG", "GGC", "CAG", "TGA",
        ]
        ref_seq = "".join(codons)  # 120 nt
        pv683367_27nt = "ACATTCCTACTCTCCTACCAGTGAAAG"
        nonhom_stub = "CCCCCTTTTTGGGGGAAAAATAAATAGCCCCCTTTTTGGGGGAAAAACCC"
        high_n_frag = ("N" * 80) + "TAATAGTGA" + ("N" * 20)

        blk = GenomeBlock(
            name="CDS_ORFx",
            block_type="CDS",
            reading_frame=0,
            sequences={
                "ref1": ref_seq,
                "ref2": ref_seq,
                "empty_rec": "",
                "pv683367_27nt": pv683367_27nt,
                "nonhom_stub": nonhom_stub,
                "high_n_frag": high_n_frag,
            },
        )
        res = align_codon_block(blk, threads=1)
        # None of Case 4 sequences should ever be placed in frameshifted_sequences
        self.assertEqual(res.metrics["frameshifted_sequences"], [])
        self.assertIn("empty_rec", res.metrics["absent_sequences"])
        self.assertIn("pv683367_27nt", res.metrics["absent_sequences"])
        self.assertIn("nonhom_stub", res.metrics["absent_sequences"])
        self.assertIn("high_n_frag", res.metrics["degraded_sequences"])
        self.assertEqual(res.metrics["qc_per_seq"]["pv683367_27nt"]["classification"], "ABSENT")
        self.assertEqual(res.metrics["qc_per_seq"]["high_n_frag"]["classification"], "DEGRADED")
        # Lossless invariant holds for all sequences including Case 4
        for rid, raw in blk.sequences.items():
            self.assertEqual(res.aligned_seqs[rid].replace("-", ""), raw)
        self.assertEqual(res.aligned_seqs["empty_rec"], "-" * res.aligned_length)

    def test_case3_nonzero_reading_frame_stop_free_frameshift(self):
        # 24-codon stop-free CDS where 1-bp deletion at codon 8 leaves 0 internal stops and sfx != ""
        codons = [
            "ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT",
            "CAC", "GAT", "GAA", "AAC", "CAG", "CGT", "AGC", "ACC",
            "GTT", "ATC", "ATG", "TTC", "CTG", "CCG", "AAG", "GGC",
        ]
        ref_body = "".join(codons)
        del1_body = "".join(codons[:7]) + "AT" + "".join(codons[8:])   # -1 bp, 0 internal stops
        del2_body = "".join(codons[:7]) + "T" + "".join(codons[8:])    # -2 bp, 0 internal stops

        for rf, pfx in ((1, "CC"), (2, "C")):
            ref_seq = pfx + ref_body
            del1_seq = pfx + del1_body
            del2_seq = pfx + del2_body
            blk = GenomeBlock(
                name=f"CDS_RF{rf}",
                block_type="CDS",
                reading_frame=rf,
                ref_start=0,
                ref_end=len(ref_seq),  # 74 for rf=1, 73 for rf=2
                sequences={"ref": ref_seq, "del1": del1_seq, "del2": del2_seq},
            )
            res = align_codon_block(blk, threads=1)
            self.assertEqual(set(res.metrics["frameshifted_sequences"]), {"del1", "del2"})
            self.assertEqual(res.metrics["qc_per_seq"]["del1"]["classification"], "FRAMESHIFT_REPAIRED")
            self.assertEqual(res.metrics["qc_per_seq"]["del2"]["classification"], "FRAMESHIFT_REPAIRED")
            self.assertEqual(res.metrics["prefix_cols"], len(pfx))
            body_len = res.aligned_length - res.metrics["prefix_cols"] - res.metrics["suffix_cols"]
            self.assertEqual(body_len % 3, 0)
            for rid, aa_aln in res.protein_seqs.items():
                self.assertEqual(len(aa_aln) * 3, body_len, f"protein_seqs mismatch for {rid}")
            for rid, raw in blk.sequences.items():
                self.assertEqual(res.aligned_seqs[rid].replace("-", ""), raw)

    def test_case1_rejects_stop_at_zero_and_nonhomologous_stubs(self):
        # Short stop-at-0 and tiny/non-homologous stubs must never enter Case 1 BOUNDARY_TRIMMED
        rng = random.Random(99)
        cset = ["ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT", "CAC", "GAT"]
        anchor_100 = "".join(rng.choices(cset, k=100)) + "TAA"

        blk = GenomeBlock(
            name="CDS_STUBS",
            block_type="CDS",
            reading_frame=0,
            sequences={
                "ref": anchor_100,
                "stub12": "TAACTAGATTGA",
                "stub27": "TAACTAGATTGATAACTAGATTGATGA",
                "stub7": "TAAACGT",
                "stub13_2codon": "ATGGCTTAAACGT",
            },
        )
        res = align_codon_block(blk, threads=1)
        self.assertEqual(res.metrics["overrun_sequences"], [])
        self.assertEqual(res.metrics["boundary_trimmed_sequences"], [])
        for sid in ("stub12", "stub27", "stub7", "stub13_2codon"):
            self.assertIn(
                res.metrics["qc_per_seq"][sid]["classification"],
                ("ABSENT", "DEGRADED"),
                f"{sid} was misclassified as {res.metrics['qc_per_seq'][sid]['classification']}",
            )
            self.assertEqual(res.aligned_seqs[sid].replace("-", ""), blk.sequences[sid])

        # E2E annotated 16-nt stop-at-0 stub against 100-aa anchor
        r_ref = ViralRecord("ref", seq="GGGG" + anchor_100 + "CCCC", features=[FeatureSpan("CDS", 4, 307, qualifiers={"gene": ["G1"]})])
        r_q1 = ViralRecord("q1", seq="GGGG" + anchor_100 + "CCCC")
        r_stub = ViralRecord("stub16", seq="GGGG" + "TAAACGTACGTACGTA" + "CCCC", features=[FeatureSpan("CDS", 4, 20, qualifiers={"gene": ["G1"]})])
        res_e2e = align_genomes([r_ref, r_q1, r_stub], reference=r_ref, threads=1)
        stub_qc = [r for r in res_e2e.qc_records if r["record_id"] == "stub16"]
        self.assertEqual(len(stub_qc), 1)
        self.assertIn(stub_qc[0]["classification"], ("ABSENT", "DEGRADED"))
        self.assertEqual(res_e2e.records[2].seq.replace("-", ""), r_stub.seq)

    def test_all_case4_degraded_high_n_block_not_overwritten_to_intact(self):
        # All-Case-4 high-N CDS block must preserve DEGRADED and set codon_fallback="all_case4"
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
        self.assertEqual(res_n.metrics["absent_sequences"], [])
        for rid, raw in blk_n.sequences.items():
            self.assertEqual(res_n.aligned_seqs[rid].replace("-", ""), raw)

        # Genuinely <3 nt micro-block (e.g. 2-nt CDS_OVERLAP) still uses no_complete_codons -> INTACT
        blk_micro = GenomeBlock(
            name="OVERLAP_MICRO",
            block_type="CDS_OVERLAP",
            reading_frame=0,
            sequences={"a": "AT", "b": "AT", "empty": ""},
        )
        res_m = align_codon_block(blk_micro, threads=1)
        self.assertEqual(res_m.metrics.get("codon_fallback"), "no_complete_codons")
        self.assertEqual(res_m.metrics["qc_per_seq"]["a"]["classification"], "INTACT")
        self.assertEqual(res_m.metrics["qc_per_seq"]["b"]["classification"], "INTACT")
        self.assertEqual(res_m.metrics["absent_sequences"], ["empty"])

    def test_case3_insertion_allgap_cols_preserved_with_case4_mafft_add(self):
        # Regression test for Bug A: Case 3 1-bp/2-bp frameshift insertions produce all-gap
        # columns ('T--' / 'GT-' vs '---') that mafft --add must not strip when Case 4 coexists.
        codons = [
            "ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT",
            "CAC", "GAT", "GAA", "AAC", "CAG", "CGT", "AGC", "ACC",
            "GTT", "ATC", "ATG", "TTC", "CTG", "CCG", "AAG", "GGC",
        ]
        ref_cds = "".join(codons) + "TAA"
        fs_ins1 = "".join(codons[:7]) + "T" + "".join(codons[7:]) + "TAA"
        fs_ins2 = "".join(codons[:12]) + "GT" + "".join(codons[12:]) + "TAA"
        c4_short = "ACATTCCTACTCTCCTACCAGTGAAAG"

        # 1. Direct align_codon_block with Case 3 1-bp & 2-bp insertions + Case 4 ABSENT (no C4 insertions)
        blk = GenomeBlock(
            name="CDS_BUG_A",
            block_type="CDS",
            reading_frame=0,
            sequences={"ref": ref_cds, "q1": ref_cds, "fs_ins1": fs_ins1, "fs_ins2": fs_ins2, "c4_short": c4_short},
        )
        res = align_codon_block(blk, threads=1)
        self.assertEqual(set(res.metrics["frameshifted_sequences"]), {"fs_ins1", "fs_ins2"})
        self.assertEqual(res.metrics["qc_per_seq"]["c4_short"]["classification"], "ABSENT")
        self.assertEqual(res.metrics["case4_insertion_cols"], [])
        self.assertEqual(res.aligned_length % 3, 0)
        stop_cols = res.metrics["stop_cols"]
        self.assertEqual(len(stop_cols), 3)
        self.assertTrue(all(0 <= c < res.aligned_length for c in stop_cols))
        self.assertEqual("".join(res.aligned_seqs["ref"][c] for c in stop_cols), "TAA")
        self.assertEqual("".join(res.aligned_seqs["fs_ins1"][c] for c in stop_cols), "TAA")
        self.assertEqual("".join(res.aligned_seqs["fs_ins2"][c] for c in stop_cols), "TAA")
        body_len = res.aligned_length - res.metrics["prefix_cols"] - res.metrics["suffix_cols"]
        self.assertEqual(body_len % 3, 0)
        for rid, aa_aln in res.protein_seqs.items():
            self.assertEqual(len(aa_aln) * 3, body_len, f"protein_seqs mismatch for {rid}")
        for rid, raw in blk.sequences.items():
            self.assertEqual(res.aligned_seqs[rid].replace("-", ""), raw)

        # 2. Direct align_codon_block when Case 4 DEGRADED DOES insert columns alongside Case 3 all-gap cols
        c4_deg_ins = ("A" * 10) + "ATG" + ("N" * 90) + "GGCTAA" + ("C" * 10)
        blk_ins = GenomeBlock(
            name="CDS_BUG_A_WITH_C4_INS",
            block_type="CDS",
            reading_frame=1,
            sequences={
                "ref": "CC" + ref_cds,
                "ov3": "CC" + ref_cds + "GGG",
                "fs_ins1": "CC" + fs_ins1,
                "c4_deg_ins": c4_deg_ins,
            },
        )
        res_ins = align_codon_block(blk_ins, threads=1)
        self.assertEqual(res_ins.metrics["qc_per_seq"]["c4_deg_ins"]["classification"], "DEGRADED")
        self.assertGreater(len(res_ins.metrics["case4_insertion_cols"]), 0)
        stop_cols_ins = res_ins.metrics["stop_cols"]
        self.assertEqual(len(stop_cols_ins), 3)
        self.assertTrue(all(0 <= c < res_ins.aligned_length for c in stop_cols_ins))
        self.assertEqual("".join(res_ins.aligned_seqs["ref"][c] for c in stop_cols_ins), "TAA")
        self.assertEqual("".join(res_ins.aligned_seqs["fs_ins1"][c] for c in stop_cols_ins), "TAA")
        self.assertEqual("".join(res_ins.aligned_seqs["ov3"][c] for c in stop_cols_ins), "TAA")
        self.assertLess(res_ins.metrics["prefix_cols"], stop_cols_ins[0])
        self.assertLess(stop_cols_ins[-1], res_ins.aligned_length - res_ins.metrics["suffix_cols"])
        for rid, raw in blk_ins.sequences.items():
            self.assertEqual(res_ins.aligned_seqs[rid].replace("-", ""), raw)
        # Verify intact T-- / --- codon columns survived alongside Case 4 insertions
        fs_s = res_ins.aligned_seqs["fs_ins1"]
        ref_s = res_ins.aligned_seqs["ref"]
        c4_ins_set = set(res_ins.metrics["case4_insertion_cols"])
        self.assertTrue(
            any(
                i not in c4_ins_set and fs_s[i:i + 3] == "T--" and ref_s[i:i + 3] == "---"
                for i in range(len(fs_s) - 2)
            )
        )

        # 3. E2E align_genomes with Case 3 fs_ins1 + Case 4 c4_short
        r_ref = ViralRecord("ref", seq="AAAA" + ref_cds + "TTTT", features=[FeatureSpan("CDS", 4, 4 + len(ref_cds), qualifiers={"gene": ["G1"]})])
        r_q1 = ViralRecord("q1", seq="AAAA" + ref_cds + "TTTT")
        r_fs = ViralRecord("fs_ins1", seq="AAAA" + fs_ins1 + "TTTT")
        r_c4 = ViralRecord("c4_short", seq="AAAA" + c4_short + "TTTT")
        res_e2e = align_genomes([r_ref, r_q1, r_fs, r_c4], reference=r_ref, threads=1)
        cds_blk = next(b for b in res_e2e.blocks if b.block_type == "CDS")
        self.assertEqual(cds_blk.aligned_length % 3, 0)
        self.assertEqual(cds_blk.metrics["case4_insertion_cols"], [])
        self.assertTrue(all(0 <= c < cds_blk.aligned_length for c in cds_blk.metrics["stop_cols"]))
        e2e_body_len = cds_blk.aligned_length - cds_blk.metrics["prefix_cols"] - cds_blk.metrics["suffix_cols"]
        for rid, aa_aln in cds_blk.protein_seqs.items():
            self.assertEqual(len(aa_aln) * 3, e2e_body_len, f"protein_seqs mismatch for {rid}")
        for orig_r, aln_r in zip([r_ref, r_q1, r_fs, r_c4], res_e2e.records):
            self.assertEqual(aln_r.seq.replace("-", ""), orig_r.seq)
        qc_map = {r["record_id"]: r["classification"] for r in res_e2e.qc_records}
        self.assertEqual(qc_map["fs_ins1"], "FRAMESHIFT_REPAIRED")
        self.assertEqual(qc_map["c4_short"], "ABSENT")

    def test_e2e_stop_free_1bp_deletion_bordering_noncoding_not_masked_by_tier3_padding(self):
        # Regression test for Bug B: Tier 3 _snap_codon_boundaries must not blindly pad 1-2 bp
        # into 3' NON_CODING to force ref_mod, which erases sfx and masks stop-free frameshifts.
        codons = [
            "ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT",
            "CAC", "GAT", "GAA", "AAC", "CAG", "CGT", "AGC", "ACC",
            "GTT", "ATC", "ATG", "TTC", "CTG", "CCG", "AAG", "GGC",
        ]
        ref_cds = "".join(codons) + "TAA"
        del1_cds = "".join(codons[:7]) + "AT" + "".join(codons[8:]) + "TAA"

        for rf, pfx in ((0, ""), (1, "CC"), (2, "C")):
            phase = (3 - rf) % 3
            r_ref = ViralRecord(
                "ref",
                seq="AAAA" + pfx + ref_cds + "TTTT",
                features=[FeatureSpan("CDS", 4, 4 + len(pfx) + len(ref_cds), phase=phase, qualifiers={"gene": ["G1"]})],
            )
            r_q1 = ViralRecord("q1", seq="AAAA" + pfx + ref_cds + "TTTT")
            r_del1 = ViralRecord("q_del1", seq="AAAA" + pfx + del1_cds + "TTTT")
            res = align_genomes([r_ref, r_q1, r_del1], reference=r_ref, threads=1)
            cds_blk = next(b for b in res.blocks if b.block_type == "CDS")
            self.assertEqual(cds_blk.reading_frame, rf)
            qc_by_id = {r["record_id"]: r for r in res.qc_records}
            self.assertEqual(qc_by_id["q_del1"]["classification"], "FRAMESHIFT_REPAIRED", f"RF={rf}: {qc_by_id['q_del1']}")
            self.assertGreaterEqual(qc_by_id["q_del1"]["frameshift_count"], 1)
            for orig_r, aln_r in zip([r_ref, r_q1, r_del1], res.records):
                self.assertEqual(aln_r.seq.replace("-", ""), orig_r.seq)

    def test_case3_compensatory_double_frameshift_zero_internal_stops_repaired(self):
        # Compensatory +1 insertion at codon 10 and -1 deletion at codon 25 produces net 0 nt length
        # difference (sfx == "") and 0 internal stops in frame 0, yet shifts 15 codons out of frame.
        codons = [
            "ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT", "CAC", "GAT",
            "GAA", "AAC", "CAG", "CGT", "AGC", "ACC", "GTT", "ATC", "ATG", "TTC",
            "CTG", "CCG", "AAG", "GGC", "TGG", "CAC", "GAA", "AAC", "TAT", "TTC",
            "GCT", "GTT", "ATG", "CCG", "AAG", "TAA",
        ]
        ref_cds = "".join(codons)
        # +1 'G' before codon 10 ('GAA') and -1 ('C') from codon 25 ('CAC' -> 'AC')
        mid = "G" + "".join(codons[10:25]) + "AC"
        fs_double = "".join(codons[:10]) + mid + "".join(codons[26:])
        self.assertEqual(len(fs_double), len(ref_cds))
        self.assertEqual(len(fs_double) % 3, 0)

        # 1. Direct align_codon_block
        blk = GenomeBlock(
            name="CDS_COMP_FS",
            block_type="CDS",
            reading_frame=0,
            sequences={"ref": ref_cds, "q1": ref_cds, "fs_double": fs_double},
        )
        res = align_codon_block(blk, threads=1)
        self.assertIn("fs_double", res.metrics["frameshifted_sequences"])
        self.assertEqual(res.metrics["qc_per_seq"]["fs_double"]["classification"], "FRAMESHIFT_REPAIRED")
        self.assertGreaterEqual(res.metrics["qc_per_seq"]["fs_double"]["frameshifts"], 2)
        self.assertEqual(res.aligned_length % 3, 0)
        self.assertEqual(res.aligned_seqs["fs_double"].replace("-", ""), fs_double)

        # 2. E2E align_genomes with unannotated query + divergent intact query (must stay INTACT)
        div_codons = list(codons)
        for idx in (3, 7, 12, 16, 21, 28):
            div_codons[idx] = "GCC"  # synonymous/conservative Ala divergence (sf_id < 0.90)
        div_cds = "".join(div_codons)

        r_ref = ViralRecord("ref", seq="AAAA" + ref_cds + "TTTT", features=[FeatureSpan("CDS", 4, 4 + len(ref_cds), qualifiers={"gene": ["G1"]})])
        r_fs = ViralRecord("fs_double", seq="AAAA" + fs_double + "TTTT")
        r_div = ViralRecord("div_intact", seq="AAAA" + div_cds + "TTTT")
        e2e_res = align_genomes([r_ref, r_fs, r_div], reference=r_ref, threads=1)
        qc_by_id = {r["record_id"]: r for r in e2e_res.qc_records}
        self.assertEqual(qc_by_id["fs_double"]["classification"], "FRAMESHIFT_REPAIRED")
        self.assertGreaterEqual(qc_by_id["fs_double"]["frameshift_count"], 2)
        self.assertEqual(qc_by_id["div_intact"]["classification"], "INTACT")
        self.assertEqual(qc_by_id["div_intact"]["frameshift_count"], 0)
        for orig_r, aln_r in zip([r_ref, r_fs, r_div], e2e_res.records):
            self.assertEqual(aln_r.seq.replace("-", ""), orig_r.seq)

        # 3. Genuine 0-internal-stop compensatory double frameshifts with non-synonymous SNPs
        #    (both 40-codon / 15-codon short CDS and >3000 nt long CDS with SNPs every 4th & 5th codon)
        safe_codons = [
            "GCC", "GCA", "GCG", "GAC", "GAG", "TTC", "GGC", "CAC", "ATC",
            "AAA", "AAG", "CTC", "AAC", "CCC", "CCA", "CAA", "CAG", "CGC",
            "TCC", "ACC", "GTC", "TAC",
        ]

        def _make_nonsyn_patch(cds_list, start, end, step):
            patch = list(cds_list[start:end])
            for idx in range(0, len(patch), step):
                c = patch[idx]
                patch[idx] = ("A" if c[0] != "A" else "G") + c[1:]
            seq = "".join(cds_list[:start]) + "G" + "".join(patch)[:-1] + "".join(cds_list[end:])
            self.assertEqual(translate_dna(seq[:-3], table=1).count("*"), 0)
            return seq

        rng_s = random.Random(101)
        s_codons = ["ATG"] + rng_s.choices(safe_codons, k=118) + ["TAA"]
        s_ref_cds = "".join(s_codons)
        short_40_nonsyn4 = _make_nonsyn_patch(s_codons, 30, 70, 4)

        p15 = list(s_codons[40:55])
        for idx in (4, 9):
            c = p15[idx]
            p15[idx] = ("A" if c[0] != "A" else "G") + c[1:]
        short_15_2snp = "".join(s_codons[:40]) + "G" + "".join(p15)[:-1] + "".join(s_codons[55:])
        self.assertEqual(translate_dna(short_15_2snp[:-3], table=1).count("*"), 0)

        s_ref_aa = translate_dna(s_ref_cds[:-3], table=1)
        s_div_c = list(s_codons)
        for idx in range(1, len(s_div_c) - 1, 3):
            for cand in safe_codons:
                if translate_dna(cand, table=1) != s_ref_aa[idx]:
                    s_div_c[idx] = cand
                    break
        div_70pct = "".join(s_div_c)

        res_short = align_genomes(
            [
                ViralRecord("sref", seq="AAAA" + s_ref_cds + "TTTT", features=[FeatureSpan("CDS", 4, 4 + len(s_ref_cds), qualifiers={"gene": ["G1"]})]),
                ViralRecord("short_40_nonsyn4", seq="AAAA" + short_40_nonsyn4 + "TTTT"),
                ViralRecord("short_15_2snp", seq="AAAA" + short_15_2snp + "TTTT"),
                ViralRecord("div_70pct", seq="AAAA" + div_70pct + "TTTT"),
            ],
            reference=None,
            threads=1,
        )
        qc_short = {r["record_id"]: r for r in res_short.qc_records}
        self.assertEqual(qc_short["short_40_nonsyn4"]["classification"], "FRAMESHIFT_REPAIRED")
        self.assertGreaterEqual(qc_short["short_40_nonsyn4"]["frameshift_count"], 2)
        self.assertEqual(qc_short["short_15_2snp"]["classification"], "FRAMESHIFT_REPAIRED")
        self.assertGreaterEqual(qc_short["short_15_2snp"]["frameshift_count"], 2)
        self.assertEqual(qc_short["div_70pct"]["classification"], "INTACT")
        self.assertEqual(qc_short["div_70pct"]["frameshift_count"], 0)

        rng_l = random.Random(202)
        long_codons = ["ATG"] + rng_l.choices(safe_codons, k=1098) + ["TAA"]
        long_ref_cds = "".join(long_codons)
        long_fs_cds = _make_nonsyn_patch(long_codons, 200, 350, 4)
        long_fs_cds5 = _make_nonsyn_patch(long_codons, 200, 350, 5)
        self.assertGreater(len(long_fs_cds), 3000)
        self.assertEqual(translate_dna(long_fs_cds[:-3], table=1).count("*"), 0)
        self.assertEqual(translate_dna(long_fs_cds5[:-3], table=1).count("*"), 0)

        l_ref_aa = translate_dna(long_ref_cds[:-3], table=1)
        l_div_c = list(long_codons)
        for idx in range(1, len(l_div_c) - 1, 3):
            for cand in safe_codons:
                if translate_dna(cand, table=1) != l_ref_aa[idx]:
                    l_div_c[idx] = cand
                    break
        ldiv_70pct = "".join(l_div_c)

        r_lref = ViralRecord("lref", seq="AAAA" + long_ref_cds + "TTTT", features=[FeatureSpan("CDS", 4, 4 + len(long_ref_cds), qualifiers={"gene": ["G1"]})])
        r_lfs = ViralRecord("lfs_snps4", seq="AAAA" + long_fs_cds + "TTTT")
        r_lfs5 = ViralRecord("lfs_snps5", seq="AAAA" + long_fs_cds5 + "TTTT")
        r_ldiv = ViralRecord("ldiv_70pct", seq="AAAA" + ldiv_70pct + "TTTT")
        res_long = align_genomes([r_lref, r_lfs, r_lfs5, r_ldiv], reference=r_lref, threads=1)
        qc_long = {r["record_id"]: r for r in res_long.qc_records}
        for lid in ("lfs_snps4", "lfs_snps5"):
            self.assertEqual(qc_long[lid]["classification"], "FRAMESHIFT_REPAIRED")
            self.assertGreaterEqual(qc_long[lid]["frameshift_count"], 2)
        self.assertEqual(qc_long["ldiv_70pct"]["classification"], "INTACT")
        self.assertEqual(qc_long["ldiv_70pct"]["frameshift_count"], 0)
        for orig_r, aln_r in zip([r_lref, r_lfs, r_lfs5, r_ldiv], res_long.records):
            self.assertEqual(aln_r.seq.replace("-", ""), orig_r.seq)

    def test_macse_dropped_clean_or_frameshifted_sequence_raises_external_tool_error(self):
        codons = [
            "ATG", "GCT", "AAA", "TTT", "GGG", "CCC", "TGG", "TAT",
            "CAC", "GAT", "GAA", "AAC", "CAG", "CGT", "AGC", "ACC",
            "GTT", "ATC", "ATG", "TTC", "CTG", "CCG", "AAG", "TGA",
        ]
        ref_seq = "".join(codons)
        clean2_seq = "".join(codons[:-1]) + "TAA"
        del1_seq = "".join(codons[:7]) + "AT" + "".join(codons[8:])

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            for label, out_fasta in (
                ("drop_clean", f">ref\\n{ref_seq}\\n>del1\\n{''.join(codons[:7]) + 'AT!' + ''.join(codons[8:])}\\n"),
                ("drop_fs", f">ref\\n{ref_seq}\\n>clean2\\n{clean2_seq}\\n"),
            ):
                stub = tmp / f"macse_{label}.sh"
                stub.write_text(
                    "#!/bin/sh\n"
                    "OUT_NT=''\nOUT_AA=''\n"
                    "while [ $# -gt 0 ]; do\n"
                    "  case \"$1\" in\n"
                    "    -out_NT) OUT_NT=\"$2\"; shift 2;;\n"
                    "    -out_AA) OUT_AA=\"$2\"; shift 2;;\n"
                    "    *) shift;;\n"
                    "  esac\n"
                    "done\n"
                    f"printf '{out_fasta}' > \"$OUT_NT\"\n"
                    "printf '>ref\\nMAKFGPWYHDEQRSATVIMFLPK*\\n' > \"$OUT_AA\"\n",
                    encoding="utf-8",
                )
                os.chmod(stub, os.stat(stub).st_mode | stat.S_IEXEC)
                blk = GenomeBlock(
                    name=f"CDS_MACSE_{label}",
                    block_type="CDS",
                    reading_frame=0,
                    sequences={"ref": ref_seq, "clean2": clean2_seq, "del1": del1_seq},
                )
                with self.assertRaises(ExternalToolError) as ctx:
                    align_codon_block(blk, frameshift_backend="macse", macse_bin=str(stub), threads=1)
                self.assertIn("missing sequences in MACSE output", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
