"""
Unit and parity regression tests for Smart-Align v0.2.0 Milestone 4:
- Strict global thread budget and concurrent heavy-MAFFT worker capping
- Size-aware MAFFT dispatch (--accuracy default vs high)
- Flat/banded _run_3frame_dp() parity with unbanded DP & automatic edge fallback
- _detect_non_collinear_for_block() monotonic high-ID fast-path vs diverged micro-inversion sensitivity
- GenomePartitioner.release_caches() cleanup
"""
from __future__ import annotations

import random
import threading
import time
import unittest
from unittest.mock import patch

from smart_align.aligner import (
    _DP_AA_TO_IDX,
    _DP_X_IDX,
    _build_profile_score_table_idx,
    _resolve_mafft_flags,
    _run_3frame_dp,
    _solve_3frame_dp_pass,
    align_all_blocks_parallel,
)
from smart_align.codon import get_genetic_code_table, reverse_complement, translate_codon, translate_dna
from smart_align.models import AlignedBlock, FeatureSpan, GenomeBlock, ViralRecord
from smart_align.partitioner import (
    GenomePartitioner,
    _aligned_pair_has_no_diverged_runs,
    _detect_non_collinear_for_block,
)

_STOP_CODONS = {"TAA", "TAG", "TGA"}


def _make_orf(rng: random.Random, n_codons: int, include_stop: bool = True) -> str:
    sense = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if (a + b + c) not in _STOP_CODONS
    ]
    codons = ["ATG"] + [rng.choice(sense) for _ in range(max(0, n_codons - (2 if include_stop else 1)))]
    if include_stop:
        codons.append("TAA")
    return "".join(codons)


class TestM4ThreadBudgetAndMafftDispatch(unittest.TestCase):
    def test_strict_thread_budget_and_heavy_worker_cap(self):
        # Mix of 3 heavy blocks (N=42, len=3201) + 2 normal blocks + 1 zero-work block
        heavy_seqs_a = {f"s{i}": ("ATG" * 1067 if i % 2 == 0 else "GCT" * 1067) for i in range(42)}
        heavy_seqs_b = {f"s{i}": ("CCC" * 1067 if i % 2 == 0 else "TTT" * 1067) for i in range(42)}
        heavy_seqs_c = {f"s{i}": ("AAA" * 1067 if i % 2 == 0 else "GGG" * 1067) for i in range(42)}
        blocks = [
            GenomeBlock(name="H0", block_type="CDS", sequences=heavy_seqs_a),
            GenomeBlock(name="H1", block_type="CDS", sequences=heavy_seqs_b),
            GenomeBlock(name="H2", block_type="CDS", sequences=heavy_seqs_c),
            GenomeBlock(name="S0", block_type="NON_CODING", sequences={"a": "ACGT" * 20, "b": "TGCA" * 20}),
            GenomeBlock(name="Z0", block_type="NON_CODING", sequences={"a": "ACGT" * 10, "b": "ACGT" * 10}),
        ]

        active_threads = 0
        max_threads_seen = 0
        active_heavy = 0
        max_heavy_seen = 0
        lock = threading.Lock()

        def fake_align_block(b, mafft_bin="mafft", genetic_code=1, algorithm="auto", extra_flags=None, threads=1, **kw):
            nonlocal active_threads, max_threads_seen, active_heavy, max_heavy_seen
            is_h = b.name.startswith("H")
            with lock:
                active_threads += threads
                max_threads_seen = max(max_threads_seen, active_threads)
                if is_h:
                    active_heavy += 1
                    max_heavy_seen = max(max_heavy_seen, active_heavy)
            time.sleep(0.015)
            with lock:
                active_threads -= threads
                if is_h:
                    active_heavy -= 1
            return AlignedBlock(
                name=b.name,
                block_type=b.block_type,
                aligned_seqs=dict(b.sequences),
                aligned_length=len(next(iter(b.sequences.values()))),
            )

        for budget, exp_max_heavy in ((4, 1), (8, 2)):
            active_threads = 0
            max_threads_seen = 0
            active_heavy = 0
            max_heavy_seen = 0
            with patch("smart_align.aligner.align_block", side_effect=fake_align_block):
                res = align_all_blocks_parallel(blocks, threads=budget)
            self.assertEqual([r.name for r in res], ["H0", "H1", "H2", "S0", "Z0"])
            self.assertLessEqual(max_threads_seen, budget)
            self.assertLessEqual(max_heavy_seen, exp_max_heavy)

    def test_size_aware_mafft_dispatch_preserves_high_and_explicit_algorithms(self):
        # Small/default keeps --auto
        self.assertEqual(_resolve_mafft_flags("auto", "default"), ["--auto"])
        self.assertEqual(
            _resolve_mafft_flags("auto", "default", n_seqs=20, max_seq_len=2500, is_protein=True),
            ["--auto"],
        )
        self.assertEqual(
            _resolve_mafft_flags("auto", "default", n_seqs=3, max_seq_len=5000, is_protein=True),
            ["--auto"],
        )
        # Large block (>=40 seqs and >3000 nt / >1000 AA) under default uses FFT-NS-i
        self.assertEqual(
            _resolve_mafft_flags("auto", "default", n_seqs=69, max_seq_len=2671, is_protein=True),
            ["--retree", "2", "--maxiterate", "2"],
        )
        self.assertEqual(
            _resolve_mafft_flags("auto", "default", n_seqs=45, max_seq_len=3500, is_protein=False),
            ["--retree", "2", "--maxiterate", "2"],
        )
        # Ultra-long block (>=4 seqs and >2500 AA / >7500 nt) under default uses FFT-NS-i
        self.assertEqual(
            _resolve_mafft_flags("auto", "default", n_seqs=11, max_seq_len=4120, is_protein=True),
            ["--retree", "2", "--maxiterate", "2"],
        )
        self.assertEqual(
            _resolve_mafft_flags("auto", "default", n_seqs=4, max_seq_len=7501, is_protein=False),
            ["--retree", "2", "--maxiterate", "2"],
        )
        # --accuracy high ALWAYS stays strictly L-INS-i regardless of size
        self.assertEqual(
            _resolve_mafft_flags("auto", "high", n_seqs=90, max_seq_len=3500, is_protein=True),
            ["--localpair", "--maxiterate", "1000"],
        )
        self.assertEqual(
            _resolve_mafft_flags("auto", "high", n_seqs=11, max_seq_len=4120, is_protein=True),
            ["--localpair", "--maxiterate", "1000"],
        )
        # Explicit algorithms always honored
        self.assertEqual(
            _resolve_mafft_flags("localpair", "default", n_seqs=90, max_seq_len=3500, is_protein=True),
            ["--localpair", "--maxiterate", "1000"],
        )
        self.assertEqual(
            _resolve_mafft_flags("genafpair", "default", n_seqs=90, max_seq_len=3500, is_protein=True),
            ["--genafpair", "--maxiterate", "1000"],
        )


class TestM4ThreeFrameDPParity(unittest.TestCase):
    def _unbanded_score(self, nt_seq: str, prot_aln: list, table: int = 1, has_stop_col: bool = False) -> int:
        L = len(nt_seq)
        M = len(prot_aln[0])
        col_scores_idx, _ = _build_profile_score_table_idx(prot_aln, has_stop_col=has_stop_col)
        nt_u = nt_seq.upper().replace("U", "T")
        code_map = get_genetic_code_table(table)
        codons3_idx = [_DP_X_IDX] * (L + 1)
        for i in range(3, L + 1):
            cod = nt_u[i - 3 : i]
            aa = code_map.get(cod) or translate_codon(cod, table=table)
            codons3_idx[i] = _DP_AA_TO_IDX.get(aa, _DP_X_IDX)
        is_n1 = [False] + [ch == "N" for ch in nt_seq]
        is_nn2 = [False, False] + [is_n1[k - 1] and is_n1[k] for k in range(2, L + 1)]
        sc, *_ = _solve_3frame_dp_pass(L, M, codons3_idx, is_n1, is_nn2, col_scores_idx, L + 1, True)
        return sc

    def test_large_banded_dp_exact_parity_with_unbanded_and_edge_fallback(self):
        rng = random.Random(4401)
        # 750 codons = 2250 nt; L * M = 2250 * 750 = 1,687,500 (> 400_000 -> triggers banded mode!)
        ref_orf = _make_orf(rng, 750, include_stop=True)
        ref_prot = translate_dna(ref_orf[:-3], allow_partial=False) + "*"

        # 1) Normal frameshift (1-bp deletion + 2-bp insertion)
        fs_norm = ref_orf[:600] + ref_orf[601:1500] + "GT" + ref_orf[1500:]
        res_norm = _run_3frame_dp(fs_norm, [ref_prot], table=1, has_stop_col=True)
        full_sc_norm = self._unbanded_score(fs_norm, [ref_prot], table=1, has_stop_col=True)
        self.assertEqual(res_norm["score"], full_sc_norm)
        self.assertGreaterEqual(res_norm["fs_count"], 2)
        rebuilt_norm = "".join(
            "".join(res_norm["insertions"][slot]) + (res_norm["col_tokens"][slot] if slot < len(ref_prot) else "")
            for slot in range(len(ref_prot) + 1)
        ).replace("-", "")
        self.assertEqual(rebuilt_norm, fs_norm)

        # 2) Large local deletion near 5' followed by compensatory insertion near 3'
        #    (forces path far from main diagonal so narrow band touches edge -> automatic widened/unbanded fallback!)
        # Delete 260 nt near start (keeps L ~ 1990 so abs(L - 3M) ~ 260, but add 260 nt at end so L == 3M!)
        ins_tail = _make_orf(rng, 87, include_stop=False)[3:]  # 258 nt
        fs_skewed = ref_orf[:30] + ref_orf[290:-3] + ins_tail + "TAA"
        # Ensure 1-bp shift inside skewed region too
        fs_skewed = fs_skewed[:500] + fs_skewed[501:]
        res_skew = _run_3frame_dp(fs_skewed, [ref_prot], table=1, has_stop_col=True)
        full_sc_skew = self._unbanded_score(fs_skewed, [ref_prot], table=1, has_stop_col=True)
        self.assertEqual(res_skew["score"], full_sc_skew)
        rebuilt_skew = "".join(
            "".join(res_skew["insertions"][slot]) + (res_skew["col_tokens"][slot] if slot < len(ref_prot) else "")
            for slot in range(len(ref_prot) + 1)
        ).replace("-", "")
        self.assertEqual(rebuilt_skew, fs_skewed)


class TestM4NonCollinearFastPathAndCacheRelease(unittest.TestCase):
    def test_fast_path_skips_clean_monotonic_but_catches_diverged_micro_inversion(self):
        rng = random.Random(4402)
        ref_cds = _make_orf(rng, 200, include_stop=True)  # 600 nt
        blk = GenomeBlock(
            name="CDS_G_0_600",
            block_type="CDS",
            ref_start=0,
            ref_end=600,
            strand=1,
            metadata={"gene": "G"},
        )

        # 1) Clean collinear query with scattered point SNPs -> zero >= 12 nt mismatch runs
        q_clean_chars = list(ref_cds)
        for p in range(15, 585, 30):  # 19 SNPs (~96.8% identity, spacing 30 nt)
            q_clean_chars[p] = "C" if q_clean_chars[p] != "C" else "G"
        q_clean = "".join(q_clean_chars)
        self.assertTrue(_aligned_pair_has_no_diverged_runs(ref_cds, q_clean))

        rec_clean = ViralRecord(
            "q_clean",
            seq=q_clean,
            features=[FeatureSpan("CDS", 0, 600, 1, qualifiers={"gene": ["G"]})],
        )
        with patch("smart_align.partitioner._detect_partial_or_short_inversion") as mock_inv:
            is_nc, reason = _detect_non_collinear_for_block(
                rec=rec_clean,
                block=blk,
                qs=0,
                qe=600,
                own_matched=True,
                is_split_gene=False,
                lacks_pri_union=False,
                tier_label="OWN_CDS",
                lo_ident=96.8,
                ref_blk_seq=ref_cds,
                own_anchor_span=(0, 600),
                mafft_bin="mafft",
                aligned_pair=(ref_cds, q_clean),
            )
        self.assertFalse(is_nc, reason)
        mock_inv.assert_not_called()

        # 2) 60-nt micro-inversion WITH 3 SNPs (0 exact 11-mers!) inside a 600-nt high-ID block (~93% global id)
        #    MUST bypass fast-path and be detected as partial_gene_inversion!
        inv_seg = list(reverse_complement(ref_cds[240:300]))
        for sp in (12, 28, 44):
            inv_seg[sp] = "A" if inv_seg[sp] != "A" else "T"
        q_inv = ref_cds[:240] + "".join(inv_seg) + ref_cds[300:]
        self.assertFalse(_aligned_pair_has_no_diverged_runs(ref_cds, q_inv))
        rec_inv = ViralRecord(
            "q_inv",
            seq=q_inv,
            features=[FeatureSpan("CDS", 0, 600, 1, qualifiers={"gene": ["G"]})],
        )
        is_nc_inv, reason_inv = _detect_non_collinear_for_block(
            rec=rec_inv,
            block=blk,
            qs=0,
            qe=600,
            own_matched=True,
            is_split_gene=False,
            lacks_pri_union=False,
            tier_label="OWN_CDS",
            lo_ident=93.5,
            ref_blk_seq=ref_cds,
            own_anchor_span=(0, 600),
            mafft_bin="mafft",
            aligned_pair=(ref_cds, q_inv),
        )
        self.assertTrue(is_nc_inv, reason_inv)
        self.assertEqual(reason_inv, "partial_gene_inversion")

        # 3) 27-nt diverged micro-inversion inside a 48-nt (< 60 nt) block with 2 SNPs
        short_cds = _make_orf(rng, 16, include_stop=True)  # 48 nt
        inv27 = list(reverse_complement(short_cds[9:36]))
        inv27[9] = "A" if inv27[9] != "A" else "T"
        inv27[18] = "C" if inv27[18] != "C" else "G"
        q_short_inv = short_cds[:9] + "".join(inv27) + short_cds[36:]
        self.assertFalse(_aligned_pair_has_no_diverged_runs(short_cds, q_short_inv))
        blk_s = GenomeBlock(
            name="CDS_S_0_48",
            block_type="CDS",
            ref_start=0,
            ref_end=48,
            strand=1,
            metadata={"gene": "S"},
        )
        rec_s_inv = ViralRecord(
            "q_short_inv",
            seq=q_short_inv,
            features=[FeatureSpan("CDS", 0, 48, 1, qualifiers={"gene": ["S"]})],
        )
        is_nc_s, reason_s = _detect_non_collinear_for_block(
            rec=rec_s_inv,
            block=blk_s,
            qs=0,
            qe=48,
            own_matched=True,
            is_split_gene=False,
            lacks_pri_union=False,
            tier_label="OWN_CDS",
            lo_ident=58.0,
            ref_blk_seq=short_cds,
            own_anchor_span=(0, 48),
            mafft_bin="mafft",
            aligned_pair=(short_cds, q_short_inv),
        )
        self.assertTrue(is_nc_s, reason_s)

    def test_genome_partitioner_release_caches(self):
        rng = random.Random(4403)
        cds = _make_orf(rng, 40, include_stop=True)
        q_chars = list(cds)
        q_chars[15] = "C" if q_chars[15] != "C" else "G"
        r1 = ViralRecord("r1", seq="AAAA" + cds + "TTTT", features=[FeatureSpan("CDS", 4, 4 + len(cds), 1, qualifiers={"gene": ["G"]})])
        r2 = ViralRecord("r2", seq="AAAA" + "".join(q_chars) + "TTTT")

        for bmode in ("reference", "union"):
            gp = GenomePartitioner([r1, r2], reference=r1, block_mode=bmode, threads=1)
            blocks = gp.build_blocks()
            self.assertTrue(blocks)
            self.assertIn("r2", gp.liftovers)
            lo_ref = gp.liftovers["r2"]
            self.assertTrue(lo_ref._aligned)
            gp.release_caches()
            self.assertEqual(gp.liftovers, {})
            self.assertFalse(hasattr(gp, "_temp_caches"))
            self.assertFalse(lo_ref._aligned)
            self.assertEqual(lo_ref._ref_aln, "")


if __name__ == "__main__":
    unittest.main()
