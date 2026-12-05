"""
Syntenic Genome Partitioner for Smart-Align.
Partitions viral genomes into contiguous, non-overlapping blocks:
- 5' and 3' UTRs
- Non-coding intergenic spacers
- Canonical single-frame CDS blocks (codon-aligned)
- Overlapping CDS blocks / ribosomal slippage junctions
"""
from __future__ import annotations

import concurrent.futures
import re
import time
import warnings
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import accumulate
from typing import Any, Dict, List, Optional, Set, Tuple

from smart_align.codon import (
    blosum62_score,
    get_genetic_code_table,
    is_stop_codon,
    reverse_complement,
    translate_dna,
)
from smart_align.liftover import (
    LiftoverError,
    PairwiseLiftover,
    find_miniprot,
    run_miniprot_boundary_transfer,
)
from smart_align.models import (
    FeatureSpan,
    GenomeBlock,
    ViralRecord,
    bio_order_indices,
    is_origin_wrapped_feature,
    resolve_executable,
    resolve_feature_bio_5p_phase,
    validate_records,
)


def _map_ref_span_end(lo: PairwiseLiftover, ref_end: int) -> int:
    """
    Map the 0-based exclusive end of a reference span without crossing insertion gaps at ref_end.
    If up to 6 trailing reference bases slid right across an insertion gap (>= 6 nt) in query,
    snap back to the left edge of that insertion gap + slid base count.
    """
    lo._align()
    if ref_end <= 0:
        return 0
    rlen = len(lo.ref_seq)
    ref_end = min(ref_end, rlen)
    if not lo._ref_to_col or not lo._col_to_query:
        return lo.map_ref_position(ref_end)
    lo_chk = max(0, ref_end - 7)
    for rp in range(ref_end, lo_chk, -1):
        c_prev = lo._ref_to_col[rp - 1]
        c_curr = lo._ref_to_col[rp]
        if c_curr - c_prev - 1 >= 6:
            q_left = (
                lo._col_to_query[c_prev + 1]
                if c_prev + 1 < len(lo._col_to_query)
                else lo._col_to_query[c_prev]
            )
            return min(len(lo.query_seq), q_left + (ref_end - rp))
    idx = min(ref_end - 1, rlen - 1)
    col = lo._ref_to_col[idx]
    if col + 1 < len(lo._col_to_query):
        return lo._col_to_query[col + 1]
    return lo.map_ref_position(ref_end)


def _map_ref_span_start(lo: PairwiseLiftover, ref_start: int) -> int:
    """
    Map the 0-based start of a reference span without pulling across an insertion gap
    if up to 6 leading reference bases slid left across an insertion gap (>= 6 nt) in query.
    """
    lo._align()
    rlen = len(lo.ref_seq)
    if ref_start <= 0:
        return 0
    if ref_start >= rlen:
        return len(lo.query_seq)
    if not lo._ref_to_col or not lo._col_to_query:
        return lo.map_ref_position(ref_start)
    hi_chk = min(rlen, ref_start + 7)
    for rp in range(ref_start, hi_chk):
        if rp + 1 > rlen:
            break
        c_curr = lo._ref_to_col[rp]
        c_next = lo._ref_to_col[rp + 1]
        if c_next - c_curr - 1 >= 6:
            q_right = lo._col_to_query[c_next]
            return max(0, q_right - (rp + 1 - ref_start))
    return lo.map_ref_position(ref_start)


def _compute_block_is_3p_partial(
    *,
    strand: int,
    qs: int,
    qe: int,
    seq_len: int,
    feat: Optional[FeatureSpan] = None,
    sub_idx: int = 0,
    sub_count: int = 1,
    seg_s: Optional[int] = None,
    seg_e: Optional[int] = None,
    template_is_3p_partial: bool = False,
    ref_has_3p_flank: bool = False,
) -> bool:
    if sub_idx < max(1, sub_count) - 1:
        return True
    if feat is not None:
        if strand == -1:
            if seg_s is not None and qs > seg_s:
                return True
            return bool(feat.is_partial_start)
        if seg_e is not None and qe < seg_e:
            return True
        return bool(feat.is_partial_end)
    if template_is_3p_partial:
        return True
    if ref_has_3p_flank:
        return (qs == 0) if strand == -1 else (qe == seq_len)
    return False


def _extract_acgt_11mers(seq: str) -> Set[str]:
    norm = seq.upper().replace("U", "T")
    n = len(norm)
    if n < 11:
        return set()
    acgt = {"A", "C", "G", "T"}
    out: Set[str] = set()
    for i in range(n - 10):
        km = norm[i : i + 11]
        if set(km) <= acgt:
            out.add(km)
    return out


def _outside_far_fwd_kmers(
    km_ref_fwd: Set[str],
    left_u: str,
    right_u: str,
    ref_len: int,
) -> Set[str]:
    flank_buf = 45
    max_gap = max(150, ref_len // 2)
    left_far = left_u[:-flank_buf] if len(left_u) > flank_buf else ""
    if left_u and len(km_ref_fwd & _extract_acgt_11mers(left_u[-75:])) >= 3:
        adj_start = len(left_u)
        last_hit = len(left_u)
        norm_l = left_u.upper().replace("U", "T")
        for p in range(len(norm_l) - 11, -1, -1):
            if norm_l[p : p + 11] in km_ref_fwd:
                if last_hit - (p + 11) > max_gap:
                    break
                adj_start = p
                last_hit = p
        left_far = left_u[:adj_start]
    right_far = right_u[flank_buf:] if len(right_u) > flank_buf else ""
    if right_u and len(km_ref_fwd & _extract_acgt_11mers(right_u[:75])) >= 3:
        adj_end = 0
        last_hit = 0
        norm_r = right_u.upper().replace("U", "T")
        for p in range(0, len(norm_r) - 10):
            if norm_r[p : p + 11] in km_ref_fwd:
                if p - last_hit > max_gap:
                    break
                adj_end = p + 11
                last_hit = p + 11
        right_far = right_u[adj_end:]
    return _extract_acgt_11mers(left_far) | _extract_acgt_11mers(right_far)


def _check_near_3p_partial(
    seq: str,
    strand: int,
    qs: int,
    qe: int,
    seq_frame: int,
    genetic_code: int,
    has_downstream_cds: bool,
) -> bool:
    if has_downstream_cds or qe <= qs:
        return False
    dist = qs if strand == -1 else (len(seq) - qe)
    if not (1 <= dist <= 3):
        return False
    sub = reverse_complement(seq[qs:qe]) if strand == -1 else seq[qs:qe]
    pfx_len = (3 - (seq_frame % 3)) % 3
    rem = sub[pfx_len:]
    if len(rem) >= 3 and len(rem) % 3 == 0 and is_stop_codon(rem[-3:], table=genetic_code, allow_ambiguous=True):
        return False
    return True


def _semiglobal_nt_identity(short_seq: str, long_seq: str) -> float:
    """
    Computes semi-global nucleotide identity aligning all of `short_seq` to the best
    matching substring of `long_seq` (free leading/trailing gaps in `long_seq`).
    Only exact ACGT matches count as matches.
    """
    s1 = short_seq.upper().replace("U", "T")
    s2 = long_seq.upper().replace("U", "T")
    n, m = len(s1), len(s2)
    if n == 0 or m == 0:
        return 0.0
    if n > m:
        return _nw_nt_identity(s1, s2)
    acgt = {"A", "C", "G", "T"}
    gap = -3
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    bt = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i * gap
        bt[i][0] = 1
        ch1 = s1[i - 1]
        is_acgt = ch1 in acgt
        row_dp = dp[i]
        prev_dp = dp[i - 1]
        row_bt = bt[i]
        for j in range(1, m + 1):
            sc_d = prev_dp[j - 1] + (2 if (is_acgt and ch1 == s2[j - 1]) else -2)
            sc_u = prev_dp[j] + gap
            sc_l = row_dp[j - 1] + gap
            if sc_d >= sc_u and sc_d >= sc_l:
                row_dp[j] = sc_d
                row_bt[j] = 0
            elif sc_u >= sc_l:
                row_dp[j] = sc_u
                row_bt[j] = 1
            else:
                row_dp[j] = sc_l
                row_bt[j] = 2
    best_j = max(range(m + 1), key=lambda j: dp[n][j])
    matches = 0
    cols = 0
    i, j = n, best_j
    while i > 0:
        d = bt[i][j]
        cols += 1
        if d == 0:
            if s1[i - 1] == s2[j - 1] and s1[i - 1] in acgt:
                matches += 1
            i -= 1
            j -= 1
        elif d == 1:
            i -= 1
        else:
            j -= 1
    return matches / max(n, cols)


def _nw_align_pair(nt1: str, nt2: str) -> Tuple[str, str]:
    """Fast pure-Python global NW traceback alignment for short (<120 nt) sequences."""
    s1 = nt1.upper().replace("U", "T")
    s2 = nt2.upper().replace("U", "T")
    n, m = len(s1), len(s2)
    if n == 0 or m == 0:
        return s1 + ("-" * m), ("-" * n) + s2
    gap = -3
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    bt = [[0] * (m + 1) for _ in range(n + 1)]
    for j in range(1, m + 1):
        dp[0][j] = j * gap
        bt[0][j] = 2
    for i in range(1, n + 1):
        dp[i][0] = i * gap
        bt[i][0] = 1
        ch1 = s1[i - 1]
        row_dp = dp[i]
        prev_dp = dp[i - 1]
        row_bt = bt[i]
        for j in range(1, m + 1):
            sc_d = prev_dp[j - 1] + (2 if ch1 == s2[j - 1] else -2)
            sc_u = prev_dp[j] + gap
            sc_l = row_dp[j - 1] + gap
            if sc_d >= sc_u and sc_d >= sc_l:
                row_dp[j] = sc_d
                row_bt[j] = 0
            elif sc_u >= sc_l:
                row_dp[j] = sc_u
                row_bt[j] = 1
            else:
                row_dp[j] = sc_l
                row_bt[j] = 2
    ra_chars: List[str] = []
    qa_chars: List[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        d = bt[i][j]
        if d == 0:
            ra_chars.append(s1[i - 1])
            qa_chars.append(s2[j - 1])
            i -= 1
            j -= 1
        elif d == 1:
            ra_chars.append(s1[i - 1])
            qa_chars.append("-")
            i -= 1
        else:
            ra_chars.append("-")
            qa_chars.append(s2[j - 1])
            j -= 1
    ra_chars.reverse()
    qa_chars.reverse()
    return "".join(ra_chars), "".join(qa_chars)


def _best_ungapped_window_identity(
    nt1: str, nt2: str, win_sz: int = 120, max_diag: int = 150
) -> Tuple[float, int, int]:
    """
    Returns (max_pct, best_i, best_j) ungapped ACGT match percentage across sliding
    windows of width `win_sz` along near-collinear diagonals between `nt1` and `nt2`.
    If `max_diag < 0`, scans all valid diagonals (`md = max(n, m)`).
    """
    s1 = nt1.upper().replace("U", "T")
    s2 = nt2.upper().replace("U", "T")
    n, m = len(s1), len(s2)
    if n < win_sz or m < win_sz:
        return 0.0, 0, 0
    acgt = {"A", "C", "G", "T"}
    md = max(max_diag, abs(n - m) + max_diag) if max_diag >= 0 else max(n, m)
    d_lo = max(-(n - win_sz), -md)
    d_hi = min(m - win_sz, md)
    best = 0
    best_i = 0
    best_j = 0
    for d in range(d_lo, d_hi + 1):
        i0 = 0 if d >= 0 else -d
        j0 = d if d >= 0 else 0
        span = min(n - i0, m - j0)
        if span < win_sz:
            continue
        pref = [0]
        pref.extend(
            accumulate(
                1 if (a == b and a in acgt) else 0
                for a, b in zip(s1[i0 : i0 + span], s2[j0 : j0 + span])
            )
        )
        for k in range(span - win_sz + 1):
            cur = pref[k + win_sz] - pref[k]
            if cur > best:
                best = cur
                best_i = i0 + k
                best_j = j0 + k
    return (100.0 * best / win_sz if best > 0 else 0.0), best_i, best_j


def _multiscale_ungapped_rc_hit(
    r_sp: str,
    q_sp: str,
    *,
    r_full: str = "",
    q_full: str = "",
    r_off: int = 0,
    q_off: int = 0,
) -> bool:
    """
    Multi-scale ungapped RC vs forward diagonal check across window sizes (120, 75, 60).
    Rejects palindromes and repeat matches via narrow local locus forward-identity
    and +/-300 nt neighborhood repeat checks.
    """
    r_norm = r_sp.upper().replace("U", "T")
    q_norm = q_sp.upper().replace("U", "T")
    if r_norm == q_norm:
        return False
    rc_q_sp = reverse_complement(q_norm)
    acgt = {"A", "C", "G", "T"}
    md = (
        -1
        if max(len(r_norm), len(q_norm)) <= 350
        else max(260, abs(len(r_norm) - len(q_norm)) + 260)
    )
    r_full_norm = r_full.upper().replace("U", "T") if r_full else ""
    q_full_norm = q_full.upper().replace("U", "T") if q_full else ""
    for w, min_acgt, min_br, max_bf, min_margin in (
        (120, 100, 54.0, 48.0, 16.0),
        (75, 65, 54.0, 46.0, 18.0),
        (60, 52, 56.0, 46.0, 18.0),
    ):
        if len(r_norm) < w or len(q_norm) < w:
            continue
        if (
            sum(1 for c in r_norm if c in acgt) < min_acgt
            or sum(1 for c in q_norm if c in acgt) < min_acgt
        ):
            continue
        br, bi, bj = _best_ungapped_window_identity(r_norm, rc_q_sp, win_sz=w, max_diag=md)
        if br < min_br:
            continue
        r_hit = r_norm[bi : bi + w]
        q_st = max(0, min(len(q_norm) - w, len(q_norm) - (bj + w)))
        q_hit = q_norm[q_st : q_st + w]
        if (
            sum(1 for c in r_hit if c in acgt) < min_acgt
            or sum(1 for c in q_hit if c in acgt) < min_acgt
        ):
            continue
        # Compare forward identity in narrow +-12 nt bands around both the RC locus
        # (q_st / bi) and the collinear offset (bi in q_norm / q_st in r_norm) so
        # off-diagonal partial palindrome windows cannot evade forward comparison.
        ql_s = max(0, q_st - 12)
        ql_e = min(len(q_norm), q_st + w + 12)
        rl_s = max(0, bi - 12)
        rl_e = min(len(r_norm), bi + w + 12)
        bf_r, _, _ = _best_ungapped_window_identity(r_hit, q_norm[ql_s:ql_e], win_sz=w, max_diag=-1)
        bf_q, _, _ = _best_ungapped_window_identity(r_norm[rl_s:rl_e], q_hit, win_sz=w, max_diag=-1)
        bf_loc = max(bf_r, bf_q)
        if abs(bi - q_st) > 6:
            qc_s = max(0, bi - 12)
            qc_e = min(len(q_norm), bi + w + 12)
            if qc_e - qc_s >= w:
                bf_c1, _, _ = _best_ungapped_window_identity(
                    r_hit, q_norm[qc_s:qc_e], win_sz=w, max_diag=-1
                )
                bf_loc = max(bf_loc, bf_c1)
            rc_s = max(0, q_st - 12)
            rc_e = min(len(r_norm), q_st + w + 12)
            if rc_e - rc_s >= w:
                bf_c2, _, _ = _best_ungapped_window_identity(
                    r_norm[rc_s:rc_e], q_hit, win_sz=w, max_diag=-1
                )
                bf_loc = max(bf_loc, bf_c2)
        if r_full_norm and q_full_norm:
            r_glob = r_off + bi
            q_glob = q_off + q_st
            qn_s = max(0, q_glob - 300)
            qn_e = min(len(q_full_norm), q_glob + w + 300)
            bf_qn, _, _ = _best_ungapped_window_identity(
                r_hit, q_full_norm[qn_s:qn_e], win_sz=w, max_diag=-1
            )
            rn_s = max(0, r_glob - 300)
            rn_e = min(len(r_full_norm), r_glob + w + 300)
            bf_rn, _, _ = _best_ungapped_window_identity(
                r_full_norm[rn_s:rn_e], q_hit, win_sz=w, max_diag=-1
            )
            # Reject if a genuine forward repeat / shifted palindrome exists nearby
            if max(bf_qn, bf_rn) >= 62.0:
                continue
        if bf_loc < max_bf and br >= bf_loc + min_margin:
            return True
    return False


def _affine_nw_ident(s1: str, s2: str, go: int = -12, ge: int = -1) -> float:
    """Affine-gap global identity (%) for short windows (<=120 nt); avoids linear-gap inflation."""
    n, m = len(s1), len(s2)
    if n == 0 or m == 0:
        return 0.0
    neg = -10**9
    M = [neg] * (m + 1)
    X = [neg] * (m + 1)
    Y = [neg] * (m + 1)
    btM = [[0] * (m + 1) for _ in range(n + 1)]
    btX = [[0] * (m + 1) for _ in range(n + 1)]
    btY = [[0] * (m + 1) for _ in range(n + 1)]
    M[0] = 0
    for j in range(1, m + 1):
        Y[j] = go + j * ge
        btY[0][j] = 2
    for i in range(1, n + 1):
        nM = [neg] * (m + 1)
        nX = [neg] * (m + 1)
        nY = [neg] * (m + 1)
        nX[0] = go + i * ge
        btX[i][0] = 1
        c1 = s1[i - 1]
        for j in range(1, m + 1):
            xm, xx = M[j] + go + ge, X[j] + ge
            if xm >= xx:
                nX[j] = xm
                btX[i][j] = 0
            else:
                nX[j] = xx
                btX[i][j] = 1
            ym, yy = nM[j - 1] + go + ge, nY[j - 1] + ge
            if ym >= yy:
                nY[j] = ym
                btY[i][j] = 0
            else:
                nY[j] = yy
                btY[i][j] = 2
            sc = 2 if c1 == s2[j - 1] else -2
            pm, px, py = M[j - 1], X[j - 1], Y[j - 1]
            if pm >= px and pm >= py:
                nM[j] = pm + sc
                btM[i][j] = 0
            elif px >= py:
                nM[j] = px + sc
                btM[i][j] = 1
            else:
                nM[j] = py + sc
                btM[i][j] = 2
        M, X, Y = nM, nX, nY
    state = max([(M[m], 0), (X[m], 1), (Y[m], 2)])[1]
    i, j = n, m
    matches = 0
    cols = 0
    while i > 0 or j > 0:
        cols += 1
        if state == 0:
            if s1[i - 1] == s2[j - 1]:
                matches += 1
            state = btM[i][j]
            i -= 1
            j -= 1
        elif state == 1:
            state = btX[i][j]
            i -= 1
        else:
            state = btY[i][j]
            j -= 1
    return 100.0 * matches / max(1, cols)


def _mapped_aligned_rc_hit(ra_sub: str, qa_sub: str) -> bool:
    """
    Checks MAFFT-aligned low-forward-identity span (ra_sub, qa_sub) for short/divergent
    inversions (60-120 nt) along the mapped locus r_to_q[i] (+-20 nt RC search slack),
    contrasting RC identity against collinear forward identity (ungapped +-3 nt and
    affine-gap NW over aligned columns) and palindrome identity at (r_win, q_hit).
    Uses shared anti-diagonal prefix sums (s = i + q_abs + w - 1) and O(1) prefix counts.
    """
    ra_norm = ra_sub.upper().replace("U", "T")
    qa_norm = qa_sub.upper().replace("U", "T")
    r_chars: List[str] = []
    q_chars: List[str] = []
    r_to_q: List[int] = []
    r_to_col: List[int] = []
    q_idx = 0
    for ci, (rc_ch, qc_ch) in enumerate(zip(ra_norm, qa_norm)):
        if rc_ch != "-":
            r_chars.append(rc_ch)
            r_to_q.append(q_idx)
            r_to_col.append(ci)
        if qc_ch != "-":
            q_chars.append(qc_ch)
            q_idx += 1
    r_sp = "".join(r_chars)
    q_sp = "".join(q_chars)
    n_r, n_q = len(r_sp), len(q_sp)
    if n_r < 60 or n_q < 60:
        return False
    acgt = {"A", "C", "G", "T"}
    r_acgt_pref = [0] * (n_r + 1)
    for idx_r, ch in enumerate(r_sp):
        r_acgt_pref[idx_r + 1] = r_acgt_pref[idx_r] + (1 if ch in acgt else 0)
    q_acgt_pref = [0] * (n_q + 1)
    for idx_q, ch in enumerate(q_sp):
        q_acgt_pref[idx_q + 1] = q_acgt_pref[idx_q] + (1 if ch in acgt else 0)
    col_to_qcnt = [0] * (len(qa_norm) + 1)
    for idx_c, ch in enumerate(qa_norm):
        col_to_qcnt[idx_c + 1] = col_to_qcnt[idx_c] + (1 if ch != "-" else 0)
    rc_q_sp = reverse_complement(q_sp)
    diag_cache: Dict[int, Tuple[int, List[int]]] = {}

    for w, min_acgt, min_br, max_bf, min_margin in (
        (120, 100, 52.0, 48.0, 14.0),
        (75, 65, 52.0, 48.0, 13.0),
        (60, 52, 50.0, 48.0, 14.0),
    ):
        if n_r < w or n_q < w:
            continue
        min_qcol = int(0.65 * w)
        for i in range(0, n_r - w + 1, 2):
            c_s = r_to_col[i]
            c_e = r_to_col[i + w - 1] + 1
            qcol_cnt = col_to_qcnt[c_e] - col_to_qcnt[c_s]
            if qcol_cnt < min_qcol:
                continue
            if r_acgt_pref[i + w] - r_acgt_pref[i] < min_acgt:
                continue
            q_exp = r_to_q[i]
            qs = max(0, q_exp - 20)
            qe = min(n_q, q_exp + w + 20)
            if qe - qs < w:
                continue
            if q_acgt_pref[qe] - q_acgt_pref[qs] < min_acgt:
                continue
            q_lo = qs
            q_hi = qe - w
            best_m = 0
            best_q = q_lo
            s_base = i + w - 1
            for q_abs in range(q_hi, q_lo - 1, -1):
                s_val = s_base + q_abs
                entry = diag_cache.get(s_val)
                if entry is None:
                    r0 = max(0, s_val - (n_q - 1))
                    r1 = min(n_r, s_val + 1)
                    span = r1 - r0
                    if span < 60:
                        pref: List[int] = []
                    else:
                        u0 = r0 + (n_q - 1 - s_val)
                        pref = [0]
                        pref.extend(
                            accumulate(
                                1 if (a == b and a in acgt) else 0
                                for a, b in zip(r_sp[r0:r1], rc_q_sp[u0 : u0 + span])
                            )
                        )
                    entry = (r0, pref)
                    diag_cache[s_val] = entry
                r0, pref = entry
                if not pref:
                    continue
                k = i - r0
                cur_m = pref[k + w] - pref[k]
                if cur_m > best_m:
                    best_m = cur_m
                    best_q = q_abs
            br = 100.0 * best_m / w if best_m > 0 else 0.0
            if br < min_br:
                continue
            if w == 60 and br < 55.0:
                if not (int(0.80 * w) <= qcol_cnt <= int(1.20 * w)):
                    continue
            if q_acgt_pref[best_q + w] - q_acgt_pref[best_q] < min_acgt:
                continue
            r_win = r_sp[i : i + w]
            q_hit = q_sp[best_q : best_q + w]
            qc_s = max(0, q_exp - 3)
            qc_e = min(n_q, q_exp + w + 3)
            bf_col = (
                _best_ungapped_window_identity(r_win, q_sp[qc_s:qc_e], win_sz=w, max_diag=-1)[0]
                if (qc_e - qc_s >= w)
                else 0.0
            )
            bf_pal = _best_ungapped_window_identity(r_win, q_hit, win_sz=w, max_diag=6)[0]
            bf_loc = max(bf_col, bf_pal)
            eff_margin = 20.0 if (w == 60 and br < 55.0) else min_margin
            if bf_loc < max_bf and br >= bf_loc + eff_margin:
                q_col_win = qa_norm[c_s:c_e].replace("-", "")
                af_col = _affine_nw_ident(r_win, q_col_win, go=-12, ge=-1)
                if af_col < 50.0 and br >= af_col + 11.0:
                    return True
    return False


def _fallback_long_rc_scan(r_norm: str, q_norm: str) -> bool:
    """
    Pure-Python RC inversion scanner for >=60 nt blocks when MAFFT aligned_pair
    is unavailable (>5000 nt without sliced alignment or missing mafft binary).
    Pass A: 6-mer anti-diagonal clustering; Pass B: 8-mer local diagonal voting +
    5-point median smoothing + 60 nt forward-dip screen -> multiscale ungapped RC hit.
    """
    n, m = len(r_norm), len(q_norm)
    if n < 60 or m < 60:
        return False
    if max(n, m) <= 450:
        return _multiscale_ungapped_rc_hit(r_norm, q_norm)

    acgt = {"A", "C", "G", "T"}

    # Pass A: O(L+Q) exact 6-mer anti-diagonal clustering
    k6 = 6
    r_idx6: Dict[str, List[int]] = {}
    for i in range(n - k6 + 1):
        km = r_norm[i : i + k6]
        if set(km) <= acgt:
            lst = r_idx6.get(km)
            if lst is None:
                r_idx6[km] = [i]
            elif len(lst) < 9:
                lst.append(i)

    rc_q = reverse_complement(q_norm)
    rc_bins: Dict[int, List[Tuple[int, int]]] = {}
    for j in range(m - k6 + 1):
        km = rc_q[j : j + k6]
        pos_list = r_idx6.get(km)
        if not pos_list or len(pos_list) > 8:
            continue
        for i in pos_list:
            b1 = (j - i) >> 2
            rc_bins.setdefault(b1, []).append((i, j))
            rc_bins.setdefault(b1 - 1, []).append((i, j))

    rc_cands: List[Tuple[int, int, int]] = []
    for pts in rc_bins.values():
        if len(pts) < 3:
            continue
        pts.sort()
        l_idx = 0
        for r_ptr in range(len(pts)):
            while pts[r_ptr][0] - pts[l_idx][0] > 160:
                l_idx += 1
            cnt = r_ptr - l_idx + 1
            if cnt >= 3 and (pts[r_ptr][0] - pts[l_idx][0]) >= 10:
                xm = (pts[l_idx][0] + pts[r_ptr][0]) // 2
                ym = (pts[l_idx][1] + pts[r_ptr][1]) // 2
                rc_cands.append((cnt, xm, ym))

    if rc_cands:
        rc_cands.sort(reverse=True)
        seen_rc: Set[Tuple[int, int]] = set()
        checked_rc = 0
        for _cnt, xm, ym in rc_cands:
            key = (xm // 40, ym // 40)
            if key in seen_rc:
                continue
            seen_rc.add(key)
            rs = max(0, xm - 140)
            re = min(n, xm + 140)
            q_mid = m - ym
            qs = max(0, q_mid - 140)
            qe = min(m, q_mid + 140)
            if _multiscale_ungapped_rc_hit(
                r_norm[rs:re],
                q_norm[qs:qe],
                r_full=r_norm,
                q_full=q_norm,
                r_off=rs,
                q_off=qs,
            ):
                return True
            checked_rc += 1
            if checked_rc >= 16:
                break

    # Pass B: 8-of-11 spaced + exact 8-mer local diagonal voting + step-preserving smooth
    # + 60 nt forward-dip screen (indel-aware)
    k8 = 8
    q_idx8: Dict[str, List[int]] = {}
    q_idx_sp: Dict[str, List[int]] = {}
    for j in range(m - k8 + 1):
        km = q_norm[j : j + k8]
        if set(km) <= acgt:
            lst = q_idx8.get(km)
            if lst is None:
                q_idx8[km] = [j]
            elif len(lst) < 9:
                lst.append(j)
    for j in range(m - 10):
        seg11 = q_norm[j : j + 11]
        sp_km = seg11[0:2] + seg11[3:5] + seg11[6:8] + seg11[9:11]
        if set(sp_km) <= acgt:
            lst_s = q_idx_sp.get(sp_km)
            if lst_s is None:
                q_idx_sp[sp_km] = [j]
            elif len(lst_s) < 9:
                lst_s.append(j)

    win_len = 300
    win_step = 150
    w_starts = list(range(0, max(1, n - win_len + 1), win_step))
    if n > win_len and (n - win_len) not in w_starts:
        w_starts.append(n - win_len)

    raw_est: List[Optional[int]] = []
    for ws in w_starts:
        we = min(n, ws + win_len)
        votes: Dict[int, int] = {}
        for i in range(ws, we - k8 + 1):
            km = r_norm[i : i + k8]
            pos_list = q_idx8.get(km)
            if pos_list and len(pos_list) <= 8:
                for j in pos_list:
                    db = (j - i) >> 3
                    votes[db] = votes.get(db, 0) + 1
        for i in range(ws, we - 10):
            seg11 = r_norm[i : i + 11]
            sp_km = seg11[0:2] + seg11[3:5] + seg11[6:8] + seg11[9:11]
            pos_list_s = q_idx_sp.get(sp_km)
            if pos_list_s and len(pos_list_s) <= 8:
                for j in pos_list_s:
                    db = (j - i) >> 3
                    votes[db] = votes.get(db, 0) + 1
        if votes:
            best_db, best_c = max(votes.items(), key=lambda x: x[1])
            raw_est.append((best_db << 3) + 4 if best_c >= 4 else None)
        else:
            raw_est.append(None)

    n_w = len(w_starts)
    filled_est: List[int] = [0] * n_w
    alt_est: List[Optional[int]] = [None] * n_w
    known_idx = [idx for idx, val in enumerate(raw_est) if val is not None]
    if not known_idx:
        for idx, ws in enumerate(w_starts):
            filled_est[idx] = int(round((m - n) * (ws / max(1, n - win_len))))
    else:
        for idx in range(n_w):
            val = raw_est[idx]
            if val is not None:
                filled_est[idx] = val
            else:
                nearest = min(known_idx, key=lambda ki: abs(ki - idx))
                filled_est[idx] = raw_est[nearest] or 0
                left_k = [ki for ki in known_idx if ki < idx]
                right_k = [ki for ki in known_idx if ki > idx]
                if left_k and right_k:
                    dl = raw_est[left_k[-1]] or 0
                    dr = raw_est[right_k[0]] or 0
                    if abs(dl - dr) > 60:
                        alt_est[idx] = dr if filled_est[idx] == dl else dl

    diag_smooth: List[int] = list(filled_est)
    for idx in range(1, n_w - 1):
        prev_d, cur_d, next_d = filled_est[idx - 1], filled_est[idx], filled_est[idx + 1]
        if abs(prev_d - next_d) <= 60 and abs(cur_d - prev_d) > 100:
            diag_smooth[idx] = (prev_d + next_d) // 2

    checked_sub: Set[Tuple[int, int]] = set()
    dip_spans: List[Tuple[int, int, int]] = []
    win_diag_pairs: List[Tuple[int, int]] = []
    for ws, d_sm, alt_d in zip(w_starts, diag_smooth, alt_est):
        win_diag_pairs.append((ws, d_sm))
        if alt_d is not None and alt_d != d_sm:
            win_diag_pairs.append((ws, alt_d))
    for ws, d in win_diag_pairs:
        we = min(n, ws + win_len)
        if we - ws < 60:
            continue
        sub_starts = list(range(ws, we - 60 + 1, 25))
        if (we - 60) not in sub_starts:
            sub_starts.append(we - 60)
        d_bucket = d >> 5
        for sub_s in sub_starts:
            if (sub_s, d_bucket) in checked_sub:
                continue
            checked_sub.add((sub_s, d_bucket))
            q_sub_s = max(0, sub_s + d - 60)
            q_sub_e = min(m, sub_s + 60 + d + 60)
            if q_sub_e - q_sub_s < 60:
                continue
            bf_sub, _, _ = _best_ungapped_window_identity(
                r_norm[sub_s : sub_s + 60],
                q_norm[q_sub_s:q_sub_e],
                win_sz=60,
                max_diag=30,
            )
            if bf_sub < 50.0:
                if (
                    dip_spans
                    and sub_s <= dip_spans[-1][1] + 60
                    and abs(d - dip_spans[-1][2]) <= 60
                ):
                    prev_s, prev_e, prev_d = dip_spans[-1]
                    dip_spans[-1] = (prev_s, max(prev_e, sub_s + 60), (prev_d + d) // 2)
                else:
                    dip_spans.append((sub_s, sub_s + 60, d))

    for ds, de, d in dip_spans:
        rs = max(0, ds - 110)
        re = min(n, de + 110)
        qs = max(0, ds + d - 110)
        qe = min(m, de + d + 110)
        if _multiscale_ungapped_rc_hit(
            r_norm[rs:re],
            q_norm[qs:qe],
            r_full=r_norm,
            q_full=q_norm,
            r_off=rs,
            q_off=qs,
        ):
            return True

    return False


@lru_cache(maxsize=64)
def _ref_rc_11mer_info(r_norm: str) -> Tuple[Set[str], str, Set[str]]:
    km_rf = _extract_acgt_11mers(r_norm)
    rc_ref = reverse_complement(r_norm)
    km_rc_only = _extract_acgt_11mers(rc_ref) - km_rf
    return km_rf, rc_ref, km_rc_only


def _aligned_pair_has_no_diverged_runs(
    ra: str,
    qa: str,
    max_contig_run: int = 12,
    win_sz: int = 24,
    max_win_mm: int = 8,
) -> bool:
    """
    O(L) column scan verifying that `(ra, qa)` contains zero contiguous
    mismatch/gap runs of length >= `max_contig_run` and zero `win_sz`-column
    windows with >= `max_win_mm` mismatches/gaps.
    """
    n = min(len(ra), len(qa))
    if n == 0:
        return True
    contig_mm = 0
    win_mm = 0
    ring = [0] * win_sz
    r_idx = 0
    filled = 0
    for a, b in zip(ra, qa):
        is_mm = 1 if (a != b or a == "-" or b == "-") else 0
        if is_mm:
            contig_mm += 1
            if contig_mm >= max_contig_run:
                return False
        else:
            contig_mm = 0
        if filled < win_sz:
            ring[r_idx] = is_mm
            win_mm += is_mm
            filled += 1
        else:
            win_mm += is_mm - ring[r_idx]
            ring[r_idx] = is_mm
        if win_mm >= max_win_mm:
            return False
        r_idx = (r_idx + 1) % win_sz
    return True


def _detect_partial_or_short_inversion(
    ref_blk_seq: str,
    q_blk_seq: str,
    *,
    mafft_bin: str,
    fwd_ident: Optional[float] = None,
    aligned_pair: Optional[Tuple[str, str]] = None,
) -> Tuple[bool, str]:
    """
    Detects whole-block and partial inversions in short (<60 nt, >=24 nt) coding blocks
    as well as partial-gene inversions inside [qs, qe) even when intact flanks keep
    global forward identity >= 50% or the record carries an annotation (own_matched=True).
    """
    ref_len = len(ref_blk_seq)
    q_len = len(q_blk_seq)
    min_q = 15 if ref_len < 60 else 30
    if ref_len < 24 or q_len < min_q:
        return False, ""
    r_norm = ref_blk_seq.upper().replace("U", "T")
    q_norm = q_blk_seq.upper().replace("U", "T")
    if r_norm == q_norm:
        return False, ""
    acgt = {"A", "C", "G", "T"}
    min_q_acgt = 15 if ref_len < 60 else 21
    if sum(1 for c in r_norm if c in acgt) < 21 or sum(1 for c in q_norm if c in acgt) < min_q_acgt:
        return False, ""

    mafft_exe = resolve_executable(mafft_bin)

    # 1. Short (<60 nt) coding block whole-block & partial inversion checks
    if ref_len < 60:
        fi = fwd_ident
        if fi is None and aligned_pair is not None:
            ra, qa = aligned_pair
            cols = sum(1 for a, b in zip(ra, qa) if a != "-" or b != "-")
            mat = sum(1 for a, b in zip(ra, qa) if (a != "-" or b != "-") and a == b)
            fi = (100.0 * mat / cols) if cols > 0 else 0.0
        if fi is None or fi < 90.0:
            if q_len < ref_len:
                id_f = _semiglobal_nt_identity(q_norm, r_norm) * 100.0
                if id_f < 75.0:
                    id_r = _semiglobal_nt_identity(reverse_complement(q_norm), r_norm) * 100.0
                    min_id_r = 85.0 if q_len < 21 else 78.0
                    if id_r >= min_id_r and id_r >= id_f + 22.0:
                        return True, "short_block_inversion"
            else:
                id_f = _semiglobal_nt_identity(r_norm, q_norm) * 100.0
                if id_f < 80.0:
                    id_r = _semiglobal_nt_identity(r_norm, reverse_complement(q_norm)) * 100.0
                    if id_r >= 75.0 and id_r >= id_f + 20.0:
                        return True, "short_block_inversion"

            q_scan = q_norm[:240] if q_len > 240 else q_norm
            if len(q_scan) >= 24:
                rc_q_scan = reverse_complement(q_scan)
                for w in (48, 36, 30, 24):
                    if w > ref_len or w > len(q_scan):
                        continue
                    step = 3 if w <= 30 else 4
                    min_id_r_w = 78.0 if w < 36 else 75.0
                    starts_r = list(range(0, ref_len - w + 1, step))
                    if (ref_len - w) not in starts_r:
                        starts_r.append(ref_len - w)
                    for ws in starts_r:
                        r_sub = r_norm[ws : ws + w]
                        if sum(1 for c in r_sub if c in acgt) < 21:
                            continue
                        id_f_s = _semiglobal_nt_identity(r_sub, q_scan) * 100.0
                        if id_f_s < 75.0:
                            id_r_s = _semiglobal_nt_identity(r_sub, rc_q_scan) * 100.0
                            if id_r_s >= max(min_id_r_w, id_f_s + 22.0):
                                return True, "partial_gene_inversion"
        return False, ""

    if ref_len < 60 or q_len < 30:
        return False, ""

    # 2A. Clustered non-palindromic RC 11-mer window inside q_norm (fast O(L+Q), any block length)
    km_rf, rc_ref, km_rc_only = _ref_rc_11mer_info(r_norm)
    km_q = _extract_acgt_11mers(q_norm)
    shared_rc_only = km_rc_only & km_q
    if len(shared_rc_only) >= 6:
        rc_pos_map: Dict[str, List[int]] = {}
        for i in range(len(rc_ref) - 10):
            km = rc_ref[i : i + 11]
            if km in shared_rc_only:
                rc_pos_map.setdefault(km, []).append(ref_len - i - 11)
        q_rc_hits: List[Tuple[int, List[int]]] = []
        for p in range(q_len - 10):
            km = q_norm[p : p + 11]
            if km in rc_pos_map:
                q_rc_hits.append((p, rc_pos_map[km]))
        if len(q_rc_hits) >= 8:
            j0 = 0
            for j1 in range(len(q_rc_hits)):
                while q_rc_hits[j1][0] - q_rc_hits[j0][0] > 150:
                    j0 += 1
                hit_cnt = j1 - j0 + 1
                if hit_cnt < 8:
                    continue
                ws = q_rc_hits[j0][0]
                we = min(q_len, max(ws + 36, q_rc_hits[j1][0] + 11))
                q_win = q_norm[ws:we]
                fwd_cnt = sum(1 for p in range(len(q_win) - 10) if q_win[p : p + 11] in km_rf)
                if hit_cnt <= 2 * fwd_cnt:
                    continue
                r_pts = sorted(rp for idx in range(j0, j1 + 1) for rp in q_rc_hits[idx][1])
                mid = r_pts[len(r_pts) // 2]
                near_pts = [rp for rp in r_pts if abs(rp - mid) <= 200]
                if len(near_pts) >= 6:
                    rs = max(0, min(near_pts) - 5)
                    re = min(ref_len, max(near_pts) + 16)
                    if re - rs >= 30:
                        r_win = r_norm[rs:re]
                        id_f = _nw_nt_identity(r_win, q_win, mafft_bin=mafft_exe or mafft_bin) * 100.0
                        id_r = _nw_nt_identity(
                            r_win, reverse_complement(q_win), mafft_bin=mafft_exe or mafft_bin
                        ) * 100.0
                        if id_r >= 72.0 and id_r >= id_f + 25.0 and id_f < 60.0:
                            return True, "partial_gene_inversion"

    # 2B. Local low-forward-identity alignment windows across the FULL block span
    if fwd_ident is None or fwd_ident < 95.0:
        ra: Optional[str] = None
        qa: Optional[str] = None
        if aligned_pair is not None:
            ra, qa = aligned_pair
        elif mafft_exe and ref_len <= 5000 and q_len <= 5000:
            lo_blk = PairwiseLiftover(r_norm, q_norm, mafft_bin=mafft_exe)
            lo_blk._align()
            ra, qa = lo_blk._ref_aln, lo_blk._query_aln
        else:
            if _fallback_long_rc_scan(r_norm, q_norm):
                return True, "partial_gene_inversion"
            return False, ""

        n_cols = len(ra)
        cands: List[Tuple[float, int, int, str, str]] = []
        low_spans: List[Tuple[int, int]] = []
        for win_sz, step in ((240, 100), (120, 50), (60, 25)):
            if n_cols < 36:
                break
            starts = list(range(0, max(1, n_cols - win_sz + 1), step))
            last_s = max(0, n_cols - win_sz)
            if last_s not in starts:
                starts.append(last_s)
            for cs in starts:
                ce = min(n_cols, cs + win_sz)
                r_s = ra[cs:ce].replace("-", "")
                q_s = qa[cs:ce].replace("-", "")
                if sum(1 for c in r_s if c in acgt) < 30 or sum(1 for c in q_s if c in acgt) < 30:
                    continue
                cols = sum(1 for a, b in zip(ra[cs:ce], qa[cs:ce]) if a != "-" or b != "-")
                mat = sum(1 for a, b in zip(ra[cs:ce], qa[cs:ce]) if (a != "-" or b != "-") and a == b)
                wf = (100.0 * mat / cols) if cols > 0 else 0.0
                if wf < 45.0:
                    cands.append((wf, cs, win_sz, r_s, q_s))
                if wf < 50.0 and win_sz in (120, 60):
                    low_spans.append((cs, ce))

        if cands:
            if len(cands) <= 48:
                selected = cands
            else:
                seen_k: Set[Tuple[int, int]] = set()
                selected = []
                for item in sorted(cands, key=lambda x: (x[0], -x[2], x[1])):
                    k = (item[1], item[2])
                    if k not in seen_k:
                        seen_k.add(k)
                        selected.append(item)
                    if len(selected) >= 16:
                        break
                n_c = len(cands)
                for idx_s in range(32):
                    pos_s = (idx_s * (n_c - 1)) // 31
                    item = cands[pos_s]
                    k = (item[1], item[2])
                    if k not in seen_k:
                        seen_k.add(k)
                        selected.append(item)
            for wf, _cs, _wsz, r_s, q_s in selected:
                id_f = _nw_nt_identity(r_s, q_s, mafft_bin=mafft_exe or mafft_bin) * 100.0
                if id_f < 55.0:
                    id_r = _nw_nt_identity(
                        r_s, reverse_complement(q_s), mafft_bin=mafft_exe or mafft_bin
                    ) * 100.0
                    if id_r >= 70.0 and id_r >= max(wf, id_f) + 25.0:
                        return True, "partial_gene_inversion"

        # Multi-scale ungapped RC fallback across merged low-forward spans (60, 75, 120 nt)
        if low_spans:
            merged_spans: List[List[int]] = []
            for cs_l, ce_l in sorted(low_spans):
                p_s = max(0, cs_l - 60)
                p_e = min(n_cols, ce_l + 60)
                if merged_spans and p_s <= merged_spans[-1][1] + 60:
                    merged_spans[-1][1] = max(merged_spans[-1][1], p_e)
                else:
                    merged_spans.append([p_s, p_e])
            for ms, me in merged_spans:
                if _mapped_aligned_rc_hit(ra[ms:me], qa[ms:me]):
                    return True, "partial_gene_inversion"

    return False, ""


def _has_rc_homology(
    ref_blk_seq: str,
    q_feat_seq: str,
    mafft_bin: str = "mafft",
) -> bool:
    """
    Verifies genuine reverse-complement sequence homology between `q_feat_seq`
    and `ref_blk_seq` before firing `opposite_strand_cds_match` (prevents
    mislabeled GenBank gene names on opposite-strand CDSs from triggering false NON_COLLINEAR).
    """
    r_norm = ref_blk_seq.upper().replace("U", "T")
    q_norm = q_feat_seq.upper().replace("U", "T")
    if not r_norm or not q_norm:
        return False
    rc_q = reverse_complement(q_norm)
    rc_ref = reverse_complement(r_norm)
    ref_len = len(r_norm)
    q_len = len(q_norm)

    if ref_len < 60 or q_len < 60:
        if q_len <= ref_len:
            id_f = _semiglobal_nt_identity(q_norm, r_norm)
            id_r = _semiglobal_nt_identity(rc_q, r_norm)
        else:
            id_f = _semiglobal_nt_identity(r_norm, q_norm)
            id_r = _semiglobal_nt_identity(rc_ref, q_norm)
        return id_r >= 0.70 and id_r > id_f + 0.10

    km_ref_fwd = _extract_acgt_11mers(r_norm)
    km_ref_rc = _extract_acgt_11mers(rc_ref)
    km_q = _extract_acgt_11mers(q_norm)
    denom = max(1, min(len(km_ref_rc), len(km_q)))
    if len(km_ref_rc) >= 10 and len(km_q) >= 10:
        rc_k_cov = len(km_ref_rc & km_q) / denom
        fwd_k_cov = len(km_ref_fwd & km_q) / max(1, min(len(km_ref_fwd), len(km_q)))
        if rc_k_cov >= 0.15 and rc_k_cov > fwd_k_cov:
            return True

    def _aa_5mers(dna_s: str) -> Set[str]:
        out: Set[str] = set()
        for fr in (0, 1, 2):
            sub = dna_s[fr:]
            cod_len = (len(sub) // 3) * 3
            if cod_len >= 15:
                aa = translate_dna(sub[:cod_len], table=1, allow_partial=False)
                for i_a in range(len(aa) - 4):
                    km_a = aa[i_a : i_a + 5]
                    if "*" not in km_a and "X" not in km_a:
                        out.add(km_a)
        return out

    aa_rc_ref = _aa_5mers(rc_ref)
    aa_fwd_ref = _aa_5mers(r_norm)
    aa_q = _aa_5mers(q_norm)
    if aa_rc_ref and aa_q:
        aa_denom = max(1, min(len(aa_rc_ref), len(aa_q)))
        aa_rc_cov = len(aa_rc_ref & aa_q) / aa_denom
        aa_fwd_cov = len(aa_fwd_ref & aa_q) / max(1, min(len(aa_fwd_ref), len(aa_q)))
        if aa_rc_cov >= 0.15 and aa_rc_cov > aa_fwd_cov:
            return True

    if min(ref_len, q_len) / max(ref_len, q_len) >= 0.40 and max(ref_len, q_len) <= 5000:
        id_r = _nw_nt_identity(r_norm, rc_q, mafft_bin=mafft_bin)
        id_f = _nw_nt_identity(r_norm, q_norm, mafft_bin=mafft_bin)
        if id_r >= 0.55 and id_r > id_f + 0.05:
            return True
    elif min(ref_len, q_len) >= 60 and max(ref_len, q_len) <= 8000 and resolve_executable(mafft_bin):
        shorter, longer = (rc_ref, q_norm) if ref_len <= q_len else (rc_q, r_norm)
        lo_rc = PairwiseLiftover(longer, shorter, mafft_bin=mafft_bin, accuracy="fast")
        _rs, _re, ident_rc, cov_rc = lo_rc.aligned_query_span_identity()
        if ident_rc >= 55.0 and cov_rc >= 0.50:
            shorter_f = r_norm if ref_len <= q_len else q_norm
            lo_f = PairwiseLiftover(longer, shorter_f, mafft_bin=mafft_bin, accuracy="fast")
            _rsf, _ref, ident_f, cov_f = lo_f.aligned_query_span_identity()
            if ident_rc > (ident_f if cov_f >= 0.30 else 0.0) + 5.0:
                return True

    return False


def _detect_non_collinear_for_block(
    *,
    rec: ViralRecord,
    block: GenomeBlock,
    qs: int,
    qe: int,
    own_matched: bool,
    is_split_gene: bool,
    lacks_pri_union: bool,
    tier_label: str,
    lo_ident: float,
    ref_blk_seq: str,
    own_anchor_span: Optional[Tuple[int, int]],
    mafft_bin: str,
    aligned_pair: Optional[Tuple[str, str]] = None,
    intact_neighbor_spans: Optional[List[Tuple[int, int]]] = None,
) -> Tuple[bool, str]:
    if own_matched and not is_split_gene and own_anchor_span is not None:
        a_ps, a_pe = own_anchor_span
        if a_pe - a_ps >= 30 and (a_pe <= qs - 15 or a_ps >= qe + 15):
            return True, "anchor_order_inversion"
        if (
            not lacks_pri_union
            and qe > qs
            and aligned_pair is not None
            and (
                lo_ident >= 95.0
                or (
                    lo_ident >= 93.0
                    and abs((qe - qs) - len(ref_blk_seq)) <= max(3, int(0.02 * len(ref_blk_seq)))
                )
            )
            and _aligned_pair_has_no_diverged_runs(aligned_pair[0], aligned_pair[1])
        ):
            return False, ""
    if not is_split_gene and not lacks_pri_union:
        if qe > qs:
            inv_hit, inv_reason = _detect_partial_or_short_inversion(
                ref_blk_seq,
                rec.seq[qs:qe],
                mafft_bin=mafft_bin,
                fwd_ident=lo_ident,
                aligned_pair=aligned_pair,
            )
            if inv_hit:
                return True, inv_reason
        if len(ref_blk_seq) < 60 and qe >= qs and (qe - qs) <= 2 * len(ref_blk_seq):
            pad_q = min(24, max(12, len(ref_blk_seq) - (qe - qs) + 6))
            p_s = max(0, qs - pad_q)
            p_e = min(len(rec.seq), qe + pad_q)
            if p_e - p_s >= 15:
                inv_hit_p, inv_reason_p = _detect_partial_or_short_inversion(
                    ref_blk_seq,
                    rec.seq[p_s:p_e],
                    mafft_bin=mafft_bin,
                )
                if inv_hit_p:
                    return True, inv_reason_p
    if own_matched or is_split_gene or lacks_pri_union:
        return False, ""

    target_genes: List[str] = []
    if block.block_type == "CDS_OVERLAP" and block.metadata.get("priority_gene"):
        cand_genes = [block.metadata.get("priority_gene")]
    else:
        cand_genes = [
            block.metadata.get("priority_gene"),
            block.metadata.get("gene"),
            *(block.metadata.get("overlapping_genes") or []),
        ]
    for g in cand_genes:
        gs = str(g or "").strip()
        if gs and gs not in target_genes:
            target_genes.append(gs)

    if target_genes:
        for qf in rec.get_cds_features():
            if qf.strand == -block.strand and any(_feature_matches_name(qf, tg) for tg in target_genes):
                if qf.sub_locations:
                    q_feat_seq = "".join(rec.seq[s:e] for s, e in qf.sub_locations if e > s)
                else:
                    q_feat_seq = rec.seq[qf.start:qf.end]
                if _has_rc_homology(ref_blk_seq, q_feat_seq, mafft_bin=mafft_bin):
                    return True, "opposite_strand_cds_match"

    ref_len_b = len(ref_blk_seq)
    if ref_len_b < 60:
        return False, ""

    span_len = qe - qs
    if span_len >= int(0.40 * ref_len_b) and lo_ident < 50.0:
        lo_rc = PairwiseLiftover(ref_blk_seq, reverse_complement(rec.seq[qs:qe]), mafft_bin=mafft_bin)
        if lo_rc.compute_span_identity(0, ref_len_b) >= 70.0:
            return True, "opposite_strand_homology"

    is_suspect = (
        span_len <= 0
        or tier_label == "ABSENT_COLLAPSED"
        or span_len < 0.20 * ref_len_b
        or lo_ident < 45.0
    )
    if is_suspect:
        km_ref_fwd = _extract_acgt_11mers(ref_blk_seq)
        if len(km_ref_fwd) >= 20:
            km_ref_rc = _extract_acgt_11mers(reverse_complement(ref_blk_seq))
            flank_buf = ref_len_b + 150
            left_cut = max(0, qs - flank_buf)
            right_cut = min(len(rec.seq), qe + flank_buf)
            left_adjusted = False
            right_adjusted = False
            if intact_neighbor_spans:
                for n_s, n_e in intact_neighbor_spans:
                    if n_e - n_s < 30:
                        continue
                    if n_e <= qs and left_cut < n_s < qs:
                        span_km = _extract_acgt_11mers(rec.seq[n_s:n_e])
                        if len(km_ref_fwd & span_km) / len(km_ref_fwd) < 0.25:
                            if n_s > left_cut:
                                left_cut = n_s
                                left_adjusted = True
                    if n_s >= qe and qe < n_e < right_cut:
                        span_km = _extract_acgt_11mers(rec.seq[n_s:n_e])
                        if len(km_ref_fwd & span_km) / len(km_ref_fwd) < 0.25:
                            if n_e < right_cut:
                                right_cut = n_e
                                right_adjusted = True
            left_u = rec.seq[:left_cut]
            right_u = rec.seq[right_cut:]
            if left_adjusted or right_adjusted:
                km_out_fwd: Set[str] = set()
                if left_adjusted:
                    km_out_fwd |= _extract_acgt_11mers(left_u)
                else:
                    km_out_fwd |= _outside_far_fwd_kmers(km_ref_fwd, left_u, "", ref_len_b)
                if right_adjusted:
                    km_out_fwd |= _extract_acgt_11mers(right_u)
                else:
                    km_out_fwd |= _outside_far_fwd_kmers(km_ref_fwd, "", right_u, ref_len_b)
            else:
                km_out_fwd = _outside_far_fwd_kmers(km_ref_fwd, left_u, right_u, ref_len_b)
            km_out_rc = _extract_acgt_11mers(left_u) | _extract_acgt_11mers(right_u)
            c_fwd = (len(km_ref_fwd & km_out_fwd) / len(km_ref_fwd)) if km_out_fwd else 0.0
            c_rc = (len(km_ref_rc & km_out_rc) / max(1, len(km_ref_rc))) if (km_ref_rc and km_out_rc) else 0.0
            if max(c_fwd, c_rc) >= 0.25:
                return True, "displaced_coding_region"

    return False, ""


def _lift_feature_for_unannotated_record(
    f: FeatureSpan,
    lo: PairwiseLiftover,
    ref_seq_len: int,
    q_seq_len: int,
    circular: bool,
) -> Optional[FeatureSpan]:
    if f.feature_type == "source":
        return None
    if f.sub_locations:
        mapped_subs = [lo.map_ref_span(s, e) for s, e in f.sub_locations]
        kept_subs = [(s, e) for s, e in mapped_subs if e > s]
        if not kept_subs:
            return None
        qs = min(s for s, _ in kept_subs)
        qe = max(e for _, e in kept_subs)
        q_subs = kept_subs if len(kept_subs) > 1 else []
        orig_wrap = (
            is_origin_wrapped_feature(f, seq_len=ref_seq_len, circular=circular)
            and len(kept_subs) == len(f.sub_locations)
        )
    else:
        qs, qe = lo.map_ref_span(f.start, f.end)
        if qe <= qs:
            return None
        q_subs = []
        orig_wrap = False

    phase = resolve_feature_bio_5p_phase(f, seq_len=ref_seq_len, circular=circular)
    if f.feature_type == "CDS" and qe > qs:
        ref_segs = _extract_cds_segments(f, seq_len=ref_seq_len, circular=circular)
        truncated_subs = bool(f.sub_locations and len(q_subs) < len(f.sub_locations))
        if f.strand == -1:
            ref_5p_m1 = lo.map_query_position(qe - 1) + 1
            if qe == q_seq_len or truncated_subs or (ref_segs and ref_5p_m1 < ref_segs[0][1] - 2):
                matched_seg = next(
                    ((ps_k, pe_k, fo_k, sp_k) for ps_k, pe_k, fo_k, sp_k in ref_segs if ps_k <= ref_5p_m1 - 1 < pe_k),
                    None,
                )
                if matched_seg is None and ref_segs:
                    matched_seg = min(ref_segs, key=lambda seg: min(abs((ref_5p_m1 - 1) - seg[0]), abs(ref_5p_m1 - seg[1])))
                if matched_seg is not None:
                    _, _, fo_k, sp_k = matched_seg
                    codon_pos = (fo_k - ref_5p_m1 - sp_k) % 3
                    phase = (3 - codon_pos) % 3
        else:
            ref_5p_p1 = lo.map_query_position(qs)
            if qs == 0 or truncated_subs or (ref_segs and ref_5p_p1 > ref_segs[0][0] + 2):
                matched_seg = next(
                    ((ps_k, pe_k, fo_k, sp_k) for ps_k, pe_k, fo_k, sp_k in ref_segs if ps_k <= ref_5p_p1 < pe_k),
                    None,
                )
                if matched_seg is None and ref_segs:
                    matched_seg = min(ref_segs, key=lambda seg: min(abs(ref_5p_p1 - seg[0]), abs(ref_5p_p1 - seg[1])))
                if matched_seg is not None:
                    _, _, fo_k, sp_k = matched_seg
                    codon_pos = (ref_5p_p1 - fo_k - sp_k) % 3
                    phase = (3 - codon_pos) % 3

    return FeatureSpan(
        feature_type=f.feature_type,
        start=qs,
        end=qe,
        strand=f.strand,
        qualifiers={k: list(v) for k, v in f.qualifiers.items()},
        is_partial_start=f.is_partial_start or (qs == 0 and f.start > 0),
        is_partial_end=f.is_partial_end or (qe == q_seq_len and f.end < ref_seq_len),
        sub_locations=q_subs,
        phase=phase,
        origin_wrapped=orig_wrap,
    )


def _feature_matches_name(feat: FeatureSpan, target: str) -> bool:
    if feat.gene_name == target:
        return True
    for k in ("gene", "gene_name", "Name", "name", "product", "standard_name", "note", "locus_tag", "ID", "id"):
        if target in feat.qualifiers.get(k, []):
            return True
    return False


_NON_ALNUM_RE = re.compile(r"[^a-z0-9]")
_GENERIC_GENE_PREFIXES = ("hypothetical", "unnamed", "unknown", "cds_", "gp_")
_GENERIC_GENE_TOKENS = frozenset({"?", "protein", "polyprotein", "orf"})


def _normalize_gene_token(name: str) -> str:
    return _NON_ALNUM_RE.sub("", name.strip().lower())


def _is_generic_gene_label(name: str) -> bool:
    low = name.strip().lower()
    if not low or low in _GENERIC_GENE_TOKENS:
        return True
    return low.startswith(_GENERIC_GENE_PREFIXES)


def _safe_gene_edit_distance_le_1(a: str, b: str) -> bool:
    """
    Returns True iff normalized alphanumeric tokens (len >= 4) have Damerau-Levenshtein
    edit distance <= 1, explicitly excluding trailing gene-index/paralog differences
    (e.g., ORF1a/ORF1b, ORF3/ORF6, ORF3/ORF3a, NS4A/NS4B, UL10/UL11).
    """
    na = _normalize_gene_token(a)
    nb = _normalize_gene_token(b)
    if len(na) < 4 or len(nb) < 4:
        return False
    if na == nb:
        return True
    if abs(len(na) - len(nb)) > 1:
        return False

    if len(na) == len(nb):
        diffs = [i for i in range(len(na)) if na[i] != nb[i]]
        if len(diffs) == 1:
            i = diffs[0]
            if i == len(na) - 1:
                return False
            if i >= len(na) - 2 and (
                na[i].isdigit() or nb[i].isdigit() or na[-1].isdigit() or nb[-1].isdigit()
            ):
                return False
            return True
        if len(diffs) == 2:
            i0, i1 = diffs
            if i1 == i0 + 1 and na[i0] == nb[i1] and na[i1] == nb[i0]:
                if na[i0].isdigit() or na[i1].isdigit():
                    return False
                return True
        return False

    shorter, longer = (na, nb) if len(na) < len(nb) else (nb, na)
    diff_idx = len(shorter)
    for idx in range(len(shorter)):
        if shorter[idx] != longer[idx]:
            diff_idx = idx
            break
    if shorter[diff_idx:] != longer[diff_idx + 1 :]:
        return False
    if diff_idx == len(shorter):
        return False
    if longer[diff_idx].isdigit():
        return False
    if diff_idx >= len(shorter) - 1 and diff_idx > 0 and shorter[diff_idx - 1].isdigit():
        return False
    return True


def _extract_gene_tokens(feat: FeatureSpan) -> List[str]:
    tokens: List[str] = []
    seen: Set[str] = set()
    if feat.gene_name:
        g = feat.gene_name.strip()
        if g and not _is_generic_gene_label(g):
            tokens.append(g)
            seen.add(g)
    for k in ("gene", "gene_name", "Name", "name", "standard_name", "locus_tag"):
        for val in feat.qualifiers.get(k, ()):
            v = str(val).strip()
            if v and v not in seen and not _is_generic_gene_label(v):
                tokens.append(v)
                seen.add(v)
    return tokens


def _features_match_exact_or_safe_fuzzy(feat_a: FeatureSpan, feat_b: FeatureSpan) -> bool:
    if feat_a.gene_name and not _is_generic_gene_label(feat_a.gene_name):
        if _feature_matches_name(feat_b, feat_a.gene_name):
            return True
    if feat_b.gene_name and not _is_generic_gene_label(feat_b.gene_name):
        if _feature_matches_name(feat_a, feat_b.gene_name):
            return True
    toks_a = _extract_gene_tokens(feat_a)
    toks_b = _extract_gene_tokens(feat_b)
    if not toks_a or not toks_b:
        return False
    norm_a = {_normalize_gene_token(t) for t in toks_a} - {""}
    norm_b = {_normalize_gene_token(t) for t in toks_b} - {""}
    if norm_a & norm_b:
        return True
    for ta in toks_a:
        for tb in toks_b:
            if _safe_gene_edit_distance_le_1(ta, tb):
                return True
    return False


def _extract_cds_segments(
    feat: FeatureSpan,
    seq_len: Optional[int] = None,
    circular: bool = False,
) -> List[Tuple[int, int, int, int]]:
    """
    Returns list of (phys_start, phys_end, frame_origin, seg_phase) per CDS sub-segment
    in 5'->3' coding order, propagating cumulative phase across joined/spliced/slippage
    and circular origin-wrapped exons.
    For strand == 1, frame_origin is sub_s (genomic left).
    For strand == -1, frame_origin is sub_e (genomic right = 5' coding end).
    """
    if feat.sub_locations and len(feat.sub_locations) > 1:
        ordered_subs = [
            feat.sub_locations[i]
            for i in bio_order_indices(feat, seq_len=seq_len, circular=circular)
        ]
        eff_phase = resolve_feature_bio_5p_phase(feat, seq_len=seq_len, circular=circular)
        adj: List[Tuple[int, int, int, int]] = []
        cum_nt = 0
        if feat.strand == -1:
            for sub_i, (sub_s, sub_e) in enumerate(ordered_subs):
                seg_phase = (eff_phase - cum_nt) % 3
                phys_e = sub_e
                if sub_i > 0:
                    prev_s, _prev_e = ordered_subs[sub_i - 1]
                    is_wrap_seam = (
                        prev_s == 0
                        and seq_len is not None
                        and seq_len > 0
                        and sub_e == seq_len
                    )
                    if not is_wrap_seam and 0 < sub_e - prev_s <= 2:
                        phys_e = prev_s
                adj.append((sub_s, phys_e, sub_e, seg_phase))
                cum_nt += max(0, sub_e - sub_s)
        else:
            for sub_i, (sub_s, sub_e) in enumerate(ordered_subs):
                seg_phase = (eff_phase - cum_nt) % 3
                phys_s = sub_s
                if sub_i > 0:
                    _prev_s, prev_e = ordered_subs[sub_i - 1]
                    is_wrap_seam = (
                        seq_len is not None
                        and seq_len > 0
                        and prev_e == seq_len
                        and sub_s == 0
                    )
                    if not is_wrap_seam and 0 < prev_e - sub_s <= 2:
                        phys_s = prev_e
                adj.append((phys_s, sub_e, sub_s, seg_phase))
                cum_nt += max(0, sub_e - sub_s)
        return adj
    s, e = feat.sub_locations[0] if len(feat.sub_locations) == 1 else (feat.start, feat.end)
    frame_origin = e if feat.strand == -1 else s
    return [(s, e, frame_origin, feat.phase % 3)]


def _slice_seg_bio_coding_nt(
    seq: str,
    strand: int,
    q_ps: int,
    q_pe: int,
    q_fo: int,
    q_sp: int,
) -> str:
    """
    Extracts biological 5'->3' nucleotide sequence for a CDS sub-segment `[q_ps, q_pe)`
    and trims leading partial-codon overhang using exact frame at the 5' physical edge.
    """
    raw_sub = seq[q_ps:q_pe]
    bio_nt = reverse_complement(raw_sub) if strand == -1 else raw_sub
    fr = (q_fo - q_pe - q_sp) % 3 if strand == -1 else (q_ps - q_fo - q_sp) % 3
    trim = (3 - fr) % 3
    if trim > 0:
        bio_nt = bio_nt[trim:]
    return bio_nt


def _detect_split_gene_spans(
    ref_cds_features: List[FeatureSpan],
    ref_adj_subs: Dict[int, List[Tuple[int, int, int, int]]],
    lo: PairwiseLiftover,
    query_features: List[FeatureSpan],
    query_seq_len: Optional[int] = None,
    circular: bool = False,
    check_ref_coverage: bool = False,
) -> Dict[Tuple[int, int], Tuple[int, int, str]]:
    """
    Detects reference CDS segments that correspond to two or more sequential split
    query CDS features (e.g., WPDV NC_026811 GP4 + GP5 matching MN508192 GP4).
    Returns mapping `(feat_idx, sub_idx) -> (outer_q_start, outer_q_end, combined_gene_name)`.
    """
    query_segs: List[Tuple[FeatureSpan, int, int, int]] = []
    for q_feat in query_features:
        for _sub_i, (q_phys_s, q_phys_e, _q_fs, _q_sp) in enumerate(
            _extract_cds_segments(q_feat, seq_len=query_seq_len, circular=circular)
        ):
            if q_phys_e > q_phys_s:
                query_segs.append((q_feat, q_feat.strand, q_phys_s, q_phys_e))

    split_spans: Dict[Tuple[int, int], Tuple[int, int, str]] = {}
    for feat_idx, ref_feat in enumerate(ref_cds_features):
        for sub_idx, (phys_s, phys_e, _fs, _sp) in enumerate(ref_adj_subs[feat_idx]):
            ls, le = lo.map_ref_span(phys_s, phys_e)
            if le <= ls:
                continue
            ref_span_len = max(1, le - ls)
            ref_orig_len = max(1, phys_e - phys_s)
            parts: List[Tuple[FeatureSpan, int, int]] = []
            for q_feat, q_strand, qps, qpe in query_segs:
                if q_strand != ref_feat.strand:
                    continue
                ov = max(0, min(qpe, le) - max(qps, ls))
                if ov <= 0:
                    continue
                q_len = max(1, qpe - qps)
                if (ov / q_len) >= 0.70 and (ov / ref_span_len) >= 0.20:
                    if check_ref_coverage:
                        paired_ref, _ = lo.aligned_ref_coverage_for_query_span(
                            qps, qpe, ref_bounds=(phys_s, phys_e)
                        )
                        if (paired_ref / q_len) < 0.40:
                            continue
                    if (ov / ref_span_len) >= 0.80:
                        parts = []
                        break
                    parts.append((q_feat, qps, qpe))
            if len(parts) < 2:
                continue
            if check_ref_coverage and sum(qpe - qps for _, qps, qpe in parts) > 1.35 * ref_orig_len:
                continue
            parts.sort(key=lambda x: (x[1], x[2]))
            # Compute covered union length inside [ls, le)
            intervals = sorted((max(ls, s), min(le, e)) for _, s, e in parts)
            union_cov = 0
            cur_s, cur_e = intervals[0]
            for s, e in intervals[1:]:
                if s <= cur_e:
                    cur_e = max(cur_e, e)
                else:
                    union_cov += cur_e - cur_s
                    cur_s, cur_e = s, e
            union_cov += cur_e - cur_s
            first_f, first_s, first_e = parts[0]
            last_f, last_s, last_e = parts[-1]
            if (
                len({id(f) for f, _, _ in parts}) >= 2
                and (union_cov / ref_span_len) >= 0.80
                and first_s < last_s
                and first_e < last_e
            ):
                split_spans[(feat_idx, sub_idx)] = (
                    min(s for _, s, _ in parts),
                    max(e for _, _, e in parts),
                    f"{first_f.gene_name}+{last_f.gene_name}",
                )
    return split_spans


def _is_distinct_alt_frame_orf(
    lo: PairwiseLiftover,
    ref_feat: FeatureSpan,
    phys_s: int,
    phys_e: int,
    r_fo: int,
    r_sp: int,
    q_feat: FeatureSpan,
    q_phys_s: int,
    q_phys_e: int,
    q_fo: int,
    q_sp: int,
    genetic_code: int = 1,
) -> bool:
    """Returns True when query CDS segment is an intact alternative-frame ORF distinct from ref CDS."""
    if ref_feat.strand != q_feat.strand:
        return False
    ls, le = lo.map_ref_span(phys_s, phys_e)
    if (min(q_phys_e, le) - max(q_phys_s, ls)) < 15:
        return False
    if _has_same_frame_overlap(
        lo, phys_s, phys_e, r_fo, r_sp, ref_feat.strand,
        q_phys_s, q_phys_e, q_fo, q_sp, q_feat.strand,
    ):
        return False
    if (
        ref_feat.gene_name
        and q_feat.gene_name
        and (
            _feature_matches_name(q_feat, ref_feat.gene_name)
            or _feature_matches_name(ref_feat, q_feat.gene_name)
        )
    ):
        return False
    q_bio_nt = _slice_seg_bio_coding_nt(
        lo.query_seq, q_feat.strand, q_phys_s, q_phys_e, q_fo, q_sp
    )
    if len(q_bio_nt) < 15:
        return False
    if not q_feat.sub_locations and len(q_bio_nt) % 3 != 0:
        return False
    q_cod_nt = q_bio_nt[: (len(q_bio_nt) // 3) * 3]
    q_aa_full = translate_dna(q_cod_nt, table=genetic_code, allow_partial=False)
    has_term = (
        len(q_bio_nt) % 3 == 0
        and len(q_cod_nt) >= 3
        and is_stop_codon(q_cod_nt[-3:], table=genetic_code, allow_ambiguous=True)
    )
    q_istops = q_aa_full[:-1].count("*") if (has_term and q_aa_full.endswith("*")) else q_aa_full.count("*")
    if q_istops > 0:
        return False
    ref_bio_nt = _slice_seg_bio_coding_nt(
        lo.ref_seq, ref_feat.strand, phys_s, phys_e, r_fo, r_sp
    )
    ref_cod_nt = ref_bio_nt[: (len(ref_bio_nt) // 3) * 3]
    ref_aa = translate_dna(ref_cod_nt, table=genetic_code, allow_partial=False).rstrip("*")
    q_aa = q_aa_full.rstrip("*")
    return _nw_aa_identity(ref_aa, q_aa) < 0.50


def _match_cds_segments_by_overlap(
    ref_cds_features: List[FeatureSpan],
    ref_adj_subs: Dict[int, List[Tuple[int, int, int, int]]],
    lo: PairwiseLiftover,
    query_features: List[FeatureSpan],
    excluded_keys: Optional[Set[Tuple[int, int]]] = None,
    query_seq_len: Optional[int] = None,
    circular: bool = False,
    check_ref_coverage: bool = False,
    genetic_code: int = 1,
) -> Dict[Tuple[int, int], Tuple[FeatureSpan, int, int, int, int, int]]:
    """
    Matches reference CDS sub-segments to query CDS sub-segments via mutual coordinate
    overlap (>= 0.5 of both query segment and lifted reference segment, same strand).
    """
    query_segs: List[Tuple[FeatureSpan, int, int, int, int, int]] = []
    for q_feat in query_features:
        for q_sub_idx, (q_phys_s, q_phys_e, q_frame_s, q_seg_phase) in enumerate(
            _extract_cds_segments(q_feat, seq_len=query_seq_len, circular=circular)
        ):
            if q_phys_e > q_phys_s:
                query_segs.append((q_feat, q_sub_idx, q_phys_s, q_phys_e, q_frame_s, q_seg_phase))

    candidates: List[Tuple[float, int, Tuple[int, int], int]] = []
    for feat_idx, ref_feat in enumerate(ref_cds_features):
        for sub_idx, (phys_s, phys_e, _fs, _sp) in enumerate(ref_adj_subs[feat_idx]):
            if excluded_keys and (feat_idx, sub_idx) in excluded_keys:
                continue
            ls, le = lo.map_ref_span(phys_s, phys_e)
            if le <= ls:
                continue
            ref_span_len = max(1, le - ls)
            ref_orig_len = max(1, phys_e - phys_s)
            for q_idx, (q_feat, _q_sub_idx, q_phys_s, q_phys_e, _q_fs, _q_sp) in enumerate(query_segs):
                if q_feat.strand != ref_feat.strand:
                    continue
                ov = max(0, min(q_phys_e, le) - max(q_phys_s, ls))
                if ov <= 0:
                    continue
                q_len = max(1, q_phys_e - q_phys_s)
                matched_std = (ov / q_len) >= 0.5 and (ov / ref_span_len) >= 0.5
                matched_orig = (
                    check_ref_coverage
                    and not matched_std
                    and (ov / q_len) >= 0.5
                    and (ov / ref_orig_len) >= 0.5
                )
                matched_trunc_ortholog = False
                if not matched_std and not matched_orig and ov >= 30:
                    shared_5p = (
                        abs(q_phys_e - le) <= 15
                        if ref_feat.strand == -1
                        else abs(q_phys_s - ls) <= 15
                    )
                    if ((ov / q_len) >= 0.35 or shared_5p) and _features_match_exact_or_safe_fuzzy(
                        ref_feat, q_feat
                    ):
                        if _has_same_frame_overlap(
                            lo,
                            phys_s,
                            phys_e,
                            _fs,
                            _sp,
                            ref_feat.strand,
                            q_phys_s,
                            q_phys_e,
                            _q_fs,
                            _q_sp,
                            q_feat.strand,
                        ):
                            matched_trunc_ortholog = True

                if matched_std or matched_orig or matched_trunc_ortholog:
                    if check_ref_coverage:
                        if not matched_trunc_ortholog and _is_distinct_alt_frame_orf(
                            lo,
                            ref_feat,
                            phys_s,
                            phys_e,
                            _fs,
                            _sp,
                            q_feat,
                            q_phys_s,
                            q_phys_e,
                            _q_fs,
                            _q_sp,
                            genetic_code=genetic_code,
                        ):
                            continue
                        paired_ref, _ = lo.aligned_ref_coverage_for_query_span(
                            q_phys_s, q_phys_e, ref_bounds=(phys_s, phys_e)
                        )
                        if paired_ref < 0.45 * min(q_len, ref_orig_len):
                            continue
                        base_score = min(ov, paired_ref) / max(q_len, ref_orig_len)
                        if matched_std:
                            score = base_score
                        elif matched_orig:
                            score = 0.99 * base_score
                        else:
                            score = 0.95 * base_score
                        candidates.append((score, paired_ref, (feat_idx, sub_idx), q_idx))
                    else:
                        union_len = max(1, max(q_phys_e, le) - min(q_phys_s, ls))
                        jaccard = ov / union_len
                        score = jaccard if matched_std else 0.95 * jaccard
                        candidates.append((score, ov, (feat_idx, sub_idx), q_idx))

    pair_seg_hits: Dict[Tuple[int, int], Set[int]] = defaultdict(set)
    for _sc, _pr, (fi, si), q_idx in candidates:
        pair_seg_hits[(fi, id(query_segs[q_idx][0]))].add(si)

    enriched: List[Tuple[int, int, float, int, Tuple[int, int], int]] = []
    for sc, pr, (fi, si), q_idx in candidates:
        qf = query_segs[q_idx][0]
        rf = ref_cds_features[fi]
        is_multi_seg = (
            1
            if (
                len(ref_adj_subs[fi]) >= 2
                and len(qf.sub_locations) >= 2
                and len(pair_seg_hits[(fi, id(qf))]) >= 2
            )
            else 0
        )
        is_prf = (
            1
            if (is_multi_seg and rf.has_ribosomal_slippage and qf.has_ribosomal_slippage)
            else 0
        )
        enriched.append((is_prf, is_multi_seg, sc, pr, (fi, si), q_idx))

    enriched.sort(key=lambda item: (item[0], item[1], item[2], item[3]), reverse=True)
    matched: Dict[Tuple[int, int], Tuple[FeatureSpan, int, int, int, int, int]] = {}
    used_q: Set[int] = set()
    for _iprf, _imulti, _jacc, _ov, ref_key, q_idx in enriched:
        if ref_key in matched or q_idx in used_q:
            continue
        matched[ref_key] = query_segs[q_idx]
        used_q.add(q_idx)
    return matched


def _identify_prf_breakpoints(
    cds_features: List[FeatureSpan],
    adjusted_sub_locs: Dict[int, List[Tuple[int, int, int, int]]],
    ref_len: int,
    circular: bool = False,
) -> Tuple[Dict[int, Set[int]], Dict[Tuple[int, int], Tuple[int, int]]]:
    """
    Identifies internal ribosomal-slippage (PRF) breakpoints across reference CDSs.
    Returns:
      - `prf_bp_feats`: mapping `bp -> set of feat_idx` having an internal PRF join at `bp`.
      - `prf_3p_bp_by_seg`: mapping `(feat_idx, sub_idx) -> (bp, next_sub_idx)` when segment
        `sub_idx` ends (in 5'->3' coding order) at an internal PRF breakpoint `bp`.
    """
    prf_bp_feats: Dict[int, Set[int]] = defaultdict(set)
    prf_3p_bp_by_seg: Dict[Tuple[int, int], Tuple[int, int]] = {}
    for feat_idx, f in enumerate(cds_features):
        segs = adjusted_sub_locs.get(feat_idx) or []
        if len(segs) < 2 or not f.has_ribosomal_slippage:
            continue
        subs_raw = f.sub_locations
        if len(subs_raw) != len(segs):
            continue
        ordered_idx = bio_order_indices(f, seq_len=ref_len, circular=circular)
        for pos_i in range(len(segs) - 1):
            ps_a, pe_a, _fo_a, _sp_a = segs[pos_i]
            ps_b, pe_b, _fo_b, _sp_b = segs[pos_i + 1]
            rs_a, re_a = subs_raw[ordered_idx[pos_i]]
            rs_b, re_b = subs_raw[ordered_idx[pos_i + 1]]
            if f.strand == -1:
                is_wrap = rs_b > re_a and (re_a == 0 or rs_b == ref_len)
                if is_wrap:
                    continue
                if abs(rs_a - re_b) <= 2 or (rs_a == re_b and f.has_ribosomal_slippage):
                    bp_a = max(0, min(ps_a, ref_len))
                    bp_b = max(0, min(pe_b, ref_len))
                    prf_bp_feats[bp_a].add(feat_idx)
                    prf_bp_feats[bp_b].add(feat_idx)
                    prf_3p_bp_by_seg[(feat_idx, pos_i)] = (bp_a, pos_i + 1)
            else:
                is_wrap = rs_b < rs_a and (re_a == ref_len or rs_b == 0)
                if is_wrap:
                    continue
                if abs(re_a - rs_b) <= 2 or (re_a == rs_b and f.has_ribosomal_slippage):
                    bp_a = max(0, min(pe_a, ref_len))
                    bp_b = max(0, min(ps_b, ref_len))
                    prf_bp_feats[bp_a].add(feat_idx)
                    prf_bp_feats[bp_b].add(feat_idx)
                    prf_3p_bp_by_seg[(feat_idx, pos_i)] = (bp_a, pos_i + 1)
    return dict(prf_bp_feats), prf_3p_bp_by_seg


def _prf_raw_lifted_is_clean(
    *,
    rec_seq: str,
    strand: int,
    bp: int,
    raw_pos: int,
    best_coord: int,
    feat_idx: int,
    sub_i: int,
    adjusted_sub_locs: Dict[int, List[Tuple[int, int, int, int]]],
    seg_anchors: Dict[Tuple[int, int], Tuple[str, int, FeatureSpan, int, int, int, int, int]],
    genetic_code: int = 1,
) -> bool:
    """
    Returns True when `raw_pos` (lifted homologous PRF site) is within <= 60 nt of a
    multi-segment query feature's drifted join offset `best_coord`, preserves both part1
    and part2 reading frames at the breakpoint, and yields 0 premature stop codons in both.
    """
    if raw_pos == best_coord or abs(best_coord - raw_pos) > 60:
        return False
    segs = adjusted_sub_locs.get(feat_idx) or []
    if sub_i < 0 or sub_i + 1 >= len(segs):
        return False
    anc1 = seg_anchors.get((feat_idx, sub_i))
    anc2 = seg_anchors.get((feat_idx, sub_i + 1))
    if anc1 is None or anc2 is None:
        return False
    qf1, _qsi1, qps1, qpe1, qfo1, qsp1 = anc1[2:]
    qf2, _qsi2, qps2, qpe2, qfo2, qsp2 = anc2[2:]
    if len(qf1.sub_locations) < 2 and not qf1.has_ribosomal_slippage:
        return False
    if len(qf2.sub_locations) < 2 and not qf2.has_ribosomal_slippage:
        return False
    _rps1, _rpe1, rfo1, rsp1 = segs[sub_i]
    _rps2, _rpe2, rfo2, rsp2 = segs[sub_i + 1]
    is_last_seg2 = (sub_i + 1) == (len(segs) - 1)

    if strand == -1:
        if qpe1 - raw_pos < 3 or raw_pos - qps2 < 3:
            return False
        ref_p1_end_rem = (rfo1 - bp - rsp1) % 3
        ref_p2_start_fr = (rfo2 - bp - rsp2) % 3
        q_p1_end_rem = (qfo1 - raw_pos - qsp1) % 3
        q_p2_start_fr = (qfo2 - raw_pos - qsp2) % 3
        if q_p1_end_rem != ref_p1_end_rem or q_p2_start_fr != ref_p2_start_fr:
            return False
        nt1 = _slice_seg_bio_coding_nt(rec_seq, -1, raw_pos, qpe1, qfo1, qsp1)
        nt2 = _slice_seg_bio_coding_nt(rec_seq, -1, qps2, raw_pos, qfo2, qsp2)
    else:
        if raw_pos - qps1 < 3 or qpe2 - raw_pos < 3:
            return False
        ref_p1_end_rem = (bp - rfo1 - rsp1) % 3
        ref_p2_start_fr = (bp - rfo2 - rsp2) % 3
        q_p1_end_rem = (raw_pos - qfo1 - qsp1) % 3
        q_p2_start_fr = (raw_pos - qfo2 - qsp2) % 3
        if q_p1_end_rem != ref_p1_end_rem or q_p2_start_fr != ref_p2_start_fr:
            return False
        nt1 = _slice_seg_bio_coding_nt(rec_seq, 1, qps1, raw_pos, qfo1, qsp1)
        nt2 = _slice_seg_bio_coding_nt(rec_seq, 1, raw_pos, qpe2, qfo2, qsp2)

    cod1 = nt1[: (len(nt1) // 3) * 3]
    if len(cod1) >= 3:
        aa1 = translate_dna(cod1, table=genetic_code, allow_partial=False)
        if "*" in aa1:
            return False
    cod2 = nt2[: (len(nt2) // 3) * 3]
    if len(cod2) >= 3:
        aa2 = translate_dna(cod2, table=genetic_code, allow_partial=False)
        has_term = (
            is_last_seg2
            and len(nt2) % 3 == 0
            and is_stop_codon(cod2[-3:], table=genetic_code, allow_ambiguous=True)
        )
        istops2 = aa2[:-1].count("*") if (has_term and aa2.endswith("*")) else aa2.count("*")
        if istops2 > 0:
            return False
    return True


def _nw_aa_identity(aa1: str, aa2: str) -> float:
    """Computes global Needleman-Wunsch identity fraction using BLOSUM62."""
    s1 = aa1.rstrip("*")
    s2 = aa2.rstrip("*")
    if not s1 or not s2:
        return 0.0
    if s1 == s2:
        return 1.0
    n, m = len(s1), len(s2)
    if min(n, m) / max(n, m) < 0.25:
        return 0.0
    gap = -4
    neg_inf = -10**9
    band = max(40, abs(n - m) + 30) if n * m > 40000 else max(n, m) + 1
    dp: List[Dict[int, int]] = [{} for _ in range(n + 1)]
    bt: List[Dict[int, int]] = [{} for _ in range(n + 1)]  # 0: diag, 1: up, 2: left
    dp[0][0] = 0
    for j in range(1, min(m, band) + 1):
        dp[0][j] = j * gap
        bt[0][j] = 2
    for i in range(1, n + 1):
        j_lo = max(0, i - band)
        j_hi = min(m, i + band)
        row_dp = dp[i]
        prev_dp = dp[i - 1]
        row_bt = bt[i]
        ch1 = s1[i - 1]
        for j in range(j_lo, j_hi + 1):
            best_sc = neg_inf
            best_dir = 0
            if j > 0 and (j - 1) in prev_dp:
                sc_d = prev_dp[j - 1] + blosum62_score(ch1, s2[j - 1])
                best_sc = sc_d
                best_dir = 0
            if j in prev_dp:
                sc_u = prev_dp[j] + gap
                if sc_u > best_sc:
                    best_sc = sc_u
                    best_dir = 1
            if j > j_lo and (j - 1) in row_dp:
                sc_l = row_dp[j - 1] + gap
                if sc_l > best_sc:
                    best_sc = sc_l
                    best_dir = 2
            row_dp[j] = best_sc
            row_bt[j] = best_dir

    if m not in dp[n]:
        return 0.0
    matches = 0
    i, j = n, m
    while i > 0 or j > 0:
        d = bt[i].get(j, 0)
        if d == 0:
            if s1[i - 1] == s2[j - 1]:
                matches += 1
            i -= 1
            j -= 1
        elif d == 1:
            i -= 1
        else:
            j -= 1
    return matches / max(n, m)


def _nw_nt_identity(nt1: str, nt2: str, mafft_bin: str = "mafft") -> float:
    """Computes global nucleotide identity fraction (banded NW for <=500 nt, MAFFT for longer)."""
    s1 = nt1.upper()
    s2 = nt2.upper()
    if not s1 or not s2:
        return 0.0
    if s1 == s2:
        return 1.0
    n, m = len(s1), len(s2)
    if min(n, m) / max(n, m) < 0.25:
        return 0.0
    if n * m > 250000:
        lo = PairwiseLiftover(s1, s2, mafft_bin=mafft_bin, accuracy="fast")
        return lo.compute_span_identity(0, n) / 100.0
    gap = -3
    neg_inf = -10**9
    band = max(30, abs(n - m) + 25)
    dp: List[Dict[int, int]] = [{} for _ in range(n + 1)]
    bt: List[Dict[int, int]] = [{} for _ in range(n + 1)]
    dp[0][0] = 0
    for j in range(1, min(m, band) + 1):
        dp[0][j] = j * gap
        bt[0][j] = 2
    for i in range(1, n + 1):
        j_lo = max(0, i - band)
        j_hi = min(m, i + band)
        row_dp = dp[i]
        prev_dp = dp[i - 1]
        row_bt = bt[i]
        ch1 = s1[i - 1]
        for j in range(j_lo, j_hi + 1):
            best_sc = neg_inf
            best_dir = 0
            if j > 0 and (j - 1) in prev_dp:
                sc_d = prev_dp[j - 1] + (2 if ch1 == s2[j - 1] else -2)
                best_sc = sc_d
                best_dir = 0
            if j in prev_dp:
                sc_u = prev_dp[j] + gap
                if sc_u > best_sc:
                    best_sc = sc_u
                    best_dir = 1
            if j > j_lo and (j - 1) in row_dp:
                sc_l = row_dp[j - 1] + gap
                if sc_l > best_sc:
                    best_sc = sc_l
                    best_dir = 2
            row_dp[j] = best_sc
            row_bt[j] = best_dir
    if m not in dp[n]:
        return 0.0
    matches = 0
    i, j = n, m
    while i > 0 or j > 0:
        d = bt[i].get(j, 0)
        if d == 0:
            if s1[i - 1] == s2[j - 1]:
                matches += 1
            i -= 1
            j -= 1
        elif d == 1:
            i -= 1
        else:
            j -= 1
    return matches / max(n, m)


def _has_same_frame_overlap(
    lo: PairwiseLiftover,
    ref_phys_s: int,
    ref_phys_e: int,
    ref_fo: int,
    ref_sp: int,
    ref_strand: int,
    q_phys_s: int,
    q_phys_e: int,
    q_fo: int,
    q_sp: int,
    q_strand: int,
) -> bool:
    """Checks via PairwiseLiftover columns if a query CDS segment is in the same reading frame as a ref CDS segment."""
    if ref_strand != q_strand:
        return False
    ls, le = lo.map_ref_span(ref_phys_s, ref_phys_e)
    ov_s = max(ls, q_phys_s)
    ov_e = min(le, q_phys_e)
    if ov_e - ov_s < 6:
        return False
    if lo.ref_seq == lo.query_seq:
        if ref_strand == -1:
            rf = (ref_fo - ov_e - ref_sp) % 3
            qf = (q_fo - ov_e - q_sp) % 3
        else:
            rf = (ov_s - ref_fo - ref_sp) % 3
            qf = (ov_s - q_fo - q_sp) % 3
        return rf == qf
    lo._align()
    if not lo._ref_aln or not lo._query_aln:
        return False
    c0 = lo._query_to_col[max(0, min(ov_s, len(lo.query_seq)))]
    c1 = lo._query_to_col[max(0, min(ov_e, len(lo.query_seq)))]
    if c1 <= c0:
        return False
    step = max(1, (c1 - c0) // 90)
    agree = 0
    total = 0
    for col in range(c0, c1, step):
        ra = lo._ref_aln[col]
        qa = lo._query_aln[col]
        if ra == "-" or qa == "-":
            continue
        rp = lo._col_to_ref[col]
        qp = lo._col_to_query[col]
        if not (ref_phys_s <= rp < ref_phys_e and q_phys_s <= qp < q_phys_e):
            continue
        if ref_strand == -1:
            r_cpos = (ref_fo - 1 - rp - ref_sp) % 3
            q_cpos = (q_fo - 1 - qp - q_sp) % 3
        else:
            r_cpos = (rp - ref_fo - ref_sp) % 3
            q_cpos = (qp - q_fo - q_sp) % 3
        total += 1
        if r_cpos == q_cpos:
            agree += 1
    return total >= 6 and (agree / total) >= 0.70


def _pick_cluster_gene_name(names: List[str], fallback: str) -> str:
    """Picks modal non-generic gene name from cluster members."""
    clean = [n.strip() for n in names if n and n.strip()]
    if not clean:
        return fallback
    generic_prefixes = ("hypothetical", "unnamed", "unknown", "cds_", "gp_")
    specific = [n for n in clean if not n.lower().startswith(generic_prefixes)]
    pool = specific if specific else clean
    counts = Counter(pool)
    return max(counts.keys(), key=lambda n: (counts[n], -pool.index(n), n))


def _build_virtual_qualifiers(cl: Dict[str, Any], c_gene: str) -> Dict[str, List[str]]:
    """Preserves source qualifiers from representative and cluster members on virtual FeatureSpans."""
    rep_feat: FeatureSpan = cl["rep"]["feat"]
    quals: Dict[str, List[str]] = {k: list(v) for k, v in rep_feat.qualifiers.items()}
    name_keys = ("gene", "gene_name", "Name", "name", "product", "standard_name", "note", "locus_tag")
    for m in sorted(cl["members"].values(), key=lambda x: x["rec_idx"]):
        m_quals = m["feat"].qualifiers
        for k in name_keys:
            for val in m_quals.get(k, ()):
                if val and val not in quals.get(k, ()):
                    quals.setdefault(k, []).append(val)
    if c_gene:
        gene_vals = [v for v in quals.get("gene", ()) if v != c_gene]
        quals["gene"] = [c_gene] + gene_vals
    return quals


class GenomePartitioner:
    """
    Partitions a collection of viral records into syntenic alignment blocks
    using an annotated reference record as a template.
    """
    def __init__(
        self,
        records: List[ViralRecord],
        reference: Optional[ViralRecord] = None,
        overlap_mode: str = "nucleotide",  # "nucleotide" or "primary"
        priority_genes: Optional[List[str]] = None,
        mafft_bin: str = "mafft",
        threads: int = 4,
        skip_failed_liftover: bool = False,
        boundary_engine: str = "auto",  # "auto", "liftover", or "miniprot"
        miniprot_bin: Optional[str] = None,
        genetic_code: int = 1,
        circular: bool = False,
        accuracy: str = "default",
        block_mode: str = "reference",
    ):
        if boundary_engine not in ("auto", "liftover", "miniprot"):
            raise ValueError(
                f"Invalid boundary_engine '{boundary_engine}'. Must be 'auto', 'liftover', or 'miniprot'."
            )
        if block_mode not in ("reference", "union"):
            raise ValueError(
                f"Invalid block_mode '{block_mode}'. Must be 'reference' or 'union'."
            )
        get_genetic_code_table(genetic_code)
        validate_records(records)
        # Copy records so partitioning/liftover never mutates caller ViralRecord.features
        self.records = [r.copy() for r in records]
        if reference is not None:
            self.reference = next((r for r in self.records if r.id == reference.id), reference.copy())
        else:
            self.reference = self._select_best_reference(self.records)
        self.overlap_mode = overlap_mode
        self.priority_genes = priority_genes or []
        self.mafft_bin = mafft_bin
        self.threads = max(1, threads)
        self.skip_failed_liftover = skip_failed_liftover
        self.boundary_engine = boundary_engine
        self.miniprot_bin = miniprot_bin
        self.genetic_code = genetic_code
        self.circular = circular
        self.accuracy = accuracy
        self.block_mode = block_mode

        if boundary_engine == "miniprot":
            self._resolved_miniprot: Optional[str] = find_miniprot(miniprot_bin or "miniprot")
        elif boundary_engine == "auto":
            self._resolved_miniprot = find_miniprot(miniprot_bin)
        else:
            self._resolved_miniprot = None

        self.liftovers: Dict[str, PairwiseLiftover] = {}
        self._temp_caches: List[Any] = []
        self.skipped_records: List[Tuple[str, str]] = []
        self.active_records: List[ViralRecord] = list(self.records)
        self.last_timings: Dict[str, float] = {}

    def release_caches(self) -> None:
        """
        Releases cached PairwiseLiftover alignment strings/maps and temporary
        partitioning caches immediately after `build_blocks()` finishes.
        """
        for lo in self.liftovers.values():
            if hasattr(lo, "release_alignments"):
                lo.release_alignments()
        self.liftovers.clear()
        for cache_obj in self._temp_caches:
            if isinstance(cache_obj, dict):
                for v in cache_obj.values():
                    lo_v = v[0] if (isinstance(v, tuple) and v) else v
                    if hasattr(lo_v, "release_alignments"):
                        lo_v.release_alignments()
                cache_obj.clear()
            elif isinstance(cache_obj, list):
                cache_obj.clear()
        self._temp_caches.clear()
        _ref_rc_11mer_info.cache_clear()

    def _select_priority_feature(
        self,
        covering_feats: List[Tuple[int, FeatureSpan, int, int, int]],
        num_real_ref_cds: Optional[int] = None,
    ) -> Tuple[int, FeatureSpan, int, int, int]:
        for pref in self.priority_genes:
            for item in covering_feats:
                if _feature_matches_name(item[1], pref):
                    return item
        return max(
            covering_feats,
            key=lambda item: (
                1 if (num_real_ref_cds is None or item[0] < num_real_ref_cds) else 0,
                item[1].length,
                item[1].end - item[1].start,
                -item[1].start,
                item[1].gene_name,
            ),
        )

    @staticmethod
    def _select_best_reference(records: List[ViralRecord]) -> ViralRecord:
        """
        Selects the best annotated reference genome representing the consensus
        gene architecture and fullest sequence length (complete 5'/3' UTRs).
        """
        annotated = [r for r in records if r.get_cds_features()]
        if not annotated:
            return max(records, key=lambda r: len(r.seq))

        max_len = max(len(r.seq) for r in annotated)
        near_full = [r for r in annotated if len(r.seq) >= 0.95 * max_len] or annotated

        # Determine consensus (modal) CDS count among near-full-length annotated genomes
        cds_counts = Counter(len(r.get_cds_features()) for r in near_full)
        modal_cds_count = cds_counts.most_common(1)[0][0]

        has_any_slippage = any(
            any(f.has_ribosomal_slippage for f in r.get_cds_features())
            for r in near_full
        )

        def ref_score(r: ViralRecord) -> Tuple[int, int, int, int]:
            cds_list = r.get_cds_features()
            matches_modal = 1 if len(cds_list) == modal_cds_count else 0
            has_slip = 1 if (not has_any_slippage or any(f.has_ribosomal_slippage for f in cds_list)) else 0
            return (matches_modal, has_slip, len(r.seq), len(cds_list))

        return max(near_full, key=ref_score)

    def get_liftover(self, record: ViralRecord) -> PairwiseLiftover:
        if record.id not in self.liftovers:
            self.liftovers[record.id] = PairwiseLiftover(
                self.reference.seq,
                record.seq,
                mafft_bin=self.mafft_bin,
                accuracy=self.accuracy,
            )
        return self.liftovers[record.id]

    def build_blocks(self) -> List[GenomeBlock]:
        """
        Builds the ordered list of contiguous GenomeBlocks spanning 0..len(reference.seq)
        (and accessory CDS blocks when `block_mode == 'union'`).
        """
        if self.block_mode == "union":
            return self._build_blocks_union()

        t_build_0 = time.perf_counter()
        liftover_wall_sec = 0.0
        liftover_thread_sec = 0.0

        ref = self.reference
        ref_len = len(ref.seq)
        cds_features = ref.get_cds_features()

        # Collect raw breakpoints on reference
        # For compound join(...) locations with a 1-2 bp ribosomal slippage overlap
        # (e.g., [(647, 6617), (6616, 10852)]), use 6617 as the physical DNA split point
        # so part 1 stays an exact multiple of 3 without creating a 1-bp micro-block.
        breakpoints: Set[int] = {0, ref_len}
        adjusted_sub_locs: Dict[int, List[Tuple[int, int, int, int]]] = {}
        bp_starts: Dict[int, Set[Tuple[int, int]]] = defaultdict(set)
        bp_ends: Dict[int, Set[Tuple[int, int]]] = defaultdict(set)
        for feat_idx, f in enumerate(cds_features):
            adj = _extract_cds_segments(f, seq_len=ref_len, circular=self.circular)
            adjusted_sub_locs[feat_idx] = adj
            for sub_idx, (phys_s, phys_e, _frame_s, _seg_phase) in enumerate(adj):
                bp_s = max(0, min(phys_s, ref_len))
                bp_e = max(0, min(phys_e, ref_len))
                breakpoints.add(bp_s)
                breakpoints.add(bp_e)
                bp_starts[bp_s].add((feat_idx, sub_idx))
                bp_ends[bp_e].add((feat_idx, sub_idx))

        prf_bp_feats, prf_3p_bp_by_seg = _identify_prf_breakpoints(
            cds_features, adjusted_sub_locs, ref_len, circular=self.circular
        )

        sorted_bp = sorted(breakpoints)

        # Build raw intervals
        raw_intervals: List[Tuple[int, int]] = []
        for i in range(len(sorted_bp) - 1):
            s, e = sorted_bp[i], sorted_bp[i + 1]
            if s < e:
                raw_intervals.append((s, e))

        # Classify each interval
        temp_blocks: List[GenomeBlock] = []
        for s, e in raw_intervals:
            covering_feats: List[Tuple[int, FeatureSpan, int, int, int]] = []
            for feat_idx, f in enumerate(cds_features):
                locs = adjusted_sub_locs[feat_idx]
                for sub_idx, (phys_s, phys_e, frame_s, seg_phase) in enumerate(locs):
                    if phys_s <= s and phys_e >= e:
                        covering_feats.append((feat_idx, f, sub_idx, frame_s, seg_phase))

            # Check distinct (strand, reading_frame) among covering features
            frames = set()
            for _f_idx, f, _sub_idx, frame_origin, seg_phase in covering_feats:
                if f.strand == -1:
                    fr = (frame_origin - e - seg_phase) % 3
                else:
                    fr = (s - frame_origin - seg_phase) % 3
                frames.add((f.strand, fr))

            if not covering_feats:
                if s == 0:
                    b_name = "5UTR"
                elif e == ref_len:
                    b_name = "3UTR"
                else:
                    b_name = f"INTERGENIC_{s}_{e}"
                block = GenomeBlock(
                    name=b_name,
                    block_type="NON_CODING",
                    ref_start=s,
                    ref_end=e,
                    reading_frame=0,
                )
            elif len(frames) == 1:
                _frame_strand, frame = next(iter(frames))
                feat_idx, feat, sub_idx, _, _ = covering_feats[0]
                gene_id = feat.gene_name or f"CDS_{feat.start}"
                sub_tag = f"_part{sub_idx + 1}" if len(feat.sub_locations) > 1 else ""
                block = GenomeBlock(
                    name=f"CDS_{gene_id}{sub_tag}_{s}_{e}",
                    block_type="CDS",
                    strand=feat.strand,
                    ref_start=s,
                    ref_end=e,
                    reading_frame=frame,
                    metadata={
                        "feature": feat,
                        "feat_idx": feat_idx,
                        "gene": gene_id,
                        "sub_idx": sub_idx,
                        "covering_features": [f.gene_name for _, f, _, _, _ in covering_feats],
                        "covering_keys": [(fi, si) for fi, _, si, _, _ in covering_feats],
                    },
                )
            else:
                gene_names = []
                for _, f, _, _, _ in covering_feats:
                    g = f.gene_name or f"CDS_{f.start}"
                    if g not in gene_names:
                        gene_names.append(g)
                name_tag = "_".join(gene_names)
                b_type = "CDS_OVERLAP" if self.overlap_mode != "nucleotide" else "NON_CODING"
                pri_feat_idx, pri_feat, pri_sub_idx, pri_frame_origin, pri_seg_phase = self._select_priority_feature(covering_feats)
                pri_gene = pri_feat.gene_name or f"CDS_{pri_feat.start}"
                if b_type == "CDS_OVERLAP":
                    if pri_feat.strand == -1:
                        primary_frame = (pri_frame_origin - e - pri_seg_phase) % 3
                    else:
                        primary_frame = (s - pri_frame_origin - pri_seg_phase) % 3
                else:
                    primary_frame = 0
                block_strand = pri_feat.strand if b_type == "CDS_OVERLAP" else 1

                block = GenomeBlock(
                    name=f"OVERLAP_{name_tag}_{s}_{e}",
                    block_type=b_type,
                    strand=block_strand,
                    ref_start=s,
                    ref_end=e,
                    reading_frame=primary_frame,
                    metadata={
                        "feature": pri_feat,
                        "feat_idx": pri_feat_idx,
                        "gene": pri_gene,
                        "priority_gene": pri_gene,
                        "priority_sub_idx": pri_sub_idx,
                        "overlapping_genes": gene_names,
                        "covering_features": [f.gene_name for _, f, _, _, _ in covering_feats],
                        "covering_keys": [(fi, si) for fi, _, si, _, _ in covering_feats],
                    },
                )

            temp_blocks.append(block)

        # Merge adjacent blocks of the same type and feature
        def _frames_continuous(prev_blk: GenomeBlock, cur_blk: GenomeBlock) -> bool:
            if prev_blk.strand == -1:
                return prev_blk.reading_frame == (cur_blk.reading_frame + ((cur_blk.ref_end - prev_blk.ref_end) % 3)) % 3
            return prev_blk.reading_frame == (cur_blk.reading_frame - ((cur_blk.ref_start - prev_blk.ref_start) % 3)) % 3

        merged_blocks: List[GenomeBlock] = []
        for b in temp_blocks:
            if not merged_blocks:
                merged_blocks.append(b)
                continue
            prev = merged_blocks[-1]
            can_merge = False
            if prev.block_type == b.block_type == "NON_CODING":
                if prev.name == b.name or ("INTERGENIC" in prev.name and "INTERGENIC" in b.name):
                    can_merge = True
                elif (
                    prev.metadata.get("overlapping_genes")
                    and prev.metadata.get("overlapping_genes") == b.metadata.get("overlapping_genes")
                ):
                    can_merge = True
            elif (
                prev.block_type == b.block_type == "CDS"
                and prev.strand == b.strand
                and prev.metadata.get("gene") == b.metadata.get("gene")
                and prev.metadata.get("sub_idx") == b.metadata.get("sub_idx")
                and _frames_continuous(prev, b)
            ):
                can_merge = True
            elif (
                prev.block_type == b.block_type == "CDS_OVERLAP"
                and prev.strand == b.strand
                and prev.metadata.get("feature") is b.metadata.get("feature")
                and prev.metadata.get("priority_sub_idx") == b.metadata.get("priority_sub_idx")
                and _frames_continuous(prev, b)
            ):
                can_merge = True

            if can_merge:
                prev.ref_end = b.ref_end
                if prev.block_type in ("CDS", "CDS_OVERLAP") and prev.strand == -1:
                    prev.reading_frame = b.reading_frame
                if prev.block_type == "CDS_OVERLAP":
                    merged_genes = list(
                        dict.fromkeys(
                            (prev.metadata.get("overlapping_genes") or [])
                            + (b.metadata.get("overlapping_genes") or [])
                        )
                    )
                    prev.metadata["overlapping_genes"] = merged_genes
                    prev.name = f"OVERLAP_{'_'.join(merged_genes)}_{prev.ref_start}_{prev.ref_end}"
                else:
                    prev.name = f"{prev.name.rsplit('_', 2)[0]}_{prev.ref_start}_{prev.ref_end}"
            else:
                merged_blocks.append(b)

        # Precompute pairwise MAFFT liftovers in parallel
        self.skipped_records = []
        failed_ids: Set[str] = set()
        records_to_align = [r for r in self.records if r.id not in self.liftovers or not self.liftovers[r.id]._aligned]
        if records_to_align:
            t_lo_0 = time.perf_counter()
            for rec in records_to_align:
                self.get_liftover(rec)
            max_workers = min(self.threads, len(records_to_align))
            with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
                def _precompute_lo(rec: ViralRecord) -> Tuple[str, Optional[LiftoverError], float]:
                    t_rec_0 = time.perf_counter()
                    lo = self.liftovers[rec.id]
                    try:
                        lo._align()
                        return rec.id, None, time.perf_counter() - t_rec_0
                    except LiftoverError as exc:
                        if not self.skip_failed_liftover or exc.is_missing_binary:
                            raise
                        return rec.id, exc, time.perf_counter() - t_rec_0

                for rid, err, rec_dur in list(pool.map(_precompute_lo, records_to_align)):
                    liftover_thread_sec += max(0.0, rec_dur)
                    if err is not None:
                        failed_ids.add(rid)
                        self.skipped_records.append((rid, str(err)))
                        self.liftovers.pop(rid, None)
                        warnings.warn(
                            f"Skipping record '{rid}' due to liftover failure: {err}",
                            UserWarning,
                            stacklevel=2,
                        )
            liftover_wall_sec += max(0.0, time.perf_counter() - t_lo_0)

        self.active_records = [r for r in self.records if r.id not in failed_ids]
        if not self.active_records:
            raise LiftoverError("All records failed liftover; no sequences remain to align.")

        # Tier 1: Match each non-reference record's own annotated CDS segments by coordinate overlap
        tier1_by_rec: Dict[str, Dict[Tuple[int, int], Tuple[FeatureSpan, int, int, int, int, int]]] = {}
        split_spans_by_rec: Dict[str, Dict[Tuple[int, int], Tuple[int, int, str]]] = {}
        records_needing_tier2: List[ViralRecord] = []
        needed_feat_indices: Set[int] = set()

        for r in self.active_records:
            if r.id == ref.id:
                continue
            lo = self.get_liftover(r)
            q_cds = r.get_cds_features()
            splits = (
                _detect_split_gene_spans(
                    cds_features,
                    adjusted_sub_locs,
                    lo,
                    q_cds,
                    query_seq_len=len(r.seq),
                    circular=self.circular,
                    check_ref_coverage=True,
                )
                if q_cds
                else {}
            )
            split_spans_by_rec[r.id] = splits
            t1 = (
                _match_cds_segments_by_overlap(
                    cds_features,
                    adjusted_sub_locs,
                    lo,
                    q_cds,
                    excluded_keys=set(splits.keys()),
                    query_seq_len=len(r.seq),
                    circular=self.circular,
                    check_ref_coverage=True,
                    genetic_code=self.genetic_code,
                )
                if q_cds
                else {}
            )
            tier1_by_rec[r.id] = t1
            missing_feats = {
                feat_idx
                for feat_idx in range(len(cds_features))
                if not all(
                    ((feat_idx, sub_idx) in t1 or (feat_idx, sub_idx) in splits)
                    for sub_idx in range(len(adjusted_sub_locs[feat_idx]))
                )
            }
            if missing_feats:
                records_needing_tier2.append(r)
                needed_feat_indices.update(missing_feats)

        # Tier 2: Optional miniprot protein-level boundary transfer for unannotated / unmatched CDS
        tier2_by_rec: Dict[str, Dict[Tuple[int, int], Tuple[FeatureSpan, int, int, int, int, int]]] = {}
        if self._resolved_miniprot and records_needing_tier2 and needed_feat_indices:
            mp_hits = run_miniprot_boundary_transfer(
                ref_record=ref,
                query_records=records_needing_tier2,
                miniprot_bin=self._resolved_miniprot,
                genetic_code=self.genetic_code,
                threads=self.threads,
                target_feat_indices=needed_feat_indices,
                circular=self.circular,
            )
            for r in records_needing_tier2:
                lo = self.get_liftover(r)
                t1 = tier1_by_rec.get(r.id, {})
                r_mp_feats: List[FeatureSpan] = []
                for f_idx in needed_feat_indices:
                    mp_feat = mp_hits.get((r.id, f_idx))
                    if mp_feat is not None:
                        r_mp_feats.append(mp_feat)
                if r_mp_feats:
                    t2_all = _match_cds_segments_by_overlap(
                        cds_features,
                        adjusted_sub_locs,
                        lo,
                        r_mp_feats,
                        query_seq_len=len(r.seq),
                        circular=self.circular,
                        check_ref_coverage=True,
                    )
                    tier2_by_rec[r.id] = {k: v for k, v in t2_all.items() if k not in t1}

        merged_bps = [b.ref_start for b in merged_blocks] + [merged_blocks[-1].ref_end]
        num_blocks = len(merged_blocks)

        rearranged_rids: Set[str] = set()
        internal_sep_by_boundary: Dict[int, Dict[str, Tuple[int, int]]] = defaultdict(dict)
        for r in self.active_records:
            lo = self.get_liftover(r)
            if r.id == ref.id:
                for b in merged_blocks:
                    b.seq_coords[r.id] = (b.ref_start, b.ref_end)
                    b.sequences[r.id] = r.seq[b.ref_start:b.ref_end]
                    if b.block_type in ("CDS", "CDS_OVERLAP"):
                        fi_r = b.metadata.get("feat_idx")
                        si_r = b.metadata.get(
                            "priority_sub_idx" if b.block_type == "CDS_OVERLAP" else "sub_idx", 0
                        )
                        f_r = cds_features[fi_r] if fi_r is not None else b.metadata.get("feature")
                        segs_r = adjusted_sub_locs.get(fi_r, []) if fi_r is not None else []
                        seg_r = segs_r[si_r] if (segs_r and 0 <= si_r < len(segs_r)) else None
                        is_3p_p_r = _compute_block_is_3p_partial(
                            strand=b.strand,
                            qs=b.ref_start,
                            qe=b.ref_end,
                            seq_len=ref_len,
                            feat=f_r,
                            sub_idx=si_r,
                            sub_count=len(segs_r) if segs_r else 1,
                            seg_s=seg_r[0] if seg_r else None,
                            seg_e=seg_r[1] if seg_r else None,
                        )
                        b.metadata.setdefault("boundary_info", {})[r.id] = {
                            "tier": "REFERENCE",
                            "matched_gene": b.metadata.get("gene", ""),
                            "own_cds_matched": True,
                            "own_start": b.ref_start,
                            "own_end": b.ref_end,
                            "lifted_span": (b.ref_start, b.ref_end),
                            "resolved_span": (b.ref_start, b.ref_end),
                            "delta_5p": 0,
                            "delta_3p": 0,
                            "liftover_delta_5p": 0,
                            "liftover_delta_3p": 0,
                            "liftover_identity": 100.0,
                            "is_5p_partial": (b.ref_end == ref_len) if b.strand == -1 else (b.ref_start == 0),
                            "is_3p_partial": is_3p_p_r,
                        }
                continue

            raw_lifted = [lo.map_ref_position(bp) for bp in merged_bps]
            raw_lifted[0] = 0
            raw_lifted[-1] = len(r.seq)
            for j in range(1, len(raw_lifted)):
                if raw_lifted[j] < raw_lifted[j - 1]:
                    raw_lifted[j] = raw_lifted[j - 1]

            t1 = tier1_by_rec.get(r.id, {})
            t2 = tier2_by_rec.get(r.id, {})
            splits_r = split_spans_by_rec.get(r.id, {})
            seg_anchors: Dict[Tuple[int, int], Tuple[str, int, FeatureSpan, int, int, int, int, int]] = {}
            for seg_key, val in t2.items():
                seg_anchors[seg_key] = ("MINIPROT", 1, *val)
            for seg_key, val in t1.items():
                seg_anchors[seg_key] = ("OWN_CDS", 2, *val)
            # Outer boundary anchors for split genes (without overriding internal seq_frames)
            outer_ends: Dict[Tuple[int, int], int] = {k: v[1] for k, v in splits_r.items()}
            outer_starts: Dict[Tuple[int, int], int] = {k: v[0] for k, v in splits_r.items()}

            mapped_coords = list(raw_lifted)
            coord_priority = [0] * (num_blocks + 1)
            coord_tier = ["LIFTOVER"] * (num_blocks + 1)
            coord_priority[0] = 3
            coord_priority[-1] = 3
            coord_tier[0] = "BOUNDARY"
            coord_tier[-1] = "BOUNDARY"

            # Handle overlap-to-gap inversions cleanly (e.g., ref OVERLAP_E_M -> query E..spacer..M)
            inverted_handled: Set[int] = set()
            decoupled_ov_blocks: Set[int] = set()
            for k in range(1, num_blocks - 1):
                mid_blk = merged_blocks[k]
                if not mid_blk.metadata.get("overlapping_genes"):
                    continue
                bp1 = merged_bps[k]
                bp2 = merged_bps[k + 1]
                best_end_A = None
                for key in bp_ends.get(bp2, set()):
                    if key in seg_anchors:
                        tier_s, pri_s, _qf, _qsidx, _qps, qpe, _qfs, _qsp = seg_anchors[key]
                        if best_end_A is None or pri_s > best_end_A[0]:
                            best_end_A = (pri_s, tier_s, qpe)
                    elif key in outer_ends:
                        if best_end_A is None or 2 > best_end_A[0]:
                            best_end_A = (2, "OWN_CDS", outer_ends[key])
                best_start_B = None
                for key in bp_starts.get(bp1, set()):
                    if key in seg_anchors:
                        tier_s, pri_s, _qf, _qsidx, qps, _qpe, _qfs, _qsp = seg_anchors[key]
                        if best_start_B is None or pri_s > best_start_B[0]:
                            best_start_B = (pri_s, tier_s, qps)
                    elif key in outer_starts:
                        if best_start_B is None or 2 > best_start_B[0]:
                            best_start_B = (2, "OWN_CDS", outer_starts[key])
                if best_end_A is not None and best_start_B is not None:
                    pri_A, tier_A, q_A_end = best_end_A
                    pri_B, tier_B, q_B_start = best_start_B
                    if q_A_end < q_B_start:
                        mapped_coords[k] = q_A_end
                        coord_priority[k] = pri_A
                        coord_tier[k] = tier_A
                        mapped_coords[k + 1] = q_B_start
                        coord_priority[k + 1] = pri_B
                        coord_tier[k + 1] = tier_B
                        inverted_handled.add(k)
                        inverted_handled.add(k + 1)
                        if mid_blk.block_type == "CDS_OVERLAP":
                            decoupled_ov_blocks.add(k)

            # Apply Tier 1/2 anchors at all remaining internal breakpoints
            for k in range(1, num_blocks):
                if k in inverted_handled:
                    continue
                bp = merged_bps[k]
                prf_fset = prf_bp_feats.get(bp, set())
                cands: List[Tuple[int, int, str, int, int, Optional[FeatureSpan]]] = []
                for key in bp_ends.get(bp, set()):
                    if key in seg_anchors:
                        tier_s, pri_s, _qf, _qsidx, _qps, qpe, _qfs, _qsp = seg_anchors[key]
                        if (
                            key[0] in prf_fset
                            and not _qf.has_ribosomal_slippage
                            and len(_qf.sub_locations) < 2
                        ):
                            continue
                        cands.append((pri_s, 1, tier_s, qpe, key[0], _qf))
                    elif key in outer_ends:
                        if key[0] in prf_fset:
                            continue
                        cands.append((2, 1, "OWN_CDS", outer_ends[key], key[0], None))
                for key in bp_starts.get(bp, set()):
                    if key in seg_anchors:
                        tier_s, pri_s, _qf, _qsidx, qps, _qpe, _qfs, _qsp = seg_anchors[key]
                        if (
                            key[0] in prf_fset
                            and not _qf.has_ribosomal_slippage
                            and len(_qf.sub_locations) < 2
                        ):
                            continue
                        cands.append((pri_s, 0, tier_s, qps, key[0], _qf))
                    elif key in outer_starts:
                        if key[0] in prf_fset:
                            continue
                        cands.append((2, 0, "OWN_CDS", outer_starts[key], key[0], None))
                if cands:
                    best_pri, _is_end, best_tier, best_coord, best_fidx, best_qf = max(
                        cands, key=lambda x: (x[0], x[1], -x[3])
                    )
                    if (
                        best_fidx in prf_fset
                        and best_qf is not None
                        and (best_qf.has_ribosomal_slippage or len(best_qf.sub_locations) >= 2)
                    ):
                        # Snap drifted PRF join back to clean homologous raw_lifted position
                        for (pf_i, ps_i), (p_bp_a, p_ns_i) in prf_3p_bp_by_seg.items():
                            if pf_i != best_fidx:
                                continue
                            segs_pf = adjusted_sub_locs.get(pf_i) or []
                            if p_ns_i >= len(segs_pf):
                                continue
                            p_bp_b = (
                                max(0, min(segs_pf[p_ns_i][1], ref_len))
                                if cds_features[pf_i].strand == -1
                                else max(0, min(segs_pf[p_ns_i][0], ref_len))
                            )
                            if bp not in (p_bp_a, p_bp_b):
                                continue
                            if _prf_raw_lifted_is_clean(
                                rec_seq=r.seq,
                                strand=cds_features[pf_i].strand,
                                bp=bp,
                                raw_pos=raw_lifted[k],
                                best_coord=best_coord,
                                feat_idx=pf_i,
                                sub_i=ps_i,
                                adjusted_sub_locs=adjusted_sub_locs,
                                seg_anchors=seg_anchors,
                                genetic_code=self.genetic_code,
                            ):
                                best_coord = raw_lifted[k]
                                best_tier = "LIFTOVER"
                                break
                    mapped_coords[k] = best_coord
                    coord_priority[k] = best_pri
                    coord_tier[k] = best_tier

            # Priority-aware monotonicity clamping
            seq_len_r = len(r.seq)
            for k in range(num_blocks + 1):
                mapped_coords[k] = max(0, min(seq_len_r, mapped_coords[k]))

            anc_indices = [k for k in range(num_blocks + 1) if coord_priority[k] > 0]
            # Resolve any inversions between anchors in favor of higher priority (left wins on tie)
            for idx_pos in range(1, len(anc_indices)):
                curr_k = anc_indices[idx_pos]
                prev_k = anc_indices[idx_pos - 1]
                if mapped_coords[curr_k] < mapped_coords[prev_k]:
                    if coord_priority[curr_k] > coord_priority[prev_k]:
                        target_val = mapped_coords[curr_k]
                        back = idx_pos - 1
                        while back >= 0 and coord_priority[anc_indices[back]] < coord_priority[curr_k]:
                            bk = anc_indices[back]
                            if mapped_coords[bk] > target_val:
                                mapped_coords[bk] = target_val
                            back -= 1
                    else:
                        mapped_coords[curr_k] = mapped_coords[prev_k]
            # Forward monotonicity pass over anchors in case backward pull created an earlier inversion
            for idx_pos in range(1, len(anc_indices)):
                curr_k = anc_indices[idx_pos]
                prev_k = anc_indices[idx_pos - 1]
                if mapped_coords[curr_k] < mapped_coords[prev_k]:
                    mapped_coords[curr_k] = mapped_coords[prev_k]

            # Clamp unanchored coordinates strictly inside [prev_anchor, next_anchor]
            for idx_pos in range(len(anc_indices) - 1):
                left_k = anc_indices[idx_pos]
                right_k = anc_indices[idx_pos + 1]
                lo_b = mapped_coords[left_k]
                hi_b = mapped_coords[right_k]
                for k in range(left_k + 1, right_k):
                    val = max(lo_b, min(hi_b, mapped_coords[k]))
                    if val < mapped_coords[k - 1]:
                        val = mapped_coords[k - 1]
                    mapped_coords[k] = val

            # Tier 3: Codon-snapped liftover for unanchored boundaries bordering non-overlap NON_CODING blocks
            self._snap_codon_boundaries(
                seq=r.seq,
                merged_blocks=merged_blocks,
                mapped_coords=mapped_coords,
                coord_priority=coord_priority,
                coord_tier=coord_tier,
                ref_cds_features=cds_features,
                ref_adj_subs=adjusted_sub_locs,
            )

            # Collapse short (<15 nt and <50% of ref block) unanchored internal CDS remnants into adjacent NON_CODING blocks
            collapsed_blocks: Set[int] = set()
            for j, block in enumerate(merged_blocks):
                if block.block_type != "CDS":
                    continue
                span_len = mapped_coords[j + 1] - mapped_coords[j]
                ref_block_len = max(1, block.ref_end - block.ref_start)
                if not (0 <= span_len < 15 and span_len < 0.5 * ref_block_len):
                    continue
                feat_idx = block.metadata.get("feat_idx")
                sub_idx = block.metadata.get("sub_idx", 0)
                has_anchor = (feat_idx, sub_idx) in seg_anchors
                if has_anchor:
                    continue
                if span_len == 0:
                    collapsed_blocks.add(j)
                    continue
                # Unanchored <15 nt internal CDS remnant
                prev_nc = j > 0 and merged_blocks[j - 1].block_type == "NON_CODING" and not merged_blocks[j - 1].metadata.get("overlapping_genes")
                next_nc = j + 1 < num_blocks and merged_blocks[j + 1].block_type == "NON_CODING" and not merged_blocks[j + 1].metadata.get("overlapping_genes")
                if prev_nc and coord_priority[j] == 0:
                    mapped_coords[j] = mapped_coords[j + 1]
                    coord_tier[j] = "ABSENT_COLLAPSED"
                    collapsed_blocks.add(j)
                elif next_nc and coord_priority[j + 1] == 0:
                    mapped_coords[j + 1] = mapped_coords[j]
                    coord_tier[j + 1] = "ABSENT_COLLAPSED"
                    collapsed_blocks.add(j)

            # Populate sequences, coordinates, per-record start frame overrides, and boundary_info
            nc_pending_ref: List[
                Tuple[
                    int,
                    GenomeBlock,
                    int,
                    int,
                    bool,
                    bool,
                    str,
                    float,
                    str,
                    Optional[Tuple[int, int]],
                    Optional[Tuple[str, str]],
                ]
            ] = []
            verified_spans_ref: List[Tuple[int, int, int]] = []
            for j, block in enumerate(merged_blocks):
                qs = mapped_coords[j]
                qe = mapped_coords[j + 1]
                if j in decoupled_ov_blocks and qe > qs:
                    internal_sep_by_boundary[j][r.id] = (qs, qe)
                    qs = qe
                    collapsed_blocks.add(j)
                block.seq_coords[r.id] = (qs, qe)
                block.sequences[r.id] = r.seq[qs:qe]

                if block.block_type in ("CDS", "CDS_OVERLAP"):
                    feat_idx = block.metadata.get("feat_idx")
                    sub_idx = block.metadata.get("priority_sub_idx" if block.block_type == "CDS_OVERLAP" else "sub_idx", 0)
                    seg_key = (feat_idx, sub_idx) if feat_idx is not None else None
                    anchor_entry = seg_anchors.get(seg_key) if seg_key is not None else None
                    split_entry = splits_r.get(seg_key) if seg_key is not None else None

                    own_matched = False
                    matched_gene = ""
                    own_start: Optional[int] = None
                    own_end: Optional[int] = None
                    tier_label = "LIFTOVER"
                    is_split_gene = False

                    if j in collapsed_blocks or (qe == qs and not anchor_entry):
                        tier_label = "ABSENT_COLLAPSED" if j in collapsed_blocks else "LIFTOVER"

                    if anchor_entry is not None:
                        tier_s, _pri_s, q_feat, _q_sub, q_phys_s, q_phys_e, q_frame_origin, q_seg_phase = anchor_entry
                        # Check if resolved [qs, qe) actually overlaps the matched query segment
                        ov_len = max(0, min(qe, q_phys_e) - max(qs, q_phys_s))
                        if ov_len > 0:
                            tier_label = tier_s
                            matched_gene = q_feat.gene_name
                            if tier_s == "OWN_CDS":
                                own_matched = True
                                ref_phys_s, ref_phys_e, _rfs, _rsp = adjusted_sub_locs[feat_idx][sub_idx]
                                own_start = q_phys_s if block.ref_start == ref_phys_s else qs
                                own_end = q_phys_e if block.ref_end == ref_phys_e else qe
                            # Compute exact per-record reading frame at 5' coding edge
                            if block.strand == -1:
                                block.seq_frames[r.id] = (q_frame_origin - qe - q_seg_phase) % 3
                            else:
                                block.seq_frames[r.id] = (qs - q_frame_origin - q_seg_phase) % 3
                    elif split_entry is not None and tier_label != "ABSENT_COLLAPSED":
                        split_s, split_e, split_name = split_entry
                        ov_len = max(0, min(qe, split_e) - max(qs, split_s))
                        if ov_len > 0:
                            tier_label = "OWN_CDS_SPLIT"
                            matched_gene = split_name
                            is_split_gene = True
                    elif tier_label != "ABSENT_COLLAPSED":
                        if coord_tier[j] == "CODON_SNAPPED" or coord_tier[j + 1] == "CODON_SNAPPED":
                            tier_label = "CODON_SNAPPED"
                            if block.strand == -1:
                                if (
                                    coord_tier[j + 1] == "CODON_SNAPPED"
                                    and sub_idx == 0
                                    and qe - qs >= 3
                                    and r.seq[qe - 3:qe] in ("CAT", "CAU")
                                ):
                                    block.seq_frames[r.id] = 0
                            elif (
                                coord_tier[j] == "CODON_SNAPPED"
                                and sub_idx == 0
                                and qe - qs >= 3
                                and r.seq[qs:qs + 3] in ("ATG", "AUG")
                            ):
                                block.seq_frames[r.id] = 0

                    lo_ident = lo.compute_span_identity(block.ref_start, block.ref_end) if qe > qs else 0.0
                    if block.strand == -1:
                        delta_5p = (qe - own_end) if own_end is not None else None
                        delta_3p = (qs - own_start) if own_start is not None else None
                        lo_delta_5p = raw_lifted[j + 1] - qe
                        lo_delta_3p = raw_lifted[j] - qs
                        is_5p_partial = qe == len(r.seq)
                    else:
                        delta_5p = (qs - own_start) if own_start is not None else None
                        delta_3p = (qe - own_end) if own_end is not None else None
                        lo_delta_5p = raw_lifted[j] - qs
                        lo_delta_3p = raw_lifted[j + 1] - qe
                        is_5p_partial = qs == 0
                    tpl_ref_binfo = block.metadata.get("boundary_info", {}).get(ref.id, {})
                    tpl_is_3p_p = bool(tpl_ref_binfo.get("is_3p_partial", False))
                    ref_has_3p_fl = (block.ref_start > 0) if block.strand == -1 else (block.ref_end < ref_len)
                    if anchor_entry is not None and ov_len > 0:
                        _q_f = anchor_entry[2]
                        _q_si = anchor_entry[3]
                        _q_ps_a, _q_pe_a = anchor_entry[4], anchor_entry[5]
                        _q_sc = len(_q_f.sub_locations) if _q_f.sub_locations else 1
                        is_3p_partial = _compute_block_is_3p_partial(
                            strand=block.strand,
                            qs=qs,
                            qe=qe,
                            seq_len=len(r.seq),
                            feat=_q_f,
                            sub_idx=_q_si,
                            sub_count=_q_sc,
                            seg_s=_q_ps_a,
                            seg_e=_q_pe_a,
                        )
                    else:
                        is_3p_partial = _compute_block_is_3p_partial(
                            strand=block.strand,
                            qs=qs,
                            qe=qe,
                            seq_len=len(r.seq),
                            template_is_3p_partial=tpl_is_3p_p,
                            ref_has_3p_flank=ref_has_3p_fl,
                        )
                        if not is_3p_partial and ref_has_3p_fl:
                            has_ds_cds = (
                                any(
                                    merged_blocks[jj].block_type in ("CDS", "CDS_OVERLAP")
                                    and mapped_coords[jj + 1] > mapped_coords[jj]
                                    for jj in range(0, j)
                                )
                                if block.strand == -1
                                else any(
                                    merged_blocks[jj].block_type in ("CDS", "CDS_OVERLAP")
                                    and mapped_coords[jj + 1] > mapped_coords[jj]
                                    for jj in range(j + 1, num_blocks)
                                )
                            )
                            blk_sf = block.seq_frames.get(r.id, block.reading_frame)
                            if _check_near_3p_partial(
                                r.seq, block.strand, qs, qe, blk_sf, self.genetic_code, has_ds_cds
                            ):
                                is_3p_partial = True
                    ref_blk_sub = ref.seq[block.ref_start : block.ref_end]
                    ap_ref: Optional[Tuple[str, str]] = None
                    if (
                        lo._ref_aln
                        and lo._query_aln
                        and lo._ref_to_col
                        and 0 <= block.ref_start <= block.ref_end <= len(ref.seq)
                    ):
                        cs_lo = lo._ref_to_col[block.ref_start]
                        ce_lo = lo._ref_to_col[block.ref_end]
                        cand_ap = (lo._ref_aln[cs_lo:ce_lo], lo._query_aln[cs_lo:ce_lo])
                        if (
                            len(ref_blk_sub) > 5000
                            or abs(len(cand_ap[1].replace("-", "")) - (qe - qs))
                            <= max(30, int(0.10 * (qe - qs)))
                        ):
                            ap_ref = cand_ap
                    if qe > qs and (own_matched or (lo_ident >= 70.0 and qe - qs >= 30)):
                        verified_spans_ref.append((j, qs, qe))
                    nc_pending_ref.append(
                        (
                            j,
                            block,
                            qs,
                            qe,
                            own_matched,
                            is_split_gene,
                            tier_label,
                            lo_ident,
                            ref_blk_sub,
                            (anchor_entry[4], anchor_entry[5])
                            if (own_matched and anchor_entry is not None)
                            else None,
                            ap_ref,
                        )
                    )
                    block.metadata.setdefault("boundary_info", {})[r.id] = {
                        "tier": tier_label,
                        "matched_gene": matched_gene,
                        "own_cds_matched": own_matched,
                        "is_split_gene": is_split_gene,
                        "own_start": own_start,
                        "own_end": own_end,
                        "lifted_span": (raw_lifted[j], raw_lifted[j + 1]),
                        "resolved_span": (qs, qe),
                        "delta_5p": delta_5p,
                        "delta_3p": delta_3p,
                        "liftover_delta_5p": lo_delta_5p,
                        "liftover_delta_3p": lo_delta_3p,
                        "liftover_identity": round(lo_ident, 2),
                        "is_5p_partial": is_5p_partial,
                        "is_3p_partial": is_3p_partial,
                        "non_collinear": False,
                        "non_collinear_reason": "",
                    }

            for (
                j_nc,
                blk_nc,
                qs_nc,
                qe_nc,
                om_nc,
                is_sg_nc,
                tl_nc,
                li_nc,
                rseq_nc,
                anc_sp_nc,
                ap_nc,
            ) in nc_pending_ref:
                nbr_spans = [(ns_r, ne_r) for jj_r, ns_r, ne_r in verified_spans_ref if jj_r != j_nc]
                is_nc, nc_reason = _detect_non_collinear_for_block(
                    rec=r,
                    block=blk_nc,
                    qs=qs_nc,
                    qe=qe_nc,
                    own_matched=om_nc,
                    is_split_gene=is_sg_nc,
                    lacks_pri_union=False,
                    tier_label=tl_nc,
                    lo_ident=li_nc,
                    ref_blk_seq=rseq_nc,
                    own_anchor_span=anc_sp_nc,
                    mafft_bin=self.mafft_bin,
                    aligned_pair=ap_nc,
                    intact_neighbor_spans=nbr_spans,
                )
                if is_nc:
                    rearranged_rids.add(r.id)
                bi_nc = blk_nc.metadata["boundary_info"][r.id]
                bi_nc["non_collinear"] = is_nc
                bi_nc["non_collinear_reason"] = nc_reason

            # If record had no CDS annotations, lift over features from reference using cached liftover
            if not r.get_cds_features() and self.reference.get_cds_features():
                for f in self.reference.features:
                    lifted_f = _lift_feature_for_unannotated_record(
                        f,
                        lo=lo,
                        ref_seq_len=ref_len,
                        q_seq_len=len(r.seq),
                        circular=self.circular,
                    )
                    if lifted_f is not None:
                        r.features.append(lifted_f)

        if internal_sep_by_boundary:
            for ins_idx in sorted(internal_sep_by_boundary.keys(), reverse=True):
                rec_spans = internal_sep_by_boundary[ins_idx]
                ref_blk_at = merged_blocks[ins_idx]
                ins_pos = int(ref_blk_at.ref_start)
                sep_blk = GenomeBlock(
                    name=f"INTERGENIC_{ins_pos}_{ins_pos}_sep_int_{ins_idx}",
                    block_type="NON_CODING",
                    ref_start=ins_pos,
                    ref_end=ins_pos,
                    reading_frame=0,
                    metadata={"union_spacer_sep": True, "union_int_sep": True},
                )
                for r_act in self.active_records:
                    if r_act.id in rec_spans:
                        sp_s, sp_e = rec_spans[r_act.id]
                    else:
                        sp_p = ref_blk_at.seq_coords[r_act.id][0]
                        sp_s, sp_e = sp_p, sp_p
                    sep_blk.seq_coords[r_act.id] = (sp_s, sp_e)
                    sep_blk.sequences[r_act.id] = r_act.seq[sp_s:sp_e]
                merged_blocks.insert(ins_idx, sep_blk)

        if rearranged_rids:
            warnings.warn(
                f"Non-collinear / rearranged genome detected in record(s): {', '.join(sorted(rearranged_rids))}. "
                f"Flagged as NON_COLLINEAR in QC.",
                UserWarning,
                stacklevel=2,
            )

        build_blocks_wall_sec = max(0.0, time.perf_counter() - t_build_0)
        self.last_timings = {
            "liftover_wall_sec": round(liftover_wall_sec, 6),
            "liftover_thread_sec": round(liftover_thread_sec, 6),
            "build_blocks_wall_sec": round(build_blocks_wall_sec, 6),
            "partition_and_collinearity_sec": round(max(0.0, build_blocks_wall_sec - liftover_wall_sec), 6),
        }
        return merged_blocks

    def _build_blocks_union(self) -> List[GenomeBlock]:
        """
        Builds syntenic GenomeBlocks in `union` mode: starts from reference core blocks,
        clusters non-reference accessory CDS segments across all annotated records by strand,
        anchor-bounded syntenic locus, and AA/NT homology, projects them cleanly onto the
        reference timeline (Case 4A overlaps/extensions and Case 4B intergenic/terminal
        insertions), and resolves per-record coordinates with index-keyed breakpoints.
        """
        t_build_0 = time.perf_counter()
        liftover_wall_sec = 0.0
        liftover_thread_sec = 0.0
        ref = self.reference
        ref_len = len(ref.seq)
        cds_features = ref.get_cds_features()
        num_real_ref_cds = len(cds_features)

        adjusted_sub_locs: Dict[int, List[Tuple[int, int, int, int]]] = {}
        for feat_idx, f in enumerate(cds_features):
            adjusted_sub_locs[feat_idx] = _extract_cds_segments(
                f, seq_len=ref_len, circular=self.circular
            )

        prf_bp_feats, prf_3p_bp_by_seg = _identify_prf_breakpoints(
            cds_features, adjusted_sub_locs, ref_len, circular=self.circular
        )

        # Step 1: Precompute pairwise MAFFT liftovers in parallel
        self.skipped_records = []
        failed_ids: Set[str] = set()
        records_to_align = [
            r for r in self.records if r.id not in self.liftovers or not self.liftovers[r.id]._aligned
        ]
        if records_to_align:
            t_lo_0 = time.perf_counter()
            for rec in records_to_align:
                self.get_liftover(rec)
            max_workers = min(self.threads, len(records_to_align))
            with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
                def _precompute_lo(rec: ViralRecord) -> Tuple[str, Optional[LiftoverError], float]:
                    t_rec_0 = time.perf_counter()
                    lo = self.liftovers[rec.id]
                    try:
                        lo._align()
                        return rec.id, None, time.perf_counter() - t_rec_0
                    except LiftoverError as exc:
                        if not self.skip_failed_liftover or exc.is_missing_binary:
                            raise
                        return rec.id, exc, time.perf_counter() - t_rec_0

                for rid, err, rec_dur in list(pool.map(_precompute_lo, records_to_align)):
                    liftover_thread_sec += max(0.0, rec_dur)
                    if err is not None:
                        failed_ids.add(rid)
                        self.skipped_records.append((rid, str(err)))
                        self.liftovers.pop(rid, None)
                        warnings.warn(
                            f"Skipping record '{rid}' due to liftover failure: {err}",
                            UserWarning,
                            stacklevel=2,
                        )
            liftover_wall_sec += max(0.0, time.perf_counter() - t_lo_0)

        self.active_records = [r for r in self.records if r.id not in failed_ids]
        if not self.active_records:
            raise LiftoverError("All records failed liftover; no sequences remain to align.")

        # Step 1b: Tier 1 matching with check_ref_coverage=True to prevent adjacent accessory ORFs
        # (like AUS CoV ORFx) from poisoning core CDS matching (NS7a/NS7b)
        tier1_by_rec: Dict[str, Dict[Tuple[int, int], Tuple[FeatureSpan, int, int, int, int, int]]] = {}
        split_spans_by_rec: Dict[str, Dict[Tuple[int, int], Tuple[int, int, str]]] = {}
        split_q_keys_by_rec: Dict[str, Set[Tuple[int, int]]] = {}

        for r in self.active_records:
            if r.id == ref.id:
                continue
            lo = self.get_liftover(r)
            q_cds = r.get_cds_features()
            splits = (
                _detect_split_gene_spans(
                    cds_features,
                    adjusted_sub_locs,
                    lo,
                    q_cds,
                    query_seq_len=len(r.seq),
                    circular=self.circular,
                    check_ref_coverage=True,
                )
                if q_cds
                else {}
            )
            split_spans_by_rec[r.id] = splits
            t1 = (
                _match_cds_segments_by_overlap(
                    cds_features,
                    adjusted_sub_locs,
                    lo,
                    q_cds,
                    excluded_keys=set(splits.keys()),
                    query_seq_len=len(r.seq),
                    circular=self.circular,
                    check_ref_coverage=True,
                    genetic_code=self.genetic_code,
                )
                if q_cds
                else {}
            )
            tier1_by_rec[r.id] = t1

            # Identify query (id(q_feat), q_sub_idx) that participated in split_spans in the same frame
            sq_keys: Set[Tuple[int, int]] = set()
            if splits and q_cds:
                for (r_fidx, r_sidx), (outer_qs, outer_qe, _sname) in splits.items():
                    r_ps, r_pe, r_fo, r_sp = adjusted_sub_locs[r_fidx][r_sidx]
                    r_strand = cds_features[r_fidx].strand
                    ls, le = lo.map_ref_span(r_ps, r_pe)
                    for q_feat in q_cds:
                        if q_feat.strand != r_strand:
                            continue
                        for q_sidx, (q_ps, q_pe, q_fo, q_sp) in enumerate(
                            _extract_cds_segments(q_feat, seq_len=len(r.seq), circular=self.circular)
                        ):
                            if q_pe <= q_ps:
                                continue
                            if q_ps >= outer_qs and q_pe <= outer_qe:
                                ov = max(0, min(q_pe, le) - max(q_ps, ls))
                                if ov / max(1, q_pe - q_ps) >= 0.70 and _has_same_frame_overlap(
                                    lo, r_ps, r_pe, r_fo, r_sp, r_strand, q_ps, q_pe, q_fo, q_sp, q_feat.strand
                                ):
                                    sq_keys.add((id(q_feat), q_sidx))
            split_q_keys_by_rec[r.id] = sq_keys

        # Step 1c: Cohort ortholog consistency refinement for stretched liftover spans
        # (prevents intervening accessory ORFs like ORFx from stealing core Tier-1 matches like NS7b)
        rec_by_id = {r.id: r for r in self.active_records}
        for r_fidx, rf in enumerate(cds_features):
            for r_sidx, (r_ps, r_pe, _r_fo, _r_sp) in enumerate(adjusted_sub_locs[r_fidx]):
                key = (r_fidx, r_sidx)
                ref_orig_len = max(1, r_pe - r_ps)
                if ref_orig_len > 4000:
                    continue
                stretched_recs: List[Tuple[str, int, int]] = []
                matched_items: List[Tuple[str, Tuple[FeatureSpan, int, int, int, int, int], float]] = []

                for r in self.active_records:
                    if r.id == ref.id or not r.get_cds_features():
                        continue
                    if key in split_spans_by_rec.get(r.id, {}):
                        continue
                    lo_r = self.get_liftover(r)
                    ls, le = lo_r.map_ref_span(r_ps, r_pe)
                    is_stretched = (le - ls) > 1.25 * ref_orig_len
                    m_val = tier1_by_rec.get(r.id, {}).get(key)
                    if is_stretched or m_val is None:
                        stretched_recs.append((r.id, ls, le))
                    if m_val is not None:
                        q_f, _q_si, q_ps, q_pe, _q_fo, _q_sp = m_val
                        pr, _ = lo_r.aligned_ref_coverage_for_query_span(
                            q_ps, q_pe, ref_bounds=(r_ps, r_pe)
                        )
                        pr_frac = pr / max(1, q_pe - q_ps)
                        matched_items.append((r.id, m_val, pr_frac))

                if not stretched_recs or len(matched_items) < 1:
                    continue

                # Pick modal cohort ortholog representative among high-coverage matches
                # Group by approximate length similarity and pick largest group's best pr_frac member
                best_rep_id, best_rep_val, _ = max(
                    matched_items,
                    key=lambda it: (
                        sum(
                            1
                            for _, ov_val, _ in matched_items
                            if min(it[1][3] - it[1][2], ov_val[3] - ov_val[2])
                            / max(1, max(it[1][3] - it[1][2], ov_val[3] - ov_val[2]))
                            >= 0.85
                        ),
                        it[2],
                    ),
                )
                rep_r_obj = rec_by_id[best_rep_id]
                rep_q_nt = rep_r_obj.seq[best_rep_val[2]:best_rep_val[3]]
                if best_rep_val[0].strand == -1:
                    rep_q_nt = reverse_complement(rep_q_nt)
                rep_q_nt_aa = _slice_seg_bio_coding_nt(
                    rep_r_obj.seq,
                    best_rep_val[0].strand,
                    best_rep_val[2],
                    best_rep_val[3],
                    best_rep_val[4],
                    best_rep_val[5],
                )
                rep_q_aa = translate_dna(rep_q_nt_aa, table=self.genetic_code, allow_partial=False)

                for rid_s, ls, le in stretched_recs:
                    r_obj = rec_by_id[rid_s]
                    t1_r = tier1_by_rec[rid_s]
                    cur_m = t1_r.get(key)
                    if cur_m is not None:
                        cur_nt = r_obj.seq[cur_m[2]:cur_m[3]]
                        if cur_m[0].strand == -1:
                            cur_nt = reverse_complement(cur_nt)
                        cur_nt_aa = _slice_seg_bio_coding_nt(
                            r_obj.seq,
                            cur_m[0].strand,
                            cur_m[2],
                            cur_m[3],
                            cur_m[4],
                            cur_m[5],
                        )
                        cur_aa = translate_dna(cur_nt_aa, table=self.genetic_code, allow_partial=False)
                        if (
                            _nw_nt_identity(cur_nt, rep_q_nt, mafft_bin=self.mafft_bin) >= 0.50
                            or _nw_aa_identity(cur_aa, rep_q_aa) >= 0.40
                        ):
                            continue

                    # Search same-strand query CDS segments of r_obj overlapping [ls, le)
                    used_q_set = {
                        (id(v[0]), v[1])
                        for k_other, v in t1_r.items()
                        if k_other != key
                    }
                    used_q_set.update(split_q_keys_by_rec.get(rid_s, set()))
                    best_swap: Optional[Tuple[float, Tuple[FeatureSpan, int, int, int, int, int]]] = None
                    for q_feat in r_obj.get_cds_features():
                        if q_feat.strand != rf.strand:
                            continue
                        for q_sidx, (q_ps, q_pe, q_fo, q_sp) in enumerate(
                            _extract_cds_segments(q_feat, seq_len=len(r_obj.seq), circular=self.circular)
                        ):
                            if q_pe <= q_ps or (id(q_feat), q_sidx) in used_q_set:
                                continue
                            ov = max(0, min(q_pe, le) - max(q_ps, ls))
                            if ov / max(1, q_pe - q_ps) < 0.50:
                                continue
                            if _is_distinct_alt_frame_orf(
                                lo_r, rf, r_ps, r_pe, _r_fo, _r_sp,
                                q_feat, q_ps, q_pe, q_fo, q_sp,
                                genetic_code=self.genetic_code,
                            ):
                                continue
                            cand_nt = r_obj.seq[q_ps:q_pe]
                            if q_feat.strand == -1:
                                cand_nt = reverse_complement(cand_nt)
                            cand_nt_aa = _slice_seg_bio_coding_nt(
                                r_obj.seq, q_feat.strand, q_ps, q_pe, q_fo, q_sp
                            )
                            cand_aa = translate_dna(cand_nt_aa, table=self.genetic_code, allow_partial=False)
                            nt_sim = _nw_nt_identity(cand_nt, rep_q_nt, mafft_bin=self.mafft_bin)
                            aa_sim = _nw_aa_identity(cand_aa, rep_q_aa)
                            if nt_sim >= 0.65 or aa_sim >= 0.50:
                                sim = max(nt_sim, aa_sim)
                                if best_swap is None or sim > best_swap[0]:
                                    best_swap = (sim, (q_feat, q_sidx, q_ps, q_pe, q_fo, q_sp))
                    if best_swap is not None:
                        t1_r[key] = best_swap[1]

        # Step 2: Collect non-redundant accessory CDS candidates from non-reference records
        candidates: List[Dict[str, Any]] = []
        rec_order_map = {r.id: idx for idx, r in enumerate(self.active_records)}

        for r in self.active_records:
            if r.id == ref.id:
                continue
            q_cds = r.get_cds_features()
            if not q_cds:
                continue
            lo = self.get_liftover(r)
            t1 = tier1_by_rec.get(r.id, {})
            splits_r = split_spans_by_rec.get(r.id, {})
            matched_q_keys: Set[Tuple[int, int]] = {
                (id(val[0]), val[1]) for val in t1.values()
            }
            matched_q_keys.update(split_q_keys_by_rec.get(r.id, set()))

            # Build Tier-1 anchor list for record r: (q_s, q_e, ref_s, ref_e, ref_fidx, ref_sidx)
            r_anchors: List[Tuple[int, int, int, int, int, int]] = []
            clipped_t1_spans: Dict[Tuple[int, int], Tuple[int, int]] = {}
            tail_pieces: List[Tuple[FeatureSpan, int, int, int, int, int, int]] = []
            for (r_fidx, r_sidx), val in t1.items():
                r_ps, r_pe = adjusted_sub_locs[r_fidx][r_sidx][:2]
                q_f_t1, q_si_t1, q_ps_t1, q_pe_t1, q_fo_t1, q_sp_t1 = val
                clip_ps, clip_pe = q_ps_t1, q_pe_t1
                if (
                    (r_fidx, r_sidx) in prf_3p_bp_by_seg
                    and not q_f_t1.has_ribosomal_slippage
                    and len(q_f_t1.sub_locations) < 2
                ):
                    bp_prf, _ = prf_3p_bp_by_seg[(r_fidx, r_sidx)]
                    prf_q_bp = lo.map_ref_position(bp_prf)
                    if q_f_t1.strand == -1:
                        if q_ps_t1 < prf_q_bp < q_pe_t1 and (prf_q_bp - q_ps_t1) >= 3:
                            clip_ps = prf_q_bp
                            tail_pieces.append(
                                (
                                    q_f_t1,
                                    q_si_t1,
                                    len(q_f_t1.sub_locations) or 1,
                                    q_ps_t1,
                                    prf_q_bp,
                                    q_fo_t1,
                                    q_sp_t1,
                                )
                            )
                    else:
                        if q_ps_t1 < prf_q_bp < q_pe_t1 and (q_pe_t1 - prf_q_bp) >= 3:
                            clip_pe = prf_q_bp
                            tail_pieces.append(
                                (
                                    q_f_t1,
                                    q_si_t1,
                                    len(q_f_t1.sub_locations) or 1,
                                    prf_q_bp,
                                    q_pe_t1,
                                    q_fo_t1,
                                    q_sp_t1,
                                )
                            )
                clipped_t1_spans[(r_fidx, r_sidx)] = (clip_ps, clip_pe)
                r_anchors.append((clip_ps, clip_pe, r_ps, r_pe, r_fidx, r_sidx))
            for (r_fidx, r_sidx), (o_qs, o_qe, _) in splits_r.items():
                r_ps, r_pe = adjusted_sub_locs[r_fidx][r_sidx][:2]
                r_anchors.append((o_qs, o_qe, r_ps, r_pe, r_fidx, r_sidx))

            # Precompute effective reference CDS spans in query coordinates for redundancy checks
            # (use Tier-1 matched query coords when available so smeared liftovers never hide ORFs)
            ref_lifted_segs: List[Tuple[int, int, int, int, int, int, int, int, int]] = []
            for r_fidx, rf in enumerate(cds_features):
                for r_sidx, (r_ps, r_pe, r_fo, r_sp) in enumerate(adjusted_sub_locs[r_fidx]):
                    r_key = (r_fidx, r_sidx)
                    if r_key in clipped_t1_spans:
                        ls, le = clipped_t1_spans[r_key]
                    elif r_key in t1:
                        ls, le = t1[r_key][2], t1[r_key][3]
                    else:
                        ls, le = lo.map_ref_span(r_ps, r_pe)
                    ref_lifted_segs.append((r_ps, r_pe, r_fo, r_sp, rf.strand, ls, le, r_fidx, r_sidx))

            pending_q_segs: List[Tuple[FeatureSpan, int, int, int, int, int, int, bool]] = []
            for q_feat in q_cds:
                q_segs = _extract_cds_segments(q_feat, seq_len=len(r.seq), circular=self.circular)
                for q_sidx, (q_ps, q_pe, q_fo, q_sp) in enumerate(q_segs):
                    if q_pe - q_ps < 3:
                        continue
                    if (id(q_feat), q_sidx) in matched_q_keys:
                        continue
                    pending_q_segs.append((q_feat, q_sidx, len(q_segs), q_ps, q_pe, q_fo, q_sp, False))
            for q_feat, q_sidx, q_scnt, t_ps, t_pe, q_fo, q_sp in tail_pieces:
                pending_q_segs.append((q_feat, q_sidx, q_scnt, t_ps, t_pe, q_fo, q_sp, True))

            idx_pq = 0
            while idx_pq < len(pending_q_segs):
                q_feat, q_sidx, q_sub_cnt, q_ps, q_pe, q_fo, q_sp, is_prf_tail_cand = pending_q_segs[idx_pq]
                idx_pq += 1
                if q_pe - q_ps < 3:
                    continue

                # Redundancy check: skip same-strand + same-frame overlap with any ref CDS
                is_redundant = False
                redundant_ref_key: Optional[Tuple[int, int]] = None
                q_len = q_pe - q_ps
                for r_ps, r_pe, r_fo, r_sp, r_strand, ls, le, _rfidx, _rsidx in ref_lifted_segs:
                    if r_strand != q_feat.strand or le <= ls:
                        continue
                    ov = max(0, min(q_pe, le) - max(q_ps, ls))
                    if ov <= 0:
                        continue
                    if (ov / q_len >= 0.50 or ov / max(1, le - ls) >= 0.80) and _has_same_frame_overlap(
                        lo, r_ps, r_pe, r_fo, r_sp, r_strand, q_ps, q_pe, q_fo, q_sp, q_feat.strand
                    ):
                        is_redundant = True
                        redundant_ref_key = (_rfidx, _rsidx)
                        break
                if is_redundant:
                    if (
                        not is_prf_tail_cand
                        and redundant_ref_key is not None
                        and redundant_ref_key in prf_3p_bp_by_seg
                        and not q_feat.has_ribosomal_slippage
                        and q_sub_cnt < 2
                    ):
                        bp_prf, _ = prf_3p_bp_by_seg[redundant_ref_key]
                        prf_q_bp = lo.map_ref_position(bp_prf)
                        if q_feat.strand == -1:
                            if q_ps < prf_q_bp < q_pe and (prf_q_bp - q_ps) >= 3:
                                pending_q_segs.append(
                                    (q_feat, q_sidx, q_sub_cnt, q_ps, prf_q_bp, q_fo, q_sp, True)
                                )
                        elif q_ps < prf_q_bp < q_pe and (q_pe - prf_q_bp) >= 3:
                            pending_q_segs.append(
                                (q_feat, q_sidx, q_sub_cnt, prf_q_bp, q_pe, q_fo, q_sp, True)
                            )
                    continue

                # Compute biological NT & AA
                bio_nt = _slice_seg_bio_coding_nt(
                    r.seq, q_feat.strand, q_ps, q_pe, q_fo, q_sp
                )
                aa = translate_dna(bio_nt, table=self.genetic_code, allow_partial=False)
                has_term = (
                    len(bio_nt) >= 3
                    and len(bio_nt) % 3 == 0
                    and is_stop_codon(bio_nt[-3:], table=self.genetic_code, allow_ambiguous=True)
                )
                istops = aa[:-1].count("*") if (has_term and aa.endswith("*")) else aa.count("*")
                is_clean = 1 if (istops == 0 and len(bio_nt) % 3 == 0 and len(bio_nt) >= 3) else 0

                # Anchor-bounded syntenic window [L_ref, R_ref] and overlapping ref anchors
                ov_anchors: List[Tuple[int, int, int, int, int, int]] = []
                left_r_ancs: List[Tuple[int, int]] = []
                right_r_ancs: List[Tuple[int, int]] = []
                for anc in r_anchors:
                    q_as, q_ae, ref_as, ref_ae, rf_i, rs_i = anc
                    ov_a = min(q_pe, q_ae) - max(q_ps, q_as)
                    if ov_a >= 3:
                        ov_anchors.append(anc)
                    elif q_ae <= q_ps:
                        left_r_ancs.append((q_ae, ref_ae))
                    elif q_as >= q_pe:
                        right_r_ancs.append((q_as, ref_as))

                L_q = max((qa for qa, _ in left_r_ancs), default=0)
                L_ref = max((ra for _, ra in left_r_ancs), default=0)
                R_q = min((qa for qa, _ in right_r_ancs), default=len(r.seq))
                R_ref = min((ra for _, ra in right_r_ancs), default=ref_len)
                if ov_anchors:
                    L_ref = min([L_ref] + [a[2] for a in ov_anchors])
                    R_ref = max([R_ref] + [a[3] for a in ov_anchors])
                if R_ref < L_ref:
                    L_ref, R_ref = min(L_ref, R_ref), max(L_ref, R_ref)

                candidates.append(
                    {
                        "record": r,
                        "rec_idx": rec_order_map[r.id],
                        "feat": q_feat,
                        "sub_idx": q_sidx,
                        "sub_count": q_sub_cnt,
                        "strand": q_feat.strand,
                        "q_ps": q_ps,
                        "q_pe": q_pe,
                        "q_fo": q_fo,
                        "q_sp": q_sp,
                        "len": q_len,
                        "is_clean": is_clean,
                        "is_prf_tail": is_prf_tail_cand,
                        "bio_nt": bio_nt,
                        "aa": aa.rstrip("*") if has_term else aa,
                        "L_ref": L_ref,
                        "R_ref": R_ref,
                        "L_q": L_q,
                        "R_q": R_q,
                        "ov_anchors": ov_anchors,
                        "ov_ref_keys": {(a[4], a[5]) for a in ov_anchors},
                        "gene_name": q_feat.gene_name or f"CDS_{q_ps}",
                    }
                )

        # Step 3: Greedy homology- & locus-based clustering of accessory CDS candidates
        candidates.sort(
            key=lambda c: (-c["is_clean"], -c["len"], c["rec_idx"], c["q_ps"], c["gene_name"])
        )

        clusters: List[Dict[str, Any]] = []
        for cand in candidates:
            # Skip same-record same-frame duplicate of an already-clustered accessory candidate
            same_rec_dup = False
            for cl in clusters:
                existing = cl["members"].get(cand["record"].id)
                if existing is None or existing["strand"] != cand["strand"]:
                    continue
                ov_e = max(0, min(cand["q_pe"], existing["q_pe"]) - max(cand["q_ps"], existing["q_ps"]))
                if ov_e / max(1, min(cand["len"], existing["len"])) >= 0.70:
                    if cand["strand"] == -1:
                        f1 = (cand["q_fo"] - cand["q_pe"] - cand["q_sp"]) % 3
                        f2 = (existing["q_fo"] - cand["q_pe"] - existing["q_sp"]) % 3
                    else:
                        f1 = (cand["q_ps"] - cand["q_fo"] - cand["q_sp"]) % 3
                        f2 = (cand["q_ps"] - existing["q_fo"] - existing["q_sp"]) % 3
                    if f1 == f2:
                        same_rec_dup = True
                        break
            if same_rec_dup:
                continue

            best_cl: Optional[Dict[str, Any]] = None
            best_score: Tuple[float, float] = (-1.0, -1.0)
            for cl in clusters:
                if cand["record"].id in cl["members"]:
                    continue
                rep = cl["rep"]
                if cand["strand"] != rep["strand"]:
                    continue
                # Syntenic locus compatibility
                if max(cand["L_ref"], rep["L_ref"]) > min(cand["R_ref"], rep["R_ref"]):
                    continue
                if cand["ov_ref_keys"] and rep["ov_ref_keys"]:
                    if not (cand["ov_ref_keys"] & rep["ov_ref_keys"]):
                        continue
                len_ratio = min(cand["len"], rep["len"]) / max(1, max(cand["len"], rep["len"]))
                if len_ratio < 0.40:
                    continue

                aa_id = _nw_aa_identity(cand["aa"], rep["aa"])
                nt_id = (
                    aa_id
                    if aa_id >= 0.40
                    else _nw_nt_identity(cand["bio_nt"], rep["bio_nt"], mafft_bin=self.mafft_bin)
                )
                if aa_id >= 0.40 or nt_id >= 0.60:
                    sim = max(aa_id, nt_id)
                    sc = (sim, len_ratio)
                    if sc > best_score:
                        best_score = sc
                        best_cl = cl

            if best_cl is not None:
                best_cl["members"][cand["record"].id] = cand
                best_cl["L_ref"] = max(best_cl["L_ref"], cand["L_ref"]) if max(best_cl["L_ref"], cand["L_ref"]) <= min(best_cl["R_ref"], cand["R_ref"]) else best_cl["L_ref"]
                best_cl["R_ref"] = min(best_cl["R_ref"], cand["R_ref"]) if max(best_cl["L_ref"], cand["L_ref"]) <= min(best_cl["R_ref"], cand["R_ref"]) else best_cl["R_ref"]
            else:
                clusters.append(
                    {
                        "id": len(clusters),
                        "rep": cand,
                        "members": {cand["record"].id: cand},
                        "L_ref": cand["L_ref"],
                        "R_ref": cand["R_ref"],
                        "first_seen": cand["rec_idx"],
                    }
                )

        for cl in clusters:
            member_names = [
                m["gene_name"]
                for m in sorted(cl["members"].values(), key=lambda x: x["rec_idx"])
            ]
            cl["gene_name"] = _pick_cluster_gene_name(member_names, cl["rep"]["gene_name"])

        # Step 4: Project clusters onto reference timeline
        # Virtual features covering reference intervals (Case 4A overlaps + Case 4B unannotated-in-ref)
        # Each entry: (start, end, strand, frame_origin, seg_phase, feat, cluster_or_None)
        virtual_ref_segs: List[Tuple[int, int, int, int, int, FeatureSpan, Dict[str, Any]]] = []
        # 0-width reference insertions: (ref_ins_pos, GenomeBlock, cluster_dict, is_ext)
        zero_width_insertions: List[Tuple[int, GenomeBlock, Dict[str, Any]]] = []

        for cl in clusters:
            rep = cl["rep"]
            rep_rec: ViralRecord = rep["record"]
            rep_s, rep_e = rep["q_ps"], rep["q_pe"]
            rep_fo, rep_sp = rep["q_fo"], rep["q_sp"]
            rep_len = rep["len"]
            c_gene = cl["gene_name"]

            if rep["ov_anchors"]:
                # Case 4A: Overlaps at least one Tier-1 matched reference CDS.
                # Partition across ALL sorted overlapping anchors and handle overhangs
                # and inter-anchor gaps cleanly without stealing downstream core CDS sequence.
                ref_sorted_ancs = sorted(
                    rep["ov_anchors"],
                    key=lambda a: (a[2], a[3], a[0], a[1]),
                )
                q_sorted_ancs = sorted(
                    rep["ov_anchors"],
                    key=lambda a: (a[0], a[1], a[2], a[3]),
                )
                member_bounds_cache: Dict[Tuple[int, int], Dict[str, Tuple[int, int, bool]]] = {}

                def _get_member_core_bounds(
                    anc_item: Tuple[int, int, int, int, int, int],
                    _cl: Dict[str, Any] = cl,
                    _cache: Dict[Tuple[int, int], Dict[str, Tuple[int, int, bool]]] = member_bounds_cache,
                ) -> Dict[str, Tuple[int, int, bool]]:
                    m_fi_k, m_si_k = int(anc_item[4]), int(anc_item[5])
                    cache_k = (m_fi_k, m_si_k)
                    if cache_k in _cache:
                        return _cache[cache_k]
                    _mqs, _mqe, m_rs_k, m_re_k, _, _ = anc_item
                    bounds_map: Dict[str, Tuple[int, int, bool]] = {}
                    for rid_m, m_dict in _cl["members"].items():
                        matched_ov = next(
                            (
                                (int(a[0]), int(a[1]), True)
                                for a in m_dict["ov_anchors"]
                                if (a[4], a[5]) == cache_k
                            ),
                            None,
                        )
                        if matched_ov is not None:
                            bounds_map[rid_m] = matched_ov
                            continue
                        m_rec = m_dict["record"]
                        lo_m = self.get_liftover(m_rec)
                        gm_s, gm_e = lo_m.map_ref_span(m_rs_k, m_re_k)
                        proj_s, proj_e = gm_s, gm_e
                        if (m_re_k - m_rs_k) <= 6000 and (gm_e - gm_s) <= 6000:
                            pad_m = 150
                            p_rs = max(0, m_rs_k - pad_m)
                            p_re = min(ref_len, m_re_k + pad_m)
                            p_qs = max(0, min(m_dict["q_ps"], gm_s) - pad_m)
                            p_qe = min(len(m_rec.seq), max(m_dict["q_pe"], gm_e) + pad_m)
                            if p_re > p_rs and p_qe > p_qs:
                                loc_m_lo = PairwiseLiftover(
                                    ref.seq[p_rs:p_re],
                                    m_rec.seq[p_qs:p_qe],
                                    mafft_bin=self.mafft_bin,
                                    accuracy=self.accuracy,
                                )
                                loc_ps = p_qs + _map_ref_span_start(loc_m_lo, m_rs_k - p_rs)
                                loc_pe = p_qs + _map_ref_span_end(loc_m_lo, m_re_k - p_rs)
                                if loc_pe > loc_ps:
                                    proj_s, proj_e = loc_ps, loc_pe
                        bounds_map[rid_m] = (proj_s, proj_e, False)
                    _cache[cache_k] = bounds_map
                    return bounds_map

                def _make_seg_cluster(
                    seg_tag: str,
                    anc_key: Optional[Tuple[int, int]],
                    is_start: bool,
                    is_end: bool,
                    _cl: Dict[str, Any] = cl,
                    _ref_ancs: List[Tuple[int, int, int, int, int, int]] = ref_sorted_ancs,
                    _rep_s: int = rep_s,
                    _rep_e: int = rep_e,
                ) -> Dict[str, Any]:
                    if len(_ref_ancs) == 1 and anc_key is not None and is_start == (_rep_s >= _ref_ancs[0][0]) and is_end == (_rep_e <= _ref_ancs[0][1]):
                        _cl["is_seg_start"] = is_start
                        _cl["is_seg_end"] = is_end
                        _cl["ov_core_key"] = anc_key
                        return _cl
                    return {
                        "id": f"{_cl['id']}_{seg_tag}",
                        "rep": _cl["rep"],
                        "members": {
                            rid_m: dict(
                                m_d,
                                orig_q_ps=m_d.get("orig_q_ps", m_d["q_ps"]),
                                orig_q_pe=m_d.get("orig_q_pe", m_d["q_pe"]),
                                ov_anchors=(
                                    [a for a in m_d["ov_anchors"] if (a[4], a[5]) == anc_key]
                                    if anc_key is not None
                                    else m_d["ov_anchors"]
                                ),
                            )
                            for rid_m, m_d in _cl["members"].items()
                        },
                        "gene_name": _cl["gene_name"],
                        "first_seen": _cl["first_seen"],
                        "L_ref": _cl["L_ref"],
                        "R_ref": _cl["R_ref"],
                        "ov_core_key": anc_key,
                        "is_seg_start": is_start,
                        "is_seg_end": is_end,
                    }

                lo_rep_cached: Optional[PairwiseLiftover] = None

                def _get_lo_rep(_rep_rec: ViralRecord = rep_rec) -> PairwiseLiftover:
                    nonlocal lo_rep_cached
                    if lo_rep_cached is None:
                        lo_rep_cached = self.get_liftover(_rep_rec)
                    return lo_rep_cached

                # 1. Project every overlapping core anchor onto virtual_ref_segs, keeping only
                # anchors with non-empty reference overlap (ov_r_e > ov_r_s) as bounding anchors.
                # If all anchors sit in a 0-width reference overhang, retain the single largest anchor
                # so adjacent ref-gap extensions keep single-anchor monotonic clamping.
                anchor_projections: List[
                    Tuple[Tuple[int, int, int, int, int, int], int, int, int, int]
                ] = []
                for ov_anc in ref_sorted_ancs:
                    m_q_s, m_q_e, m_ref_s, m_ref_e, m_fi, m_si = ov_anc
                    ov_q_s = max(rep_s, m_q_s)
                    ov_q_e = min(rep_e, m_q_e)
                    if ov_q_e <= ov_q_s:
                        continue
                    if (m_ref_e - m_ref_s) <= 6000 and (m_q_e - m_q_s) <= 6000:
                        local_m_lo = PairwiseLiftover(
                            ref.seq[m_ref_s:m_ref_e],
                            rep_rec.seq[m_q_s:m_q_e],
                            mafft_bin=self.mafft_bin,
                            accuracy=self.accuracy,
                        )
                        ov_r_s = m_ref_s if ov_q_s == m_q_s else m_ref_s + local_m_lo.map_query_position(ov_q_s - m_q_s)
                        ov_r_e = m_ref_e if ov_q_e == m_q_e else m_ref_s + local_m_lo.map_query_position(ov_q_e - m_q_s)
                    else:
                        lo_rep = _get_lo_rep()
                        ov_r_s = m_ref_s if ov_q_s == m_q_s else max(m_ref_s, min(m_ref_e, lo_rep.map_query_position(ov_q_s)))
                        ov_r_e = m_ref_e if ov_q_e == m_q_e else max(m_ref_s, min(m_ref_e, lo_rep.map_query_position(ov_q_e)))
                    if ov_r_e > ov_r_s:
                        anchor_projections.append((ov_anc, ov_q_s, ov_q_e, ov_r_s, ov_r_e))

                if anchor_projections:
                    active_ancs = [ap[0] for ap in anchor_projections]
                    ref_sorted_ancs = sorted(active_ancs, key=lambda a: (a[2], a[3], a[0], a[1]))
                    q_sorted_ancs = sorted(active_ancs, key=lambda a: (a[0], a[1], a[2], a[3]))
                else:
                    single_anc = max(
                        rep["ov_anchors"],
                        key=lambda a: (min(rep_e, a[1]) - max(rep_s, a[0]), a[3] - a[2]),
                    )
                    ref_sorted_ancs = [single_anc]
                    q_sorted_ancs = [single_anc]

                for anc_idx, (ov_anc, ov_q_s, ov_q_e, ov_r_s, ov_r_e) in enumerate(anchor_projections):
                    m_q_s, m_q_e, m_ref_s, m_ref_e, m_fi, m_si = ov_anc
                    if rep["strand"] == -1:
                        ov_frame = (rep_fo - ov_q_e - rep_sp) % 3
                        v_fo = ov_r_e
                    else:
                        ov_frame = (ov_q_s - rep_fo - rep_sp) % 3
                        v_fo = ov_r_s
                    v_sp = (-ov_frame) % 3
                    seg_cl = _make_seg_cluster(
                        f"anc{anc_idx}",
                        (m_fi, m_si),
                        is_start=(ov_q_s == rep_s),
                        is_end=(ov_q_e == rep_e),
                        _ref_ancs=ref_sorted_ancs,
                    )
                    v_feat = FeatureSpan(
                        feature_type="CDS",
                        start=ov_r_s,
                        end=ov_r_e,
                        strand=rep["strand"],
                        qualifiers=_build_virtual_qualifiers(cl, c_gene),
                        phase=v_sp,
                    )
                    virtual_ref_segs.append((ov_r_s, ov_r_e, rep["strand"], v_fo, v_sp, v_feat, seg_cl))

                # 2. Partition all uncovered overhangs and inter-anchor gaps cleanly
                cursor_q = rep_s
                prev_anc: Optional[Tuple[int, int, int, int, int, int]] = None
                gap_idx = 0
                for ov_anc in q_sorted_ancs:
                    m_q_s, m_q_e, m_ref_s, m_ref_e, m_fi, m_si = ov_anc
                    if m_q_e <= cursor_q:
                        continue
                    if m_q_s > cursor_q:
                        gap_s = cursor_q
                        gap_e = min(rep_e, m_q_s)
                        gap_len = gap_e - gap_s
                        if prev_anc is None:
                            # 5' / left overhang before first overlapping anchor
                            if gap_len >= 3:
                                right_bounds = _get_member_core_bounds(ov_anc)
                                ext_fr = (rep_fo - gap_e - rep_sp) % 3 if rep["strand"] == -1 else (gap_s - rep_fo - rep_sp) % 3
                                ext_cl = {
                                    "id": f"{cl['id']}_left",
                                    "rep": dict(rep, q_ps=gap_s, q_pe=gap_e, len=gap_len, L_q=rep["L_q"], R_q=m_q_s),
                                    "members": {
                                        rid: dict(
                                            m,
                                            q_ps=m["q_ps"],
                                            q_pe=min(m["q_pe"], m_anc_s),
                                            orig_q_ps=m.get("orig_q_ps", m["q_ps"]),
                                            orig_q_pe=m.get("orig_q_pe", m["q_pe"]),
                                            len=max(0, min(m["q_pe"], m_anc_s) - m["q_ps"]),
                                            core_anc_bound=has_core_b,
                                        )
                                        for rid, m in cl["members"].items()
                                        for m_anc_s, _m_anc_e, has_core_b in [right_bounds[rid]]
                                        if min(m["q_pe"], m_anc_s) > m["q_ps"]
                                    },
                                    "gene_name": c_gene,
                                    "first_seen": cl["first_seen"],
                                    "L_ref": cl["L_ref"],
                                    "R_ref": m_ref_s,
                                    "ov_core_key": (m_fi, m_si),
                                    "ext_side": "left",
                                }
                                ext_blk = GenomeBlock(
                                    name=f"CDS_{c_gene}_{m_ref_s}_{m_ref_s}",
                                    block_type="CDS",
                                    strand=rep["strand"],
                                    ref_start=m_ref_s,
                                    ref_end=m_ref_s,
                                    reading_frame=ext_fr,
                                    metadata={
                                        "gene": c_gene,
                                        "sub_idx": rep["sub_idx"],
                                        "covering_features": [c_gene],
                                        "union_cluster_id": ext_cl["id"],
                                        "union_cluster": ext_cl,
                                        "union_rep_record": rep_rec,
                                        "union_rep_feat": rep["feat"],
                                        "union_rep_feat_seg": (rep_s, rep_e),
                                        "union_rep_seg": (gap_s, gap_e, rep_fo, rep_sp),
                                        "union_rep_sub_count": rep["sub_count"],
                                        "union_rep_len": gap_len,
                                        "ref_absent": True,
                                    },
                                )
                                zero_width_insertions.append((m_ref_s, ext_blk, ext_cl))
                        else:
                            # Interior gap between prev_anc and ov_anc
                            _p_qs, _p_qe, _p_rs, p_ref_e, _p_fi, _p_si = prev_anc
                            placed_in_ref = False
                            r_cand_s = p_ref_e
                            r_cand_e = p_ref_e
                            if m_ref_s > p_ref_e and gap_len >= 3:
                                if (m_ref_s - p_ref_e) <= 5000 and gap_len <= 5000:
                                    gap_lo = PairwiseLiftover(
                                        ref.seq[p_ref_e:m_ref_s],
                                        rep_rec.seq[gap_s:gap_e],
                                        mafft_bin=self.mafft_bin,
                                        accuracy=self.accuracy,
                                    )
                                    loc_gs, loc_ge = gap_lo.map_query_span(0, gap_len)
                                    cov_g, nt_id_g = gap_lo.aligned_ref_coverage_for_query_span(0, gap_len)
                                    r_cand_s = p_ref_e + loc_gs
                                    r_cand_e = p_ref_e + loc_ge
                                else:
                                    lo_rep = _get_lo_rep()
                                    r_cand_s, r_cand_e = lo_rep.map_query_span(gap_s, gap_e)
                                    r_cand_s = max(p_ref_e, min(m_ref_s, r_cand_s))
                                    r_cand_e = max(r_cand_s, min(m_ref_s, r_cand_e))
                                    cov_g, nt_id_g = lo_rep.aligned_ref_coverage_for_query_span(
                                        gap_s, gap_e, ref_bounds=(p_ref_e, m_ref_s)
                                    )
                                if cov_g >= max(3, int(0.50 * gap_len)) and nt_id_g >= 0.50 and r_cand_e > r_cand_s:
                                    if rep["strand"] == -1:
                                        g_fr = (rep_fo - gap_e - rep_sp) % 3
                                        v_fo = r_cand_e
                                    else:
                                        g_fr = (gap_s - rep_fo - rep_sp) % 3
                                        v_fo = r_cand_s
                                    v_sp = (-g_fr) % 3
                                    gap_cl = _make_seg_cluster(
                                        f"gap{gap_idx}",
                                        None,
                                        is_start=False,
                                        is_end=False,
                                    )
                                    v_feat = FeatureSpan(
                                        feature_type="CDS",
                                        start=r_cand_s,
                                        end=r_cand_e,
                                        strand=rep["strand"],
                                        qualifiers=_build_virtual_qualifiers(cl, c_gene),
                                        phase=v_sp,
                                    )
                                    virtual_ref_segs.append((r_cand_s, r_cand_e, rep["strand"], v_fo, v_sp, v_feat, gap_cl))
                                    placed_in_ref = True
                            if not placed_in_ref and (gap_len >= 3 or (gap_len > 0 and m_ref_s == p_ref_e)):
                                left_bounds = _get_member_core_bounds(prev_anc)
                                right_bounds = _get_member_core_bounds(ov_anc)
                                if m_ref_s - p_ref_e >= 2:
                                    ins_pos = max(p_ref_e + 1, min(m_ref_s - 1, r_cand_s))
                                else:
                                    ins_pos = max(p_ref_e, m_ref_s)
                                ext_fr = (rep_fo - gap_e - rep_sp) % 3 if rep["strand"] == -1 else (gap_s - rep_fo - rep_sp) % 3
                                ext_cl = {
                                    "id": f"{cl['id']}_mid_{gap_idx}",
                                    "rep": dict(rep, q_ps=gap_s, q_pe=gap_e, len=gap_len, L_q=prev_anc[1], R_q=m_q_s),
                                    "members": {
                                        rid: dict(
                                            m,
                                            q_ps=max(m["q_ps"], p_anc_e),
                                            q_pe=min(m["q_pe"], m_anc_s),
                                            orig_q_ps=m.get("orig_q_ps", m["q_ps"]),
                                            orig_q_pe=m.get("orig_q_pe", m["q_pe"]),
                                            len=max(0, min(m["q_pe"], m_anc_s) - max(m["q_ps"], p_anc_e)),
                                            core_anc_left_bound=has_p_b,
                                            core_anc_right_bound=has_m_b,
                                        )
                                        for rid, m in cl["members"].items()
                                        for _p_s, p_anc_e, has_p_b in [left_bounds[rid]]
                                        for m_anc_s, _m_e, has_m_b in [right_bounds[rid]]
                                        if min(m["q_pe"], m_anc_s) > max(m["q_ps"], p_anc_e)
                                    },
                                    "gene_name": c_gene,
                                    "first_seen": cl["first_seen"],
                                    "L_ref": p_ref_e,
                                    "R_ref": m_ref_s,
                                    "ext_side": "mid",
                                }
                                ext_blk = GenomeBlock(
                                    name=f"CDS_{c_gene}_{ins_pos}_{ins_pos}",
                                    block_type="CDS",
                                    strand=rep["strand"],
                                    ref_start=ins_pos,
                                    ref_end=ins_pos,
                                    reading_frame=ext_fr,
                                    metadata={
                                        "gene": c_gene,
                                        "sub_idx": rep["sub_idx"],
                                        "covering_features": [c_gene],
                                        "union_cluster_id": ext_cl["id"],
                                        "union_cluster": ext_cl,
                                        "union_rep_record": rep_rec,
                                        "union_rep_feat": rep["feat"],
                                        "union_rep_feat_seg": (rep_s, rep_e),
                                        "union_rep_seg": (gap_s, gap_e, rep_fo, rep_sp),
                                        "union_rep_sub_count": rep["sub_count"],
                                        "union_rep_len": gap_len,
                                        "ref_absent": True,
                                    },
                                )
                                zero_width_insertions.append((ins_pos, ext_blk, ext_cl))
                        gap_idx += 1
                    if m_q_e > cursor_q:
                        cursor_q = min(rep_e, m_q_e)
                        prev_anc = ov_anc

                # 3. 3' / right overhang after last overlapping anchor
                if prev_anc is not None and (rep_e - cursor_q) >= 3:
                    _p_qs, _p_qe, _p_rs, p_ref_e, p_fi, p_si = prev_anc
                    left_bounds = _get_member_core_bounds(prev_anc)
                    ext_s, ext_e = cursor_q, rep_e
                    ext_fr = (rep_fo - ext_e - rep_sp) % 3 if rep["strand"] == -1 else (ext_s - rep_fo - rep_sp) % 3
                    ext_cl = {
                        "id": f"{cl['id']}_right",
                        "rep": dict(rep, q_ps=ext_s, q_pe=ext_e, len=ext_e - ext_s, L_q=cursor_q, R_q=rep["R_q"]),
                        "members": {
                            rid: dict(
                                m,
                                q_ps=max(m["q_ps"], m_anc_e),
                                q_pe=m["q_pe"],
                                orig_q_ps=m.get("orig_q_ps", m["q_ps"]),
                                orig_q_pe=m.get("orig_q_pe", m["q_pe"]),
                                len=max(0, m["q_pe"] - max(m["q_ps"], m_anc_e)),
                                core_anc_bound=has_core_b,
                            )
                            for rid, m in cl["members"].items()
                            for _m_anc_s, m_anc_e, has_core_b in [left_bounds[rid]]
                            if m["q_pe"] > max(m["q_ps"], m_anc_e)
                        },
                        "gene_name": c_gene,
                        "first_seen": cl["first_seen"],
                        "L_ref": p_ref_e,
                        "R_ref": cl["R_ref"],
                        "ov_core_key": (p_fi, p_si),
                        "ext_side": "right",
                    }
                    ext_blk = GenomeBlock(
                        name=f"CDS_{c_gene}_{p_ref_e}_{p_ref_e}",
                        block_type="CDS",
                        strand=rep["strand"],
                        ref_start=p_ref_e,
                        ref_end=p_ref_e,
                        reading_frame=ext_fr,
                        metadata={
                            "gene": c_gene,
                            "sub_idx": rep["sub_idx"],
                            "covering_features": [c_gene],
                            "union_cluster_id": ext_cl["id"],
                            "union_cluster": ext_cl,
                            "union_rep_record": rep_rec,
                            "union_rep_feat": rep["feat"],
                            "union_rep_feat_seg": (rep_s, rep_e),
                            "union_rep_seg": (ext_s, ext_e, rep_fo, rep_sp),
                            "union_rep_sub_count": rep["sub_count"],
                            "union_rep_len": ext_e - ext_s,
                            "ref_absent": True,
                        },
                    )
                    zero_width_insertions.append((p_ref_e, ext_blk, ext_cl))
            else:
                # Case 4B: Intergenic or 5'/3'-terminal accessory cluster
                L_ref, R_ref = cl["L_ref"], cl["R_ref"]
                L_rep, R_rep = rep["L_q"], rep["R_q"]
                if (R_ref - L_ref) <= 5000 and (R_rep - L_rep) <= 5000:
                    local_lo = PairwiseLiftover(
                        ref.seq[L_ref:R_ref],
                        rep_rec.seq[L_rep:R_rep],
                        mafft_bin=self.mafft_bin,
                        accuracy=self.accuracy,
                    )
                    loc_s, loc_e = local_lo.map_query_span(rep_s - L_rep, rep_e - L_rep)
                    cov_nt, nt_id = local_lo.aligned_ref_coverage_for_query_span(rep_s - L_rep, rep_e - L_rep)
                    r_cand_s = L_ref + loc_s
                    r_cand_e = L_ref + loc_e
                else:
                    lo_rep = self.get_liftover(rep_rec)
                    r_cand_s, r_cand_e = lo_rep.map_query_span(rep_s, rep_e)
                    r_cand_s = max(L_ref, min(R_ref, r_cand_s))
                    r_cand_e = max(r_cand_s, min(R_ref, r_cand_e))
                    cov_nt, nt_id = lo_rep.aligned_ref_coverage_for_query_span(
                        rep_s, rep_e, ref_bounds=(L_ref, R_ref)
                    )

                if cov_nt >= max(15, int(0.50 * rep_len)) and nt_id >= 0.50 and r_cand_e > r_cand_s:
                    # Reference carries an unannotated homolog of this accessory ORF
                    if rep["strand"] == -1:
                        u_fr = (rep_fo - rep_e - rep_sp) % 3
                        v_fo = r_cand_e
                    else:
                        u_fr = (rep_s - rep_fo - rep_sp) % 3
                        v_fo = r_cand_s
                    v_sp = (-u_fr) % 3
                    v_feat = FeatureSpan(
                        feature_type="CDS",
                        start=r_cand_s,
                        end=r_cand_e,
                        strand=rep["strand"],
                        qualifiers=_build_virtual_qualifiers(cl, c_gene),
                        phase=v_sp,
                    )
                    virtual_ref_segs.append((r_cand_s, r_cand_e, rep["strand"], v_fo, v_sp, v_feat, cl))
                else:
                    # Absent in reference -> 0-width insertion block inside [L_ref, R_ref]
                    ref_ins_pos = max(L_ref, min(R_ref, r_cand_s))
                    if rep_s == 0 and L_ref == 0 and ref_ins_pos <= 5:
                        ref_ins_pos = 0
                    elif rep_e == len(rep_rec.seq) and R_ref == ref_len and (ref_len - ref_ins_pos) <= 5:
                        ref_ins_pos = ref_len
                    elif R_ref - L_ref >= 2:
                        lo_ins = L_ref + 1 if rep_s > L_rep else L_ref
                        hi_ins = R_ref - 1 if rep_e < R_rep else R_ref
                        if lo_ins <= hi_ins:
                            ref_ins_pos = max(lo_ins, min(hi_ins, ref_ins_pos))
                    ins_fr = (rep_fo - rep_e - rep_sp) % 3 if rep["strand"] == -1 else (rep_s - rep_fo - rep_sp) % 3
                    ins_blk = GenomeBlock(
                        name=f"CDS_{c_gene}_{ref_ins_pos}_{ref_ins_pos}",
                        block_type="CDS",
                        strand=rep["strand"],
                        ref_start=ref_ins_pos,
                        ref_end=ref_ins_pos,
                        reading_frame=ins_fr,
                        metadata={
                            "gene": c_gene,
                            "sub_idx": rep["sub_idx"],
                            "covering_features": [c_gene],
                            "union_cluster_id": cl["id"],
                            "union_cluster": cl,
                            "union_rep_record": rep_rec,
                            "union_rep_feat": rep["feat"],
                            "union_rep_seg": (rep_s, rep_e, rep_fo, rep_sp),
                            "union_rep_sub_count": rep["sub_count"],
                            "union_rep_len": rep_len,
                            "ref_absent": True,
                        },
                    )
                    zero_width_insertions.append((ref_ins_pos, ins_blk, cl))

        # Step 4b: Build base intervals from reference CDS + virtual overlapping/unannotated features
        breakpoints: Set[int] = {0, ref_len}
        for feat_idx in range(num_real_ref_cds):
            for phys_s, phys_e, _fs, _sp in adjusted_sub_locs[feat_idx]:
                breakpoints.add(max(0, min(phys_s, ref_len)))
                breakpoints.add(max(0, min(phys_e, ref_len)))
        for vs, ve, *_ in virtual_ref_segs:
            breakpoints.add(max(0, min(vs, ref_len)))
            breakpoints.add(max(0, min(ve, ref_len)))

        sorted_bp = sorted(breakpoints)
        raw_intervals: List[Tuple[int, int]] = [
            (sorted_bp[i], sorted_bp[i + 1])
            for i in range(len(sorted_bp) - 1)
            if sorted_bp[i] < sorted_bp[i + 1]
        ]

        v_cluster_by_idx: Dict[int, Dict[str, Any]] = {
            v_idx: v_cl for v_idx, (_, _, _, _, _, _, v_cl) in enumerate(virtual_ref_segs)
        }
        temp_blocks: List[GenomeBlock] = []
        for s, e in raw_intervals:
            covering_feats: List[Tuple[int, FeatureSpan, int, int, int]] = []
            covering_clusters: List[Dict[str, Any]] = []
            covering_cluster_spans: Dict[Any, Tuple[int, int]] = {}
            for feat_idx, f in enumerate(cds_features):
                for sub_idx, (phys_s, phys_e, frame_s, seg_phase) in enumerate(adjusted_sub_locs[feat_idx]):
                    if phys_s <= s and phys_e >= e:
                        covering_feats.append((feat_idx, f, sub_idx, frame_s, seg_phase))
            for v_idx, (vs, ve, _vstrand, v_fo, v_sp, v_feat, v_cl) in enumerate(virtual_ref_segs):
                if vs <= s and ve >= e:
                    covering_feats.append((num_real_ref_cds + v_idx, v_feat, 0, v_fo, v_sp))
                    covering_clusters.append(v_cl)
                    covering_cluster_spans[v_cl["id"]] = (
                        max(0, min(vs, ref_len)),
                        max(0, min(ve, ref_len)),
                    )

            frames = set()
            for _f_idx, f, _sub_idx, frame_origin, seg_phase in covering_feats:
                if f.strand == -1:
                    fr = (frame_origin - e - seg_phase) % 3
                else:
                    fr = (s - frame_origin - seg_phase) % 3
                frames.add((f.strand, fr))

            if not covering_feats:
                if s == 0:
                    b_name = "5UTR"
                elif e == ref_len:
                    b_name = "3UTR"
                else:
                    b_name = f"INTERGENIC_{s}_{e}"
                block = GenomeBlock(
                    name=b_name,
                    block_type="NON_CODING",
                    ref_start=s,
                    ref_end=e,
                    reading_frame=0,
                )
            elif len(frames) == 1:
                _frame_strand, frame = next(iter(frames))
                feat_idx, feat, sub_idx, _, _ = covering_feats[0]
                gene_id = feat.gene_name or f"CDS_{feat.start}"
                sub_tag = f"_part{sub_idx + 1}" if len(feat.sub_locations) > 1 else ""
                real_keys = [(fi, si) for fi, _, si, _, _ in covering_feats if fi < num_real_ref_cds]
                pri_union_cl = (
                    v_cluster_by_idx.get(feat_idx - num_real_ref_cds)
                    if feat_idx >= num_real_ref_cds
                    else None
                )
                block = GenomeBlock(
                    name=f"CDS_{gene_id}{sub_tag}_{s}_{e}",
                    block_type="CDS",
                    strand=feat.strand,
                    ref_start=s,
                    ref_end=e,
                    reading_frame=frame,
                    metadata={
                        "feature": feat,
                        "feat_idx": feat_idx if feat_idx < num_real_ref_cds else None,
                        "gene": gene_id,
                        "sub_idx": sub_idx,
                        "covering_features": [f.gene_name for _, f, _, _, _ in covering_feats],
                        "covering_keys": real_keys,
                        "union_clusters": covering_clusters,
                        "union_cluster_spans": covering_cluster_spans,
                        "priority_union_cluster": pri_union_cl,
                    },
                )
            else:
                gene_names = []
                for _, f, _, _, _ in covering_feats:
                    g = f.gene_name or f"CDS_{f.start}"
                    if g not in gene_names:
                        gene_names.append(g)
                name_tag = "_".join(gene_names)
                b_type = "CDS_OVERLAP" if self.overlap_mode != "nucleotide" else "NON_CODING"
                pri_feat_idx, pri_feat, pri_sub_idx, pri_frame_origin, pri_seg_phase = self._select_priority_feature(
                    covering_feats, num_real_ref_cds=num_real_ref_cds
                )
                pri_gene = pri_feat.gene_name or f"CDS_{pri_feat.start}"
                pri_union_cl = (
                    v_cluster_by_idx.get(pri_feat_idx - num_real_ref_cds)
                    if (b_type == "CDS_OVERLAP" and pri_feat_idx >= num_real_ref_cds)
                    else None
                )
                if b_type == "CDS_OVERLAP":
                    if pri_feat.strand == -1:
                        primary_frame = (pri_frame_origin - e - pri_seg_phase) % 3
                    else:
                        primary_frame = (s - pri_frame_origin - pri_seg_phase) % 3
                else:
                    primary_frame = 0
                block_strand = pri_feat.strand if b_type == "CDS_OVERLAP" else 1
                real_keys = [(fi, si) for fi, _, si, _, _ in covering_feats if fi < num_real_ref_cds]
                block = GenomeBlock(
                    name=f"OVERLAP_{name_tag}_{s}_{e}",
                    block_type=b_type,
                    strand=block_strand,
                    ref_start=s,
                    ref_end=e,
                    reading_frame=primary_frame,
                    metadata={
                        "feature": pri_feat,
                        "feat_idx": pri_feat_idx if pri_feat_idx < num_real_ref_cds else None,
                        "gene": pri_gene,
                        "priority_gene": pri_gene,
                        "priority_sub_idx": pri_sub_idx,
                        "overlapping_genes": gene_names,
                        "covering_features": [f.gene_name for _, f, _, _, _ in covering_feats],
                        "covering_keys": real_keys,
                        "union_clusters": covering_clusters,
                        "union_cluster_spans": covering_cluster_spans,
                        "priority_union_cluster": pri_union_cl,
                    },
                )
            temp_blocks.append(block)

        def _frames_continuous(prev_blk: GenomeBlock, cur_blk: GenomeBlock) -> bool:
            if prev_blk.strand == -1:
                return prev_blk.reading_frame == (cur_blk.reading_frame + ((cur_blk.ref_end - prev_blk.ref_end) % 3)) % 3
            return prev_blk.reading_frame == (cur_blk.reading_frame - ((cur_blk.ref_start - prev_blk.ref_start) % 3)) % 3

        merged_blocks: List[GenomeBlock] = []
        for b in temp_blocks:
            if not merged_blocks:
                merged_blocks.append(b)
                continue
            prev = merged_blocks[-1]
            can_merge = False
            if prev.block_type == b.block_type == "NON_CODING":
                if prev.name == b.name or ("INTERGENIC" in prev.name and "INTERGENIC" in b.name):
                    can_merge = True
                elif (
                    prev.metadata.get("overlapping_genes")
                    and prev.metadata.get("overlapping_genes") == b.metadata.get("overlapping_genes")
                ):
                    can_merge = True
            elif (
                prev.block_type == b.block_type == "CDS"
                and prev.strand == b.strand
                and prev.metadata.get("gene") == b.metadata.get("gene")
                and prev.metadata.get("sub_idx") == b.metadata.get("sub_idx")
                and _frames_continuous(prev, b)
            ):
                can_merge = True
            elif (
                prev.block_type == b.block_type == "CDS_OVERLAP"
                and prev.strand == b.strand
                and prev.metadata.get("feature") is b.metadata.get("feature")
                and prev.metadata.get("priority_sub_idx") == b.metadata.get("priority_sub_idx")
                and _frames_continuous(prev, b)
            ):
                can_merge = True

            if can_merge:
                prev.ref_end = b.ref_end
                if prev.block_type in ("CDS", "CDS_OVERLAP") and prev.strand == -1:
                    prev.reading_frame = b.reading_frame
                if prev.block_type == "CDS_OVERLAP":
                    merged_genes = list(
                        dict.fromkeys(
                            (prev.metadata.get("overlapping_genes") or [])
                            + (b.metadata.get("overlapping_genes") or [])
                        )
                    )
                    prev.metadata["overlapping_genes"] = merged_genes
                    prev.name = f"OVERLAP_{'_'.join(merged_genes)}_{prev.ref_start}_{prev.ref_end}"
                else:
                    prev.name = f"{prev.name.rsplit('_', 2)[0]}_{prev.ref_start}_{prev.ref_end}"
                prev_cl = prev.metadata.get("union_clusters") or []
                cur_cl = b.metadata.get("union_clusters") or []
                for c_item in cur_cl:
                    if c_item not in prev_cl:
                        prev_cl.append(c_item)
                prev.metadata["union_clusters"] = prev_cl
                prev_spans = dict(prev.metadata.get("union_cluster_spans") or {})
                prev_spans.update(b.metadata.get("union_cluster_spans") or {})
                prev.metadata["union_cluster_spans"] = prev_spans
                prev_keys = list(prev.metadata.get("covering_keys") or [])
                for k_item in (b.metadata.get("covering_keys") or []):
                    if k_item not in prev_keys:
                        prev_keys.append(k_item)
                prev.metadata["covering_keys"] = prev_keys
            else:
                merged_blocks.append(b)

        # Step 4c: Cluster overlapping 0-width insertions into components, partition into
        # CDS / CDS_OVERLAP sub-blocks, topologically sort components, and insert cleanly
        if zero_width_insertions:
            n_zw = len(zero_width_insertions)
            zw_adj: Dict[int, Set[int]] = {i: set() for i in range(n_zw)}
            for i in range(n_zw):
                pos_i, _blk_i, cl_i = zero_width_insertions[i]
                for j_i in range(i + 1, n_zw):
                    pos_j, _blk_j, cl_j = zero_width_insertions[j_i]
                    lo_p, hi_p = (pos_i, pos_j) if pos_i <= pos_j else (pos_j, pos_i)
                    if lo_p < hi_p and any(
                        mb.block_type in ("CDS", "CDS_OVERLAP")
                        and mb.ref_end > mb.ref_start
                        and max(mb.ref_start, lo_p) < min(mb.ref_end, hi_p)
                        for mb in merged_blocks
                    ):
                        continue
                    shared_rids = set(cl_i["members"].keys()) & set(cl_j["members"].keys())
                    if any(
                        max(cl_i["members"][rid]["q_ps"], cl_j["members"][rid]["q_ps"])
                        < min(cl_i["members"][rid]["q_pe"], cl_j["members"][rid]["q_pe"])
                        for rid in shared_rids
                    ):
                        zw_adj[i].add(j_i)
                        zw_adj[j_i].add(i)

            zw_visited: Set[int] = set()
            zw_components: List[List[int]] = []
            for i in range(n_zw):
                if i in zw_visited:
                    continue
                comp_idx_list: List[int] = []
                queue = [i]
                zw_visited.add(i)
                while queue:
                    cur = queue.pop(0)
                    comp_idx_list.append(cur)
                    for nxt in sorted(zw_adj[cur]):
                        if nxt not in zw_visited:
                            zw_visited.add(nxt)
                            queue.append(nxt)
                comp_idx_list.sort()
                zw_components.append(comp_idx_list)

            def _select_priority_cluster_item(
                cov_items: List[Tuple[Any, int, int, int, int, Dict[str, Any]]],
            ) -> Tuple[Any, int, int, int, int, Dict[str, Any]]:
                for pref in self.priority_genes:
                    for item in cov_items:
                        cl_it = item[5]
                        if cl_it["gene_name"] == pref or any(
                            _feature_matches_name(m["feat"], pref)
                            for m in cl_it["members"].values()
                        ):
                            return item
                return max(
                    cov_items,
                    key=lambda item: (
                        item[5]["rep"]["feat"].length,
                        item[5]["rep"]["len"],
                        -item[1],
                        item[5]["gene_name"],
                    ),
                )

            def _tl_frames_continuous(prev_blk: GenomeBlock, cur_blk: GenomeBlock) -> bool:
                ps = int(prev_blk.metadata["tl_start"])
                pe = int(prev_blk.metadata["tl_end"])
                cs = int(cur_blk.metadata["tl_start"])
                ce = int(cur_blk.metadata["tl_end"])
                if prev_blk.strand == -1:
                    return prev_blk.reading_frame == (cur_blk.reading_frame + ((ce - pe) % 3)) % 3
                return prev_blk.reading_frame == (cur_blk.reading_frame - ((cs - ps) % 3)) % 3

            comp_entries: List[Dict[str, Any]] = []
            for comp_indices in zw_components:
                ext_positions = [
                    zero_width_insertions[idx][0]
                    for idx in comp_indices
                    if zero_width_insertions[idx][2].get("ext_side")
                ]
                comp_ins_pos = (
                    ext_positions[0]
                    if ext_positions
                    else min(zero_width_insertions[idx][0] for idx in comp_indices)
                )
                outer_spans_by_rid: Dict[str, Tuple[int, int]] = {}
                for idx in comp_indices:
                    cl_c = zero_width_insertions[idx][2]
                    for rid_c, m_c in cl_c["members"].items():
                        if rid_c in outer_spans_by_rid:
                            prev_s_o, prev_e_o = outer_spans_by_rid[rid_c]
                            outer_spans_by_rid[rid_c] = (
                                min(prev_s_o, m_c["q_ps"]),
                                max(prev_e_o, m_c["q_pe"]),
                            )
                        else:
                            outer_spans_by_rid[rid_c] = (m_c["q_ps"], m_c["q_pe"])

                if len(comp_indices) == 1:
                    orig_pos, orig_blk, orig_cl = zero_width_insertions[comp_indices[0]]
                    comp_entries.append(
                        {
                            "ins_pos": orig_pos,
                            "sub_blocks": [orig_blk],
                            "outer_spans": outer_spans_by_rid,
                            "total_members": len(orig_cl["members"]),
                            "first_seen": orig_cl["first_seen"],
                            "comp_name": orig_cl["gene_name"],
                        }
                    )
                    continue

                comp_cls = [zero_width_insertions[idx][2] for idx in comp_indices]
                # Step 4c.2: Pick a contiguous/overlapping component representative (preferring
                # single-group carriers without internal deletion/IGR gaps) and seed ONLY its
                # largest contiguous overlapping cluster group so bridged ORFs splice cleanly.
                rid_cand_groups: Dict[
                    str,
                    Tuple[
                        Tuple[int, int, int, int, int],
                        List[Dict[str, Any]],
                    ],
                ] = {}
                all_comp_rids = sorted(
                    {rid_c for cl_c in comp_cls for rid_c in cl_c["members"]},
                    key=lambda rid_k: rec_order_map[rid_k],
                )
                for rid_c in all_comp_rids:
                    rec_cls_c = [cl_c for cl_c in comp_cls if rid_c in cl_c["members"]]
                    n_rc = len(rec_cls_c)
                    rc_visited: Set[int] = set()
                    rc_groups: List[List[Dict[str, Any]]] = []
                    for i_rc in range(n_rc):
                        if i_rc in rc_visited:
                            continue
                        grp_idx: List[int] = []
                        q_rc = [i_rc]
                        rc_visited.add(i_rc)
                        while q_rc:
                            cur_rc = q_rc.pop(0)
                            grp_idx.append(cur_rc)
                            m_cur = rec_cls_c[cur_rc]["members"][rid_c]
                            for nxt_rc in range(n_rc):
                                if nxt_rc in rc_visited:
                                    continue
                                m_nxt = rec_cls_c[nxt_rc]["members"][rid_c]
                                if max(m_cur["q_ps"], m_nxt["q_ps"]) < min(m_cur["q_pe"], m_nxt["q_pe"]):
                                    rc_visited.add(nxt_rc)
                                    q_rc.append(nxt_rc)
                        rc_groups.append([rec_cls_c[idx_g] for idx_g in grp_idx])
                    best_grp_c = max(
                        rc_groups,
                        key=lambda grp: (
                            len(grp),
                            sum(int(cl_g["members"][rid_c].get("is_clean", 0)) for cl_g in grp),
                            max(cl_g["members"][rid_c]["q_pe"] for cl_g in grp)
                            - min(cl_g["members"][rid_c]["q_ps"] for cl_g in grp),
                        ),
                    )
                    best_grp_clean = sum(
                        int(cl_g["members"][rid_c].get("is_clean", 0)) for cl_g in best_grp_c
                    )
                    total_clean = sum(
                        int(cl_g["members"][rid_c].get("is_clean", 0)) for cl_g in rec_cls_c
                    )
                    rid_cand_groups[rid_c] = (
                        (
                            1 if len(rc_groups) == 1 else 0,
                            len(best_grp_c),
                            best_grp_clean,
                            total_clean,
                            -rec_order_map[rid_c],
                        ),
                        best_grp_c,
                    )

                comp_rep_rid = max(
                    rid_cand_groups.keys(), key=lambda rid_k: rid_cand_groups[rid_k][0]
                )
                seed_cls = rid_cand_groups[comp_rep_rid][1]
                comp_rep_rec = rec_by_id[comp_rep_rid]

                tl_seq = comp_rep_rec.seq
                tl_offset = 0
                placed: Dict[Any, Tuple[int, int, int, int, Dict[str, Any]]] = {}
                for cl_c in seed_cls:
                    m_c = cl_c["members"][comp_rep_rid]
                    placed[cl_c["id"]] = (
                        m_c["q_ps"],
                        m_c["q_pe"],
                        m_c["q_fo"],
                        m_c["q_sp"],
                        cl_c,
                    )

                while len(placed) < len(comp_cls):
                    bridged_one = False
                    tl_cov_min = min(sp[0] for sp in placed.values())
                    tl_cov_max = max(sp[1] for sp in placed.values())
                    for cl_u in comp_cls:
                        if cl_u["id"] in placed:
                            continue
                        bridge_cand = None
                        for cl_b in comp_cls:
                            if cl_b["id"] not in placed:
                                continue
                            shared_b = sorted(
                                set(cl_u["members"].keys()) & set(cl_b["members"].keys()),
                                key=lambda rid_k: (-cl_u["members"][rid_k].get("is_clean", 0), rec_order_map[rid_k]),
                            )
                            for rid_s in shared_b:
                                m_b = cl_b["members"][rid_s]
                                m_u = cl_u["members"][rid_s]
                                if max(m_b["q_ps"], m_u["q_ps"]) < min(m_b["q_pe"], m_u["q_pe"]):
                                    bridge_cand = (cl_b, rid_s, m_b, m_u)
                                    break
                            if bridge_cand is not None:
                                break
                        if bridge_cand is None:
                            continue
                        cl_b, rid_s, m_b, m_u = bridge_cand
                        b_tl_s, b_tl_e, _, _, _ = placed[cl_b["id"]]
                        r_s_obj = rec_by_id[rid_s]
                        b_tl_seq = tl_seq[b_tl_s + tl_offset : b_tl_e + tl_offset]
                        b_q_seq = r_s_obj.seq[m_b["q_ps"] : m_b["q_pe"]]
                        ov_q_s = max(m_b["q_ps"], m_u["q_ps"])
                        ov_q_e = min(m_b["q_pe"], m_u["q_pe"])
                        if b_tl_seq == b_q_seq:
                            d0 = ov_q_s - m_b["q_ps"]
                            d1 = ov_q_e - m_b["q_ps"]
                        else:
                            lo_br = PairwiseLiftover(
                                b_tl_seq,
                                b_q_seq,
                                mafft_bin=self.mafft_bin,
                                accuracy=self.accuracy,
                            )
                            d0, d1 = lo_br.map_query_span(ov_q_s - m_b["q_ps"], ov_q_e - m_b["q_ps"])
                        ov_tl_s = b_tl_s + d0
                        ov_tl_e = b_tl_s + d1
                        left_ext = max(0, m_b["q_ps"] - m_u["q_ps"])
                        right_ext = max(0, m_u["q_pe"] - m_b["q_pe"])
                        u_tl_s = ov_tl_s - left_ext
                        u_tl_e = ov_tl_e + right_ext
                        if u_tl_s < tl_cov_min:
                            need_l = tl_cov_min - u_tl_s
                            ins_l = tl_cov_min + tl_offset
                            ext_l = r_s_obj.seq[m_u["q_ps"] : min(m_u["q_pe"], m_u["q_ps"] + need_l)]
                            tl_seq = tl_seq[:ins_l] + ext_l + tl_seq[ins_l:]
                            tl_offset += len(ext_l)
                            tl_cov_min = u_tl_s
                        if u_tl_e > tl_cov_max:
                            need_r = u_tl_e - tl_cov_max
                            ins_r = tl_cov_max + tl_offset
                            ext_r = r_s_obj.seq[max(m_u["q_ps"], m_u["q_pe"] - need_r) : m_u["q_pe"]]
                            tl_seq = tl_seq[:ins_r] + ext_r + tl_seq[ins_r:]
                            tl_cov_max = u_tl_e
                        if cl_u["rep"]["strand"] == -1:
                            fr_end = (m_u["q_fo"] - m_u["q_pe"] - m_u["q_sp"]) % 3
                            u_tl_fo = u_tl_e
                            u_tl_sp = (-fr_end) % 3
                        else:
                            fr_start = (m_u["q_ps"] - m_u["q_fo"] - m_u["q_sp"]) % 3
                            u_tl_fo = u_tl_s
                            u_tl_sp = (-fr_start) % 3
                        placed[cl_u["id"]] = (u_tl_s, u_tl_e, u_tl_fo, u_tl_sp, cl_u)
                        bridged_one = True
                    if not bridged_one:
                        break

                comp_spans: Dict[Any, Tuple[int, int, int, int, Dict[str, Any]]] = {
                    cid: (ts + tl_offset, te + tl_offset, tfo + tl_offset, tsp, cobj)
                    for cid, (ts, te, tfo, tsp, cobj) in placed.items()
                }
                comp_tpl_rec = (
                    comp_rep_rec
                    if (tl_offset == 0 and len(tl_seq) == len(comp_rep_rec.seq))
                    else ViralRecord(id=comp_rep_rec.id, seq=tl_seq)
                )

                tl_bps = sorted(
                    {sp[0] for sp in comp_spans.values()}
                    | {sp[1] for sp in comp_spans.values()}
                )
                raw_sub_blocks: List[GenomeBlock] = []
                for bp_i in range(len(tl_bps) - 1):
                    s_tl, e_tl = tl_bps[bp_i], tl_bps[bp_i + 1]
                    if e_tl <= s_tl:
                        continue
                    cov_items = [
                        (cid, sp[0], sp[1], sp[2], sp[3], sp[4])
                        for cid, sp in comp_spans.items()
                        if sp[0] <= s_tl and sp[1] >= e_tl
                    ]
                    if not cov_items:
                        raw_sub_blocks.append(
                            GenomeBlock(
                                name=f"INTERGENIC_{comp_ins_pos}_{comp_ins_pos}",
                                block_type="NON_CODING",
                                ref_start=comp_ins_pos,
                                ref_end=comp_ins_pos,
                                reading_frame=0,
                                metadata={
                                    "ref_absent": True,
                                    "comp_ins_pos": comp_ins_pos,
                                    "tl_start": s_tl,
                                    "tl_end": e_tl,
                                    "union_covering_clusters": [],
                                    "union_comp_clusters": comp_cls,
                                    "union_comp_spans": comp_spans,
                                    "union_comp_rep_id": comp_rep_rid,
                                    "union_rep_record": comp_tpl_rec,
                                    "union_spacer_sep": True,
                                },
                            )
                        )
                        continue

                    frames_tl: Set[Tuple[int, int]] = set()
                    for _cid_c, _ts_c, _te_c, tfo_c, tsp_c, cl_c in cov_items:
                        st_c = int(cl_c["rep"]["strand"])
                        if st_c == -1:
                            fr_c = (tfo_c - e_tl - tsp_c) % 3
                        else:
                            fr_c = (s_tl - tfo_c - tsp_c) % 3
                        frames_tl.add((st_c, fr_c))

                    pri_cid, pri_tl_s, pri_tl_e, pri_fo, pri_sp, pri_cl = _select_priority_cluster_item(cov_items)
                    pri_strand = int(pri_cl["rep"]["strand"])
                    if pri_strand == -1:
                        pri_fr = (pri_fo - e_tl - pri_sp) % 3
                    else:
                        pri_fr = (s_tl - pri_fo - pri_sp) % 3
                    cov_cls_list = [it[5] for it in cov_items]
                    pri_gene = pri_cl["gene_name"]

                    if len(frames_tl) == 1:
                        b_type_sub = "CDS"
                        b_strand_sub = pri_strand
                        b_fr_sub = pri_fr
                        b_name_sub = f"CDS_{pri_gene}_{comp_ins_pos}_{comp_ins_pos}"
                        meta_sub: Dict[str, Any] = {
                            "gene": pri_gene,
                            "sub_idx": pri_cl["rep"]["sub_idx"],
                            "covering_features": [c["gene_name"] for c in cov_cls_list],
                            "union_cluster_id": pri_cid,
                            "union_cluster": pri_cl,
                            "union_covering_clusters": cov_cls_list,
                            "union_comp_clusters": comp_cls,
                            "union_comp_spans": comp_spans,
                            "union_comp_rep_id": comp_rep_rid,
                            "union_rep_record": comp_tpl_rec,
                            "union_rep_feat": pri_cl["rep"]["feat"],
                            "union_rep_seg": (s_tl, e_tl, pri_fo, pri_sp),
                            "union_rep_feat_seg": (pri_tl_s, pri_tl_e),
                            "union_rep_sub_count": pri_cl["rep"]["sub_count"],
                            "union_rep_len": e_tl - s_tl,
                            "tl_start": s_tl,
                            "tl_end": e_tl,
                            "comp_ins_pos": comp_ins_pos,
                            "ref_absent": True,
                        }
                    else:
                        gene_names_sub = list(dict.fromkeys(c["gene_name"] for c in cov_cls_list))
                        b_type_sub = "CDS_OVERLAP" if self.overlap_mode != "nucleotide" else "NON_CODING"
                        b_strand_sub = pri_strand if b_type_sub == "CDS_OVERLAP" else 1
                        b_fr_sub = pri_fr if b_type_sub == "CDS_OVERLAP" else 0
                        b_name_sub = f"OVERLAP_{'_'.join(gene_names_sub)}_{comp_ins_pos}_{comp_ins_pos}"
                        meta_sub = {
                            "gene": pri_gene,
                            "priority_gene": pri_gene,
                            "overlapping_genes": gene_names_sub,
                            "sub_idx": pri_cl["rep"]["sub_idx"],
                            "covering_features": [c["gene_name"] for c in cov_cls_list],
                            "union_cluster_id": pri_cid,
                            "union_cluster": pri_cl,
                            "union_covering_clusters": cov_cls_list,
                            "union_comp_clusters": comp_cls,
                            "union_comp_spans": comp_spans,
                            "union_comp_rep_id": comp_rep_rid,
                            "union_rep_record": comp_tpl_rec,
                            "union_rep_feat": pri_cl["rep"]["feat"],
                            "union_rep_seg": (s_tl, e_tl, pri_fo, pri_sp),
                            "union_rep_feat_seg": (pri_tl_s, pri_tl_e),
                            "union_rep_sub_count": pri_cl["rep"]["sub_count"],
                            "union_rep_len": e_tl - s_tl,
                            "tl_start": s_tl,
                            "tl_end": e_tl,
                            "comp_ins_pos": comp_ins_pos,
                            "ref_absent": True,
                        }
                    raw_sub_blocks.append(
                        GenomeBlock(
                            name=b_name_sub,
                            block_type=b_type_sub,
                            strand=b_strand_sub,
                            ref_start=comp_ins_pos,
                            ref_end=comp_ins_pos,
                            reading_frame=b_fr_sub,
                            metadata=meta_sub,
                        )
                    )

                # Merge adjacent compatible sub-blocks inside component
                merged_sub_blocks: List[GenomeBlock] = []
                for sb_blk in raw_sub_blocks:
                    if not merged_sub_blocks:
                        merged_sub_blocks.append(sb_blk)
                        continue
                    prev_sb = merged_sub_blocks[-1]
                    can_merge_sb = False
                    if prev_sb.block_type == sb_blk.block_type == "NON_CODING":
                        prev_ovg = prev_sb.metadata.get("overlapping_genes")
                        cur_ovg = sb_blk.metadata.get("overlapping_genes")
                        if (not prev_ovg and not cur_ovg) or (prev_ovg and prev_ovg == cur_ovg):
                            can_merge_sb = True
                    elif (
                        prev_sb.block_type == sb_blk.block_type == "CDS"
                        and prev_sb.strand == sb_blk.strand
                        and prev_sb.metadata.get("union_cluster_id") == sb_blk.metadata.get("union_cluster_id")
                        and {c["id"] for c in (prev_sb.metadata.get("union_covering_clusters") or [])}
                        == {c["id"] for c in (sb_blk.metadata.get("union_covering_clusters") or [])}
                        and _tl_frames_continuous(prev_sb, sb_blk)
                    ):
                        can_merge_sb = True
                    elif (
                        prev_sb.block_type == sb_blk.block_type == "CDS_OVERLAP"
                        and prev_sb.strand == sb_blk.strand
                        and prev_sb.metadata.get("union_cluster_id") == sb_blk.metadata.get("union_cluster_id")
                        and _tl_frames_continuous(prev_sb, sb_blk)
                    ):
                        can_merge_sb = True

                    if can_merge_sb:
                        new_tl_s = int(prev_sb.metadata["tl_start"])
                        new_tl_e = int(sb_blk.metadata["tl_end"])
                        prev_sb.metadata["tl_end"] = new_tl_e
                        prev_sb.metadata["union_rep_len"] = new_tl_e - new_tl_s
                        if prev_sb.block_type in ("CDS", "CDS_OVERLAP"):
                            p_seg = prev_sb.metadata["union_rep_seg"]
                            prev_sb.metadata["union_rep_seg"] = (new_tl_s, new_tl_e, p_seg[2], p_seg[3])
                            if prev_sb.strand == -1:
                                prev_sb.reading_frame = sb_blk.reading_frame
                            seen_cids = {c["id"] for c in (prev_sb.metadata.get("union_covering_clusters") or [])}
                            for c_it in (sb_blk.metadata.get("union_covering_clusters") or []):
                                if c_it["id"] not in seen_cids:
                                    prev_sb.metadata["union_covering_clusters"].append(c_it)
                                    seen_cids.add(c_it["id"])
                            prev_sb.metadata["covering_features"] = [
                                c["gene_name"] for c in prev_sb.metadata["union_covering_clusters"]
                            ]
                        if prev_sb.metadata.get("overlapping_genes"):
                            merged_genes_sb = list(
                                dict.fromkeys(
                                    (prev_sb.metadata.get("overlapping_genes") or [])
                                    + (sb_blk.metadata.get("overlapping_genes") or [])
                                )
                            )
                            prev_sb.metadata["overlapping_genes"] = merged_genes_sb
                            prev_sb.name = f"OVERLAP_{'_'.join(merged_genes_sb)}_{comp_ins_pos}_{comp_ins_pos}"
                    else:
                        merged_sub_blocks.append(sb_blk)

                # Disambiguate duplicate sub-block base names with _part{k} (e.g., contained overlaps)
                base_prefixes = [sb_b.name.rsplit("_", 2)[0] for sb_b in merged_sub_blocks]
                prefix_counts = Counter(base_prefixes)
                prefix_seen: Counter = Counter()
                for sb_b, base_pfx in zip(merged_sub_blocks, base_prefixes):
                    if prefix_counts[base_pfx] > 1:
                        prefix_seen[base_pfx] += 1
                        sb_b.name = f"{base_pfx}_part{prefix_seen[base_pfx]}_{comp_ins_pos}_{comp_ins_pos}"

                comp_entries.append(
                    {
                        "ins_pos": comp_ins_pos,
                        "sub_blocks": merged_sub_blocks,
                        "outer_spans": outer_spans_by_rid,
                        "total_members": len(outer_spans_by_rid),
                        "first_seen": min(c["first_seen"] for c in comp_cls),
                        "comp_name": merged_sub_blocks[0].name,
                    }
                )

            # Step 4c.3: Group components by ins_pos, topologically sort distinct components,
            # and insert INTERGENIC_sep ONLY between distinct components
            by_pos: Dict[int, List[Dict[str, Any]]] = defaultdict(list)
            for comp_e in comp_entries:
                by_pos[int(comp_e["ins_pos"])].append(comp_e)

            for ins_pos in sorted(by_pos.keys()):
                comps_here = by_pos[ins_pos]
                if len(comps_here) > 1:
                    n_it = len(comps_here)
                    adj_edges: Dict[int, Set[int]] = {i: set() for i in range(n_it)}
                    indeg: Dict[int, int] = {i: 0 for i in range(n_it)}
                    for i in range(n_it):
                        for j_i in range(n_it):
                            if i == j_i:
                                continue
                            osp_i = comps_here[i]["outer_spans"]
                            osp_j = comps_here[j_i]["outer_spans"]
                            shared_rids = set(osp_i.keys()) & set(osp_j.keys())
                            if any(osp_i[rid][1] <= osp_j[rid][0] for rid in shared_rids):
                                if j_i not in adj_edges[i]:
                                    adj_edges[i].add(j_i)
                                    indeg[j_i] += 1
                    ordered_indices: List[int] = []
                    ready = [i for i in range(n_it) if indeg[i] == 0]
                    while ready:
                        ready.sort(
                            key=lambda idx: (
                                -comps_here[idx]["total_members"],
                                comps_here[idx]["first_seen"],
                                comps_here[idx]["comp_name"],
                            )
                        )
                        cur = ready.pop(0)
                        ordered_indices.append(cur)
                        for nxt in adj_edges[cur]:
                            indeg[nxt] -= 1
                            if indeg[nxt] == 0:
                                ready.append(nxt)
                    if len(ordered_indices) < n_it:
                        rem_set = set(range(n_it)) - set(ordered_indices)
                        for i in sorted(
                            rem_set,
                            key=lambda idx: (
                                -comps_here[idx]["total_members"],
                                comps_here[idx]["first_seen"],
                                comps_here[idx]["comp_name"],
                            ),
                        ):
                            ordered_indices.append(i)
                    comps_here = [comps_here[i] for i in ordered_indices]

                ins_blocks: List[GenomeBlock] = []
                for it_idx, comp_e in enumerate(comps_here):
                    if it_idx > 0:
                        ins_blocks.append(
                            GenomeBlock(
                                name=f"INTERGENIC_{ins_pos}_{ins_pos}_sep_{it_idx}",
                                block_type="NON_CODING",
                                ref_start=ins_pos,
                                ref_end=ins_pos,
                                reading_frame=0,
                                metadata={"union_spacer_sep": True, "sep_idx": it_idx},
                            )
                        )
                    ins_blocks.extend(comp_e["sub_blocks"])
                if ins_pos == 0:
                    merged_blocks = ins_blocks + merged_blocks
                elif ins_pos >= ref_len:
                    merged_blocks = merged_blocks + ins_blocks
                else:
                    # Find where ins_pos falls in merged_blocks
                    new_merged: List[GenomeBlock] = []
                    inserted = False
                    for b in merged_blocks:
                        if not inserted and b.ref_start < ins_pos < b.ref_end:
                            if b.block_type == "NON_CODING" and not b.metadata.get("overlapping_genes"):
                                left_name = "5UTR" if b.ref_start == 0 else f"INTERGENIC_{b.ref_start}_{ins_pos}"
                                right_name = "3UTR" if b.ref_end == ref_len else f"INTERGENIC_{ins_pos}_{b.ref_end}"
                                left_b = GenomeBlock(
                                    name=left_name,
                                    block_type="NON_CODING",
                                    ref_start=b.ref_start,
                                    ref_end=ins_pos,
                                    reading_frame=0,
                                )
                                right_b = GenomeBlock(
                                    name=right_name,
                                    block_type="NON_CODING",
                                    ref_start=ins_pos,
                                    ref_end=b.ref_end,
                                    reading_frame=0,
                                )
                                new_merged.append(left_b)
                                new_merged.extend(ins_blocks)
                                new_merged.append(right_b)
                                inserted = True
                                continue
                            # Fallback if ins_pos landed inside a CDS: snap to nearest boundary
                            if (ins_pos - b.ref_start) <= (b.ref_end - ins_pos):
                                for ib in ins_blocks:
                                    ib.ref_start = b.ref_start
                                    ib.ref_end = b.ref_start
                                    if ib.block_type == "NON_CODING" and not ib.metadata.get("overlapping_genes"):
                                        ib.name = f"INTERGENIC_{b.ref_start}_{b.ref_start}_sep_{ib.metadata.get('sep_idx', 1)}"
                                    else:
                                        ib.name = f"{ib.name.rsplit('_', 2)[0]}_{b.ref_start}_{b.ref_start}"
                                new_merged.extend(ins_blocks)
                                new_merged.append(b)
                            else:
                                for ib in ins_blocks:
                                    ib.ref_start = b.ref_end
                                    ib.ref_end = b.ref_end
                                    if ib.block_type == "NON_CODING" and not ib.metadata.get("overlapping_genes"):
                                        ib.name = f"INTERGENIC_{b.ref_end}_{b.ref_end}_sep_{ib.metadata.get('sep_idx', 1)}"
                                    else:
                                        ib.name = f"{ib.name.rsplit('_', 2)[0]}_{b.ref_end}_{b.ref_end}"
                                new_merged.append(b)
                                new_merged.extend(ins_blocks)
                            inserted = True
                            continue
                        if not inserted and ins_pos == b.ref_start:
                            new_merged.extend(ins_blocks)
                            inserted = True
                        new_merged.append(b)
                        if not inserted and ins_pos == b.ref_end:
                            new_merged.extend(ins_blocks)
                            inserted = True
                    if not inserted:
                        new_merged.extend(ins_blocks)
                    merged_blocks = new_merged

            # Wrap contiguous 0-width runs with prunable NON_CODING spacer separators when abutting CDS blocks
            # (or genome ends) so genuine leading/trailing IGRs never leak into adjacent CDS/0-width blocks.
            padded_merged: List[GenomeBlock] = []
            idx_m = 0
            n_m = len(merged_blocks)
            while idx_m < n_m:
                cur_b = merged_blocks[idx_m]
                if (
                    cur_b.ref_start == cur_b.ref_end
                    and (cur_b.metadata.get("ref_absent") or cur_b.metadata.get("union_spacer_sep"))
                ):
                    run_pos = cur_b.ref_start
                    run_end = idx_m + 1
                    while (
                        run_end < n_m
                        and merged_blocks[run_end].ref_start == merged_blocks[run_end].ref_end == run_pos
                        and (
                            merged_blocks[run_end].metadata.get("ref_absent")
                            or merged_blocks[run_end].metadata.get("union_spacer_sep")
                        )
                    ):
                        run_end += 1
                    run_slice = merged_blocks[idx_m:run_end]
                    prev_b = padded_merged[-1] if padded_merged else None
                    next_b = merged_blocks[run_end] if run_end < n_m else None
                    if run_slice[0].block_type in ("CDS", "CDS_OVERLAP") and (
                        (prev_b is None and run_pos == 0)
                        or (
                            prev_b is not None
                            and prev_b.block_type in ("CDS", "CDS_OVERLAP")
                            and not prev_b.metadata.get("ref_absent")
                        )
                    ):
                        padded_merged.append(
                            GenomeBlock(
                                name=f"INTERGENIC_{run_pos}_{run_pos}_sep_pre",
                                block_type="NON_CODING",
                                ref_start=run_pos,
                                ref_end=run_pos,
                                reading_frame=0,
                                metadata={"union_spacer_sep": True, "union_edge_sep": "pre"},
                            )
                        )
                    padded_merged.extend(run_slice)
                    if run_slice[-1].block_type in ("CDS", "CDS_OVERLAP") and (
                        (next_b is None and run_pos >= ref_len)
                        or (
                            next_b is not None
                            and next_b.block_type in ("CDS", "CDS_OVERLAP")
                            and not next_b.metadata.get("ref_absent")
                        )
                    ):
                        padded_merged.append(
                            GenomeBlock(
                                name=f"INTERGENIC_{run_pos}_{run_pos}_sep_post",
                                block_type="NON_CODING",
                                ref_start=run_pos,
                                ref_end=run_pos,
                                reading_frame=0,
                                metadata={"union_spacer_sep": True, "union_edge_sep": "post"},
                            )
                        )
                    idx_m = run_end
                else:
                    padded_merged.append(cur_b)
                    idx_m += 1
            merged_blocks = padded_merged

        # Disambiguate any duplicate block names (e.g., divergent union components at same comp_ins_pos)
        seen_block_names: Set[str] = set()
        for blk_u in merged_blocks:
            orig_bname = blk_u.name
            if orig_bname in seen_block_names:
                parts_bn = orig_bname.rsplit("_", 2)
                k_u = 2
                if len(parts_bn) == 3 and parts_bn[1].isdigit() and parts_bn[2].isdigit():
                    base_bn, rs_bn, re_bn = parts_bn
                    cand_bn = f"{base_bn}_u{k_u}_{rs_bn}_{re_bn}"
                    while cand_bn in seen_block_names:
                        k_u += 1
                        cand_bn = f"{base_bn}_u{k_u}_{rs_bn}_{re_bn}"
                else:
                    cand_bn = f"{orig_bname}_u{k_u}"
                    while cand_bn in seen_block_names:
                        k_u += 1
                        cand_bn = f"{orig_bname}_u{k_u}"
                blk_u.name = cand_bn
            seen_block_names.add(blk_u.name)

        # Step 4d: Tier 2 optional miniprot boundary transfer for missing reference CDSs
        records_needing_tier2: List[ViralRecord] = []
        needed_feat_indices: Set[int] = set()

        for r in self.active_records:
            if r.id == ref.id:
                continue
            t1 = tier1_by_rec.get(r.id, {})
            splits_r = split_spans_by_rec.get(r.id, {})
            missing_feats = {
                feat_idx
                for feat_idx in range(num_real_ref_cds)
                if not all(
                    ((feat_idx, sub_idx) in t1 or (feat_idx, sub_idx) in splits_r)
                    for sub_idx in range(len(adjusted_sub_locs[feat_idx]))
                )
            }
            if missing_feats:
                records_needing_tier2.append(r)
                needed_feat_indices.update(missing_feats)

        tier2_by_rec: Dict[str, Dict[Tuple[int, int], Tuple[FeatureSpan, int, int, int, int, int]]] = {}
        if self._resolved_miniprot and records_needing_tier2 and needed_feat_indices:
            mp_hits = run_miniprot_boundary_transfer(
                ref_record=ref,
                query_records=records_needing_tier2,
                miniprot_bin=self._resolved_miniprot,
                genetic_code=self.genetic_code,
                threads=self.threads,
                target_feat_indices=needed_feat_indices,
                circular=self.circular,
            )
            for r in records_needing_tier2:
                lo = self.get_liftover(r)
                t1 = tier1_by_rec.get(r.id, {})
                r_mp_feats = [
                    mp_hits[(r.id, f_idx)]
                    for f_idx in needed_feat_indices
                    if (r.id, f_idx) in mp_hits
                ]
                if r_mp_feats:
                    t2_all = _match_cds_segments_by_overlap(
                        cds_features,
                        adjusted_sub_locs,
                        lo,
                        r_mp_feats,
                        query_seq_len=len(r.seq),
                        circular=self.circular,
                        check_ref_coverage=True,
                    )
                    tier2_by_rec[r.id] = {k: v for k, v in t2_all.items() if k not in t1}

        # Step 5: Index-keyed breakpoint & boundary resolution across all active records
        num_blocks = len(merged_blocks)
        merged_bps = [b.ref_start for b in merged_blocks] + [merged_blocks[-1].ref_end]

        # Precompute reference segment end/start maps for overlap-to-gap inversions
        ref_bp_starts: Dict[int, Set[Tuple[int, int]]] = defaultdict(set)
        ref_bp_ends: Dict[int, Set[Tuple[int, int]]] = defaultdict(set)
        for feat_idx in range(num_real_ref_cds):
            for sub_idx, (phys_s, phys_e, _fs, _sp) in enumerate(adjusted_sub_locs[feat_idx]):
                ref_bp_starts[max(0, min(phys_s, ref_len))].add((feat_idx, sub_idx))
                ref_bp_ends[max(0, min(phys_e, ref_len))].add((feat_idx, sub_idx))

        rearranged_rids: Set[str] = set()
        internal_sep_by_boundary: Dict[int, Dict[str, Tuple[int, int]]] = defaultdict(dict)
        for r in self.active_records:
            lo = self.get_liftover(r)
            if r.id == ref.id:
                for b in merged_blocks:
                    if b.metadata.get("ref_absent"):
                        b.seq_coords[r.id] = (b.ref_start, b.ref_end)
                        b.sequences[r.id] = ""
                        b.metadata.setdefault("boundary_info", {})[r.id] = {
                            "tier": "ABSENT_COLLAPSED",
                            "matched_gene": "",
                            "own_cds_matched": False,
                            "is_split_gene": False,
                            "own_start": None,
                            "own_end": None,
                            "lifted_span": (b.ref_start, b.ref_end),
                            "resolved_span": (b.ref_start, b.ref_end),
                            "delta_5p": None,
                            "delta_3p": None,
                            "liftover_delta_5p": 0,
                            "liftover_delta_3p": 0,
                            "liftover_identity": 0.0,
                            "is_5p_partial": False,
                            "is_3p_partial": False,
                        }
                    else:
                        b.seq_coords[r.id] = (b.ref_start, b.ref_end)
                        b.sequences[r.id] = r.seq[b.ref_start:b.ref_end]
                        if b.block_type in ("CDS", "CDS_OVERLAP"):
                            pri_u_cl = b.metadata.get("priority_union_cluster")
                            if (
                                b.block_type == "CDS_OVERLAP"
                                and pri_u_cl is not None
                                and b.metadata.get("covering_keys")
                                and r.id not in pri_u_cl["members"]
                            ):
                                b.metadata.setdefault("boundary_info", {})[r.id] = {
                                    "tier": "REFERENCE",
                                    "matched_gene": "",
                                    "own_cds_matched": False,
                                    "lacks_priority_union_gene": True,
                                    "own_start": None,
                                    "own_end": None,
                                    "lifted_span": (b.ref_start, b.ref_end),
                                    "resolved_span": (b.ref_start, b.ref_end),
                                    "delta_5p": None,
                                    "delta_3p": None,
                                    "liftover_delta_5p": 0,
                                    "liftover_delta_3p": 0,
                                    "liftover_identity": 100.0,
                                    "is_5p_partial": (b.ref_end == ref_len) if b.strand == -1 else (b.ref_start == 0),
                                    "is_3p_partial": False,
                                }
                            elif pri_u_cl is not None and r.id not in pri_u_cl["members"]:
                                rep_m_u = pri_u_cl.get("rep") or {}
                                rep_f_u = rep_m_u.get("feat")
                                rep_s_u = int(rep_m_u.get("q_ps", 0))
                                rep_e_u = int(rep_m_u.get("q_pe", 0))
                                rep_rec_u = rep_m_u.get("record")
                                rep_seq_len_u = len(rep_rec_u.seq) if rep_rec_u is not None else 0
                                tpl_is_3p_u = (
                                    _compute_block_is_3p_partial(
                                        strand=b.strand,
                                        qs=rep_s_u,
                                        qe=rep_e_u,
                                        seq_len=rep_seq_len_u,
                                        feat=rep_f_u,
                                        sub_idx=int(rep_m_u.get("sub_idx", 0)),
                                        sub_count=int(rep_m_u.get("sub_count", 1)),
                                        seg_s=int(rep_m_u.get("orig_q_ps", rep_s_u)),
                                        seg_e=int(rep_m_u.get("orig_q_pe", rep_e_u)),
                                    )
                                    if rep_f_u is not None
                                    else False
                                )
                                rep_has_3p_fl_u = (
                                    (rep_s_u > 0) if b.strand == -1 else (rep_e_u < rep_seq_len_u)
                                )
                                is_3p_p_r = _compute_block_is_3p_partial(
                                    strand=b.strand,
                                    qs=b.ref_start,
                                    qe=b.ref_end,
                                    seq_len=ref_len,
                                    template_is_3p_partial=tpl_is_3p_u,
                                    ref_has_3p_flank=rep_has_3p_fl_u,
                                )
                                b.metadata.setdefault("boundary_info", {})[r.id] = {
                                    "tier": "LIFTOVER",
                                    "matched_gene": "",
                                    "own_cds_matched": False,
                                    "own_start": None,
                                    "own_end": None,
                                    "lifted_span": (b.ref_start, b.ref_end),
                                    "resolved_span": (b.ref_start, b.ref_end),
                                    "delta_5p": None,
                                    "delta_3p": None,
                                    "liftover_delta_5p": 0,
                                    "liftover_delta_3p": 0,
                                    "liftover_identity": 100.0,
                                    "is_5p_partial": (b.ref_end == ref_len) if b.strand == -1 else (b.ref_start == 0),
                                    "is_3p_partial": is_3p_p_r,
                                }
                            else:
                                fi_r = b.metadata.get("feat_idx")
                                si_r = b.metadata.get(
                                    "priority_sub_idx" if b.block_type == "CDS_OVERLAP" else "sub_idx", 0
                                )
                                f_r = cds_features[fi_r] if fi_r is not None else b.metadata.get("feature")
                                segs_r = adjusted_sub_locs.get(fi_r, []) if fi_r is not None else []
                                seg_r = segs_r[si_r] if (segs_r and 0 <= si_r < len(segs_r)) else None
                                is_3p_p_r = _compute_block_is_3p_partial(
                                    strand=b.strand,
                                    qs=b.ref_start,
                                    qe=b.ref_end,
                                    seq_len=ref_len,
                                    feat=f_r,
                                    sub_idx=si_r,
                                    sub_count=len(segs_r) if segs_r else 1,
                                    seg_s=seg_r[0] if seg_r else None,
                                    seg_e=seg_r[1] if seg_r else None,
                                )
                                b.metadata.setdefault("boundary_info", {})[r.id] = {
                                    "tier": "REFERENCE",
                                    "matched_gene": b.metadata.get("gene", ""),
                                    "own_cds_matched": True,
                                    "own_start": b.ref_start,
                                    "own_end": b.ref_end,
                                    "lifted_span": (b.ref_start, b.ref_end),
                                    "resolved_span": (b.ref_start, b.ref_end),
                                    "delta_5p": 0,
                                    "delta_3p": 0,
                                    "liftover_delta_5p": 0,
                                    "liftover_delta_3p": 0,
                                    "liftover_identity": 100.0,
                                    "is_5p_partial": (b.ref_end == ref_len) if b.strand == -1 else (b.ref_start == 0),
                                    "is_3p_partial": is_3p_p_r,
                                }
                continue

            was_unannotated = not r.get_cds_features()
            raw_lifted = [lo.map_ref_position(bp) for bp in merged_bps]
            raw_lifted[0] = 0
            raw_lifted[-1] = len(r.seq)
            for k_bp in range(1, num_blocks):
                prev_b_k = merged_blocks[k_bp - 1]
                cur_b_k = merged_blocks[k_bp]
                if (
                    prev_b_k.block_type in ("CDS", "CDS_OVERLAP")
                    and not prev_b_k.metadata.get("ref_absent")
                    and cur_b_k.metadata.get("union_spacer_sep")
                    and cur_b_k.metadata.get("union_edge_sep") == "pre"
                    and prev_b_k.ref_end > 0
                ):
                    end_pos_k = _map_ref_span_end(lo, prev_b_k.ref_end)
                    raw_lifted[k_bp] = max(raw_lifted[k_bp - 1], min(raw_lifted[k_bp], end_pos_k))
                elif (
                    prev_b_k.metadata.get("union_spacer_sep")
                    and prev_b_k.metadata.get("union_edge_sep") == "post"
                    and cur_b_k.block_type in ("CDS", "CDS_OVERLAP")
                    and not cur_b_k.metadata.get("ref_absent")
                    and cur_b_k.ref_start < ref_len
                ):
                    start_pos_k = _map_ref_span_start(lo, cur_b_k.ref_start)
                    raw_lifted[k_bp] = max(raw_lifted[k_bp], min(len(r.seq), start_pos_k))
            for j in range(1, len(raw_lifted)):
                if raw_lifted[j] < raw_lifted[j - 1]:
                    raw_lifted[j] = raw_lifted[j - 1]

            t1 = tier1_by_rec.get(r.id, {})
            t2 = tier2_by_rec.get(r.id, {})
            splits_r = split_spans_by_rec.get(r.id, {})
            seg_anchors: Dict[Tuple[int, int], Tuple[str, int, FeatureSpan, int, int, int, int, int]] = {}
            for seg_key, val in t2.items():
                seg_anchors[seg_key] = ("MINIPROT", 1, *val)
            for seg_key, val in t1.items():
                seg_anchors[seg_key] = ("OWN_CDS", 2, *val)
            outer_ends: Dict[Tuple[int, int], int] = {k: v[1] for k, v in splits_r.items()}
            outer_starts: Dict[Tuple[int, int], int] = {k: v[0] for k, v in splits_r.items()}

            mapped_coords = list(raw_lifted)
            coord_priority = [0] * (num_blocks + 1)
            coord_tier = ["LIFTOVER"] * (num_blocks + 1)
            coord_priority[0] = 3
            coord_priority[-1] = 3
            coord_tier[0] = "BOUNDARY"
            coord_tier[-1] = "BOUNDARY"

            # Overlap-to-gap inversions on reference-derived overlap blocks
            inverted_handled: Set[int] = set()
            decoupled_ov_blocks: Set[int] = set()
            for k in range(1, num_blocks - 1):
                mid_blk = merged_blocks[k]
                if mid_blk.metadata.get("ref_absent") or not mid_blk.metadata.get("overlapping_genes"):
                    continue
                bp1 = merged_bps[k]
                bp2 = merged_bps[k + 1]
                best_end_A = None
                for key in ref_bp_ends.get(bp2, set()):
                    if key in seg_anchors:
                        tier_s, pri_s, _qf, _qsidx, _qps, qpe, _qfs, _qsp = seg_anchors[key]
                        if best_end_A is None or pri_s > best_end_A[0]:
                            best_end_A = (pri_s, tier_s, qpe)
                    elif key in outer_ends:
                        if best_end_A is None or 2 > best_end_A[0]:
                            best_end_A = (2, "OWN_CDS", outer_ends[key])
                best_start_B = None
                for key in ref_bp_starts.get(bp1, set()):
                    if key in seg_anchors:
                        tier_s, pri_s, _qf, _qsidx, qps, _qpe, _qfs, _qsp = seg_anchors[key]
                        if best_start_B is None or pri_s > best_start_B[0]:
                            best_start_B = (pri_s, tier_s, qps)
                    elif key in outer_starts:
                        if best_start_B is None or 2 > best_start_B[0]:
                            best_start_B = (2, "OWN_CDS", outer_starts[key])
                if best_end_A is not None and best_start_B is not None:
                    pri_A, tier_A, q_A_end = best_end_A
                    pri_B, tier_B, q_B_start = best_start_B
                    if q_A_end < q_B_start:
                        mapped_coords[k] = q_A_end
                        coord_priority[k] = pri_A
                        coord_tier[k] = tier_A
                        mapped_coords[k + 1] = q_B_start
                        coord_priority[k + 1] = pri_B
                        coord_tier[k + 1] = tier_B
                        inverted_handled.add(k)
                        inverted_handled.add(k + 1)
                        if mid_blk.block_type == "CDS_OVERLAP":
                            decoupled_ov_blocks.add(k)

            # Index-keyed anchor candidates per boundary k (0..num_blocks)
            comp_lo_cache: Dict[Tuple[Any, int, int, int, int], PairwiseLiftover] = {}

            def _map_comp_tl_pos(
                tl_p: int,
                comp_spans_map: Dict[Any, Tuple[int, int, int, int, Dict[str, Any]]],
                comp_tpl_rec_obj: ViralRecord,
                pri_cid_pref: Any,
                rec_obj: ViralRecord = r,
                lo_cache: Dict[Tuple[Any, int, int, int, int], PairwiseLiftover] = comp_lo_cache,
            ) -> Optional[int]:
                for _cid, (cl_ts, cl_te, _tfo, _tsp, cl_obj) in comp_spans_map.items():
                    if rec_obj.id in cl_obj["members"]:
                        m_hit = cl_obj["members"][rec_obj.id]
                        if tl_p == cl_ts:
                            return int(m_hit["q_ps"])
                        if tl_p == cl_te:
                            return int(m_hit["q_pe"])
                cands_sp = [
                    (
                        1 if cid == pri_cid_pref else 0,
                        cl_te - cl_ts,
                        cid,
                        cl_ts,
                        cl_te,
                        cl_obj,
                    )
                    for cid, (cl_ts, cl_te, _tfo, _tsp, cl_obj) in comp_spans_map.items()
                    if rec_obj.id in cl_obj["members"] and cl_ts <= tl_p <= cl_te
                ]
                if not cands_sp:
                    return None
                _p_hit, _span_l, cid_best, cl_ts, cl_te, cl_best = max(cands_sp, key=lambda x: (x[0], x[1]))
                m_best = cl_best["members"][rec_obj.id]
                q_ps_m, q_pe_m = int(m_best["q_ps"]), int(m_best["q_pe"])
                tpl_sub = comp_tpl_rec_obj.seq[cl_ts:cl_te]
                q_sub = rec_obj.seq[q_ps_m:q_pe_m]
                if tpl_sub == q_sub:
                    return q_ps_m + (tl_p - cl_ts)
                cache_k = (cid_best, cl_ts, cl_te, q_ps_m, q_pe_m)
                if cache_k not in lo_cache:
                    lo_cache[cache_k] = PairwiseLiftover(
                        tpl_sub,
                        q_sub,
                        mafft_bin=self.mafft_bin,
                        accuracy=self.accuracy,
                    )
                return q_ps_m + lo_cache[cache_k].map_ref_position(tl_p - cl_ts)

            boundary_cands: Dict[
                int, List[Tuple[int, int, str, int, Optional[int], Optional[FeatureSpan]]]
            ] = defaultdict(list)
            for j, block in enumerate(merged_blocks):
                if block.metadata.get("ref_absent"):
                    if "union_comp_spans" in block.metadata:
                        cov_cls = block.metadata.get("union_covering_clusters") or []
                        if any(r.id in cl_c["members"] for cl_c in cov_cls):
                            tl_s = int(block.metadata["tl_start"])
                            tl_e = int(block.metadata["tl_end"])
                            c_spans = block.metadata["union_comp_spans"]
                            c_tpl = block.metadata["union_rep_record"]
                            pri_cid_pref = block.metadata.get("union_cluster_id")
                            q_sub_s = _map_comp_tl_pos(tl_s, c_spans, c_tpl, pri_cid_pref)
                            q_sub_e = _map_comp_tl_pos(tl_e, c_spans, c_tpl, pri_cid_pref)
                            if q_sub_s is not None and q_sub_e is not None and q_sub_e > q_sub_s:
                                boundary_cands[j].append((2, 0, "OWN_CDS", q_sub_s, None, None))
                                boundary_cands[j + 1].append((2, 1, "OWN_CDS", q_sub_e, None, None))
                    else:
                        u_cl = block.metadata.get("union_cluster")
                        if u_cl is not None and r.id in u_cl["members"]:
                            m = u_cl["members"][r.id]
                            ext_side = u_cl.get("ext_side")
                            has_core_b = m.get("core_anc_bound", True)
                            if ext_side == "left":
                                boundary_cands[j].append((2, 0, "OWN_CDS", m["q_ps"], None, None))
                                if has_core_b:
                                    boundary_cands[j + 1].append((2, 1, "OWN_CDS", m["q_pe"], None, None))
                                else:
                                    boundary_cands[j + 1].append((0, 1, "LIFTOVER", m["q_pe"], None, None))
                            elif ext_side == "right":
                                if has_core_b:
                                    boundary_cands[j].append((2, 0, "OWN_CDS", m["q_ps"], None, None))
                                else:
                                    boundary_cands[j].append((0, 0, "LIFTOVER", m["q_ps"], None, None))
                                boundary_cands[j + 1].append((2, 1, "OWN_CDS", m["q_pe"], None, None))
                            elif ext_side == "mid":
                                pri_l = 2 if m.get("core_anc_left_bound", True) else 0
                                tier_l = "OWN_CDS" if pri_l == 2 else "LIFTOVER"
                                pri_r = 2 if m.get("core_anc_right_bound", True) else 0
                                tier_r = "OWN_CDS" if pri_r == 2 else "LIFTOVER"
                                boundary_cands[j].append((pri_l, 0, tier_l, m["q_ps"], None, None))
                                boundary_cands[j + 1].append((pri_r, 1, tier_r, m["q_pe"], None, None))
                            else:
                                boundary_cands[j].append((2, 0, "OWN_CDS", m["q_ps"], None, None))
                                boundary_cands[j + 1].append((2, 1, "OWN_CDS", m["q_pe"], None, None))
                    continue

                for key in block.metadata.get("covering_keys") or []:
                    r_ps, r_pe = adjusted_sub_locs[key[0]][key[1]][:2]
                    if key in seg_anchors:
                        tier_s, pri_s, _qf, _qsidx, qps, qpe, _qfs, _qsp = seg_anchors[key]
                        if block.ref_start == r_ps:
                            bp_l = max(0, min(r_ps, ref_len))
                            prf_l = prf_bp_feats.get(bp_l, set())
                            if not (
                                key[0] in prf_l
                                and not _qf.has_ribosomal_slippage
                                and len(_qf.sub_locations) < 2
                            ):
                                boundary_cands[j].append((pri_s, 0, tier_s, qps, key[0], _qf))
                        if block.ref_end == r_pe:
                            bp_r = max(0, min(r_pe, ref_len))
                            prf_r = prf_bp_feats.get(bp_r, set())
                            if not (
                                key[0] in prf_r
                                and not _qf.has_ribosomal_slippage
                                and len(_qf.sub_locations) < 2
                            ):
                                boundary_cands[j + 1].append((pri_s, 1, tier_s, qpe, key[0], _qf))
                    elif key in outer_starts or key in outer_ends:
                        if key in outer_starts and block.ref_start == r_ps:
                            bp_l = max(0, min(r_ps, ref_len))
                            if key[0] not in prf_bp_feats.get(bp_l, set()):
                                boundary_cands[j].append((2, 0, "OWN_CDS", outer_starts[key], key[0], None))
                        if key in outer_ends and block.ref_end == r_pe:
                            bp_r = max(0, min(r_pe, ref_len))
                            if key[0] not in prf_bp_feats.get(bp_r, set()):
                                boundary_cands[j + 1].append((2, 1, "OWN_CDS", outer_ends[key], key[0], None))

                # Also anchor internal overlap boundaries from union accessory carriers (pri=1 so core Tier-1 wins ties)
                pri_fidx_blk = block.metadata.get("feat_idx")
                pri_sidx_blk = block.metadata.get(
                    "priority_sub_idx" if block.block_type == "CDS_OVERLAP" else "sub_idx", 0
                )
                has_real_pri_span = (
                    block.block_type == "CDS_OVERLAP"
                    and pri_fidx_blk is not None
                    and pri_fidx_blk < num_real_ref_cds
                    and (pri_fidx_blk, pri_sidx_blk) in seg_anchors
                )
                u_spans = block.metadata.get("union_cluster_spans") or {}
                for u_cl in block.metadata.get("union_clusters") or []:
                    if r.id in u_cl["members"]:
                        m = u_cl["members"][r.id]
                        u_span = u_spans.get(u_cl["id"])
                        if u_span is None:
                            continue
                        u_vs, u_ve = u_span
                        skip_prf_tail_u = bool(u_cl["rep"].get("is_prf_tail")) and has_real_pri_span
                        if u_cl.get("is_seg_start", True) and block.ref_start == u_vs and j > 0:
                            # Only anchor if this boundary came from the virtual union segment
                            if not any(
                                adjusted_sub_locs[k_r[0]][k_r[1]][0] == block.ref_start
                                for k_r in (block.metadata.get("covering_keys") or [])
                            ):
                                if not skip_prf_tail_u:
                                    boundary_cands[j].append((1, 0, "OWN_CDS", m["q_ps"], None, None))
                        if u_cl.get("is_seg_end", True) and block.ref_end == u_ve and j + 1 < num_blocks:
                            if not any(
                                adjusted_sub_locs[k_r[0]][k_r[1]][1] == block.ref_end
                                for k_r in (block.metadata.get("covering_keys") or [])
                            ):
                                if not skip_prf_tail_u:
                                    boundary_cands[j + 1].append((1, 1, "OWN_CDS", m["q_pe"], None, None))

            for k in range(1, num_blocks):
                if k in inverted_handled:
                    continue
                cands = boundary_cands.get(k)
                if cands:
                    best_pri, _is_end, best_tier, best_coord, best_fidx, best_qf = max(
                        cands, key=lambda x: (x[0], x[1], -x[3])
                    )
                    bp_k = merged_bps[k]
                    prf_fset_k = prf_bp_feats.get(bp_k, set())
                    if (
                        best_fidx is not None
                        and best_fidx in prf_fset_k
                        and best_qf is not None
                        and (best_qf.has_ribosomal_slippage or len(best_qf.sub_locations) >= 2)
                    ):
                        for (pf_i, ps_i), (p_bp_a, p_ns_i) in prf_3p_bp_by_seg.items():
                            if pf_i != best_fidx:
                                continue
                            segs_pf = adjusted_sub_locs.get(pf_i) or []
                            if p_ns_i >= len(segs_pf):
                                continue
                            p_bp_b = (
                                max(0, min(segs_pf[p_ns_i][1], ref_len))
                                if cds_features[pf_i].strand == -1
                                else max(0, min(segs_pf[p_ns_i][0], ref_len))
                            )
                            if bp_k not in (p_bp_a, p_bp_b):
                                continue
                            if _prf_raw_lifted_is_clean(
                                rec_seq=r.seq,
                                strand=cds_features[pf_i].strand,
                                bp=bp_k,
                                raw_pos=raw_lifted[k],
                                best_coord=best_coord,
                                feat_idx=pf_i,
                                sub_i=ps_i,
                                adjusted_sub_locs=adjusted_sub_locs,
                                seg_anchors=seg_anchors,
                                genetic_code=self.genetic_code,
                            ):
                                best_coord = raw_lifted[k]
                                best_tier = "LIFTOVER"
                                break
                    mapped_coords[k] = best_coord
                    coord_priority[k] = best_pri
                    coord_tier[k] = best_tier

            # Priority-aware monotonicity clamping
            seq_len_r = len(r.seq)
            for k in range(num_blocks + 1):
                mapped_coords[k] = max(0, min(seq_len_r, mapped_coords[k]))

            anc_indices = [k for k in range(num_blocks + 1) if coord_priority[k] > 0]
            for idx_pos in range(1, len(anc_indices)):
                curr_k = anc_indices[idx_pos]
                prev_k = anc_indices[idx_pos - 1]
                if mapped_coords[curr_k] < mapped_coords[prev_k]:
                    if coord_priority[curr_k] > coord_priority[prev_k]:
                        target_val = mapped_coords[curr_k]
                        back = idx_pos - 1
                        while back >= 0 and coord_priority[anc_indices[back]] < coord_priority[curr_k]:
                            bk = anc_indices[back]
                            if mapped_coords[bk] > target_val:
                                mapped_coords[bk] = target_val
                            back -= 1
                    else:
                        mapped_coords[curr_k] = mapped_coords[prev_k]
            for idx_pos in range(1, len(anc_indices)):
                curr_k = anc_indices[idx_pos]
                prev_k = anc_indices[idx_pos - 1]
                if mapped_coords[curr_k] < mapped_coords[prev_k]:
                    mapped_coords[curr_k] = mapped_coords[prev_k]

            for idx_pos in range(len(anc_indices) - 1):
                left_k = anc_indices[idx_pos]
                right_k = anc_indices[idx_pos + 1]
                lo_b = mapped_coords[left_k]
                hi_b = mapped_coords[right_k]
                for k in range(left_k + 1, right_k):
                    val = max(lo_b, min(hi_b, mapped_coords[k]))
                    if val < mapped_coords[k - 1]:
                        val = mapped_coords[k - 1]
                    mapped_coords[k] = val

            # Case C: Resolve ref_absent union blocks for non-member records via local inter-anchor liftover
            union_absent_blocks: Set[int] = set()
            union_local_ident: Dict[int, float] = {}
            union_local_spans: Dict[int, Tuple[int, int]] = {}
            union_local_lo: Dict[int, Tuple[PairwiseLiftover, int]] = {}
            case_c_lo_cache: Dict[Tuple[str, int, int, int, int], PairwiseLiftover] = {}
            for j, block in enumerate(merged_blocks):
                if not block.metadata.get("ref_absent") or block.block_type == "NON_CODING":
                    continue
                if "union_comp_spans" in block.metadata:
                    cov_cls = block.metadata.get("union_covering_clusters") or []
                    if not cov_cls:
                        union_absent_blocks.add(j)
                        continue
                    if any(r.id in cl_c["members"] for cl_c in cov_cls):
                        continue
                    comp_cls = block.metadata.get("union_comp_clusters") or []
                    if not was_unannotated and any(r.id in cl_c["members"] for cl_c in comp_cls):
                        union_absent_blocks.add(j)
                        continue
                else:
                    u_cl = block.metadata.get("union_cluster")
                    if u_cl is None:
                        union_absent_blocks.add(j)
                        continue
                    if r.id in u_cl["members"]:
                        continue

                u_cl = block.metadata["union_cluster"]
                rep_rec = block.metadata["union_rep_record"]
                rep_s, rep_e, _rep_fo, _rep_sp = block.metadata["union_rep_seg"]
                rep_len = int(block.metadata["union_rep_len"])
                if "union_comp_spans" in block.metadata:
                    c_spans = block.metadata["union_comp_spans"]
                    comp_min_s = min(sp[0] for sp in c_spans.values())
                    comp_max_e = max(sp[1] for sp in c_spans.values())
                    L_rep = max(0, comp_min_s - 200)
                    R_rep = min(len(rep_rec.seq), comp_max_e + 200)
                else:
                    rep_info = u_cl["rep"]
                    L_rep = max(0, min(rep_s - 200, rep_info.get("L_q", rep_s)))
                    R_rep = min(len(rep_rec.seq), max(rep_e + 200, rep_info.get("R_q", rep_e)))
                if rep_s - L_rep > 2000:
                    L_rep = rep_s - 2000
                if R_rep - rep_e > 2000:
                    R_rep = rep_e + 2000

                # Find flanking non-absent anchor/core boundaries around j
                k_left = j
                while k_left > 0:
                    if coord_priority[k_left] > 0:
                        break
                    if (
                        merged_blocks[k_left - 1].block_type in ("CDS", "CDS_OVERLAP")
                        and not merged_blocks[k_left - 1].metadata.get("ref_absent")
                    ):
                        break
                    k_left -= 1

                k_right = j + 1
                while k_right < num_blocks:
                    if coord_priority[k_right] > 0:
                        break
                    if (
                        merged_blocks[k_right].block_type in ("CDS", "CDS_OVERLAP")
                        and not merged_blocks[k_right].metadata.get("ref_absent")
                    ):
                        break
                    k_right += 1

                L_r = mapped_coords[k_left]
                R_r = mapped_coords[k_right]
                min_cov = max(15, int(0.30 * rep_len)) if rep_len >= 15 else max(3, int(0.50 * rep_len))
                unanc_left = coord_priority[k_left] == 0 and k_left > 0
                unanc_right = coord_priority[k_right] == 0 and k_right < num_blocks
                if (R_r - L_r < min_cov or "union_comp_spans" in block.metadata) and (
                    unanc_left or unanc_right
                ):
                    if unanc_left:
                        L_r = max(mapped_coords[k_left - 1], L_r - 2000)
                    if unanc_right:
                        R_r = min(mapped_coords[k_right + 1], R_r + 2000)
                if R_r - L_r < min_cov:
                    union_absent_blocks.add(j)
                    continue

                # Include up to 200 nt flanking context on unanchored sides to match rep_rec[L_rep:R_rep]
                # and cap query window if huge
                win_L_r, win_R_r = L_r, R_r
                if unanc_left:
                    win_L_r = max(mapped_coords[k_left - 1], min(win_L_r, mapped_coords[k_left] - 200))
                if unanc_right:
                    win_R_r = min(mapped_coords[k_right + 1], max(win_R_r, mapped_coords[k_right] + 200))
                max_cc_win = min(25000, max(5000, (R_rep - L_rep) + 2000))
                if win_R_r - win_L_r > max_cc_win:
                    orig_win_L, orig_win_R = win_L_r, win_R_r
                    mid = (mapped_coords[j] + mapped_coords[j + 1]) // 2
                    win_L_r = max(orig_win_L, min(orig_win_R - max_cc_win, mid - max_cc_win // 2))
                    win_R_r = min(orig_win_R, win_L_r + max_cc_win)

                cc_key = (rep_rec.id, L_rep, R_rep, win_L_r, win_R_r)
                if cc_key not in case_c_lo_cache:
                    cc_acc = (
                        "fast"
                        if max(R_rep - L_rep, win_R_r - win_L_r) > 5000
                        else self.accuracy
                    )
                    case_c_lo_cache[cc_key] = PairwiseLiftover(
                        rep_rec.seq[L_rep:R_rep],
                        r.seq[win_L_r:win_R_r],
                        mafft_bin=self.mafft_bin,
                        accuracy=cc_acc,
                    )
                local_u_lo = case_c_lo_cache[cc_key]
                paired_q_bases, nt_id = local_u_lo.aligned_query_coverage_for_ref_span(
                    rep_s - L_rep, rep_e - L_rep
                )
                if paired_q_bases >= min_cov and nt_id >= 0.45:
                    cand_s, cand_e = local_u_lo.map_ref_span(rep_s - L_rep, rep_e - L_rep)
                    if (cand_e - cand_s) > rep_len + 5:
                        snap_s = _map_ref_span_start(local_u_lo, rep_s - L_rep)
                        snap_e = _map_ref_span_end(local_u_lo, rep_e - L_rep)
                        if snap_e > snap_s:
                            cand_s, cand_e = snap_s, snap_e
                    q_cs = max(win_L_r, min(win_R_r, win_L_r + cand_s))
                    q_ce = max(q_cs, min(win_R_r, win_L_r + cand_e))
                    if local_u_lo._query_aln and local_u_lo._ref_to_col:
                        if q_ce < win_R_r and (q_ce - q_cs) < rep_len:
                            max_k_e = min(6, rep_len - (q_ce - q_cs), win_R_r - q_ce)
                            best_k_e = 0
                            for k_e in range(1, max_k_e + 1):
                                rel_rp = (rep_e - L_rep) - k_e
                                if rel_rp < 0 or rel_rp >= len(local_u_lo._ref_to_col) - 1:
                                    break
                                if local_u_lo._query_aln[local_u_lo._ref_to_col[rel_rp]] != "-":
                                    break
                                if r.seq[q_ce : q_ce + k_e] == rep_rec.seq[rep_e - k_e : rep_e]:
                                    best_k_e = k_e
                            if best_k_e > 0:
                                q_ce += best_k_e
                        if q_cs > win_L_r and (q_ce - q_cs) < rep_len:
                            max_k_s = min(6, rep_len - (q_ce - q_cs), q_cs - win_L_r)
                            best_k_s = 0
                            for k_s in range(1, max_k_s + 1):
                                rel_rp = (rep_s - L_rep) + k_s - 1
                                if rel_rp < 0 or rel_rp >= len(local_u_lo._ref_to_col) - 1:
                                    break
                                if local_u_lo._query_aln[local_u_lo._ref_to_col[rel_rp]] != "-":
                                    break
                                if r.seq[q_cs - k_s : q_cs] == rep_rec.seq[rep_s : rep_s + k_s]:
                                    best_k_s = k_s
                            if best_k_s > 0:
                                q_cs -= best_k_s
                    if q_ce - q_cs >= min_cov:
                        if coord_priority[k_left] == 0 and mapped_coords[k_left] > q_cs:
                            mapped_coords[k_left] = max(win_L_r, q_cs)
                        if coord_priority[k_right] == 0 and mapped_coords[k_right] < q_ce:
                            mapped_coords[k_right] = min(win_R_r, q_ce)
                        mapped_coords[j] = q_cs
                        mapped_coords[j + 1] = q_ce
                        for k_mid in range(k_left + 1, j):
                            mapped_coords[k_mid] = max(win_L_r, min(q_cs, mapped_coords[k_mid]))
                            if mapped_coords[k_mid] < mapped_coords[k_mid - 1]:
                                mapped_coords[k_mid] = mapped_coords[k_mid - 1]
                        for k_mid in range(j + 2, k_right):
                            mapped_coords[k_mid] = max(q_ce, min(win_R_r, mapped_coords[k_mid]))
                            if mapped_coords[k_mid] < mapped_coords[k_mid - 1]:
                                mapped_coords[k_mid] = mapped_coords[k_mid - 1]
                        union_local_ident[j] = nt_id * 100.0
                        union_local_spans[j] = (q_cs, q_ce)
                        union_local_lo[j] = (local_u_lo, L_rep)
                        continue

                union_absent_blocks.add(j)

            # Collapse union_absent_blocks cleanly to empty slices without leaking neighbor bases,
            # routing genuine internal intergenic gaps between present flanks into prunable NON_CODING separators.
            absent_internal_empty_coord: Dict[int, int] = {}
            sorted_absent = sorted(union_absent_blocks)
            absent_runs: List[Tuple[int, int]] = []
            for j_abs in sorted_absent:
                if absent_runs and j_abs == absent_runs[-1][1] + 1:
                    absent_runs[-1] = (absent_runs[-1][0], j_abs)
                else:
                    absent_runs.append((j_abs, j_abs))

            for run_a, run_b in absent_runs:
                L_run = mapped_coords[run_a]
                R_run = mapped_coords[run_b + 1]
                if (
                    coord_priority[run_a] == 0
                    and coord_priority[run_b + 1] == 0
                    and L_run < R_run
                ):
                    j_prev = run_a - 1
                    if (
                        j_prev >= 0
                        and j_prev not in union_absent_blocks
                        and merged_blocks[j_prev].metadata.get("ref_absent")
                        and merged_blocks[j_prev].metadata.get("union_rep_record") is not None
                    ):
                        gap_abs = R_run - L_run
                        prev_blk = merged_blocks[j_prev]
                        prev_rep_len = int(prev_blk.metadata.get("union_rep_len") or 0)
                        prev_cur_len = mapped_coords[j_prev + 1] - mapped_coords[j_prev]
                        if prev_cur_len < prev_rep_len and gap_abs <= prev_rep_len - prev_cur_len + 3:
                            p_rec = prev_blk.metadata["union_rep_record"]
                            p_rs, p_re = prev_blk.metadata["union_rep_seg"][:2]
                            q_tail = r.seq[L_run:R_run]
                            t_tail = p_rec.seq[max(p_rs, p_re - gap_abs) : p_re]
                            if (
                                len(q_tail) == len(t_tail)
                                and sum(a == b for a, b in zip(q_tail, t_tail)) >= 0.7 * len(q_tail)
                            ):
                                for k_mv in range(run_a, run_b + 1):
                                    mapped_coords[k_mv] = R_run
                                    coord_tier[k_mv] = "ABSENT_COLLAPSED"
                                continue

                left_present = run_a > 0 and (
                    coord_priority[run_a] > 0 or (run_a - 1) in union_local_spans
                )
                right_present = (run_b + 1 < num_blocks) and (
                    coord_priority[run_b + 1] > 0 or (run_b + 1) in union_local_spans
                )

                if left_present and right_present:
                    if L_run < R_run:
                        internal_sep_by_boundary[run_a][r.id] = (L_run, R_run)
                    for k_mv in range(run_a + 1, run_b + 1):
                        mapped_coords[k_mv] = L_run
                        coord_tier[k_mv] = "ABSENT_COLLAPSED"
                    for k_mv in range(run_a, run_b + 1):
                        absent_internal_empty_coord[k_mv] = R_run
                elif right_present and not left_present:
                    for k_mv in range(run_a, run_b + 1):
                        mapped_coords[k_mv] = R_run
                        coord_tier[k_mv] = "ABSENT_COLLAPSED"
                elif left_present and not right_present:
                    for k_mv in range(run_a + 1, run_b + 2):
                        mapped_coords[k_mv] = L_run
                        coord_tier[k_mv] = "ABSENT_COLLAPSED"
                else:
                    if run_b + 1 < num_blocks and merged_blocks[run_b + 1].block_type == "NON_CODING":
                        for k_mv in range(run_a + 1, run_b + 2):
                            mapped_coords[k_mv] = L_run
                            coord_tier[k_mv] = "ABSENT_COLLAPSED"
                    elif run_a > 0 and merged_blocks[run_a - 1].block_type == "NON_CODING":
                        for k_mv in range(run_a, run_b + 1):
                            mapped_coords[k_mv] = R_run
                            coord_tier[k_mv] = "ABSENT_COLLAPSED"
                    else:
                        for k_mv in range(run_a + 1, run_b + 2):
                            mapped_coords[k_mv] = L_run
                            coord_tier[k_mv] = "ABSENT_COLLAPSED"

                # Ensure monotonicity across siblings
                for k_chk in range(1, num_blocks + 1):
                    if mapped_coords[k_chk] < mapped_coords[k_chk - 1]:
                        mapped_coords[k_chk] = mapped_coords[k_chk - 1]

            # Tier 3: Codon-snapped liftover (supports both ref and union_rep_record templates)
            self._snap_codon_boundaries(
                seq=r.seq,
                merged_blocks=merged_blocks,
                mapped_coords=mapped_coords,
                coord_priority=coord_priority,
                coord_tier=coord_tier,
                ref_cds_features=cds_features,
                ref_adj_subs=adjusted_sub_locs,
            )

            # Micro-remnant collapse (using union_rep_len when ref_absent)
            collapsed_blocks: Set[int] = set(union_absent_blocks)
            for j, block in enumerate(merged_blocks):
                if block.block_type != "CDS" or j in collapsed_blocks:
                    continue
                span_len = mapped_coords[j + 1] - mapped_coords[j]
                ref_block_len = max(
                    1, int(block.metadata.get("union_rep_len") or (block.ref_end - block.ref_start))
                )
                if not (0 <= span_len < 15 and span_len < 0.5 * ref_block_len):
                    continue
                if block.metadata.get("ref_absent"):
                    if "union_covering_clusters" in block.metadata:
                        has_anchor = any(
                            r.id in c["members"]
                            for c in (block.metadata.get("union_covering_clusters") or [])
                        )
                    else:
                        u_cl = block.metadata["union_cluster"]
                        has_anchor = r.id in u_cl["members"]
                else:
                    feat_idx = block.metadata.get("feat_idx")
                    sub_idx = block.metadata.get("sub_idx", 0)
                    has_anchor = (feat_idx, sub_idx) in seg_anchors
                if has_anchor:
                    continue
                if span_len == 0:
                    collapsed_blocks.add(j)
                    continue
                prev_nc = (
                    j > 0
                    and merged_blocks[j - 1].block_type == "NON_CODING"
                    and not merged_blocks[j - 1].metadata.get("overlapping_genes")
                )
                next_nc = (
                    j + 1 < num_blocks
                    and merged_blocks[j + 1].block_type == "NON_CODING"
                    and not merged_blocks[j + 1].metadata.get("overlapping_genes")
                )
                if prev_nc and coord_priority[j] == 0:
                    mapped_coords[j] = mapped_coords[j + 1]
                    coord_tier[j] = "ABSENT_COLLAPSED"
                    collapsed_blocks.add(j)
                elif next_nc and coord_priority[j + 1] == 0:
                    mapped_coords[j + 1] = mapped_coords[j]
                    coord_tier[j + 1] = "ABSENT_COLLAPSED"
                    collapsed_blocks.add(j)

            # Populate sequences, coordinates, per-record start frame overrides, and boundary_info
            nc_pending_u: List[
                Tuple[
                    int,
                    GenomeBlock,
                    int,
                    int,
                    bool,
                    bool,
                    bool,
                    str,
                    float,
                    str,
                    Optional[Tuple[int, int]],
                    Optional[Tuple[str, str]],
                ]
            ] = []
            verified_spans_u: List[Tuple[int, int, int]] = []
            for j, block in enumerate(merged_blocks):
                if j in absent_internal_empty_coord:
                    empty_p = absent_internal_empty_coord[j]
                    qs, qe = empty_p, empty_p
                else:
                    qs = mapped_coords[j]
                    qe = mapped_coords[j + 1]
                    if j in decoupled_ov_blocks and qe > qs:
                        internal_sep_by_boundary[j][r.id] = (qs, qe)
                        qs = qe
                        collapsed_blocks.add(j)
                block.seq_coords[r.id] = (qs, qe)
                block.sequences[r.id] = r.seq[qs:qe]

                if block.block_type not in ("CDS", "CDS_OVERLAP"):
                    continue

                if block.metadata.get("ref_absent"):
                    u_cl = block.metadata["union_cluster"]
                    rep_rec = block.metadata["union_rep_record"]
                    rep_s, rep_e, _rep_fo, _rep_sp = block.metadata["union_rep_seg"]
                    sub_idx = int(block.metadata.get("sub_idx", 0))
                    is_pri_member = r.id in u_cl["members"]
                    cov_cls = block.metadata.get("union_covering_clusters")
                    cov_member_cl = (
                        next((c for c in cov_cls if r.id in c["members"]), None)
                        if cov_cls is not None
                        else (u_cl if is_pri_member else None)
                    )
                    own_matched = False
                    matched_gene = ""
                    own_start: Optional[int] = None
                    own_end: Optional[int] = None
                    lacks_pri_union = False
                    tier_label = "ABSENT_COLLAPSED" if (j in collapsed_blocks or qe == qs) else "LIFTOVER"

                    if is_pri_member and qe > qs:
                        m = u_cl["members"][r.id]
                        ov_len = max(0, min(qe, m["q_pe"]) - max(qs, m["q_ps"]))
                        if ov_len > 0:
                            tier_label = "OWN_CDS"
                            own_matched = True
                            matched_gene = m["gene_name"]
                            own_start = qs
                            own_end = qe
                            if block.strand == -1:
                                block.seq_frames[r.id] = (m["q_fo"] - qe - m["q_sp"]) % 3
                            else:
                                block.seq_frames[r.id] = (qs - m["q_fo"] - m["q_sp"]) % 3
                    elif cov_member_cl is not None and qe > qs:
                        m_alt = cov_member_cl["members"][r.id]
                        ov_len = max(0, min(qe, m_alt["q_pe"]) - max(qs, m_alt["q_ps"]))
                        if ov_len > 0:
                            if block.block_type == "CDS_OVERLAP":
                                lacks_pri_union = True
                                tier_label = "OWN_CDS"
                                own_matched = False
                            else:
                                tier_label = "OWN_CDS"
                                own_matched = True
                                matched_gene = m_alt["gene_name"]
                                own_start = qs
                                own_end = qe
                                if block.strand == -1:
                                    block.seq_frames[r.id] = (m_alt["q_fo"] - qe - m_alt["q_sp"]) % 3
                                else:
                                    block.seq_frames[r.id] = (qs - m_alt["q_fo"] - m_alt["q_sp"]) % 3
                    elif j in collapsed_blocks and (qe - qs) >= 15 and not was_unannotated:
                        lacks_pri_union = True
                    elif qe > qs and j not in collapsed_blocks:
                        if coord_tier[j] == "CODON_SNAPPED" or coord_tier[j + 1] == "CODON_SNAPPED":
                            tier_label = "CODON_SNAPPED"
                            if block.strand == -1:
                                if (
                                    coord_tier[j + 1] == "CODON_SNAPPED"
                                    and sub_idx == 0
                                    and qe - qs >= 3
                                    and r.seq[qe - 3:qe] in ("CAT", "CAU")
                                ):
                                    block.seq_frames[r.id] = 0
                            elif (
                                coord_tier[j] == "CODON_SNAPPED"
                                and sub_idx == 0
                                and qe - qs >= 3
                                and r.seq[qs:qs + 3] in ("ATG", "AUG")
                            ):
                                block.seq_frames[r.id] = 0

                    ap_u: Optional[Tuple[str, str]] = None
                    if qe <= qs:
                        lo_ident = 0.0
                    elif r.id == rep_rec.id and "union_comp_spans" not in block.metadata:
                        lo_ident = 100.0
                    elif (
                        "union_comp_spans" in block.metadata
                        and r.id == block.metadata.get("union_comp_rep_id")
                    ):
                        lo_ident = 100.0
                    elif j in union_local_ident:
                        lo_ident = union_local_ident[j]
                    else:
                        rep_nt_sub = rep_rec.seq[rep_s:rep_e]
                        q_nt_sub = r.seq[qs:qe]
                        if (
                            len(rep_nt_sub) > 5000
                            and len(q_nt_sub) > 5000
                            and min(len(rep_nt_sub), len(q_nt_sub)) / max(len(rep_nt_sub), len(q_nt_sub)) >= 0.25
                            and resolve_executable(self.mafft_bin)
                        ):
                            lo_u_pair = PairwiseLiftover(
                                rep_nt_sub, q_nt_sub, mafft_bin=self.mafft_bin, accuracy="fast"
                            )
                            lo_ident = lo_u_pair.compute_span_identity(0, len(rep_nt_sub))
                            if lo_ident < 95.0 and lo_u_pair._ref_aln and lo_u_pair._query_aln:
                                ap_u = (lo_u_pair._ref_aln, lo_u_pair._query_aln)
                        else:
                            lo_ident = _nw_nt_identity(rep_nt_sub, q_nt_sub, mafft_bin=self.mafft_bin) * 100.0

                    if (
                        ap_u is None
                        and lo_ident < 95.0
                        and (rep_e - rep_s) > 5000
                        and j in union_local_lo
                    ):
                        loc_lo_u, loc_lrep_u = union_local_lo[j]
                        rel_rs = rep_s - loc_lrep_u
                        rel_re = rep_e - loc_lrep_u
                        if (
                            loc_lo_u._ref_aln
                            and loc_lo_u._ref_to_col
                            and 0 <= rel_rs <= rel_re <= len(loc_lo_u.ref_seq)
                        ):
                            cs_lo_u = loc_lo_u._ref_to_col[rel_rs]
                            ce_lo_u = loc_lo_u._ref_to_col[rel_re]
                            ap_u = (
                                loc_lo_u._ref_aln[cs_lo_u:ce_lo_u],
                                loc_lo_u._query_aln[cs_lo_u:ce_lo_u],
                            )

                    lifted_sp = union_local_spans.get(j, (qs, qe))
                    if block.strand == -1:
                        delta_5p = (qe - own_end) if own_end is not None else None
                        delta_3p = (qs - own_start) if own_start is not None else None
                        lo_delta_5p = lifted_sp[1] - qe
                        lo_delta_3p = lifted_sp[0] - qs
                        is_5p_partial = qe == len(r.seq)
                    else:
                        delta_5p = (qs - own_start) if own_start is not None else None
                        delta_3p = (qe - own_end) if own_end is not None else None
                        lo_delta_5p = lifted_sp[0] - qs
                        lo_delta_3p = lifted_sp[1] - qe
                        is_5p_partial = qs == 0

                    rep_f_u: Optional[FeatureSpan] = block.metadata.get("union_rep_feat")
                    rep_feat_seg_u = block.metadata.get("union_rep_feat_seg")
                    rep_sub_cnt_u = int(block.metadata.get("union_rep_sub_count", 1))
                    tpl_is_3p_u = _compute_block_is_3p_partial(
                        strand=block.strand,
                        qs=rep_s,
                        qe=rep_e,
                        seq_len=len(rep_rec.seq),
                        feat=rep_f_u,
                        sub_idx=sub_idx,
                        sub_count=rep_sub_cnt_u,
                        seg_s=rep_feat_seg_u[0] if rep_feat_seg_u else None,
                        seg_e=rep_feat_seg_u[1] if rep_feat_seg_u else None,
                    )
                    if own_matched and is_pri_member and qe > qs:
                        m_u_own = u_cl["members"][r.id]
                        is_3p_partial = _compute_block_is_3p_partial(
                            strand=block.strand,
                            qs=qs,
                            qe=qe,
                            seq_len=len(r.seq),
                            feat=m_u_own.get("feat"),
                            sub_idx=int(m_u_own.get("sub_idx", 0)),
                            sub_count=int(m_u_own.get("sub_count", 1)),
                            seg_s=int(m_u_own.get("orig_q_ps", m_u_own["q_ps"])),
                            seg_e=int(m_u_own.get("orig_q_pe", m_u_own["q_pe"])),
                        )
                    elif own_matched and cov_member_cl is not None and qe > qs:
                        m_u_alt = cov_member_cl["members"][r.id]
                        is_3p_partial = _compute_block_is_3p_partial(
                            strand=block.strand,
                            qs=qs,
                            qe=qe,
                            seq_len=len(r.seq),
                            feat=m_u_alt.get("feat"),
                            sub_idx=int(m_u_alt.get("sub_idx", 0)),
                            sub_count=int(m_u_alt.get("sub_count", 1)),
                            seg_s=int(m_u_alt.get("orig_q_ps", m_u_alt["q_ps"])),
                            seg_e=int(m_u_alt.get("orig_q_pe", m_u_alt["q_pe"])),
                        )
                    else:
                        rep_has_3p_fl = (rep_s > 0) if block.strand == -1 else (rep_e < len(rep_rec.seq))
                        is_3p_partial = _compute_block_is_3p_partial(
                            strand=block.strand,
                            qs=qs,
                            qe=qe,
                            seq_len=len(r.seq),
                            template_is_3p_partial=tpl_is_3p_u,
                            ref_has_3p_flank=rep_has_3p_fl,
                        )
                        if not is_3p_partial and rep_has_3p_fl:
                            has_ds_cds = (
                                any(
                                    merged_blocks[jj].block_type in ("CDS", "CDS_OVERLAP")
                                    and mapped_coords[jj + 1] > mapped_coords[jj]
                                    for jj in range(0, j)
                                )
                                if block.strand == -1
                                else any(
                                    merged_blocks[jj].block_type in ("CDS", "CDS_OVERLAP")
                                    and mapped_coords[jj + 1] > mapped_coords[jj]
                                    for jj in range(j + 1, num_blocks)
                                )
                            )
                            blk_sf = block.seq_frames.get(r.id, block.reading_frame)
                            if _check_near_3p_partial(
                                r.seq, block.strand, qs, qe, blk_sf, self.genetic_code, has_ds_cds
                            ):
                                is_3p_partial = True

                    u_anchor_span: Optional[Tuple[int, int]] = None
                    if own_matched:
                        if u_cl is not None and r.id in u_cl["members"]:
                            _mu = u_cl["members"][r.id]
                            u_anchor_span = (int(_mu["q_ps"]), int(_mu["q_pe"]))
                        elif cov_member_cl is not None and r.id in cov_member_cl["members"]:
                            _ma = cov_member_cl["members"][r.id]
                            u_anchor_span = (int(_ma["q_ps"]), int(_ma["q_pe"]))

                    if qe > qs and (own_matched or (lo_ident >= 70.0 and qe - qs >= 30)):
                        verified_spans_u.append((j, qs, qe))
                    nc_pending_u.append(
                        (
                            j,
                            block,
                            qs,
                            qe,
                            own_matched,
                            False,
                            lacks_pri_union,
                            tier_label,
                            lo_ident,
                            rep_rec.seq[rep_s:rep_e],
                            u_anchor_span,
                            ap_u,
                        )
                    )
                    block.metadata.setdefault("boundary_info", {})[r.id] = {
                        "tier": tier_label,
                        "matched_gene": matched_gene,
                        "own_cds_matched": own_matched,
                        "is_split_gene": False,
                        "lacks_priority_union_gene": lacks_pri_union,
                        "own_start": own_start,
                        "own_end": own_end,
                        "lifted_span": lifted_sp,
                        "resolved_span": (qs, qe),
                        "delta_5p": delta_5p,
                        "delta_3p": delta_3p,
                        "liftover_delta_5p": lo_delta_5p,
                        "liftover_delta_3p": lo_delta_3p,
                        "liftover_identity": round(lo_ident, 2),
                        "is_5p_partial": is_5p_partial,
                        "is_3p_partial": is_3p_partial,
                        "non_collinear": False,
                        "non_collinear_reason": "",
                    }
                    continue

                # Reference-derived (including Case 4A CDS_OVERLAP) block
                feat_idx = block.metadata.get("feat_idx")
                sub_idx = block.metadata.get(
                    "priority_sub_idx" if block.block_type == "CDS_OVERLAP" else "sub_idx", 0
                )
                pri_union_cl = block.metadata.get("priority_union_cluster")
                seg_key = (feat_idx, sub_idx) if feat_idx is not None else None
                anchor_entry = seg_anchors.get(seg_key) if seg_key is not None else None
                split_entry = splits_r.get(seg_key) if seg_key is not None else None

                own_matched = False
                matched_gene = ""
                own_start = None
                own_end = None
                tier_label = "LIFTOVER"
                is_split_gene = False
                lacks_pri_union = False

                if j in collapsed_blocks or (qe == qs and not anchor_entry):
                    tier_label = "ABSENT_COLLAPSED" if j in collapsed_blocks else "LIFTOVER"

                if anchor_entry is not None:
                    tier_s, _pri_s, q_feat, _q_sub, q_phys_s, q_phys_e, q_frame_origin, q_seg_phase = anchor_entry
                    ov_len = max(0, min(qe, q_phys_e) - max(qs, q_phys_s))
                    if ov_len > 0:
                        tier_label = tier_s
                        matched_gene = q_feat.gene_name
                        if tier_s == "OWN_CDS":
                            own_matched = True
                            ref_phys_s, ref_phys_e, _rfs, _rsp = adjusted_sub_locs[feat_idx][sub_idx]
                            own_start = q_phys_s if block.ref_start == ref_phys_s else qs
                            own_end = q_phys_e if block.ref_end == ref_phys_e else qe
                        if block.strand == -1:
                            block.seq_frames[r.id] = (q_frame_origin - qe - q_seg_phase) % 3
                        else:
                            block.seq_frames[r.id] = (qs - q_frame_origin - q_seg_phase) % 3
                elif pri_union_cl is not None:
                    if r.id in pri_union_cl["members"] and qe > qs:
                        m = pri_union_cl["members"][r.id]
                        ov_len = max(0, min(qe, m["q_pe"]) - max(qs, m["q_ps"]))
                        if ov_len > 0:
                            tier_label = "OWN_CDS"
                            own_matched = True
                            matched_gene = m["gene_name"]
                            v_feat_ref: Optional[FeatureSpan] = block.metadata.get("feature")
                            ov_core_key = pri_union_cl.get("ov_core_key")
                            has_core_ov_key = ov_core_key is not None
                            matched_anc = (
                                next(
                                    (
                                        a
                                        for a in m["ov_anchors"]
                                        if (a[4], a[5]) == ov_core_key
                                    ),
                                    None,
                                )
                                if has_core_ov_key
                                else next(iter(m["ov_anchors"]), None)
                            )
                            if matched_anc is not None:
                                m_anc_s, m_anc_e = matched_anc[0], matched_anc[1]
                                own_start = (
                                    max(m["q_ps"], m_anc_s)
                                    if (
                                        v_feat_ref is not None
                                        and block.ref_start == v_feat_ref.start
                                        and (
                                            has_core_ov_key
                                            or pri_union_cl.get("is_seg_start", True)
                                        )
                                    )
                                    else qs
                                )
                                own_end = (
                                    min(m["q_pe"], m_anc_e)
                                    if (
                                        v_feat_ref is not None
                                        and block.ref_end == v_feat_ref.end
                                        and (
                                            has_core_ov_key
                                            or pri_union_cl.get("is_seg_end", True)
                                        )
                                    )
                                    else qe
                                )
                            else:
                                own_start = qs
                                own_end = qe
                            if block.strand == -1:
                                block.seq_frames[r.id] = (m["q_fo"] - qe - m["q_sp"]) % 3
                            else:
                                block.seq_frames[r.id] = (qs - m["q_fo"] - m["q_sp"]) % 3
                    elif block.block_type == "CDS_OVERLAP" and not was_unannotated:
                        has_ann_non_pri = bool(block.metadata.get("covering_keys")) or any(
                            r.id in u_cl["members"]
                            for u_cl in (block.metadata.get("union_clusters") or [])
                        )
                        if has_ann_non_pri:
                            lacks_pri_union = True
                elif split_entry is not None and tier_label != "ABSENT_COLLAPSED":
                    split_s, split_e, split_name = split_entry
                    ov_len = max(0, min(qe, split_e) - max(qs, split_s))
                    if ov_len > 0:
                        tier_label = "OWN_CDS_SPLIT"
                        matched_gene = split_name
                        is_split_gene = True
                elif tier_label != "ABSENT_COLLAPSED":
                    if coord_tier[j] == "CODON_SNAPPED" or coord_tier[j + 1] == "CODON_SNAPPED":
                        tier_label = "CODON_SNAPPED"
                        if block.strand == -1:
                            if (
                                coord_tier[j + 1] == "CODON_SNAPPED"
                                and sub_idx == 0
                                and qe - qs >= 3
                                and r.seq[qe - 3:qe] in ("CAT", "CAU")
                            ):
                                block.seq_frames[r.id] = 0
                        elif (
                            coord_tier[j] == "CODON_SNAPPED"
                            and sub_idx == 0
                            and qe - qs >= 3
                            and r.seq[qs:qs + 3] in ("ATG", "AUG")
                        ):
                            block.seq_frames[r.id] = 0

                lo_ident = lo.compute_span_identity(block.ref_start, block.ref_end) if qe > qs else 0.0
                if block.strand == -1:
                    delta_5p = (qe - own_end) if own_end is not None else None
                    delta_3p = (qs - own_start) if own_start is not None else None
                    lo_delta_5p = raw_lifted[j + 1] - qe
                    lo_delta_3p = raw_lifted[j] - qs
                    is_5p_partial = qe == len(r.seq)
                else:
                    delta_5p = (qs - own_start) if own_start is not None else None
                    delta_3p = (qe - own_end) if own_end is not None else None
                    lo_delta_5p = raw_lifted[j] - qs
                    lo_delta_3p = raw_lifted[j + 1] - qe
                    is_5p_partial = qs == 0
                tpl_ref_binfo = block.metadata.get("boundary_info", {}).get(ref.id, {})
                tpl_is_3p_p = bool(tpl_ref_binfo.get("is_3p_partial", False))
                ref_has_3p_fl = (block.ref_start > 0) if block.strand == -1 else (block.ref_end < ref_len)
                if anchor_entry is not None and ov_len > 0:
                    _q_f = anchor_entry[2]
                    _q_si = anchor_entry[3]
                    _q_ps_a, _q_pe_a = anchor_entry[4], anchor_entry[5]
                    _q_sc = len(_q_f.sub_locations) if _q_f.sub_locations else 1
                    is_3p_partial = _compute_block_is_3p_partial(
                        strand=block.strand,
                        qs=qs,
                        qe=qe,
                        seq_len=len(r.seq),
                        feat=_q_f,
                        sub_idx=_q_si,
                        sub_count=_q_sc,
                        seg_s=_q_ps_a,
                        seg_e=_q_pe_a,
                    )
                elif pri_union_cl is not None and own_matched and r.id in pri_union_cl["members"]:
                    m_pri_u = pri_union_cl["members"][r.id]
                    is_3p_partial = _compute_block_is_3p_partial(
                        strand=block.strand,
                        qs=qs,
                        qe=qe,
                        seq_len=len(r.seq),
                        feat=m_pri_u.get("feat"),
                        sub_idx=int(m_pri_u.get("sub_idx", 0)),
                        sub_count=int(m_pri_u.get("sub_count", 1)),
                        seg_s=int(m_pri_u.get("orig_q_ps", m_pri_u["q_ps"])),
                        seg_e=int(m_pri_u.get("orig_q_pe", m_pri_u["q_pe"])),
                    )
                else:
                    is_3p_partial = _compute_block_is_3p_partial(
                        strand=block.strand,
                        qs=qs,
                        qe=qe,
                        seq_len=len(r.seq),
                        template_is_3p_partial=tpl_is_3p_p,
                        ref_has_3p_flank=ref_has_3p_fl,
                    )
                    if not is_3p_partial and ref_has_3p_fl:
                        has_ds_cds = (
                            any(
                                merged_blocks[jj].block_type in ("CDS", "CDS_OVERLAP")
                                and mapped_coords[jj + 1] > mapped_coords[jj]
                                for jj in range(0, j)
                            )
                            if block.strand == -1
                            else any(
                                merged_blocks[jj].block_type in ("CDS", "CDS_OVERLAP")
                                and mapped_coords[jj + 1] > mapped_coords[jj]
                                for jj in range(j + 1, num_blocks)
                            )
                        )
                        blk_sf = block.seq_frames.get(r.id, block.reading_frame)
                        if _check_near_3p_partial(
                            r.seq, block.strand, qs, qe, blk_sf, self.genetic_code, has_ds_cds
                        ):
                            is_3p_partial = True
                r_anchor_span: Optional[Tuple[int, int]] = None
                if own_matched:
                    if anchor_entry is not None:
                        r_anchor_span = (anchor_entry[4], anchor_entry[5])
                    elif pri_union_cl is not None and r.id in pri_union_cl["members"]:
                        _mp = pri_union_cl["members"][r.id]
                        r_anchor_span = (int(_mp["q_ps"]), int(_mp["q_pe"]))

                ref_blk_sub_r = ref.seq[block.ref_start : block.ref_end]
                ap_ref_r: Optional[Tuple[str, str]] = None
                if (
                    lo._ref_aln
                    and lo._query_aln
                    and lo._ref_to_col
                    and 0 <= block.ref_start <= block.ref_end <= len(ref.seq)
                ):
                    cs_lo = lo._ref_to_col[block.ref_start]
                    ce_lo = lo._ref_to_col[block.ref_end]
                    cand_ap_r = (lo._ref_aln[cs_lo:ce_lo], lo._query_aln[cs_lo:ce_lo])
                    if (
                        len(ref_blk_sub_r) > 5000
                        or abs(len(cand_ap_r[1].replace("-", "")) - (qe - qs))
                        <= max(30, int(0.10 * (qe - qs)))
                    ):
                        ap_ref_r = cand_ap_r
                if qe > qs and (own_matched or (lo_ident >= 70.0 and qe - qs >= 30)):
                    verified_spans_u.append((j, qs, qe))
                nc_pending_u.append(
                    (
                        j,
                        block,
                        qs,
                        qe,
                        own_matched,
                        is_split_gene,
                        lacks_pri_union,
                        tier_label,
                        lo_ident,
                        ref_blk_sub_r,
                        r_anchor_span,
                        ap_ref_r,
                    )
                )
                block.metadata.setdefault("boundary_info", {})[r.id] = {
                    "tier": tier_label,
                    "matched_gene": matched_gene,
                    "own_cds_matched": own_matched,
                    "is_split_gene": is_split_gene,
                    "lacks_priority_union_gene": lacks_pri_union,
                    "own_start": own_start,
                    "own_end": own_end,
                    "lifted_span": (raw_lifted[j], raw_lifted[j + 1]),
                    "resolved_span": (qs, qe),
                    "delta_5p": delta_5p,
                    "delta_3p": delta_3p,
                    "liftover_delta_5p": lo_delta_5p,
                    "liftover_delta_3p": lo_delta_3p,
                    "liftover_identity": round(lo_ident, 2),
                    "is_5p_partial": is_5p_partial,
                    "is_3p_partial": is_3p_partial,
                    "non_collinear": False,
                    "non_collinear_reason": "",
                }

            for (
                j_nc_u,
                blk_nc_u,
                qs_nc_u,
                qe_nc_u,
                om_nc_u,
                is_sg_nc_u,
                lp_nc_u,
                tl_nc_u,
                li_nc_u,
                rseq_nc_u,
                anc_sp_nc_u,
                ap_nc_u,
            ) in nc_pending_u:
                nbr_spans_u = [(ns_u, ne_u) for jj_u, ns_u, ne_u in verified_spans_u if jj_u != j_nc_u]
                is_nc_fin, nc_reason_fin = _detect_non_collinear_for_block(
                    rec=r,
                    block=blk_nc_u,
                    qs=qs_nc_u,
                    qe=qe_nc_u,
                    own_matched=om_nc_u,
                    is_split_gene=is_sg_nc_u,
                    lacks_pri_union=lp_nc_u,
                    tier_label=tl_nc_u,
                    lo_ident=li_nc_u,
                    ref_blk_seq=rseq_nc_u,
                    own_anchor_span=anc_sp_nc_u,
                    mafft_bin=self.mafft_bin,
                    aligned_pair=ap_nc_u,
                    intact_neighbor_spans=nbr_spans_u,
                )
                if is_nc_fin:
                    rearranged_rids.add(r.id)
                bi_nc_u = blk_nc_u.metadata["boundary_info"][r.id]
                bi_nc_u["non_collinear"] = is_nc_fin
                bi_nc_u["non_collinear_reason"] = nc_reason_fin

            # Lift features onto originally unannotated records (including discovered union ORFs)
            if was_unannotated:
                for f in self.reference.features:
                    lifted_f = _lift_feature_for_unannotated_record(
                        f,
                        lo=lo,
                        ref_seq_len=ref_len,
                        q_seq_len=len(r.seq),
                        circular=self.circular,
                    )
                    if lifted_f is not None:
                        r.features.append(lifted_f)

                emitted_comp_cids: Set[Any] = set()
                for j, block in enumerate(merged_blocks):
                    if not block.metadata.get("ref_absent"):
                        continue
                    if "union_comp_spans" in block.metadata:
                        comp_cls_list = block.metadata.get("union_comp_clusters") or []
                        for cl_c in comp_cls_list:
                            cid_c = cl_c["id"]
                            if cid_c in emitted_comp_cids:
                                continue
                            emitted_comp_cids.add(cid_c)
                            sub_hits: List[Tuple[int, GenomeBlock, int, int]] = []
                            for j_s, b_s in enumerate(merged_blocks):
                                if not b_s.metadata.get("ref_absent"):
                                    continue
                                if any(c["id"] == cid_c for c in (b_s.metadata.get("union_covering_clusters") or [])):
                                    qs_s, qe_s = b_s.seq_coords.get(r.id, (0, 0))
                                    if qe_s > qs_s and j_s not in collapsed_blocks:
                                        sub_hits.append((j_s, b_s, qs_s, qe_s))
                            if not sub_hits:
                                continue
                            qs_full = min(it[2] for it in sub_hits)
                            qe_full = max(it[3] for it in sub_hits)
                            rep_len_c = int(cl_c["rep"]["len"])
                            if qe_full - qs_full < min(rep_len_c, max(3, int(0.30 * rep_len_c))):
                                continue
                            st_c_full = int(cl_c["rep"]["strand"])
                            five_p_hit = (
                                max(sub_hits, key=lambda it: int(it[1].metadata["tl_end"]))
                                if st_c_full == -1
                                else min(sub_hits, key=lambda it: int(it[1].metadata["tl_start"]))
                            )
                            b_5p = five_p_hit[1]
                            if b_5p.metadata.get("union_cluster_id") == cid_c:
                                u_fr = b_5p.seq_frames.get(r.id, b_5p.reading_frame) % 3
                            else:
                                rep_c = cl_c["rep"]
                                u_fr = (
                                    (int(rep_c["q_fo"]) - int(rep_c["q_pe"]) - int(rep_c["q_sp"])) % 3
                                    if st_c_full == -1
                                    else (int(rep_c["q_ps"]) - int(rep_c["q_fo"]) - int(rep_c["q_sp"])) % 3
                                )
                            rep_rec_c: ViralRecord = cl_c["rep"]["record"]
                            u_quals = _build_virtual_qualifiers(cl_c, cl_c["gene_name"])
                            u_quals.setdefault("note", [])
                            u_quals["note"].append(f"Inferred via union liftover from {rep_rec_c.id}")
                            r.features.append(
                                FeatureSpan(
                                    feature_type="CDS",
                                    start=qs_full,
                                    end=qe_full,
                                    strand=st_c_full,
                                    qualifiers=u_quals,
                                    phase=(3 - u_fr) % 3,
                                )
                            )
                        continue
                    qs_u, qe_u = block.seq_coords.get(r.id, (0, 0))
                    if qe_u <= qs_u or j in collapsed_blocks or not block.metadata.get("union_cluster"):
                        continue
                    rep_feat: FeatureSpan = block.metadata["union_rep_feat"]
                    rep_rec: ViralRecord = block.metadata["union_rep_record"]
                    u_fr = block.seq_frames.get(r.id, block.reading_frame) % 3
                    u_quals = _build_virtual_qualifiers(
                        block.metadata["union_cluster"],
                        str(block.metadata.get("gene") or rep_feat.gene_name),
                    )
                    u_quals.setdefault("note", [])
                    u_quals["note"].append(f"Inferred via union liftover from {rep_rec.id}")
                    new_uf = FeatureSpan(
                        feature_type="CDS",
                        start=qs_u,
                        end=qe_u,
                        strand=block.strand,
                        qualifiers=u_quals,
                        phase=(3 - u_fr) % 3,
                    )
                    r.features.append(new_uf)

            for _lo_c in comp_lo_cache.values():
                if hasattr(_lo_c, "release_alignments"):
                    _lo_c.release_alignments()
            comp_lo_cache.clear()
            for _lo_c in case_c_lo_cache.values():
                if hasattr(_lo_c, "release_alignments"):
                    _lo_c.release_alignments()
            case_c_lo_cache.clear()
            for _lo_u_tup in union_local_lo.values():
                if _lo_u_tup and hasattr(_lo_u_tup[0], "release_alignments"):
                    _lo_u_tup[0].release_alignments()
            union_local_lo.clear()

        if internal_sep_by_boundary:
            for ins_idx in sorted(internal_sep_by_boundary.keys(), reverse=True):
                rec_spans = internal_sep_by_boundary[ins_idx]
                ref_blk_at = merged_blocks[ins_idx]
                ins_pos = int(ref_blk_at.ref_start)
                sep_blk = GenomeBlock(
                    name=f"INTERGENIC_{ins_pos}_{ins_pos}_sep_int_{ins_idx}",
                    block_type="NON_CODING",
                    ref_start=ins_pos,
                    ref_end=ins_pos,
                    reading_frame=0,
                    metadata={"union_spacer_sep": True, "union_int_sep": True},
                )
                for r_act in self.active_records:
                    if r_act.id in rec_spans:
                        sp_s, sp_e = rec_spans[r_act.id]
                    else:
                        sp_p = ref_blk_at.seq_coords[r_act.id][0]
                        sp_s, sp_e = sp_p, sp_p
                    sep_blk.seq_coords[r_act.id] = (sp_s, sp_e)
                    sep_blk.sequences[r_act.id] = r_act.seq[sp_s:sp_e]
                merged_blocks.insert(ins_idx, sep_blk)

        merged_blocks = [
            b
            for b in merged_blocks
            if not (
                b.metadata.get("union_spacer_sep")
                and all(not b.sequences.get(r.id) for r in self.active_records)
            )
        ]

        if rearranged_rids:
            warnings.warn(
                f"Non-collinear / rearranged genome detected in record(s): {', '.join(sorted(rearranged_rids))}. "
                f"Flagged as NON_COLLINEAR in QC.",
                UserWarning,
                stacklevel=2,
            )

        build_blocks_wall_sec = max(0.0, time.perf_counter() - t_build_0)
        self.last_timings = {
            "liftover_wall_sec": round(liftover_wall_sec, 6),
            "liftover_thread_sec": round(liftover_thread_sec, 6),
            "build_blocks_wall_sec": round(build_blocks_wall_sec, 6),
            "partition_and_collinearity_sec": round(max(0.0, build_blocks_wall_sec - liftover_wall_sec), 6),
        }
        return merged_blocks

    def _find_3p_stop_snap(
        self,
        seq: str,
        qs: int,
        qe: int,
        hi_bound: int,
        reading_frame: int,
        ref_tail_aa: str,
    ) -> Optional[int]:
        """
        Shared 5'->3' stop-codon snapping search with 4 frameshift-protection guards.
        Works directly on forward sequence or on a local RC window for strand == -1.
        """
        exp_pfx = (3 - (reading_frame % 3)) % 3
        best_pfx = exp_pfx
        # Only switch frame for interior stop search if expected frame has interior stops
        if qe - qs >= 33:
            interior_end = max(qs + exp_pfx, qe - 30)
            exp_stops = self._count_stops(seq[qs + exp_pfx:interior_end])
            if exp_stops > 0:
                for cand_pfx in (0, 1, 2):
                    if cand_pfx == exp_pfx:
                        continue
                    cand_stops = self._count_stops(seq[qs + cand_pfx:interior_end])
                    if cand_stops == 0:
                        best_pfx = cand_pfx
                        break

        frame_start = qs + best_pfx
        scan_start = max(frame_start + 3, qe - 30)
        scan_end = min(hi_bound, qe + 30)
        rem = (scan_start - frame_start) % 3
        if rem != 0:
            scan_start += 3 - rem
        if scan_start < frame_start + 3:
            scan_start = frame_start + 3

        upstream_stop: Optional[int] = None
        downstream_stop: Optional[int] = None
        pos = frame_start + 3
        prior_stops = 0
        while pos <= scan_end:
            codon = seq[pos - 3:pos]
            if len(codon) == 3 and is_stop_codon(codon, table=self.genetic_code, allow_ambiguous=True):
                if pos >= scan_start and pos <= qe:
                    if prior_stops == 0 and upstream_stop is None:
                        upstream_stop = pos
                        break
                elif pos > qe:
                    if prior_stops == 0 and downstream_stop is None:
                        downstream_stop = pos
                        break
                prior_stops += 1
            pos += 3

        snapped_end: Optional[int] = None
        if upstream_stop is not None:
            allow_upstream = True
            if (
                (qe - frame_start) % 3 != 0
                and qe >= frame_start + 3
                and is_stop_codon(seq[qe - 3:qe], table=self.genetic_code, allow_ambiguous=True)
            ):
                allow_upstream = False
            if allow_upstream:
                tail_s = max(frame_start, upstream_stop - 33)
                tail_nt = seq[tail_s:upstream_stop - 3]
                tail_aa = translate_dna(tail_nt, table=self.genetic_code, allow_partial=False)
                if len(tail_aa) >= 4 and len(ref_tail_aa) >= len(tail_aa):
                    best_tail_id = max(
                        sum(
                            1
                            for a, b in zip(tail_aa, ref_tail_aa[off:off + len(tail_aa)])
                            if a == b
                        )
                        / len(tail_aa)
                        for off in range(len(ref_tail_aa) - len(tail_aa) + 1)
                    )
                    if best_tail_id < 0.40:
                        allow_upstream = False
            if allow_upstream:
                imm_s = max(frame_start, upstream_stop - 15)
                imm_nt = seq[imm_s:upstream_stop - 3]
                imm_aa = translate_dna(imm_nt, table=self.genetic_code, allow_partial=False)
                if len(imm_aa) >= 3 and len(ref_tail_aa) >= len(imm_aa):
                    best_imm_id = max(
                        sum(
                            1
                            for a, b in zip(imm_aa, ref_tail_aa[off:off + len(imm_aa)])
                            if a == b
                        )
                        / len(imm_aa)
                        for off in range(len(ref_tail_aa) - len(imm_aa) + 1)
                    )
                    if best_imm_id == 0.0:
                        allow_upstream = False
            if allow_upstream and qe - upstream_stop >= 6:
                post_s = max(frame_start, upstream_stop - 3)
                for cand_shift in (1, 2):
                    cand_sub = seq[post_s + cand_shift:qe]
                    cand_cod = cand_sub[:(len(cand_sub) // 3) * 3]
                    if len(cand_cod) < 9:
                        continue
                    cand_aa = translate_dna(cand_cod, table=self.genetic_code, allow_partial=False)
                    if cand_aa.endswith("*"):
                        cand_aa = cand_aa[:-1]
                    cand_sense = cand_aa[:-1] if len(cand_aa) >= 4 else cand_aa
                    if len(cand_sense) >= 3 and "*" not in cand_sense and len(ref_tail_aa) >= len(cand_sense):
                        ref_end_win = ref_tail_aa[-min(len(ref_tail_aa), len(cand_sense) + 4):]
                        best_post_id = max(
                            sum(
                                1
                                for a, b in zip(cand_sense, ref_end_win[off:off + len(cand_sense)])
                                if a == b
                            )
                            / len(cand_sense)
                            for off in range(len(ref_end_win) - len(cand_sense) + 1)
                        )
                        if best_post_id >= 0.60:
                            allow_upstream = False
                            break
            if allow_upstream:
                snapped_end = upstream_stop
        elif downstream_stop is not None:
            allow_downstream = True
            if (qe - frame_start) % 3 != 0 and qe >= frame_start + 12:
                q_tail_e = frame_start + ((qe - frame_start) // 3) * 3
                q_tail_s = max(frame_start, q_tail_e - 30)
                q_tail_nt = seq[q_tail_s:q_tail_e]
                q_tail_aa = translate_dna(q_tail_nt, table=self.genetic_code, allow_partial=False)
                if len(q_tail_aa) >= 4 and len(ref_tail_aa) >= len(q_tail_aa):
                    best_q_tail_id = max(
                        sum(
                            1
                            for a, b in zip(q_tail_aa, ref_tail_aa[off:off + len(q_tail_aa)])
                            if a == b
                        )
                        / len(q_tail_aa)
                        for off in range(len(ref_tail_aa) - len(q_tail_aa) + 1)
                    )
                    if best_q_tail_id < 0.40:
                        allow_downstream = False
            if allow_downstream:
                snapped_end = downstream_stop
        return snapped_end

    def _snap_codon_boundaries(
        self,
        seq: str,
        merged_blocks: List[GenomeBlock],
        mapped_coords: List[int],
        coord_priority: List[int],
        coord_tier: List[str],
        ref_cds_features: List[FeatureSpan],
        ref_adj_subs: Dict[int, List[Tuple[int, int, int, int]]],
    ) -> None:
        """
        Tier 3: Bounded codon-snapped liftover for unanchored CDS boundaries bordering
        non-overlap NON_CODING blocks. Preserves strict monotonicity of mapped_coords.
        """
        num_blocks = len(merged_blocks)
        ref_seq = self.reference.seq

        for j, block in enumerate(merged_blocks):
            if block.block_type not in ("CDS", "CDS_OVERLAP"):
                continue
            qs = mapped_coords[j]
            qe = mapped_coords[j + 1]
            if qe <= qs:
                continue

            feat_idx = block.metadata.get("feat_idx")
            sub_idx = block.metadata.get("priority_sub_idx" if block.block_type == "CDS_OVERLAP" else "sub_idx", 0)
            if block.metadata.get("ref_absent") and block.metadata.get("union_rep_record") is not None:
                rep_rec = block.metadata["union_rep_record"]
                tpl_seq = rep_rec.seq
                rep_seg = block.metadata["union_rep_seg"]
                tpl_blk_s, tpl_blk_e = rep_seg[0], rep_seg[1]
                feat_seg = block.metadata.get("union_rep_feat_seg")
                tpl_s, tpl_e = (feat_seg[0], feat_seg[1]) if feat_seg is not None else (tpl_blk_s, tpl_blk_e)
                tpl_sub_count = int(block.metadata.get("union_rep_sub_count", 1))
                tpl_has_feat = True
            else:
                tpl_seq = ref_seq
                ref_feat = ref_cds_features[feat_idx] if feat_idx is not None else None
                ref_segs = ref_adj_subs.get(feat_idx, []) if feat_idx is not None else []
                ref_seg = ref_segs[sub_idx] if ref_segs and sub_idx < len(ref_segs) else None
                tpl_s = ref_seg[0] if ref_seg is not None else 0
                tpl_e = ref_seg[1] if ref_seg is not None else 0
                tpl_blk_s, tpl_blk_e = block.ref_start, block.ref_end
                tpl_sub_count = len(ref_segs)
                tpl_has_feat = ref_seg is not None and ref_feat is not None

            if block.strand == -1:
                # 5' start snap (CAT at qe bordering merged_blocks[j + 1])
                if (
                    j + 1 < num_blocks
                    and coord_priority[j + 1] == 0
                    and (qe < len(seq) or (tpl_e == len(tpl_seq) and (qe - qs) >= 0.7 * max(1, tpl_e - tpl_s)))
                    and merged_blocks[j + 1].block_type == "NON_CODING"
                    and not merged_blocks[j + 1].metadata.get("overlapping_genes")
                    and sub_idx == 0
                    and tpl_has_feat
                    and tpl_blk_e == tpl_e
                    and tpl_seq[tpl_e - 3:tpl_e] in ("CAT", "CAU")
                    and qe - qs >= 3
                    and seq[qe - 3:qe] not in ("CAT", "CAU")
                ):
                    hi_bound = mapped_coords[j + 2]
                    search_s = max(qs + 3, qe - 12)
                    search_e = min(hi_bound, qe + 12)
                    best_cat: Optional[int] = None
                    best_key: Optional[Tuple[int, int]] = None
                    for pos in range(search_s, search_e + 1):
                        if seq[pos - 3:pos] in ("CAT", "CAU"):
                            in_frame_pref = 0 if (pos - qe) % 3 == 0 else 1
                            dist = abs(pos - qe)
                            cand_key = (in_frame_pref, dist)
                            if best_key is None or cand_key < best_key:
                                best_key = cand_key
                                best_cat = pos
                    if best_cat is not None:
                        mapped_coords[j + 1] = best_cat
                        coord_tier[j + 1] = "CODON_SNAPPED"
                        qe = best_cat

                # 3' stop snap (at qs bordering merged_blocks[j - 1])
                if (
                    j > 0
                    and coord_priority[j] == 0
                    and merged_blocks[j - 1].block_type == "NON_CODING"
                    and not merged_blocks[j - 1].metadata.get("overlapping_genes")
                    and tpl_has_feat
                    and sub_idx == tpl_sub_count - 1
                    and tpl_blk_s == tpl_s
                    and is_stop_codon(
                        reverse_complement(tpl_seq[tpl_s:tpl_s + 3]),
                        table=self.genetic_code,
                        allow_ambiguous=True,
                    )
                ):
                    lo_bound = mapped_coords[j - 1]
                    rc_win = reverse_complement(seq[lo_bound:qe])
                    ref_rc = reverse_complement(tpl_seq[tpl_blk_s:tpl_blk_e])
                    ref_pfx = (3 - (block.reading_frame % 3)) % 3
                    ref_cod_s = ref_pfx
                    ref_cod_e = len(ref_rc) - ((len(ref_rc) - ref_cod_s) % 3)
                    ref_tail_nt = ref_rc[max(ref_cod_s, ref_cod_e - 78):max(ref_cod_s, ref_cod_e - 3)]
                    ref_tail_aa = translate_dna(ref_tail_nt, table=self.genetic_code, allow_partial=False)

                    snapped_rc_end = self._find_3p_stop_snap(
                        seq=rc_win,
                        qs=0,
                        qe=qe - qs,
                        hi_bound=qe - lo_bound,
                        reading_frame=block.reading_frame,
                        ref_tail_aa=ref_tail_aa,
                    )
                    if snapped_rc_end is not None:
                        new_qs = qe - snapped_rc_end
                        if lo_bound <= new_qs < qe:
                            mapped_coords[j] = new_qs
                            coord_tier[j] = "CODON_SNAPPED"
                continue

            # Forward (+1) strand: 5' start snap
            if (
                j > 0
                and coord_priority[j] == 0
                and (qs > 0 or (tpl_s == 0 and (qe - qs) >= 0.7 * max(1, tpl_e - tpl_s)))
                and merged_blocks[j - 1].block_type == "NON_CODING"
                and not merged_blocks[j - 1].metadata.get("overlapping_genes")
                and sub_idx == 0
                and tpl_has_feat
                and tpl_blk_s == tpl_s
                and tpl_seq[tpl_s:tpl_s + 3] in ("ATG", "AUG")
                and qe - qs >= 3
                and seq[qs:qs + 3] not in ("ATG", "AUG")
            ):
                lo_bound = mapped_coords[j - 1]
                search_s = max(lo_bound, qs - 12)
                search_e = min(qe - 3, qs + 12)
                best_atg: Optional[int] = None
                best_key = None
                for pos in range(search_s, search_e + 1):
                    if seq[pos:pos + 3] in ("ATG", "AUG"):
                        in_frame_pref = 0 if (pos - qs) % 3 == 0 else 1
                        dist = abs(pos - qs)
                        cand_key = (in_frame_pref, dist)
                        if best_key is None or cand_key < best_key:
                            best_key = cand_key
                            best_atg = pos
                if best_atg is not None:
                    mapped_coords[j] = best_atg
                    coord_tier[j] = "CODON_SNAPPED"
                    qs = best_atg

            # Forward (+1) strand: 3' stop snap
            if (
                j + 1 < num_blocks
                and coord_priority[j + 1] == 0
                and merged_blocks[j + 1].block_type == "NON_CODING"
                and not merged_blocks[j + 1].metadata.get("overlapping_genes")
                and tpl_has_feat
                and sub_idx == tpl_sub_count - 1
                and tpl_blk_e == tpl_e
                and is_stop_codon(tpl_seq[tpl_e - 3:tpl_e], table=self.genetic_code, allow_ambiguous=True)
            ):
                hi_bound = mapped_coords[j + 2]
                ref_pfx = (3 - (block.reading_frame % 3)) % 3
                ref_cod_s = tpl_blk_s + ref_pfx
                ref_cod_e = tpl_blk_e - ((tpl_blk_e - ref_cod_s) % 3)
                ref_tail_nt = tpl_seq[max(ref_cod_s, ref_cod_e - 78):max(ref_cod_s, ref_cod_e - 3)]
                ref_tail_aa = translate_dna(ref_tail_nt, table=self.genetic_code, allow_partial=False)

                snapped_end = self._find_3p_stop_snap(
                    seq=seq,
                    qs=qs,
                    qe=qe,
                    hi_bound=hi_bound,
                    reading_frame=block.reading_frame,
                    ref_tail_aa=ref_tail_aa,
                )
                if snapped_end is not None:
                    mapped_coords[j + 1] = snapped_end
                    coord_tier[j + 1] = "CODON_SNAPPED"

    def _count_stops(self, nt: str) -> int:
        stops = 0
        for i in range(0, len(nt) - 2, 3):
            if is_stop_codon(nt[i:i + 3], table=self.genetic_code, allow_ambiguous=True):
                stops += 1
        return stops
