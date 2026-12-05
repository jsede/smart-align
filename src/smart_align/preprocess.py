"""
Preprocessing module for Smart-Align v2 (Milestone 3).
Implements:
  - --auto-orient: k-mer / 6-frame AA / MAFFT strand detection + RC coordinate transform
  - --circular: circular k-mer cluster voting + origin-junction refinement + modulo rotation
  - --segmented: canonical k-mer containment clustering into per-segment cohorts
All functions operate strictly on copied ViralRecord objects and never mutate caller inputs.
"""
from __future__ import annotations

import concurrent.futures
import re
import statistics
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from smart_align.codon import IUPAC_EXPANSIONS, STANDARD_GENETIC_CODE, reverse_complement, translate_dna
from smart_align.liftover import PairwiseLiftover
from smart_align.models import (
    FeatureSpan,
    ViralRecord,
    bio_order_indices,
    is_origin_wrapped_feature,
    plus_wrap_order,
    resolve_executable,
    resolve_feature_bio_5p_phase,
    run_external_command,
    validate_records,
)
from smart_align.partitioner import GenomePartitioner

_ACGT = frozenset(("A", "C", "G", "T"))
_ACGTU = frozenset(("A", "C", "G", "T", "U"))
_IUPAC_MATCH_PAIRS: frozenset[Tuple[str, str]] = frozenset(
    (b1, b2)
    for b1, s1 in IUPAC_EXPANSIONS.items()
    for b2, s2 in IUPAC_EXPANSIONS.items()
    if b1 != "N" and b2 != "N" and (s1 & s2)
)


def _iupac_window_votes(ref_norm: str, q_norm: str) -> List[Tuple[int, int]]:
    l_r = len(ref_norm)
    l_q = len(q_norm)
    min_len = min(l_r, l_q)
    w = min(24, max(8, min_len // 16))
    if w > min_len or w < 6:
        return []
    n_anc = min(16, max(4, min_len // 50))
    ref_ext = ref_norm + ref_norm[: w - 1]
    q_ext = q_norm + q_norm[: w - 1]
    anchors: List[Tuple[int, str]] = []
    for idx_a in range(n_anc):
        p_r = (idx_a * l_r) // n_anc
        win = ref_ext[p_r : p_r + w]
        if win.count("N") * 2 >= w:
            continue
        anchors.append((p_r, win))
    if not anchors:
        return []

    step = 1 if l_q <= 3000 else max(1, l_q // 600)
    votes: List[Tuple[int, int]] = []
    min_score = 0.70 * w
    for p_r, win in anchors:
        p_r_signed = (p_r - l_r) if p_r > (l_r // 2) else p_r
        best_pos_scores: List[Tuple[float, int]] = []
        best_sc = -1.0
        for p_q in range(0, l_q, step):
            sc = 0.0
            for a, b in zip(win, q_ext[p_q : p_q + w]):
                if a == b and a != "N":
                    sc += 1.0
                elif (a, b) in _IUPAC_MATCH_PAIRS:
                    sc += 0.8
            if sc > best_sc:
                best_sc = sc
                best_pos_scores = [(sc, p_q)]
            elif sc == best_sc:
                best_pos_scores.append((sc, p_q))
        if step > 1 and best_pos_scores:
            refined: List[Tuple[float, int]] = []
            ref_best_sc = -1.0
            seen_pq: Set[int] = set()
            for _, center_pq in best_pos_scores[:3]:
                for d in range(-step, step + 1):
                    p_q = (center_pq + d) % l_q
                    if p_q in seen_pq:
                        continue
                    seen_pq.add(p_q)
                    sc = 0.0
                    for a, b in zip(win, q_ext[p_q : p_q + w]):
                        if a == b and a != "N":
                            sc += 1.0
                        elif (a, b) in _IUPAC_MATCH_PAIRS:
                            sc += 0.8
                    if sc > ref_best_sc:
                        ref_best_sc = sc
                        refined = [(sc, p_q)]
                    elif sc == ref_best_sc:
                        refined.append((sc, p_q))
            best_sc = ref_best_sc
            best_pos_scores = refined
        if best_sc >= min_score and len(best_pos_scores) <= 4:
            for _, p_q in best_pos_scores:
                votes.append(((p_q - p_r_signed) % l_q, p_r))
    return votes


def _iupac_pair_identity(seq_a: str, seq_b: str) -> float:
    matches = 0.0
    cols = 0
    for a, b in zip(seq_a, seq_b):
        if a != "-" or b != "-":
            cols += 1
            if a == b and a != "N":
                matches += 1.0
            elif (a, b) in _IUPAC_MATCH_PAIRS:
                matches += 0.8
    return (100.0 * matches / cols) if cols > 0 else 0.0


def untransform_sequence(
    seq: str,
    flipped: bool = False,
    rotation_offset: int = 0,
    uses_uracil: bool = False,
    u_positions: Optional[Sequence[int]] = None,
) -> str:
    """Inverts (flipped -> left-rotate by rotation_offset) back to original raw nucleotide sequence."""
    ungapped = seq.replace("-", "")
    n = len(ungapped)
    off = (rotation_offset % n) if n > 0 else 0
    unrotated = (ungapped[n - off:] + ungapped[:n - off]) if off != 0 else ungapped
    res = reverse_complement(unrotated) if flipped else unrotated
    if uses_uracil:
        res = res.replace("T", "U")
    elif u_positions:
        chars = list(res)
        for pos in u_positions:
            if 0 <= pos < len(chars) and chars[pos] == "T":
                chars[pos] = "U"
        res = "".join(chars)
    return res


def _is_origin_wrapped_feature(feat: FeatureSpan, seq_len: int) -> bool:
    return is_origin_wrapped_feature(feat, seq_len=seq_len)


def _plus_wrap_order(segs: List[Tuple[int, int]], strand: int = 1) -> List[Tuple[int, int]]:
    return plus_wrap_order(segs, strand=strand)


def transform_record_rc(record: ViralRecord, circular: bool = False) -> ViralRecord:
    """Returns a deep reverse-complemented copy of ViralRecord with all FeatureSpan coords transformed."""
    seq_len = len(record.seq)
    rc_feats: List[FeatureSpan] = []
    for f in record.features:
        new_strand = 1 if f.feature_type == "source" else -f.strand
        was_wrapped = is_origin_wrapped_feature(f, seq_len=seq_len, circular=circular)
        eff_phase = resolve_feature_bio_5p_phase(f, seq_len=seq_len, circular=circular)
        new_subs: List[Tuple[int, int]] = []
        new_sub_phases: List[int] = []
        has_sub_ph = bool(f.sub_phases and len(f.sub_phases) == len(f.sub_locations))
        if f.sub_locations:
            if was_wrapped and len(f.sub_locations) > 1:
                ord_idx = bio_order_indices(f, seq_len=seq_len, circular=circular or was_wrapped)
                new_subs = [
                    (seq_len - f.sub_locations[i][1], seq_len - f.sub_locations[i][0])
                    for i in ord_idx
                ]
                if has_sub_ph:
                    new_sub_phases = [f.sub_phases[i] for i in ord_idx]
            else:
                new_subs = [(seq_len - e, seq_len - s) for s, e in f.sub_locations]
                if len(new_subs) > 1:
                    if has_sub_ph:
                        paired = sorted(zip(new_subs, f.sub_phases), key=lambda x: (x[0][0], x[0][1]))
                        new_subs = [p[0] for p in paired]
                        new_sub_phases = [p[1] for p in paired]
                    else:
                        new_subs.sort(key=lambda x: (x[0], x[1]))
                elif has_sub_ph:
                    new_sub_phases = list(f.sub_phases)

        if new_subs:
            new_start = min(s for s, _ in new_subs)
            new_end = max(e for _, e in new_subs)
        else:
            new_start = seq_len - f.end
            new_end = seq_len - f.start

        rc_feat = FeatureSpan(
            feature_type=f.feature_type,
            start=new_start,
            end=new_end,
            strand=new_strand,
            qualifiers={k: list(v) for k, v in f.qualifiers.items()},
            is_partial_start=f.is_partial_end,
            is_partial_end=f.is_partial_start,
            sub_locations=new_subs,
            phase=eff_phase,
            sub_phases=new_sub_phases,
            origin_wrapped=was_wrapped,
        )
        if has_sub_ph:
            rc_feat.phase = resolve_feature_bio_5p_phase(rc_feat, seq_len=seq_len, circular=was_wrapped)
        rc_feats.append(rc_feat)

    return ViralRecord(
        id=record.id,
        name=record.name,
        description=record.description,
        seq=reverse_complement(record.seq),
        features=rc_feats,
        metadata=dict(record.metadata),
    )


def _extract_nonpal_acgt_kmers(seq: str, k: int, circular: bool = False) -> Set[str]:
    norm = seq.upper().replace("U", "T")
    n = len(norm)
    if n < k or k <= 0:
        return set()
    ext = (norm + norm[:k - 1]) if circular else norm
    limit = n if circular else (n - k + 1)
    kmers: Set[str] = set()
    for i in range(limit):
        km = ext[i:i + k]
        if set(km) <= _ACGT:
            rc_km = reverse_complement(km)
            if km != rc_km:
                kmers.add(km)
    return kmers


def _extract_canonical_acgt_kmers(seq: str, k: int, circular: bool = True) -> Set[str]:
    norm = seq.upper().replace("U", "T")
    n = len(norm)
    if n < k or k <= 0:
        return set()
    ext = (norm + norm[:k - 1]) if circular else norm
    limit = n if circular else (n - k + 1)
    kmers: Set[str] = set()
    for i in range(limit):
        km = ext[i:i + k]
        if set(km) <= _ACGT:
            rc_km = reverse_complement(km)
            kmers.add(km if km <= rc_km else rc_km)
    return kmers


def _build_ref_aa_4mers(ref_record: ViralRecord, circular: bool = False) -> Set[str]:
    """Extracts translated AA 4-mers across all CDS features of `ref_record`."""
    ref_len = len(ref_record.seq)
    ref_aa_4mers: Set[str] = set()
    for f in ref_record.get_cds_features():
        if f.sub_locations:
            order = bio_order_indices(f, seq_len=ref_len, circular=circular)
            subs = [f.sub_locations[i] for i in order]
        else:
            subs = [(f.start, f.end)]
        if f.strand == -1:
            nt = "".join(reverse_complement(ref_record.seq[s:e]) for s, e in subs)
        else:
            nt = "".join(ref_record.seq[s:e] for s, e in subs)
        eff_phase = resolve_feature_bio_5p_phase(f, seq_len=ref_len, circular=circular)
        if eff_phase > 0 and eff_phase < len(nt):
            nt = nt[eff_phase:]
        aa = translate_dna(nt, allow_partial=False).replace("*", "")
        for i in range(len(aa) - 3):
            k4 = aa[i:i + 4]
            if "X" not in k4:
                ref_aa_4mers.add(k4)
    return ref_aa_4mers


def _aa_6frame_strand_vote(
    ref_record: ViralRecord,
    query_seq: str,
    circular: bool = False,
    *,
    _ref_aa4_cache: Optional[Set[str]] = None,
) -> Tuple[int, int]:
    """Counts 4-mer AA hits against reference CDS translations in forward vs RC 3 frames."""
    ref_aa_4mers = _ref_aa4_cache if _ref_aa4_cache is not None else _build_ref_aa_4mers(ref_record, circular=circular)
    if not ref_aa_4mers:
        return 0, 0

    def _hits(seq: str) -> int:
        best = 0
        for fr in (0, 1, 2):
            aa = translate_dna(seq[fr:], allow_partial=False)
            cnt = sum(1 for i in range(len(aa) - 3) if aa[i:i + 4] in ref_aa_4mers)
            if cnt > best:
                best = cnt
        return best

    return _hits(query_seq), _hits(reverse_complement(query_seq))


def _strand_vote_for_pair(s_a: str, s_b: str) -> Tuple[int, int]:
    """Fast non-palindromic 9-mer (+ 7-mer fallback) directional strand vote between `s_a` and `s_b`."""
    m_len = min(len(s_a), len(s_b))
    k_v = 9 if m_len >= 120 else (7 if m_len >= 60 else max(4, m_len // 5))
    ref_fwd, _ = _extract_nonpal_kmer_ints(s_a, k_v, circular=False)
    q_fwd, q_rc = _extract_nonpal_kmer_ints(s_b, k_v, circular=False)
    f_hits = len(q_fwd & ref_fwd)
    r_hits = len(q_rc & ref_fwd)
    if f_hits == 0 and r_hits == 0 and k_v > 7 and m_len >= 60:
        ref_fwd, _ = _extract_nonpal_kmer_ints(s_a, 7, circular=False)
        q_fwd, q_rc = _extract_nonpal_kmer_ints(s_b, 7, circular=False)
        f_hits = len(q_fwd & ref_fwd)
        r_hits = len(q_rc & ref_fwd)
    return f_hits, r_hits


def _should_flip_record_kmer_aa(
    ref_record: ViralRecord,
    query_record: ViralRecord,
    circular: bool = False,
    *,
    _ref_nonpal_cache: Optional[Dict[int, Set[int]]] = None,
    _ref_aa4_cache: Optional[Set[str]] = None,
) -> Optional[bool]:
    ref_seq = ref_record.seq
    q_seq = query_record.seq
    if not ref_seq or not q_seq:
        return False
    ref_norm = ref_seq.upper().replace("U", "T")
    q_norm = q_seq.upper().replace("U", "T")
    if q_norm == ref_norm:
        return False
    if q_norm == reverse_complement(ref_norm):
        return q_norm != ref_norm

    def _get_ref_nonpal(k_val: int) -> Set[int]:
        if _ref_nonpal_cache is not None:
            cached = _ref_nonpal_cache.get(k_val)
            if cached is None:
                cached, _ = _extract_nonpal_kmer_ints(ref_seq, k_val, circular=circular)
                _ref_nonpal_cache[k_val] = cached
            return cached
        ref_f, _ = _extract_nonpal_kmer_ints(ref_seq, k_val, circular=circular)
        return ref_f

    min_len = min(len(ref_seq), len(q_seq))
    q_13_pair: Optional[Tuple[Set[int], Set[int]]] = None

    # Fast directional ACGT 13-mer strand voting for len >= 400 with strong directional margin
    if min_len >= 400:
        ref_13 = _get_ref_nonpal(13)
        q_fwd_13, q_rc_13 = _extract_nonpal_kmer_ints(q_seq, 13, circular=circular)
        q_13_pair = (q_fwd_13, q_rc_13)
        if ref_13 and q_fwd_13:
            denom = len(q_fwd_13)
            fwd_frac = len(q_fwd_13 & ref_13) / denom
            rc_frac = len(q_rc_13 & ref_13) / denom
            if max(fwd_frac, rc_frac) >= 0.08 and abs(fwd_frac - rc_frac) >= 0.03:
                return rc_frac > fwd_frac

    if min_len >= 120:
        k_candidates = [13, 9, 7]
    elif min_len >= 50:
        k_candidates = [9, 7, 5]
    else:
        k_candidates = [max(4, min_len // 5), 4]

    seen_k: Set[int] = set()
    for k in k_candidates:
        if k in seen_k or k > min_len or k < 4:
            continue
        seen_k.add(k)
        ref_km = _get_ref_nonpal(k)
        if k == 13 and q_13_pair is not None:
            q_fwd_km, q_rc_km = q_13_pair
        else:
            q_fwd_km, q_rc_km = _extract_nonpal_kmer_ints(q_seq, k, circular=circular)
        if not ref_km or not q_fwd_km:
            continue
        fwd_hits = len(q_fwd_km & ref_km)
        rc_hits = len(q_rc_km & ref_km)

        if rc_hits > fwd_hits:
            if (rc_hits >= 3 and rc_hits >= 1.5 * max(1, fwd_hits)) or (fwd_hits == 0 and rc_hits >= 2):
                return True
        elif fwd_hits > rc_hits:
            if (fwd_hits >= 3 and fwd_hits >= 1.5 * max(1, rc_hits)) or (rc_hits == 0 and fwd_hits >= 2):
                return False

    # Secondary fallback: 6-frame AA 4-mer check
    fwd_aa, rc_aa = _aa_6frame_strand_vote(
        ref_record,
        q_seq,
        circular=circular,
        _ref_aa4_cache=_ref_aa4_cache,
    )
    if rc_aa > fwd_aa and rc_aa >= 3 and rc_aa >= 1.5 * max(1, fwd_aa):
        return True
    if fwd_aa > rc_aa and fwd_aa >= 3 and fwd_aa >= 1.5 * max(1, rc_aa):
        return False
    return None


def _should_flip_mafft(ref_norm: str, q_norm: str, mafft_bin: str = "mafft") -> bool:
    if max(len(ref_norm), len(q_norm)) <= 30000:
        lo_fwd = PairwiseLiftover(ref_norm, q_norm, mafft_bin=mafft_bin)
        lo_rc = PairwiseLiftover(ref_norm, reverse_complement(q_norm), mafft_bin=mafft_bin)
        id_fwd = lo_fwd.compute_span_identity(0, len(ref_norm))
        id_rc = lo_rc.compute_span_identity(0, len(ref_norm))
        if id_rc > id_fwd + 1.0:
            return True
    return False


def _should_flip_record(
    ref_record: ViralRecord,
    query_record: ViralRecord,
    circular: bool = False,
    mafft_bin: str = "mafft",
    *,
    _ref_nonpal_cache: Optional[Dict[int, Set[int]]] = None,
    _ref_aa4_cache: Optional[Set[str]] = None,
) -> bool:
    decided = _should_flip_record_kmer_aa(
        ref_record,
        query_record,
        circular=circular,
        _ref_nonpal_cache=_ref_nonpal_cache,
        _ref_aa4_cache=_ref_aa4_cache,
    )
    if decided is not None:
        return decided

    ref_norm = ref_record.seq.upper().replace("U", "T")
    q_norm = query_record.seq.upper().replace("U", "T")
    return _should_flip_mafft(ref_norm, q_norm, mafft_bin=mafft_bin)


def auto_orient_records(
    records: List[ViralRecord],
    reference: Optional[ViralRecord] = None,
    circular: bool = False,
    mafft_bin: str = "mafft",
    threads: int = 1,
) -> Tuple[List[ViralRecord], Dict[str, bool]]:
    """
    Orients all records to match the reference strand using k-mer / AA / MAFFT checks.
    Never flips the reference record and never mutates caller ViralRecords.
    """
    validate_records(records)
    copied = [r.copy() for r in records]
    if reference is not None:
        ref = next((r for r in copied if r.id == reference.id), reference.copy())
    else:
        ref = GenomePartitioner._select_best_reference(copied)

    ref_nonpal_cache: Dict[int, Set[int]] = {}
    ref_aa4_cache = _build_ref_aa_4mers(ref, circular=circular)
    ref_norm = ref.seq.upper().replace("U", "T")

    flip_decisions: Dict[str, bool] = {}
    pending_mafft: List[ViralRecord] = []
    for rec in copied:
        if rec.id == ref.id:
            flip_decisions[rec.id] = False
            continue
        decided = _should_flip_record_kmer_aa(
            ref,
            rec,
            circular=circular,
            _ref_nonpal_cache=ref_nonpal_cache,
            _ref_aa4_cache=ref_aa4_cache,
        )
        if decided is not None:
            flip_decisions[rec.id] = decided
        else:
            pending_mafft.append(rec)

    if pending_mafft:
        n_workers = max(1, min(threads, len(pending_mafft)))
        if n_workers > 1:
            with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as pool:
                futs = [
                    (rec.id, pool.submit(_should_flip_mafft, ref_norm, rec.seq.upper().replace("U", "T"), mafft_bin))
                    for rec in pending_mafft
                ]
                for rid, fut in futs:
                    flip_decisions[rid] = fut.result()
        else:
            for rec in pending_mafft:
                flip_decisions[rec.id] = _should_flip_mafft(
                    ref_norm, rec.seq.upper().replace("U", "T"), mafft_bin=mafft_bin
                )

    oriented: List[ViralRecord] = []
    flipped_map: Dict[str, bool] = {}
    for rec in copied:
        flip = flip_decisions.get(rec.id, False)
        if flip:
            oriented.append(transform_record_rc(rec, circular=circular))
            flipped_map[rec.id] = True
        else:
            oriented.append(rec)
            flipped_map[rec.id] = False

    return oriented, flipped_map


def _circular_dist(pos: int, length: int) -> int:
    if length <= 0:
        return 0
    p = pos % length
    return min(p, length - p)


def _circular_median(offsets: List[int], period: int) -> int:
    if not offsets or period <= 0:
        return 0
    anchor = offsets[0]
    diffs = sorted(((o - anchor + period // 2) % period) - (period // 2) for o in offsets)
    med_diff = int(round(statistics.median(diffs)))
    return (anchor + med_diff) % period


def find_circular_rotation(
    ref_seq: str,
    query_seq: str,
    mafft_bin: str = "mafft",
) -> int:
    """
    Finds the left-rotation offset `off` in [0, len(query_seq) - 1] such that
    `query_seq[off:] + query_seq[:off]` aligns with `ref_seq` starting at ref[0].
    """
    ref_norm = ref_seq.upper().replace("U", "T")
    q_norm = query_seq.upper().replace("U", "T")
    l_r = len(ref_norm)
    l_q = len(q_norm)
    if l_r == 0 or l_q == 0 or ref_norm == q_norm:
        return 0

    min_len = min(l_r, l_q)
    if min_len >= 400:
        k_list = [13, 11, 9, 7]
    elif min_len >= 150:
        k_list = [11, 9, 7, 5]
    else:
        k_list = [max(4, min_len // 15), 6, 5, 4]

    votes: List[Tuple[int, int]] = []  # (raw_off, p_r)
    seen_k: Set[int] = set()
    for k in k_list:
        if k in seen_k or k < 4 or k > min_len:
            continue
        seen_k.add(k)
        ref_ext = ref_norm + ref_norm[:k - 1]
        ref_pos: Dict[str, List[int]] = defaultdict(list)
        for p_r in range(l_r):
            km = ref_ext[p_r:p_r + k]
            if set(km) <= _ACGT:
                ref_pos[km].append(p_r)
        # Filter high-copy repeats
        ref_pos_clean = {km: pos_list for km, pos_list in ref_pos.items() if len(pos_list) <= 4}

        q_ext = q_norm + q_norm[:k - 1]
        cand_votes: List[Tuple[int, int]] = []
        for p_q in range(l_q):
            km = q_ext[p_q:p_q + k]
            pos_list = ref_pos_clean.get(km)
            if pos_list:
                for p_r in pos_list:
                    p_r_signed = (p_r - l_r) if p_r > (l_r // 2) else p_r
                    cand_votes.append(((p_q - p_r_signed) % l_q, p_r))
        if len(cand_votes) >= 3:
            votes = cand_votes
            break
        if len(cand_votes) > len(votes):
            votes = cand_votes

    used_iupac_fallback = False
    if not votes:
        votes = _iupac_window_votes(ref_norm, q_norm)
        used_iupac_fallback = bool(votes)

    if not votes:
        if max(l_r, l_q) <= 4000 and resolve_executable(mafft_bin):
            lo_circ = PairwiseLiftover(q_norm + q_norm, ref_norm, mafft_bin=mafft_bin)
            q_start_double = lo_circ.map_query_position(0)
            q_end_double = lo_circ.map_query_position(l_r)
            if q_end_double > q_start_double:
                lo_circ._align()
                if lo_circ._ref_aln and lo_circ._query_aln:
                    c0 = lo_circ._ref_to_col[max(0, min(q_start_double, len(lo_circ.ref_seq)))]
                    c1 = lo_circ._ref_to_col[max(0, min(q_end_double, len(lo_circ.ref_seq)))]
                    if c1 > c0 and _iupac_pair_identity(lo_circ._ref_aln[c0:c1], lo_circ._query_aln[c0:c1]) >= 55.0:
                        return q_start_double % l_q
        return 0

    w_bin = max(12, min(40, l_q // 50))
    n_bins = max(1, (l_q + w_bin - 1) // w_bin)

    def _cluster_votes(vote_list: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
        bins_v: Dict[int, List[Tuple[int, int]]] = defaultdict(list)
        for raw_off, p_r in vote_list:
            bins_v[raw_off // w_bin].append((raw_off, p_r))
        b_score: Optional[Tuple[int, int]] = None
        b_cluster: List[Tuple[int, int]] = []
        for b in range(n_bins):
            b_next = (b + 1) % n_bins
            pair = bins_v.get(b, []) + ([] if b_next == b else bins_v.get(b_next, []))
            if not pair:
                continue
            cnt = len(pair)
            med = _circular_median([o for o, _ in pair], l_q)
            score = (cnt, -_circular_dist(med, l_q))
            if b_score is None or score > b_score:
                b_score = score
                b_cluster = pair
        return b_cluster

    r_win = min(150, l_r // 4, l_q // 4)
    origin_radius = max(r_win, min(200, l_r // 4, l_q // 4))
    origin_votes = [v for v in votes if _circular_dist(v[1], l_r) <= origin_radius]
    best_cluster: List[Tuple[int, int]] = []
    if len(origin_votes) >= 8:
        orig_cluster = _cluster_votes(origin_votes)
        if len(orig_cluster) >= max(5, len(origin_votes) // 3):
            best_cluster = orig_cluster
    if not best_cluster:
        best_cluster = _cluster_votes(votes)

    if not best_cluster:
        return 0

    # Pick vote closest to ref[0] (minimizes cumulative indel drift from ref[0])
    near_origin_votes = sorted(best_cluster, key=lambda item: (_circular_dist(item[1], l_r), _circular_dist(item[0], l_q)))
    best_off, best_pr = near_origin_votes[0]
    best_dist = _circular_dist(best_pr, l_r)

    if best_dist == 0:
        return best_off % l_q

    has_straddling_exact = (
        l_r == l_q
        and any(pr < 50 and off == best_off for off, pr in best_cluster)
        and any(pr > l_r - 50 and off == best_off for off, pr in best_cluster)
    )
    if has_straddling_exact:
        return best_off % l_q

    # Optional origin-junction refinement when homologs have indels near origin and homologous origin flanks
    if best_dist > 0 and r_win >= 20:
        ref_junc = ref_norm[l_r - r_win:] + ref_norm[:r_win]
        q_triple = q_norm + q_norm + q_norm
        # Extract centered window in q_triple around (best_off + l_q) so both positive
        # and small negative rotations remain strictly in-bounds.
        pad = max(25, min(max(25, l_q // 2 - r_win), abs(l_q - l_r) + 40))
        center = best_off + l_q
        q_win_start = center - r_win - pad
        q_win_end = center + r_win + pad
        if q_win_start >= 0 and q_win_end <= len(q_triple):
            q_junc = q_triple[q_win_start:q_win_end]
            # Only refine via MAFFT if origin flanks actually share homology
            ref_j_km = _extract_canonical_acgt_kmers(ref_junc, min(7, r_win // 3), circular=False)
            q_j_km = _extract_canonical_acgt_kmers(q_junc, min(7, r_win // 3), circular=False)
            shared_j = len(ref_j_km & q_j_km)
            if shared_j >= 3 or used_iupac_fallback:
                lo = PairwiseLiftover(ref_junc, q_junc, mafft_bin=mafft_bin)
                trim_e = min(15, r_win // 4)
                junc_id = max(
                    lo.compute_span_identity(0, len(ref_junc)),
                    lo.compute_span_identity(trim_e, len(ref_junc) - trim_e),
                )
                if junc_id < 55.0 and used_iupac_fallback:
                    lo._align()
                    if lo._ref_aln and lo._query_aln:
                        junc_id = max(junc_id, _iupac_pair_identity(lo._ref_aln, lo._query_aln))
                if junc_id >= 55.0:
                    q_rel = lo.map_ref_position(r_win)
                    refined_off = (q_win_start + q_rel) % l_q
                    # Sanity check: refined_off must remain within cluster neighborhood
                    if _circular_dist((refined_off - best_off) % l_q, l_q) <= max(w_bin, 40, pad):
                        return refined_off

    return best_off % l_q


def rotate_record(record: ViralRecord, offset: int) -> ViralRecord:
    """
    Left-rotates a circular ViralRecord by `offset` (`seq[off:] + seq[:off]`) and
    transforms all FeatureSpan coordinates modulo sequence length, merging segments
    across the old 0/L seam and resolving origin-wrapped GFF3 phases.
    """
    seq_len = len(record.seq)
    if seq_len == 0:
        return record.copy()
    off = offset % seq_len
    if off == 0:
        return record.copy()

    cut = seq_len - off
    new_seq = record.seq[off:] + record.seq[:off]
    new_feats: List[FeatureSpan] = []

    for f in record.features:
        if f.feature_type == "source":
            new_feats.append(
                FeatureSpan(
                    feature_type="source",
                    start=0,
                    end=seq_len,
                    strand=f.strand,
                    qualifiers={k: list(v) for k, v in f.qualifiers.items()},
                )
            )
            continue

        # Resolve biological 5' phase and biological segment order before rotation
        eff_phase = resolve_feature_bio_5p_phase(f, seq_len=seq_len, circular=True)

        if f.sub_locations:
            bio_ord = bio_order_indices(f, seq_len=seq_len, circular=True)
            segs = [f.sub_locations[idx] for idx in bio_ord]
        else:
            segs = [(f.start, f.end)]
        # Tag pieces in biological 5'->3' order with whether they touched original 0 or seq_len
        pieces: List[Tuple[int, int, bool, bool]] = []
        for s, e in segs:
            if e <= s:
                continue
            if e - s >= seq_len:
                pieces.append((0, seq_len, True, True))
                continue
            from_zero = (s == 0)
            to_end = (e == seq_len)
            ns = (s - off) % seq_len
            ne_inc = (e - 1 - off) % seq_len
            if ns <= ne_inc:
                pieces.append((ns, ne_inc + 1, from_zero, to_end))
            elif f.strand == -1:
                pieces.append((0, ne_inc + 1, False, to_end))
                pieces.append((ns, seq_len, from_zero, False))
            else:
                pieces.append((ns, seq_len, from_zero, False))
                pieces.append((0, ne_inc + 1, False, to_end))

        # Merge across the old 0/L seam (`cut = seq_len - off`) preserving biological order
        merged_pieces = list(pieces)
        while True:
            merged_pair = False
            for i in range(len(merged_pieces)):
                s1, e1, fz1, te1 = merged_pieces[i]
                if not (te1 and e1 == cut):
                    continue
                for j in range(len(merged_pieces)):
                    if j == i:
                        continue
                    s2, e2, fz2, te2 = merged_pieces[j]
                    if fz2 and s2 == cut:
                        merged_item = (s1, e2, fz1, te2)
                        lo_idx, hi_idx = min(i, j), max(i, j)
                        merged_pieces.pop(hi_idx)
                        merged_pieces.pop(lo_idx)
                        merged_pieces.insert(lo_idx, merged_item)
                        merged_pair = True
                        break
                if merged_pair:
                    break
            if not merged_pair:
                break

        if not merged_pieces:
            continue

        new_origin_wrapped = False
        if len(merged_pieces) == 1:
            new_s, new_e = merged_pieces[0][0], merged_pieces[0][1]
            new_subs: List[Tuple[int, int]] = []
        else:
            bio_coords = [(p[0], p[1]) for p in merged_pieces]
            if f.strand == -1:
                new_origin_wrapped = any(
                    bio_coords[i][0] < bio_coords[i + 1][0]
                    for i in range(len(bio_coords) - 1)
                )
                new_subs = (
                    bio_coords
                    if new_origin_wrapped
                    else sorted(bio_coords, key=lambda x: (x[0], x[1]))
                )
            else:
                new_origin_wrapped = any(
                    bio_coords[i][0] > bio_coords[i + 1][0]
                    for i in range(len(bio_coords) - 1)
                )
                new_subs = (
                    bio_coords
                    if new_origin_wrapped
                    else sorted(bio_coords, key=lambda x: (x[0], x[1]))
                )
            new_s = min(s for s, _ in new_subs)
            new_e = max(e for _, e in new_subs)

        new_feats.append(
            FeatureSpan(
                feature_type=f.feature_type,
                start=new_s,
                end=new_e,
                strand=f.strand,
                qualifiers={k: list(v) for k, v in f.qualifiers.items()},
                is_partial_start=f.is_partial_start,
                is_partial_end=f.is_partial_end,
                sub_locations=new_subs,
                phase=eff_phase,
                sub_phases=[],
                origin_wrapped=new_origin_wrapped,
            )
        )

    return ViralRecord(
        id=record.id,
        name=record.name,
        description=record.description,
        seq=new_seq,
        features=new_feats,
        metadata=dict(record.metadata),
    )


def rotate_circular_records(
    records: List[ViralRecord],
    reference: Optional[ViralRecord] = None,
    mafft_bin: str = "mafft",
) -> Tuple[List[ViralRecord], Dict[str, int]]:
    """
    Rotates all circular records to align with the reference origin (`rotation_offset = 0` on reference).
    """
    validate_records(records)
    copied = [r.copy() for r in records]
    if reference is not None:
        ref = next((r for r in copied if r.id == reference.id), reference.copy())
    else:
        ref = GenomePartitioner._select_best_reference(copied)

    rotated: List[ViralRecord] = []
    rot_map: Dict[str, int] = {}
    for rec in copied:
        if rec.id == ref.id:
            rotated.append(rec)
            rot_map[rec.id] = 0
            continue
        off = find_circular_rotation(ref.seq, rec.seq, mafft_bin=mafft_bin)
        rot_map[rec.id] = off
        rotated.append(rotate_record(rec, off) if off != 0 else rec)

    return rotated, rot_map


def _kmer_containment(km_a: Union[Sequence[Any], Set[Any]], km_b: Union[Sequence[Any], Set[Any]]) -> Tuple[float, int]:
    if not km_a or not km_b:
        return 0.0, 0
    s_a = km_a if isinstance(km_a, set) else set(km_a)
    s_b = km_b if isinstance(km_b, set) else set(km_b)
    if len(s_a) > len(s_b):
        s_a, s_b = s_b, s_a
    shared = len(s_a & s_b)
    return shared / min(len(s_a), len(s_b)), shared


def _extract_aa_kmers(seq: str, k: int = 5) -> Set[str]:
    norm = seq.upper().replace("U", "T")
    if len(norm) < k * 3:
        return set()
    rc = reverse_complement(norm)
    out: Set[str] = set()
    for strand_s in (norm, rc):
        for fr in (0, 1, 2):
            aa = translate_dna(strand_s[fr:], allow_partial=False)
            for i in range(len(aa) - k + 1):
                km = aa[i : i + k]
                if "*" not in km and "X" not in km:
                    out.add(km)
    return out


_SEGMENT_IGNORE_VALS = frozenset({"", "NA", "N/A", "NONE", "UNKNOWN", "UNASSIGNED", "?"})


def _normalize_segment_label(raw: str) -> str:
    s = str(raw).strip().upper()
    while True:
        s_next = re.sub(r"^(?:SEGMENT|SEG|RNA)[\s:_-]+", "", s).strip()
        if s_next == s:
            break
        s = s_next
    return "" if s in _SEGMENT_IGNORE_VALS else s


def _record_segment_labels(rec: ViralRecord) -> Set[str]:
    labels: Set[str] = set()
    for feat in rec.features:
        for val in feat.qualifiers.get("segment", ()):
            norm = _normalize_segment_label(val)
            if norm:
                labels.add(norm)
    meta_seg = rec.metadata.get("segment") if rec.metadata else None
    if meta_seg is not None:
        if isinstance(meta_seg, (list, tuple, set)):
            for val in meta_seg:
                norm = _normalize_segment_label(str(val))
                if norm:
                    labels.add(norm)
        else:
            norm = _normalize_segment_label(str(meta_seg))
            if norm:
                labels.add(norm)
    return labels


def _aligned_aa_identity(ref_aln: str, query_aln: str) -> Tuple[float, int]:
    """Computes best-frame aligned AA identity across paired 3-nt codons in a pairwise MSA."""
    if not ref_aln or len(ref_aln) != len(query_aln):
        return 0.0, 0
    best_ident = 0.0
    best_codons = 0
    code = STANDARD_GENETIC_CODE
    for ra_s, qa_s in (
        (ref_aln.upper().replace("U", "T"), query_aln.upper().replace("U", "T")),
        (reverse_complement(ref_aln).upper().replace("U", "T"), reverse_complement(query_aln).upper().replace("U", "T")),
    ):
        for fr in (0, 1, 2):
            skip = fr
            r_buf = []
            q_buf = []
            aligned_codons = 0
            aa_matches = 0
            for a, b in zip(ra_s, qa_s):
                if a == "-":
                    continue
                if skip > 0:
                    skip -= 1
                    continue
                r_buf.append(a)
                q_buf.append(b)
                if len(r_buf) == 3:
                    if "-" not in q_buf:
                        aa_r = code.get("".join(r_buf))
                        aa_q = code.get("".join(q_buf))
                        if aa_r and aa_q and aa_r != "*" and aa_q != "*":
                            aligned_codons += 1
                            if aa_r == aa_q:
                                aa_matches += 1
                    r_buf.clear()
                    q_buf.clear()
            if aligned_codons > 0:
                ident = aa_matches / aligned_codons
                if (ident, aligned_codons) > (best_ident, best_codons):
                    best_ident = ident
                    best_codons = aligned_codons
    return best_ident, best_codons


def assign_segments(
    records: List[ViralRecord],
    explicit_references: Optional[List[ViralRecord]] = None,
    mafft_bin: str = "mafft",
    threads: int = 4,
) -> List[Tuple[str, List[ViralRecord], Optional[ViralRecord]]]:
    """
    Clusters multi-segment inputs into per-segment cohorts via canonical ACGT k-mer containment.
    Returns list of (seg_tag, segment_records, explicit_ref_for_segment).
    Raises ValueError if orphan contigs cannot be assigned or if multiple explicit references
    collapse into the same segment.
    """
    validate_records(records)
    copied = [r.copy() for r in records]
    len_by_id: Dict[str, int] = {r.id: len(r.seq) for r in copied}
    seq_by_id: Dict[str, str] = {r.id: r.seq for r in copied}
    kmer_cache: Dict[Tuple[str, int], Set[int]] = {}

    def _kmers(rid: str, k_val: int) -> Set[int]:
        key = (rid, k_val)
        if key not in kmer_cache:
            kmer_cache[key] = _extract_canonical_kmer_ints(seq_by_id[rid], k_val, circular=True)
        return kmer_cache[key]

    def _pair_sim(id_a: str, id_b: str) -> Tuple[float, int]:
        m_len = min(len_by_id[id_a], len_by_id[id_b])
        k_val = 13 if m_len >= 400 else (11 if m_len >= 30 else max(5, m_len // 3))
        km_a = _kmers(id_a, k_val)
        km_b = _kmers(id_b, k_val)
        if not km_a or not km_b:
            return 0.0, 0
        shared = len(km_a & km_b)
        return shared / min(len(km_a), len(km_b)), shared

    aa_kmer_cache: Dict[str, Set[str]] = {}

    def _aa5_kmers(rid: str) -> Set[str]:
        if rid not in aa_kmer_cache:
            aa_kmer_cache[rid] = _extract_aa_kmers(seq_by_id[rid], k=5)
        return aa_kmer_cache[rid]

    mafft_resolved = resolve_executable(mafft_bin)
    mafft_sim_cache: Dict[Tuple[str, str], float] = {}
    long_kmer_pos_cache: Dict[Tuple[str, int], Dict[str, List[int]]] = {}
    long_aa5_pos_cache: Dict[str, Dict[str, List[int]]] = {}
    max_workers = max(1, int(threads))

    def _long_kmer_pos(rid: str, k_val: int) -> Dict[str, List[int]]:
        ckey = (rid, k_val)
        if ckey not in long_kmer_pos_cache:
            norm = seq_by_id[rid].upper().replace("U", "T")
            idx: Dict[str, List[int]] = {}
            for i in range(len(norm) - k_val + 1):
                km = norm[i : i + k_val]
                if set(km) <= _ACGT:
                    lst = idx.get(km)
                    if lst is None:
                        idx[km] = [i]
                    elif len(lst) < 8:
                        lst.append(i)
            long_kmer_pos_cache[ckey] = idx
        return long_kmer_pos_cache[ckey]

    def _long_aa5_pos(rid: str) -> Dict[str, List[int]]:
        if rid not in long_aa5_pos_cache:
            norm = seq_by_id[rid].upper().replace("U", "T")
            idx: Dict[str, List[int]] = {}
            for fr in (0, 1, 2):
                aa = translate_dna(norm[fr:], allow_partial=False)
                for ai in range(len(aa) - 4):
                    km = aa[ai : ai + 5]
                    if "*" not in km and "X" not in km:
                        nt_pos = fr + ai * 3
                        lst = idx.get(km)
                        if lst is None:
                            idx[km] = [nt_pos]
                        elif len(lst) < 8:
                            lst.append(nt_pos)
            long_aa5_pos_cache[rid] = idx
        return long_aa5_pos_cache[rid]

    def _sliced_mafft_sim_over_30k(
        long_id: str,
        s_long: str,
        s_short: str,
        nt_idx: Optional[Dict[str, List[int]]] = None,
        aa_idx: Optional[Dict[str, List[int]]] = None,
    ) -> float:
        assert mafft_resolved is not None
        n_long = len(s_long)
        n_short = len(s_short)
        k_anc = 11 if n_short >= 60 else 9
        if nt_idx is None:
            nt_idx = _long_kmer_pos(long_id, k_anc)
        if aa_idx is None:
            aa_idx = _long_aa5_pos(long_id)
        slice_w = 2500
        best_id = 0.0

        f_vote, r_vote = _strand_vote_for_pair(s_long, s_short)
        if f_vote >= r_vote:
            strand_cands = [(s_short, f_vote > r_vote), (reverse_complement(s_short), False)]
        else:
            strand_cands = [(reverse_complement(s_short), True), (s_short, False)]

        for cand_s, clear_strand in strand_cands:
            cand_norm = cand_s.upper().replace("U", "T")
            bins: Dict[int, List[Tuple[int, int]]] = defaultdict(list)
            for j in range(len(cand_norm) - k_anc + 1):
                km = cand_norm[j : j + k_anc]
                pos_list = nt_idx.get(km)
                if pos_list:
                    for pa in pos_list:
                        bins[(pa - j) // 400].append((pa, j))
            for fr in (0, 1, 2):
                aa_c = translate_dna(cand_norm[fr:], allow_partial=False)
                for aj in range(len(aa_c) - 4):
                    km_c = aa_c[aj : aj + 5]
                    pos_list = aa_idx.get(km_c)
                    if pos_list:
                        j_nt = fr + aj * 3
                        for pa in pos_list:
                            bins[(pa - j_nt) // 400].append((pa, j_nt))

            chosen_bins: List[int] = []
            for b_id, _pts in sorted(bins.items(), key=lambda x: len(x[1]), reverse=True):
                if all(abs(b_id - prev_b) > 1 for prev_b in chosen_bins):
                    chosen_bins.append(b_id)
                    if len(chosen_bins) >= 2:
                        break

            cand_best = 0.0
            if n_short <= slice_w:
                win_spans: List[Tuple[int, int]] = []
                if chosen_bins:
                    pad = 400
                    win_target = min(n_long, n_short + 2 * pad)
                    for b_id in chosen_bins:
                        pts = bins.get(b_id - 1, []) + bins[b_id] + bins.get(b_id + 1, [])
                        offs = sorted(pa - j for pa, j in pts)
                        off_med = offs[len(offs) // 2]
                        ra_s = max(0, min(n_long - win_target, off_med - pad))
                        ra_e = min(n_long, ra_s + win_target)
                        win_spans.append((ra_s, ra_e))
                else:
                    mid_s = max(0, (n_long - slice_w) // 2)
                    end_s = max(0, n_long - slice_w)
                    win_spans = [(0, min(n_long, slice_w))]
                    if mid_s not in {s for s, _ in win_spans}:
                        win_spans.append((mid_s, min(n_long, mid_s + slice_w)))
                    if end_s not in {s for s, _ in win_spans}:
                        win_spans.append((end_s, n_long))
                for ra_s, ra_e in win_spans:
                    lo = PairwiseLiftover(
                        s_long[ra_s:ra_e], cand_s, mafft_bin=mafft_resolved, accuracy="fast"
                    )
                    _rs, _re, ident_span, cov_ratio = lo.aligned_query_span_identity()
                    lo.release_alignments()
                    ident = ident_span if cov_ratio >= 0.65 else 0.0
                    if ident > cand_best:
                        cand_best = ident
            else:
                pair_slices: List[Tuple[int, int]] = []
                if chosen_bins:
                    for b_id in chosen_bins:
                        pts = bins.get(b_id - 1, []) + bins[b_id] + bins.get(b_id + 1, [])
                        offs = sorted(pa - j for pa, j in pts)
                        js = sorted(j for _pa, j in pts)
                        off_med = offs[len(offs) // 2]
                        j_med = js[len(js) // 2]
                        qb_lo = max(0, -off_med)
                        qb_hi = min(n_short - slice_w, n_long - slice_w - off_med)
                        if qb_lo <= qb_hi:
                            qb_s = max(qb_lo, min(qb_hi, j_med - slice_w // 2))
                            ra_s = qb_s + off_med
                        else:
                            qb_s = max(0, min(n_short - slice_w, j_med - slice_w // 2))
                            ra_s = max(0, min(n_long - slice_w, qb_s + off_med))
                        pair_slices.append((ra_s, qb_s))
                else:
                    for frac in (0.25, 0.70):
                        ra_s = max(0, min(n_long - slice_w, int(frac * (n_long - slice_w))))
                        qb_s = max(0, min(n_short - slice_w, int(frac * (n_short - slice_w))))
                        pair_slices.append((ra_s, qb_s))
                for ra_s, qb_s in pair_slices:
                    lo = PairwiseLiftover(
                        s_long[ra_s : ra_s + slice_w],
                        cand_s[qb_s : qb_s + slice_w],
                        mafft_bin=mafft_resolved,
                        accuracy="fast",
                    )
                    ident = lo.compute_span_identity(0, slice_w)
                    lo.release_alignments()
                    if ident > cand_best:
                        cand_best = ident
            if cand_best > best_id:
                best_id = cand_best
            if cand_best >= 55.0 or (cand_best >= 52.0 and clear_strand):
                break
        return best_id

    def _compute_pair_mafft_sim(
        id_a: str,
        id_b: str,
        long_nt_idx: Optional[Dict[str, List[int]]] = None,
        long_aa_idx: Optional[Dict[str, List[int]]] = None,
    ) -> float:
        if not mafft_resolved:
            return 0.0
        sa, sb = seq_by_id[id_a], seq_by_id[id_b]
        if len(sa) < 60 or len(sb) < 60:
            return 0.0
        long_id, s_long, s_short = (id_a, sa, sb) if len(sa) >= len(sb) else (id_b, sb, sa)
        if len(s_long) > 10000:
            best_id = _sliced_mafft_sim_over_30k(
                long_id, s_long, s_short, nt_idx=long_nt_idx, aa_idx=long_aa_idx
            )
        else:
            best_id = 0.0
            f_vote, r_vote = _strand_vote_for_pair(s_long, s_short)
            if f_vote >= r_vote:
                strand_cands = [(s_short, f_vote > r_vote), (reverse_complement(s_short), False)]
            else:
                strand_cands = [(reverse_complement(s_short), True), (s_short, False)]
            acc_mode = "fast" if len(s_long) > 5000 else "default"
            cov_full = (len(s_short) / len(s_long)) >= 0.80
            for cand_s, clear_strand in strand_cands:
                lo = PairwiseLiftover(
                    s_long,
                    cand_s,
                    mafft_bin=mafft_resolved,
                    accuracy=acc_mode,
                )
                if cov_full:
                    ident = lo.compute_span_identity(0, len(s_long))
                else:
                    _rs, _re, ident_span, cov_ratio = lo.aligned_query_span_identity()
                    ident = ident_span if cov_ratio >= 0.65 else 0.0
                lo.release_alignments()
                if ident > best_id:
                    best_id = ident
                if ident >= 55.0 or (ident >= 52.0 and clear_strand):
                    break
        return (best_id / 100.0) if best_id >= 52.0 else 0.0

    def _pair_mafft_sim(id_a: str, id_b: str) -> float:
        key = (id_a, id_b) if id_a <= id_b else (id_b, id_a)
        if key in mafft_sim_cache:
            return mafft_sim_cache[key]
        sc = _compute_pair_mafft_sim(id_a, id_b)
        mafft_sim_cache[key] = sc
        return sc

    def _needs_mafft_for_pair_sim(id_a: str, id_b: str, sim: float) -> bool:
        m_len = min(len_by_id[id_a], len_by_id[id_b])
        if not mafft_resolved or m_len < 60:
            return False
        min_uniq = (
            min(
                len(_kmers(id_a, 13)) / max(1, len_by_id[id_a]),
                len(_kmers(id_b, 13)) / max(1, len_by_id[id_b]),
            )
            if m_len >= 400
            else 1.0
        )
        return sim < 0.35 or min_uniq < 0.85

    def _pass2_needs_mafft(id_a: str, id_b: str) -> bool:
        la, lb = len_by_id[id_a], len_by_id[id_b]
        m_len = min(la, lb)
        if not mafft_resolved or m_len < 60:
            return False
        aa_sim, aa_sh = _kmer_containment(_aa5_kmers(id_a), _aa5_kmers(id_b))
        if aa_sim >= 0.015 and aa_sh >= 4:
            return True
        if m_len >= 11:
            k11_sim, k11_sh = _kmer_containment(_kmers(id_a, 11), _kmers(id_b, 11))
            if k11_sim >= 0.012 and k11_sh >= 5:
                return True
        return False

    def _pair_sim_pass2(id_a: str, id_b: str) -> float:
        la, lb = len_by_id[id_a], len_by_id[id_b]
        m_len = min(la, lb)
        can_mafft = bool(mafft_resolved and m_len >= 60)
        best = 0.0
        aa_sim, aa_sh = _kmer_containment(_aa5_kmers(id_a), _aa5_kmers(id_b))
        if aa_sim >= 0.025 and aa_sh >= 8:
            if not can_mafft or _pair_mafft_sim(id_a, id_b) > 0.0:
                best = max(best, aa_sim)
        elif aa_sim >= 0.015 and aa_sh >= 4:
            if can_mafft and _pair_mafft_sim(id_a, id_b) > 0.0:
                best = max(best, aa_sim)
        if m_len >= 11:
            k11_sim, k11_sh = _kmer_containment(_kmers(id_a, 11), _kmers(id_b, 11))
            if k11_sim >= 0.025 and k11_sh >= 8:
                if not can_mafft or _pair_mafft_sim(id_a, id_b) > 0.0:
                    best = max(best, k11_sim)
            elif k11_sim >= 0.012 and k11_sh >= 5:
                if can_mafft and _pair_mafft_sim(id_a, id_b) > 0.0:
                    best = max(best, k11_sim)
        return best

    def _pair_sim_verified(
        id_a: str, id_b: str, min_sim: float, min_shared: int
    ) -> Tuple[float, int]:
        sim, shared = _pair_sim(id_a, id_b)
        if sim < min_sim or shared < min_shared:
            return sim, shared
        if _needs_mafft_for_pair_sim(id_a, id_b, sim):
            if _pair_mafft_sim(id_a, id_b) <= 0.0:
                return 0.0, 0
        return sim, shared

    rec_by_id = {r.id: r for r in copied}
    orig_order = {r.id: idx for idx, r in enumerate(copied)}

    explicit_refs = [rec_by_id[r.id] for r in (explicit_references or []) if r.id in rec_by_id]
    explicit_ids = {r.id for r in explicit_refs}

    executor: Optional[concurrent.futures.ThreadPoolExecutor] = (
        concurrent.futures.ThreadPoolExecutor(max_workers=max_workers)
        if (max_workers > 1 and mafft_resolved)
        else None
    )

    def _prewarm_mafft_pairs(pairs: Sequence[Tuple[str, str]]) -> None:
        if executor is None or not mafft_resolved or not pairs:
            return
        todo: List[Tuple[Tuple[str, str], str, str, Optional[Dict[str, List[int]]], Optional[Dict[str, List[int]]]]] = []
        seen_keys: Set[Tuple[str, str]] = set()
        for id_a, id_b in pairs:
            key = (id_a, id_b) if id_a <= id_b else (id_b, id_a)
            if key in mafft_sim_cache or key in seen_keys:
                continue
            seen_keys.add(key)
            sa, sb = seq_by_id[id_a], seq_by_id[id_b]
            if len(sa) < 60 or len(sb) < 60:
                mafft_sim_cache[key] = 0.0
                continue
            long_id, s_long, s_short = (id_a, sa, sb) if len(sa) >= len(sb) else (id_b, sb, sa)
            nt_idx = None
            aa_idx = None
            if len(s_long) > 10000:
                k_anc = 11 if len(s_short) >= 60 else 9
                nt_idx = _long_kmer_pos(long_id, k_anc)
                aa_idx = _long_aa5_pos(long_id)
            todo.append((key, id_a, id_b, nt_idx, aa_idx))
        if len(todo) <= 1:
            for _key, id_a, id_b, _nt, _aa in todo:
                _pair_mafft_sim(id_a, id_b)
            return
        futs = [
            (key, executor.submit(_compute_pair_mafft_sim, id_a, id_b, nt_idx, aa_idx))
            for key, id_a, id_b, nt_idx, aa_idx in todo
        ]
        for key, fut in futs:
            mafft_sim_cache[key] = fut.result()

    try:
        clusters: List[List[ViralRecord]] = []
        cluster_seeds: List[ViralRecord] = []
        cluster_explicit_ref: List[Optional[ViralRecord]] = []

        # 1. Seed with explicit references first
        for eref in explicit_refs:
            for seed in cluster_seeds:
                sim, shared = _pair_sim_verified(eref.id, seed.id, 0.06, 3)
                if sim >= 0.06 and shared >= 3:
                    raise ValueError(
                        f"Explicit references '{seed.id}' and '{eref.id}' belong to the same segment "
                        f"(k-mer containment={sim:.3f}). Provide at most one reference per segment."
                    )
            clusters.append([eref])
            cluster_seeds.append(eref)
            cluster_explicit_ref.append(eref)

        # 2. Cluster annotated records (most CDSs, longest sequence first)
        annotated_rem = [r for r in copied if r.id not in explicit_ids and r.get_cds_features()]
        annotated_rem.sort(key=lambda r: (-len(r.get_cds_features()), -len(r.seq), orig_order[r.id]))

        best_verified_sim: Dict[str, float] = {}
        if executor is not None and cluster_seeds and annotated_rem:
            init_pairs: List[Tuple[str, str]] = []
            for r2 in annotated_rem:
                for seed in cluster_seeds:
                    sim2, shared2 = _pair_sim(r2.id, seed.id)
                    if sim2 >= 0.06 and shared2 >= 3:
                        if _needs_mafft_for_pair_sim(r2.id, seed.id, sim2):
                            init_pairs.append((r2.id, seed.id))
                        elif sim2 > best_verified_sim.get(r2.id, -1.0):
                            best_verified_sim[r2.id] = sim2
            _prewarm_mafft_pairs(init_pairs)

        for pos_r, r in enumerate(annotated_rem):
            cands: List[Tuple[float, int, int, str]] = []
            for idx, seed in enumerate(cluster_seeds):
                sim, shared = _pair_sim(r.id, seed.id)
                if sim >= 0.06 and shared >= 3:
                    cands.append((sim, -idx, idx, seed.id))
            cands.sort(reverse=True)
            best_idx = -1
            for sim, _neg_idx, idx, seed_id in cands:
                if not _needs_mafft_for_pair_sim(r.id, seed_id, sim) or _pair_mafft_sim(r.id, seed_id) > 0.0:
                    best_idx = idx
                    break
            if best_idx >= 0:
                clusters[best_idx].append(r)
            else:
                clusters.append([r])
                cluster_seeds.append(r)
                cluster_explicit_ref.append(None)
                if executor is not None and len(r.seq) >= 60:
                    wave_pairs: List[Tuple[str, str]] = []
                    wave_sims: List[Tuple[str, float]] = []
                    for r2 in annotated_rem[pos_r + 1 :]:
                        sim2, shared2 = _pair_sim(r2.id, r.id)
                        if sim2 < 0.06 or shared2 < 3:
                            continue
                        if sim2 <= best_verified_sim.get(r2.id, -1.0):
                            continue
                        if not _needs_mafft_for_pair_sim(r2.id, r.id, sim2):
                            best_verified_sim[r2.id] = sim2
                        else:
                            wave_pairs.append((r2.id, r.id))
                            wave_sims.append((r2.id, sim2))
                    if wave_pairs:
                        _prewarm_mafft_pairs(wave_pairs)
                        for r2_id, sim2 in wave_sims:
                            key2 = (r2_id, r.id) if r2_id <= r.id else (r.id, r2_id)
                            if mafft_sim_cache.get(key2, 0.0) > 0.0 and sim2 > best_verified_sim.get(r2_id, -1.0):
                                best_verified_sim[r2_id] = sim2

        # 3. Assign unannotated records to existing clusters
        unannotated_rem = [r for r in copied if r.id not in explicit_ids and not r.get_cds_features()]
        if executor is not None and unannotated_rem and clusters:
            unann_pairs: List[Tuple[str, str]] = []
            for r in unannotated_rem:
                for members in clusters:
                    for m in members[:3]:
                        sim, shared = _pair_sim(r.id, m.id)
                        if sim >= 0.03 and shared >= 3 and _needs_mafft_for_pair_sim(r.id, m.id, sim):
                            unann_pairs.append((r.id, m.id))
            _prewarm_mafft_pairs(unann_pairs)

        still_unassigned: List[ViralRecord] = []
        for r in unannotated_rem:
            best_idx = -1
            best_sim = -1.0
            for idx, members in enumerate(clusters):
                cand_sim = 0.0
                cand_shared = 0
                for m in members[:3]:
                    sim, shared = _pair_sim_verified(r.id, m.id, 0.03, 3)
                    if sim > cand_sim:
                        cand_sim = sim
                        cand_shared = shared
                if cand_sim >= 0.03 and cand_shared >= 3 and cand_sim > best_sim:
                    best_sim = cand_sim
                    best_idx = idx
            if best_idx >= 0:
                clusters[best_idx].append(r)
            else:
                still_unassigned.append(r)

        # 4. Cluster remaining unannotated records among themselves (e.g. unannotated segment cohort)
        unann_clusters: List[List[ViralRecord]] = []
        for pos_u, r in enumerate(still_unassigned):
            cands_u: List[Tuple[float, int, int, str]] = []
            for idx, members in enumerate(unann_clusters):
                sim, shared = _pair_sim(r.id, members[0].id)
                if sim >= 0.06 and shared >= 3:
                    cands_u.append((sim, -idx, idx, members[0].id))
            cands_u.sort(reverse=True)
            best_idx = -1
            for sim, _neg_idx, idx, m0_id in cands_u:
                if not _needs_mafft_for_pair_sim(r.id, m0_id, sim) or _pair_mafft_sim(r.id, m0_id) > 0.0:
                    best_idx = idx
                    break
            if best_idx >= 0:
                unann_clusters[best_idx].append(r)
            else:
                unann_clusters.append([r])
                if executor is not None and len(r.seq) >= 60:
                    u_wave = [
                        (r2.id, r.id)
                        for r2 in still_unassigned[pos_u + 1 :]
                        if (lambda s_sh: s_sh[0] >= 0.06 and s_sh[1] >= 3 and _needs_mafft_for_pair_sim(r2.id, r.id, s_sh[0]))(_pair_sim(r2.id, r.id))
                    ]
                    _prewarm_mafft_pairs(u_wave)

        for uc in unann_clusters:
            clusters.append(uc)
            cluster_seeds.append(uc[0])
            cluster_explicit_ref.append(None)

        # Pass 2 fallback for divergent (~65-75% NT) or IUPAC-dense cohorts when singletons remain
        if len(clusters) > 1 and any(
            exp_ref is None and len(members) == 1
            for members, exp_ref in zip(clusters, cluster_explicit_ref)
        ):
            for sim_idx, sim_fn in enumerate((_pair_sim_pass2, _pair_mafft_sim)):
                singleton_indices = [
                    idx
                    for idx, (members, exp_ref) in enumerate(zip(clusters, cluster_explicit_ref))
                    if exp_ref is None and len(members) == 1
                ]
                if not singleton_indices or len(clusters) <= 1:
                    break
                non_singleton_indices = [
                    idx
                    for idx, (members, exp_ref) in enumerate(zip(clusters, cluster_explicit_ref))
                    if exp_ref is not None or len(members) > 1
                ]

                if executor is not None and non_singleton_indices:
                    p2a_pairs: List[Tuple[str, str]] = []
                    for s_idx in singleton_indices:
                        r = clusters[s_idx][0]
                        for t_idx in non_singleton_indices:
                            for m in clusters[t_idx][:3]:
                                if sim_idx == 1 or _pass2_needs_mafft(r.id, m.id):
                                    p2a_pairs.append((r.id, m.id))
                    _prewarm_mafft_pairs(p2a_pairs)

                merged_into: Set[int] = set()
                # 2a. Attach singletons to existing multi-member or explicit-ref clusters
                for s_idx in singleton_indices:
                    r = clusters[s_idx][0]
                    best_t = -1
                    best_sc = 0.0
                    for t_idx in non_singleton_indices:
                        cand_sc = max(sim_fn(r.id, m.id) for m in clusters[t_idx][:3])
                        if cand_sc > best_sc:
                            best_sc = cand_sc
                            best_t = t_idx
                    if best_t >= 0:
                        clusters[best_t].append(r)
                        merged_into.add(s_idx)

                # 2b. Cluster remaining singletons among themselves
                rem_singletons = [
                    clusters[idx][0] for idx in singleton_indices if idx not in merged_into
                ]
                rem_singletons.sort(
                    key=lambda r: (-len(r.get_cds_features()), -len(r.seq), orig_order[r.id])
                )
                new_groups: List[List[ViralRecord]] = []
                for pos_rs, r in enumerate(rem_singletons):
                    best_g = -1
                    best_sc = 0.0
                    for g_idx, grp in enumerate(new_groups):
                        cand_sc = max(sim_fn(r.id, m.id) for m in grp[:3])
                        if cand_sc > best_sc:
                            best_sc = cand_sc
                            best_g = g_idx
                    if best_g >= 0:
                        new_groups[best_g].append(r)
                    else:
                        new_groups.append([r])
                        if executor is not None:
                            p2b_pairs = [
                                (r2.id, r.id)
                                for r2 in rem_singletons[pos_rs + 1 :]
                                if sim_idx == 1 or _pass2_needs_mafft(r2.id, r.id)
                            ]
                            _prewarm_mafft_pairs(p2b_pairs)

                if merged_into or any(len(g) > 1 for g in new_groups):
                    new_clusters: List[List[ViralRecord]] = []
                    new_seeds: List[ViralRecord] = []
                    new_exp: List[Optional[ViralRecord]] = []
                    singleton_set = set(singleton_indices)
                    for idx, (members, seed, exp_ref) in enumerate(
                        zip(clusters, cluster_seeds, cluster_explicit_ref)
                    ):
                        if idx not in singleton_set:
                            new_clusters.append(members)
                            new_seeds.append(seed)
                            new_exp.append(exp_ref)
                    for grp in new_groups:
                        new_clusters.append(grp)
                        new_seeds.append(grp[0])
                        new_exp.append(None)
                    clusters = new_clusters
                    cluster_seeds = new_seeds
                    cluster_explicit_ref = new_exp

        # Pass 3: Cluster-to-Cluster Connected-Component Merging for divergent homologous subtypes/lineages
        if len(clusters) > 1:
            pass3_verify_cache: Dict[Tuple[str, str], bool] = {}

            def _select_cluster_reps(
                members: List[ViralRecord], exp_ref: Optional[ViralRecord]
            ) -> List[ViralRecord]:
                if len(members) <= 3:
                    if exp_ref is not None and exp_ref in members:
                        return [exp_ref] + [m for m in members if m.id != exp_ref.id]
                    return list(members)
                rep0 = exp_ref if (exp_ref is not None and exp_ref in members) else members[0]
                chosen: List[ViralRecord] = [rep0]
                chosen_ids: Set[str] = {rep0.id}
                pool = members if len(members) <= 60 else members[:60]
                rem = [m for m in pool if m.id not in chosen_ids]
                if rem:
                    rep1 = min(
                        rem,
                        key=lambda m: (_pair_sim(rep0.id, m.id)[0], -len(m.seq), orig_order[m.id]),
                    )
                    chosen.append(rep1)
                    chosen_ids.add(rep1.id)
                rem = [m for m in pool if m.id not in chosen_ids]
                if rem:
                    rep2 = min(
                        rem,
                        key=lambda m: (
                            max(_pair_sim(c.id, m.id)[0] for c in chosen),
                            -len(m.seq),
                            orig_order[m.id],
                        ),
                    )
                    chosen.append(rep2)
                return chosen

            def _compute_pass3_verify(
                id_a: str,
                id_b: str,
                aa_sim: float,
                aa_sh: int,
                k11_sim: float,
                k11_sh: int,
                min_uniq: float,
                min_k9_uniq: float,
                long_nt_idx: Optional[Dict[str, List[int]]] = None,
                long_aa_idx: Optional[Dict[str, List[int]]] = None,
            ) -> bool:
                la, lb = len_by_id[id_a], len_by_id[id_b]
                m_len = min(la, lb)
                if not mafft_resolved or m_len < 60:
                    return (aa_sim >= 0.04 and aa_sh >= 10) or (k11_sim >= 0.03 and k11_sh >= 10)

                sa, sb = seq_by_id[id_a], seq_by_id[id_b]
                long_id, s_long, s_short = (id_a, sa, sb) if len(sa) >= len(sb) else (id_b, sb, sa)
                if len(s_long) > 10000:
                    best_id = _sliced_mafft_sim_over_30k(
                        long_id, s_long, s_short, nt_idx=long_nt_idx, aa_idx=long_aa_idx
                    )
                    return best_id >= 45.0

                len_ratio = len(s_short) / len(s_long)
                f_vote, r_vote = _strand_vote_for_pair(s_long, s_short)
                strand_cands = (
                    (s_short, reverse_complement(s_short))
                    if f_vote >= r_vote
                    else (reverse_complement(s_short), s_short)
                )
                acc_mode = "fast" if len(s_long) > 5000 else "default"
                for cand_s in strand_cands:
                    lo = PairwiseLiftover(
                        s_long,
                        cand_s,
                        mafft_bin=mafft_resolved,
                        accuracy=acc_mode,
                    )
                    try:
                        if len_ratio >= 0.80:
                            ident = lo.compute_span_identity(0, len(s_long))
                            cov_ok = True
                            if ident >= 45.0:
                                return True
                        else:
                            rs, re_, ident_span, cov_ratio = lo.aligned_query_span_identity()
                            cov_ok = cov_ratio >= 0.60 and (re_ - rs) >= 0.40 * len(s_long)
                            if cov_ok and ident_span >= 55.0:
                                return True
                            if cov_ok and ident_span >= 45.0:
                                lo._align()
                                aa_ident, n_cod = _aligned_aa_identity(lo._ref_aln, lo._query_aln)
                                if n_cod >= 30 and aa_ident >= 0.40:
                                    return True
                        if cov_ok and aa_sh >= 8 and min_uniq >= 0.70 and min_k9_uniq >= 0.78:
                            lo._align()
                            aa_ident, n_cod = _aligned_aa_identity(lo._ref_aln, lo._query_aln)
                            if n_cod >= 30 and aa_ident >= 0.40:
                                return True
                    finally:
                        lo.release_alignments()
                return False

            def _prep_pass3_args(id_a: str, id_b: str) -> Tuple[float, float, Optional[Dict[str, List[int]]], Optional[Dict[str, List[int]]]]:
                la, lb = len_by_id[id_a], len_by_id[id_b]
                m_len = min(la, lb)
                if max(la, lb) > 10000:
                    long_id, s_long, s_short = (
                        (id_a, seq_by_id[id_a], seq_by_id[id_b])
                        if la >= lb
                        else (id_b, seq_by_id[id_b], seq_by_id[id_a])
                    )
                    k_anc = 11 if len(s_short) >= 60 else 9
                    return 1.0, 1.0, _long_kmer_pos(long_id, k_anc), _long_aa5_pos(long_id)
                non_n_a = sum(1 for c in seq_by_id[id_a].upper() if c in _ACGTU)
                non_n_b = sum(1 for c in seq_by_id[id_b].upper() if c in _ACGTU)
                min_uniq = (
                    min(
                        len(_kmers(id_a, 13)) / max(1, non_n_a),
                        len(_kmers(id_b, 13)) / max(1, non_n_b),
                    )
                    if m_len >= 400
                    else 1.0
                )
                min_k9_uniq = (
                    min(
                        len(_kmers(id_a, 9)) / max(1, min(non_n_a, 10000)),
                        len(_kmers(id_b, 9)) / max(1, min(non_n_b, 10000)),
                    )
                    if m_len >= 400
                    else 1.0
                )
                return min_uniq, min_k9_uniq, None, None

            def _verify_pass3_cluster_pair(
                id_a: str,
                id_b: str,
                seg_relation: str,
                aa_sim: float,
                aa_sh: int,
                k11_sim: float,
                k11_sh: int,
            ) -> bool:
                key = (id_a, id_b) if id_a <= id_b else (id_b, id_a)
                if seg_relation == "mismatch" and aa_sim < 0.08:
                    return False
                if seg_relation == "unknown" and k11_sh < 25:
                    return False
                if key in pass3_verify_cache:
                    return pass3_verify_cache[key]
                if mafft_sim_cache.get(key, 0.0) > 0.0:
                    pass3_verify_cache[key] = True
                    return True
                min_uniq, min_k9_uniq, l_nt, l_aa = _prep_pass3_args(id_a, id_b)
                ok = _compute_pass3_verify(
                    id_a, id_b, aa_sim, aa_sh, k11_sim, k11_sh, min_uniq, min_k9_uniq, l_nt, l_aa
                )
                pass3_verify_cache[key] = ok
                return ok

            n_cl = len(clusters)
            cl_med_len: List[float] = [
                float(statistics.median(len(r.seq) for r in members)) for members in clusters
            ]
            cl_seg_labels: List[Set[str]] = []
            for members in clusters:
                lbls: Set[str] = set()
                for m in members:
                    lbls.update(_record_segment_labels(m))
                cl_seg_labels.append(lbls)
            cl_reps: List[List[ViralRecord]] = [
                _select_cluster_reps(members, exp_ref)
                for members, exp_ref in zip(clusters, cluster_explicit_ref)
            ]

            cand_edges: List[
                Tuple[Tuple[int, float, float, int], int, int, str, str, str, float, int, float, int]
            ] = []
            for i in range(n_cl):
                for j in range(i + 1, n_cl):
                    if cluster_explicit_ref[i] is not None and cluster_explicit_ref[j] is not None:
                        continue
                    if (cluster_explicit_ref[i] is None and len(clusters[i]) < 2) or (
                        cluster_explicit_ref[j] is None and len(clusters[j]) < 2
                    ):
                        continue
                    len_hi = max(cl_med_len[i], cl_med_len[j])
                    len_lo = min(cl_med_len[i], cl_med_len[j])
                    if len_hi <= 0.0 or (len_lo / len_hi) < 0.45:
                        continue

                    if cl_seg_labels[i] and cl_seg_labels[j]:
                        seg_rel = "match" if (cl_seg_labels[i] & cl_seg_labels[j]) else "mismatch"
                    else:
                        seg_rel = "unknown"

                    best_aa_sim = 0.0
                    best_aa_sh = 0
                    best_k11_sim = 0.0
                    best_k11_sh = 0
                    best_pair_ids: Optional[Tuple[str, str]] = None
                    best_pair_score = (-1.0, -1, -1.0, -1)

                    for rep_a in cl_reps[i]:
                        aa_a = _aa5_kmers(rep_a.id)
                        k11_a = _kmers(rep_a.id, 11) if len_by_id[rep_a.id] >= 11 else set()
                        for rep_b in cl_reps[j]:
                            aa_sim, aa_sh = _kmer_containment(aa_a, _aa5_kmers(rep_b.id))
                            if len_by_id[rep_a.id] >= 11 and len_by_id[rep_b.id] >= 11:
                                k11_sim, k11_sh = _kmer_containment(k11_a, _kmers(rep_b.id, 11))
                            else:
                                k11_sim, k11_sh = 0.0, 0
                            if aa_sim > best_aa_sim:
                                best_aa_sim = aa_sim
                            if aa_sh > best_aa_sh:
                                best_aa_sh = aa_sh
                            if k11_sim > best_k11_sim:
                                best_k11_sim = k11_sim
                            if k11_sh > best_k11_sh:
                                best_k11_sh = k11_sh
                            la_r, lb_r = len_by_id[rep_a.id], len_by_id[rep_b.id]
                            if min(la_r, lb_r) / max(la_r, lb_r) >= 0.45:
                                sc_pair = (aa_sim, aa_sh, k11_sim, k11_sh)
                                if sc_pair > best_pair_score:
                                    best_pair_score = sc_pair
                                    best_pair_ids = (rep_a.id, rep_b.id)

                    if best_pair_ids is None:
                        best_pair_ids = (cl_reps[i][0].id, cl_reps[j][0].id)

                    if seg_rel == "mismatch" and best_aa_sim < 0.08:
                        continue

                    if seg_rel == "match":
                        cand_ok = (best_aa_sim >= 0.012 and best_aa_sh >= 6) or (
                            best_k11_sim >= 0.015 and best_k11_sh >= 8
                        )
                    else:
                        cand_ok = (
                            best_aa_sim >= 0.015
                            and best_aa_sh >= 6
                            and best_k11_sh >= 25
                        )
                    if not cand_ok:
                        continue

                    sort_key = (
                        1 if seg_rel == "match" else 0,
                        best_aa_sim,
                        best_k11_sim,
                        best_aa_sh,
                    )
                    cand_edges.append(
                        (
                            sort_key,
                            i,
                            j,
                            best_pair_ids[0],
                            best_pair_ids[1],
                            seg_rel,
                            best_aa_sim,
                            best_aa_sh,
                            best_k11_sim,
                            best_k11_sh,
                        )
                    )

            if cand_edges:
                cand_edges.sort(key=lambda item: item[0], reverse=True)
                if executor is not None and len(cand_edges) > 1:
                    p3_futs: List[Tuple[Tuple[str, str], Any]] = []
                    seen_p3: Set[Tuple[str, str]] = set()
                    for (
                        _sk,
                        _i,
                        _j,
                        rep_id_a,
                        rep_id_b,
                        seg_rel,
                        b_aa_sim,
                        b_aa_sh,
                        b_k11_sim,
                        b_k11_sh,
                    ) in cand_edges:
                        if seg_rel == "mismatch" and b_aa_sim < 0.08:
                            continue
                        if seg_rel == "unknown" and b_k11_sh < 25:
                            continue
                        key3 = (rep_id_a, rep_id_b) if rep_id_a <= rep_id_b else (rep_id_b, rep_id_a)
                        if key3 in pass3_verify_cache or key3 in seen_p3 or mafft_sim_cache.get(key3, 0.0) > 0.0:
                            continue
                        seen_p3.add(key3)
                        min_u, min_k9_u, l_nt, l_aa = _prep_pass3_args(rep_id_a, rep_id_b)
                        p3_futs.append(
                            (
                                key3,
                                executor.submit(
                                    _compute_pass3_verify,
                                    rep_id_a,
                                    rep_id_b,
                                    b_aa_sim,
                                    b_aa_sh,
                                    b_k11_sim,
                                    b_k11_sh,
                                    min_u,
                                    min_k9_u,
                                    l_nt,
                                    l_aa,
                                ),
                            )
                        )
                    for key3, fut in p3_futs:
                        pass3_verify_cache[key3] = fut.result()

                uf_parent = list(range(n_cl))
                comp_exp_ref: List[Optional[ViralRecord]] = list(cluster_explicit_ref)

                def _uf_find(x: int) -> int:
                    while uf_parent[x] != x:
                        uf_parent[x] = uf_parent[uf_parent[x]]
                        x = uf_parent[x]
                    return x

                merged_any = False
                for (
                    _sk,
                    i,
                    j,
                    rep_id_a,
                    rep_id_b,
                    seg_rel,
                    b_aa_sim,
                    b_aa_sh,
                    b_k11_sim,
                    b_k11_sh,
                ) in cand_edges:
                    ri = _uf_find(i)
                    rj = _uf_find(j)
                    if ri == rj:
                        continue
                    if comp_exp_ref[ri] is not None and comp_exp_ref[rj] is not None:
                        continue
                    if not _verify_pass3_cluster_pair(
                        rep_id_a,
                        rep_id_b,
                        seg_rel,
                        b_aa_sim,
                        b_aa_sh,
                        b_k11_sim,
                        b_k11_sh,
                    ):
                        continue
                    if comp_exp_ref[rj] is not None and comp_exp_ref[ri] is None:
                        ri, rj = rj, ri
                    uf_parent[rj] = ri
                    if comp_exp_ref[ri] is None:
                        comp_exp_ref[ri] = comp_exp_ref[rj]
                    merged_any = True

                if merged_any:
                    comp_members: Dict[int, List[ViralRecord]] = defaultdict(list)
                    comp_order: List[int] = []
                    for idx in range(n_cl):
                        root = _uf_find(idx)
                        if root not in comp_members:
                            comp_order.append(root)
                        comp_members[root].extend(clusters[idx])

                    merged_clusters: List[List[ViralRecord]] = []
                    merged_seeds: List[ViralRecord] = []
                    merged_exp: List[Optional[ViralRecord]] = []
                    for root in comp_order:
                        members = comp_members[root]
                        exp_ref = comp_exp_ref[root]
                        if exp_ref is not None:
                            seed = exp_ref
                        else:
                            seed = min(
                                members,
                                key=lambda r: (
                                    -len(r.get_cds_features()),
                                    -len(r.seq),
                                    orig_order[r.id],
                                ),
                            )
                        merged_clusters.append(members)
                        merged_seeds.append(seed)
                        merged_exp.append(exp_ref)
                    clusters = merged_clusters
                    cluster_seeds = merged_seeds
                    cluster_explicit_ref = merged_exp

        # Reject unassignable singleton orphan contigs (annotated or unannotated) with insufficient similarity
        if len(clusters) > 1:
            if executor is not None:
                orphan_pairs: List[Tuple[str, str]] = []
                for members, exp_ref in zip(clusters, cluster_explicit_ref):
                    if exp_ref is not None or len(members) != 1:
                        continue
                    r = members[0]
                    for other in copied:
                        if other.id == r.id:
                            continue
                        sim, shared = _pair_sim(r.id, other.id)
                        if sim >= 0.015 and shared >= 1 and _needs_mafft_for_pair_sim(r.id, other.id, sim):
                            orphan_pairs.append((r.id, other.id))
                _prewarm_mafft_pairs(orphan_pairs)

            orphans: List[str] = []
            for members, exp_ref in zip(clusters, cluster_explicit_ref):
                if exp_ref is not None or len(members) != 1:
                    continue
                r = members[0]
                max_other_sim = 0.0
                for other in copied:
                    if other.id == r.id:
                        continue
                    sim, _ = _pair_sim_verified(r.id, other.id, 0.015, 1)
                    if sim > max_other_sim:
                        max_other_sim = sim
                if max_other_sim < 0.015:
                    orphans.append(r.id)
            if orphans:
                raise ValueError(
                    f"Could not assign orphan contig(s) {', '.join(orphans)} to any segment "
                    f"(insufficient sequence similarity)."
                )
    finally:
        if executor is not None:
            executor.shutdown(wait=True)

    # 5. Build deterministic seg_tags based on chosen reference ID for each segment
    used_tags: Counter = Counter()
    results: List[Tuple[str, List[ViralRecord], Optional[ViralRecord]]] = []
    for members, exp_ref in zip(clusters, cluster_explicit_ref):
        # Preserve original input order inside each segment
        members.sort(key=lambda r: orig_order[r.id])
        chosen_ref = exp_ref if exp_ref is not None else GenomePartitioner._select_best_reference(members)
        raw_tag = re.sub(r"[^A-Za-z0-9_.-]+", "_", chosen_ref.id).strip("_") or "segment"
        used_tags[raw_tag] += 1
        seg_tag = raw_tag if used_tags[raw_tag] == 1 else f"{raw_tag}_{used_tags[raw_tag]}"
        results.append((seg_tag, members, exp_ref))

    return results


_BASE_TO_2BIT = {"A": 0, "C": 1, "G": 2, "T": 3, "U": 3}


def _extract_canonical_kmer_ints(
    seq: str,
    k: int,
    subsample_mask: int = 0,
    circular: bool = False,
) -> Set[int]:
    """Fast 2-bit rolling canonical k-mer integer extractor with optional modimizer mask."""
    n = len(seq)
    if n < k or k <= 0:
        return set()
    ext = (seq + seq[: k - 1]) if circular else seq
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd = 0
    rev = 0
    run = 0
    out: Set[int] = set()
    base_map = _BASE_TO_2BIT
    for ch in ext.upper():
        code = base_map.get(ch)
        if code is None:
            fwd = 0
            rev = 0
            run = 0
            continue
        fwd = ((fwd << 2) | code) & mask
        rev = (rev >> 2) | ((3 ^ code) << shift)
        run += 1
        if run >= k:
            canon = fwd if fwd <= rev else rev
            if subsample_mask == 0 or (canon & subsample_mask) == 0:
                out.add(canon)
    if subsample_mask != 0 and not out:
        return _extract_canonical_kmer_ints(seq, k, subsample_mask=0, circular=circular)
    return out


def _extract_nonpal_kmer_ints(seq: str, k: int, circular: bool = False) -> Tuple[Set[int], Set[int]]:
    """
    Fast 2-bit rolling non-palindromic k-mer integer extractor.
    Returns `(fwd_ints, rc_ints)` for all ACGT k-mers with `fwd != rev`.
    """
    n = len(seq)
    if n < k or k <= 0:
        return set(), set()
    ext = (seq + seq[: k - 1]) if circular else seq
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd = 0
    rev = 0
    run = 0
    fwd_out: Set[int] = set()
    rc_out: Set[int] = set()
    base_map = _BASE_TO_2BIT
    for ch in ext.upper():
        code = base_map.get(ch)
        if code is None:
            fwd = 0
            rev = 0
            run = 0
            continue
        fwd = ((fwd << 2) | code) & mask
        rev = (rev >> 2) | ((3 ^ code) << shift)
        run += 1
        if run >= k and fwd != rev:
            fwd_out.add(fwd)
            rc_out.add(rev)
    return fwd_out, rc_out


def select_core_record_ids(
    records: List[ViralRecord],
    reference: Optional[ViralRecord],
    core_size: int,
    k: int = 15,
    threads: int = 1,
) -> Set[str]:
    """
    Selects up to `core_size` diverse representative record IDs via O(K * N)
    greedy farthest-first (k-center) traversal seeded on `reference.id`.
    Uses `mash` if available on PATH, else fast pure-Python canonical k-mers.
    """
    if core_size < 1:
        raise ValueError(f"core_size must be >= 1 (a positive integer), got {core_size}.")
    if not records:
        return set()
    if len(records) <= core_size:
        return {r.id for r in records}

    ref_rec = (
        next((r for r in records if r.id == reference.id), reference)
        if reference is not None
        else GenomePartitioner._select_best_reference(records)
    )
    ref_id = ref_rec.id
    selected: List[str] = [ref_id]
    selected_set: Set[str] = {ref_id}
    if core_size == 1:
        return selected_set

    rec_by_id = {r.id: r for r in records}
    ordered_ids = [r.id for r in records]
    min_dist: Dict[str, float] = {rid: float("inf") for rid in ordered_ids}
    min_dist[ref_id] = 0.0

    mash_bin = resolve_executable("mash")
    if mash_bin:
        min_len = min(len(r.seq) for r in records)
        k_use = k if min_len >= k else max(5, min_len // 2)
        with tempfile.TemporaryDirectory() as tmp_dir:
            td = Path(tmp_dir)
            all_fa = td / "all.fasta"
            with open(all_fa, "w", encoding="utf-8") as fh:
                for r in records:
                    fh.write(f">{r.id}\n{r.seq.replace('U', 'T')}\n")
            sketch_prefix = td / "all"
            run_external_command(
                [mash_bin, "sketch", "-i", "-k", str(k_use), "-p", str(max(1, threads)), "-o", str(sketch_prefix), str(all_fa)],
                context="Scale-mode Mash sketch",
            )
            msh_path = td / "all.msh"
            while len(selected) < core_size:
                center_id = selected[-1]
                center_fa = td / "center.fasta"
                center_fa.write_text(f">{center_id}\n{rec_by_id[center_id].seq.replace('U', 'T')}\n", encoding="utf-8")
                proc = run_external_command(
                    [mash_bin, "dist", "-p", str(max(1, threads)), str(center_fa), str(msh_path)],
                    context="Scale-mode Mash distance",
                )
                for line in proc.stdout.splitlines():
                    parts = line.split("\t")
                    if len(parts) >= 3:
                        qid = parts[1].strip()
                        if qid in min_dist:
                            try:
                                d_val = float(parts[2])
                            except ValueError:
                                continue
                            if d_val < min_dist[qid]:
                                min_dist[qid] = d_val
                next_id = max(
                    (rid for rid in ordered_ids if rid not in selected_set),
                    key=lambda rid: min_dist[rid],
                )
                selected.append(next_id)
                selected_set.add(next_id)
                min_dist[next_id] = 0.0
        return selected_set

    min_len = min(len(r.seq) for r in records)
    k_py = 13 if min_len >= 100 else max(5, min_len // 3)
    sub_mask = 7 if (min_len >= 500 and len(records) > 50) else 0
    kmer_sets: Dict[str, Set[int]] = {
        r.id: _extract_canonical_kmer_ints(r.seq, k_py, subsample_mask=sub_mask)
        for r in records
    }

    while len(selected) < core_size:
        center_km = kmer_sets[selected[-1]]
        len_c = len(center_km)
        for rid in ordered_ids:
            if rid in selected_set:
                continue
            km = kmer_sets[rid]
            if not center_km or not km:
                dist = 1.0
            else:
                shared = len(center_km & km)
                union = len_c + len(km) - shared
                dist = 1.0 - (shared / union) if union > 0 else 1.0
            if dist < min_dist[rid]:
                min_dist[rid] = dist

        next_id = max(
            (rid for rid in ordered_ids if rid not in selected_set),
            key=lambda rid: min_dist[rid],
        )
        selected.append(next_id)
        selected_set.add(next_id)
        min_dist[next_id] = 0.0

    return selected_set
