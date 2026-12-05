"""
Block-specific alignment engine for Smart-Align.
Implements parallel codon alignment for CDS blocks (with H4 terminal stop column
enforcement and 4-case frameshift-aware classification/repair) and iterative
nucleotide alignment for non-coding blocks.
"""
from __future__ import annotations

import concurrent.futures
import re
import tempfile
import threading
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from smart_align.codon import (
    align_codons_with_gaps,
    blosum62_score,
    get_genetic_code_table,
    is_stop_codon,
    reverse_complement,
    translate_codon,
    translate_dna,
)
from smart_align.models import (
    AlignedBlock,
    ExternalToolError,
    GenomeBlock,
    resolve_executable,
    run_external_command,
)

_NEG_INF = -10**9
_G_OPEN = -10
_G_EXT = -2
_FS_PENALTY = -20
_FS_N_PENALTY_1 = -1
_FS_N_PENALTY_2 = -1
_FS_MIN_GAIN = 15

_DP_AA_ALPHA = "ARNDCQEGHILKMFPSTWYVX*"
_DP_AA_TO_IDX: Dict[str, int] = {ch: idx for idx, ch in enumerate(_DP_AA_ALPHA)}
_DP_X_IDX = 20
_DP_STOP_IDX = 21
_DP_BLOSUM62_FLAT: Tuple[Tuple[int, ...], ...] = tuple(
    tuple(blosum62_score(a1, a2) for a2 in _DP_AA_ALPHA)
    for a1 in _DP_AA_ALPHA
)


def _merge_time_intervals_sec(intervals: List[Tuple[float, float]]) -> float:
    if not intervals:
        return 0.0
    sorted_iv = sorted(intervals)
    total = 0.0
    cur_s, cur_e = sorted_iv[0]
    for s, e in sorted_iv[1:]:
        if s <= cur_e:
            if e > cur_e:
                cur_e = e
        else:
            total += max(0.0, cur_e - cur_s)
            cur_s, cur_e = s, e
    total += max(0.0, cur_e - cur_s)
    return total


def _parse_fasta_dict(fasta_text: str) -> Dict[str, str]:
    res: Dict[str, List[str]] = {}
    curr_id = ""
    for line in fasta_text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            parts = line[1:].split()
            if not parts:
                raise ValueError("Encountered FASTA header '>' with an empty sequence ID.")
            curr_id = parts[0]
            if curr_id in res:
                raise ValueError(f"Duplicate sequence ID '{curr_id}' in FASTA.")
            res[curr_id] = []
        elif curr_id:
            res[curr_id].append(line.upper())
    return {k: "".join(v) for k, v in res.items()}


def _append_thread_flag(
    cmd: List[str],
    threads: int,
    extra_flags: Optional[List[str]] = None,
) -> None:
    if threads > 1 and not (
        extra_flags and any(f == "--thread" or f.startswith("--thread=") for f in extra_flags)
    ):
        cmd.extend(["--thread", str(threads)])


def _resolve_mafft_flags(
    algorithm: str,
    accuracy: str = "default",
    *,
    n_seqs: int = 0,
    max_seq_len: int = 0,
    is_protein: bool = False,
) -> List[str]:
    if algorithm == "localpair":
        return ["--localpair", "--maxiterate", "1000"]
    if algorithm == "genafpair":
        return ["--genafpair", "--maxiterate", "1000"]
    if accuracy == "fast":
        return ["--retree", "2"]
    if accuracy == "high":
        return ["--localpair", "--maxiterate", "1000"]
    if (
        (n_seqs >= 40 and ((is_protein and max_seq_len > 1000) or (not is_protein and max_seq_len > 3000)))
        or (n_seqs >= 4 and ((is_protein and max_seq_len > 2500) or (not is_protein and max_seq_len > 7500)))
    ):
        return ["--retree", "2", "--maxiterate", "2"]
    return ["--auto"]


def _restore_masked_stars(aligned_seqs: Dict[str, str], orig_seqs: Dict[str, str]) -> Dict[str, str]:
    restored: Dict[str, str] = {}
    for k, aln_s in aligned_seqs.items():
        orig_s = orig_seqs.get(k)
        if orig_s is None or "*" not in orig_s:
            restored[k] = aln_s
            continue
        chars: List[str] = []
        pos = 0
        for ch in aln_s:
            if ch == "-":
                chars.append("-")
            else:
                chars.append(orig_s[pos] if pos < len(orig_s) else ch)
                pos += 1
        restored[k] = "".join(chars)
    return restored


def _run_famsa_protein_msa(
    seqs: Dict[str, str],
    famsa_bin: str,
    threads: int,
    context: str,
) -> Dict[str, str]:
    resolved_famsa = resolve_executable(famsa_bin)
    if not resolved_famsa:
        raise ExternalToolError(
            f"FAMSA binary '{famsa_bin}' not found or not executable.",
            cmd=[famsa_bin],
            is_missing_binary=True,
        )
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".faa") as f_in:
        for k, p in seqs.items():
            f_in.write(f">{k}\n{p.replace('*', 'X')}\n")
        tmp_in = f_in.name
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".aln.faa") as f_out:
        tmp_out = f_out.name

    cmd = [resolved_famsa, "-t", str(max(1, threads)), tmp_in, tmp_out]
    try:
        proc = run_external_command(cmd, context=context)
        out_text = Path(tmp_out).read_text(encoding="utf-8") if Path(tmp_out).is_file() else ""
        if not out_text.strip():
            out_text = proc.stdout
        stderr_t = (proc.stderr or "").strip()
    finally:
        for p_tmp in (tmp_in, tmp_out):
            try:
                Path(p_tmp).unlink()
            except Exception:
                pass

    parsed = _parse_fasta_dict(out_text)
    if not parsed or any(k not in parsed for k in seqs):
        raise ExternalToolError(
            f"{context}: FAMSA produced empty or incomplete protein alignment."
            + (f"\nStderr:\n{stderr_t}" if stderr_t else ""),
            cmd=cmd,
            returncode=0,
            stderr=stderr_t,
        )
    return _restore_masked_stars(parsed, seqs)


def _parse_mafft_map_file(map_text: str) -> Dict[str, List[Tuple[int, Optional[int]]]]:
    result: Dict[str, List[Tuple[int, Optional[int]]]] = {}
    curr_id = ""
    for raw_line in map_text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            curr_id = line[1:].split()[0]
            result.setdefault(curr_id, [])
            continue
        if line.startswith("#") or not curr_id:
            continue
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 3:
            continue
        try:
            orig_pos = int(parts[1])
        except ValueError:
            continue
        ref_col = None if parts[2] == "-" else int(parts[2])
        result[curr_id].append((orig_pos, ref_col))
    return result


def _align_with_core_and_add(
    seqs: Dict[str, str],
    *,
    is_protein: bool,
    core_ids: Optional[Set[str]],
    core_size: int,
    anchor_id: Optional[str],
    mafft_bin: str,
    algorithm: str,
    accuracy: str,
    protein_aligner: str,
    famsa_bin: str,
    extra_flags: Optional[List[str]],
    threads: int,
    context: str,
) -> Dict[str, str]:
    """
    Scale-mode alignment: builds a codon/protein/nucleotide MSA over a diverse core
    subset, then places all remaining sequences via `mafft --add --keeplength --mapout`
    and reconstructs every insertion slot from `.map` so the alignment is 100% lossless.
    """
    eff_core_size = max(1, core_size)
    ordered_keys = list(seqs.keys())
    if core_ids:
        core_keys = [k for k in ordered_keys if k in core_ids]
        if anchor_id and anchor_id in seqs and anchor_id not in core_keys:
            core_keys = [anchor_id] + core_keys
        if 1 <= len(core_keys) < eff_core_size and len(ordered_keys) > len(core_keys):
            core_key_set = set(core_keys)
            for k in ordered_keys:
                if k not in core_key_set:
                    core_keys.append(k)
                    core_key_set.add(k)
                    if len(core_keys) >= eff_core_size:
                        break
    else:
        core_keys = []

    if not core_keys:
        pool = sorted(ordered_keys, key=lambda k: (-len(seqs[k]), ordered_keys.index(k)))
        if anchor_id and anchor_id in seqs:
            core_keys = [anchor_id] + [k for k in pool if k != anchor_id]
        else:
            core_keys = pool

    if len(core_keys) > eff_core_size:
        if anchor_id and anchor_id in core_keys:
            core_keys = [anchor_id] + [k for k in core_keys if k != anchor_id][: eff_core_size - 1]
        else:
            core_keys = core_keys[:eff_core_size]

    core_set = set(core_keys)
    non_core_keys = [k for k in ordered_keys if k not in core_set]
    core_seqs = {k: seqs[k] for k in core_keys}

    # 1. Align core subset
    if len(set(core_seqs.values())) <= 1:
        core_aln = dict(core_seqs)
    elif is_protein and protein_aligner == "famsa":
        core_aln = _run_famsa_protein_msa(core_seqs, famsa_bin, threads, f"{context} (core)")
    else:
        with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fasta") as f_c:
            for k, v in core_seqs.items():
                f_c.write(f">{k}\n{v.replace('*', 'X') if is_protein else v}\n")
            tmp_core_in = f_c.name
        if accuracy == "default" and algorithm == "auto" and len(core_seqs) <= 200:
            core_flags = ["--localpair", "--maxiterate", "1000"]
        else:
            core_flags = _resolve_mafft_flags(
                algorithm,
                accuracy,
                n_seqs=len(core_seqs),
                max_seq_len=max((len(v) for v in core_seqs.values()), default=0),
                is_protein=is_protein,
            )
        cmd_core = [mafft_bin]
        if is_protein:
            cmd_core.append("--amino")
        cmd_core.append("--quiet")
        cmd_core.extend(core_flags)
        _append_thread_flag(cmd_core, threads, extra_flags)
        if extra_flags:
            cmd_core.extend(extra_flags)
        cmd_core.append(tmp_core_in)
        try:
            proc_c = run_external_command(cmd_core, context=f"{context} (core)")
            core_out = proc_c.stdout
            core_err = (proc_c.stderr or "").strip()
        finally:
            try:
                Path(tmp_core_in).unlink()
            except Exception:
                pass
        core_aln = _parse_fasta_dict(core_out)
        if not core_aln:
            raise ExternalToolError(
                f"{context} (core): MAFFT exited 0 but returned empty output."
                + (f"\nStderr:\n{core_err}" if core_err else ""),
                cmd=cmd_core,
                returncode=0,
                stderr=core_err,
            )
        if is_protein:
            core_aln = _restore_masked_stars(core_aln, core_seqs)

    if not non_core_keys:
        return core_aln

    core_len = len(next(iter(core_aln.values())))

    # 2. Place remaining sequences via mafft --add --keeplength --mapout
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".core.fasta") as f_seed:
        for k in core_keys:
            s_val = core_aln[k]
            f_seed.write(f">{k}\n{s_val.replace('*', 'X') if is_protein else s_val}\n")
        if len(core_keys) == 1:
            only_s = core_aln[core_keys[0]]
            f_seed.write(f">__sa_seed_dup__\n{only_s.replace('*', 'X') if is_protein else only_s}\n")
        tmp_seed = f_seed.name

    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".add.fasta") as f_add:
        for k in non_core_keys:
            s_val = seqs[k]
            f_add.write(f">{k}\n{s_val.replace('*', 'X') if is_protein else s_val}\n")
        tmp_add = f_add.name

    map_path = Path(tmp_add + ".map")
    cmd_add = [mafft_bin, "--amino" if is_protein else "--nuc", "--quiet", "--mapout"]
    _append_thread_flag(cmd_add, threads, extra_flags)
    if extra_flags:
        cmd_add.extend(extra_flags)
    cmd_add.extend(["--add", tmp_add, "--keeplength", tmp_seed])

    try:
        proc_add = run_external_command(cmd_add, context=f"{context} (--add)")
        add_err = (proc_add.stderr or "").strip()
        if not map_path.is_file():
            raise ExternalToolError(
                f"{context} (--add): MAFFT --mapout did not create expected map file '{map_path.name}'."
                + (f"\nStderr:\n{add_err}" if add_err else ""),
                cmd=cmd_add,
                returncode=0,
                stderr=add_err,
            )
        parsed_map = _parse_mafft_map_file(map_path.read_text(encoding="utf-8"))
    finally:
        for p_tmp in (tmp_seed, tmp_add, str(map_path)):
            try:
                Path(p_tmp).unlink()
            except Exception:
                pass

    q_ref_chars: Dict[str, Dict[int, str]] = {}
    q_ins_slots: Dict[str, Dict[int, List[str]]] = {}
    for qid in non_core_keys:
        entries = parsed_map.get(qid)
        orig_seq = seqs[qid]
        if entries is None or len(entries) != len(orig_seq):
            raise ExternalToolError(
                f"{context} (--add): .map entry count mismatch for '{qid}' "
                f"(got {len(entries) if entries is not None else 0}, expected {len(orig_seq)}).",
                cmd=cmd_add,
                returncode=0,
            )
        ref_map: Dict[int, str] = {}
        ins_map: Dict[int, List[str]] = defaultdict(list)
        last_rc = 0
        for orig_pos, ref_col in entries:
            ch = orig_seq[orig_pos - 1]
            if ref_col is None:
                ins_map[last_rc].append(ch)
            else:
                if ref_col < 1 or ref_col > core_len:
                    raise ExternalToolError(
                        f"{context} (--add): .map ref_col {ref_col} out of bounds 1..{core_len} for '{qid}'.",
                        cmd=cmd_add,
                        returncode=0,
                    )
                ref_map[ref_col] = ch
                last_rc = ref_col
        q_ref_chars[qid] = ref_map
        q_ins_slots[qid] = ins_map

    max_ins = [
        max((len(q_ins_slots[qid].get(slot, ())) for qid in non_core_keys), default=0)
        for slot in range(core_len + 1)
    ]

    full_aln: Dict[str, str] = {}
    for k in ordered_keys:
        parts: List[str] = []
        ins_map_k = q_ins_slots.get(k)
        ref_map_k = q_ref_chars.get(k)
        core_str_k = core_aln.get(k)

        w0 = max_ins[0]
        if w0 > 0:
            ins0 = "".join(ins_map_k.get(0, ())) if ins_map_k is not None else ""
            parts.append(ins0.ljust(w0, "-"))

        for col in range(1, core_len + 1):
            if core_str_k is not None:
                parts.append(core_str_k[col - 1])
            else:
                parts.append(ref_map_k.get(col, "-") if ref_map_k is not None else "-")
            w = max_ins[col]
            if w > 0:
                ins_c = "".join(ins_map_k.get(col, ())) if ins_map_k is not None else ""
                parts.append(ins_c.ljust(w, "-"))

        reconstructed = "".join(parts)
        if reconstructed.replace("-", "") != seqs[k]:
            raise AssertionError(
                f"{context}: scale-mode lossless reconstruction failed for '{k}' "
                f"(expected len={len(seqs[k])}, got len={len(reconstructed.replace('-', ''))})."
            )
        full_aln[k] = reconstructed

    return full_aln


def _block_overlap_metrics(block: GenomeBlock) -> Dict[str, Any]:
    metrics: Dict[str, Any] = {}
    if block.metadata:
        if "priority_gene" in block.metadata:
            metrics["priority_gene"] = block.metadata["priority_gene"]
        if "overlapping_genes" in block.metadata:
            metrics["overlapping_genes"] = list(block.metadata["overlapping_genes"])
    return metrics


def _score_single_frame(nt_seq: str, target_prot: str, table: int) -> Tuple[int, float, int]:
    """
    Global Needleman-Wunsch alignment of frame-0 translated `nt_seq` against `target_prot`
    (banded when n * m > 50_000). Returns (score, aa_identity, aligned_aa_count).
    """
    sc, aa_ident, n_q, _matches, _q_ins = _score_single_frame_detail(nt_seq, target_prot, table)
    return sc, aa_ident, n_q


def _score_single_frame_detail(
    nt_seq: str, target_prot: str, table: int
) -> Tuple[int, float, int, int, int]:
    """
    Global Needleman-Wunsch alignment of frame-0 translated `nt_seq` against `target_prot`
    (banded when n * m > 50_000). Returns (score, aa_identity, aligned_aa_count, matches, q_ins).
    """
    aa_seq = translate_dna(nt_seq, table=table, allow_partial=False)
    if aa_seq and is_stop_codon(nt_seq[(len(aa_seq) - 1) * 3:len(aa_seq) * 3], table=table, allow_ambiguous=True):
        if len(nt_seq) == len(aa_seq) * 3:
            aa_seq = aa_seq[:-1]
    n = len(aa_seq)
    m = len(target_prot)
    if n == 0 or m == 0:
        return 0, 0.0, 0, 0, 0
    if aa_seq == target_prot:
        sc = sum(blosum62_score(a, a) for a in aa_seq)
        return sc, 1.0, n, n, 0

    gap_p = -6
    if n * m <= 50_000:
        dp = [[0] * (m + 1) for _ in range(n + 1)]
        bt = [[0] * (m + 1) for _ in range(n + 1)]
        for i in range(1, n + 1):
            dp[i][0] = i * gap_p
            bt[i][0] = 1
        for j in range(1, m + 1):
            dp[0][j] = j * gap_p
            bt[0][j] = 2

        for i in range(1, n + 1):
            a1_row = _DP_BLOSUM62_FLAT[_DP_AA_TO_IDX.get(aa_seq[i - 1], _DP_X_IDX)]
            dp_i = dp[i]
            dp_prev = dp[i - 1]
            bt_i = bt[i]
            aa_to_idx = _DP_AA_TO_IDX
            x_idx = _DP_X_IDX
            for j in range(1, m + 1):
                sc_diag = dp_prev[j - 1] + a1_row[aa_to_idx.get(target_prot[j - 1], x_idx)]
                sc_up = dp_prev[j] + gap_p
                sc_left = dp_i[j - 1] + gap_p
                if sc_diag >= sc_up and sc_diag >= sc_left:
                    dp_i[j] = sc_diag
                    bt_i[j] = 0
                elif sc_up >= sc_left:
                    dp_i[j] = sc_up
                    bt_i[j] = 1
                else:
                    dp_i[j] = sc_left
                    bt_i[j] = 2

        i, j = n, m
        matches = 0
        cols = 0
        q_ins = 0
        while i > 0 or j > 0:
            op = bt[i][j]
            if op == 0:
                cols += 1
                if aa_seq[i - 1] == target_prot[j - 1] and aa_seq[i - 1] != "*":
                    matches += 1
                i -= 1
                j -= 1
            elif op == 1:
                cols += 1
                q_ins += 1
                i -= 1
            else:
                cols += 1
                j -= 1
        return dp[n][m], matches / max(1, cols), n, matches, q_ins

    # Banded NW for long sequences (flat 2-row list + bytearray traceback)
    aa_to_idx = _DP_AA_TO_IDX
    x_idx = _DP_X_IDX
    b62_flat = _DP_BLOSUM62_FLAT
    aa_idx_list = [aa_to_idx.get(ch, x_idx) for ch in aa_seq]
    target_idx_list = [aa_to_idx.get(ch, x_idx) for ch in target_prot]

    d_lo: Optional[int] = None
    d_hi: Optional[int] = None
    half_w = max(80, abs(n - m) + 40)
    if n >= 60 and m >= 60:
        t_5mers: Dict[str, int] = {}
        for j_p in range(m - 4):
            km = target_prot[j_p : j_p + 5]
            if "-" not in km and "X" not in km and "*" not in km:
                t_5mers[km] = -1 if km in t_5mers else j_p
        if t_5mers:
            dbkts: Dict[int, int] = {}
            for i_p in range(n - 4):
                j_hit = t_5mers.get(aa_seq[i_p : i_p + 5], -1)
                if j_hit >= 0:
                    bkt = (j_hit - i_p) // 10
                    dbkts[bkt] = dbkts.get(bkt, 0) + 1
            min_cnt = 4 if m >= 100 else 2
            gbkts = [bkt for bkt, cnt in dbkts.items() if cnt >= min_cnt]
            if gbkts:
                d_lo = min(gbkts) * 10
                d_hi = max(gbkts) * 10 + 9
                half_w = min(200, max(60, int(0.03 * max(n, m)) + 30))

    neg_inf = _NEG_INF
    neg_thresh = _NEG_INF // 2
    prev_dp = [neg_inf] * (m + 1)
    cur_dp = [neg_inf] * (m + 1)
    has_diag = (d_lo is not None) and (d_hi is not None)
    d_min_v = d_lo if d_lo is not None else 0
    d_max_v = d_hi if d_hi is not None else 0

    hi_0 = min(m, max(0, d_max_v + half_w) if has_diag else half_w)
    row_los: List[int] = [0] * (n + 1)
    row_his: List[int] = [0] * (n + 1)
    bt_rows: List[bytearray] = [bytearray()] * (n + 1)

    row_los[0] = 0
    row_his[0] = hi_0
    bt_0 = bytearray(hi_0 + 1)
    prev_dp[0] = 0
    for j in range(1, hi_0 + 1):
        prev_dp[j] = j * gap_p
        bt_0[j] = 2
    bt_rows[0] = bt_0
    prev_lo = 0
    prev_hi = hi_0

    for i in range(1, n + 1):
        a1_row = b62_flat[aa_idx_list[i - 1]]
        if has_diag:
            j_lo = i + d_min_v - half_w
            if j_lo < 0:
                j_lo = 0
            elif j_lo > m:
                j_lo = m
            j_hi = m if i == n else (i + d_max_v + half_w)
            if j_hi < 0:
                j_hi = 0
            elif j_hi > m:
                j_hi = m
        else:
            center = int(round(i * m / max(1, n)))
            j_lo = center - half_w
            if j_lo < 0:
                j_lo = 0
            j_hi = center + half_w
            if j_hi > m:
                j_hi = m

        row_los[i] = j_lo
        row_his[i] = j_hi
        bt_i = bytearray(j_hi - j_lo + 1)
        if j_lo == 0:
            v = prev_dp[0] + gap_p
            if v > neg_thresh:
                cur_dp[0] = v
                bt_i[0] = 1
        j_start = 1 if j_lo == 0 else j_lo
        for j in range(j_start, j_hi + 1):
            v1 = prev_dp[j - 1] + a1_row[target_idx_list[j - 1]]
            v2 = prev_dp[j] + gap_p
            v3 = cur_dp[j - 1] + gap_p
            if v1 >= v2 and v1 >= v3:
                best = v1
                op = 0
            elif v2 >= v3:
                best = v2
                op = 1
            else:
                best = v3
                op = 2
            if best > neg_thresh:
                cur_dp[j] = best
                bt_i[j - j_lo] = op
        bt_rows[i] = bt_i
        if i < n:
            prev_dp[prev_lo : prev_hi + 1] = [neg_inf] * (prev_hi - prev_lo + 1)
            prev_dp, cur_dp = cur_dp, prev_dp
            prev_lo = j_lo
            prev_hi = j_hi

    best_score = cur_dp[m] if (row_los[n] <= m <= row_his[n] and cur_dp[m] > neg_thresh) else neg_inf
    i, j = n, m
    matches = 0
    cols = 0
    q_ins = 0
    while i > 0 or j > 0:
        lo_r, hi_r = row_los[i], row_his[i]
        if not (lo_r <= j <= hi_r):
            break
        op = bt_rows[i][j - lo_r]
        if op == 0 and i > 0 and j > 0:
            cols += 1
            if aa_seq[i - 1] == target_prot[j - 1] and aa_seq[i - 1] != "*":
                matches += 1
            i -= 1
            j -= 1
        elif op == 1 and i > 0:
            cols += 1
            q_ins += 1
            i -= 1
        elif op == 2 and j > 0:
            cols += 1
            j -= 1
        else:
            break
    return best_score, matches / max(1, cols), n, matches, q_ins


def _score_short_fragment_local(
    nt_seq: str,
    target_prot: str,
    table: int = 1,
) -> Tuple[int, float, int, int, int]:
    """
    Semi-global (glocal) Needleman-Wunsch alignment fitting `nt_seq`'s frame-0
    translation end-to-end against the best local substring of `target_prot`
    (zero flanking gap penalty on `target_prot`).
    Returns (best_score, frag_identity, aligned_aa_count, matches, indels).
    """
    aa_seq = translate_dna(nt_seq, table=table, allow_partial=False)
    if aa_seq and is_stop_codon(nt_seq[(len(aa_seq) - 1) * 3:len(aa_seq) * 3], table=table, allow_ambiguous=True):
        if len(nt_seq) == len(aa_seq) * 3:
            aa_seq = aa_seq[:-1]
    n = len(aa_seq)
    m = len(target_prot)
    if n == 0 or m == 0:
        return 0, 0.0, 0, 0, 0

    gap_p = -6
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    bt = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i * gap_p
        bt[i][0] = 1
    for i in range(1, n + 1):
        a1 = aa_seq[i - 1]
        dp_i = dp[i]
        dp_prev = dp[i - 1]
        bt_i = bt[i]
        for j in range(1, m + 1):
            sc_diag = dp_prev[j - 1] + blosum62_score(a1, target_prot[j - 1])
            sc_up = dp_prev[j] + gap_p
            sc_left = dp_i[j - 1] + gap_p
            if sc_diag >= sc_up and sc_diag >= sc_left:
                dp_i[j] = sc_diag
                bt_i[j] = 0
            elif sc_up >= sc_left:
                dp_i[j] = sc_up
                bt_i[j] = 1
            else:
                dp_i[j] = sc_left
                bt_i[j] = 2

    best_j = max(range(m + 1), key=lambda jj: dp[n][jj])
    best_sc = dp[n][best_j]
    i, j = n, best_j
    matches = 0
    cols = 0
    indels = 0
    while i > 0:
        op = bt[i][j]
        if op == 0 and j > 0:
            cols += 1
            if aa_seq[i - 1] == target_prot[j - 1] and aa_seq[i - 1] != "*":
                matches += 1
            i -= 1
            j -= 1
        elif op == 1 or j == 0:
            cols += 1
            indels += 1
            i -= 1
        else:
            cols += 1
            indels += 1
            j -= 1
    return best_sc, matches / max(1, cols), n, matches, indels


_TERM_STOP_SCORES: Tuple[int, ...] = tuple(6 if aa == "*" else -8 for aa in _DP_AA_ALPHA)
_ALL_GAP_SCORES: Tuple[int, ...] = tuple(-8 if aa == "*" else -1 for aa in _DP_AA_ALPHA)


def _build_profile_score_table_idx(
    prot_aln_seqs: List[str],
    has_stop_col: bool,
) -> Tuple[List[Tuple[int, ...]], List[Set[str]]]:
    """
    Precomputes per-column BLOSUM62 score lookup tuples (indexed by _DP_AA_TO_IDX)
    and non-gap residue sets.
    """
    if not prot_aln_seqs:
        return [], []
    m_cols = len(prot_aln_seqs[0])
    n_seqs = len(prot_aln_seqs)
    col_scores_idx: List[Tuple[int, ...]] = []
    col_aas_list: List[Set[str]] = []
    aa_to_idx = _DP_AA_TO_IDX
    x_idx = _DP_X_IDX
    b62_flat = _DP_BLOSUM62_FLAT
    term_scores = _TERM_STOP_SCORES
    gap_scores = _ALL_GAP_SCORES
    n_alpha = len(_DP_AA_ALPHA)

    if n_seqs == 1:
        seq0 = prot_aln_seqs[0]
        last_j = m_cols - 1
        for j, ch in enumerate(seq0):
            if has_stop_col and j == last_j:
                col_aas_list.append(set() if ch in ("-", "X", "*") else {ch})
                col_scores_idx.append(term_scores)
            elif ch in ("-", "X", "*"):
                col_aas_list.append(set())
                col_scores_idx.append(gap_scores)
            else:
                col_aas_list.append({ch})
                col_scores_idx.append(b62_flat[aa_to_idx.get(ch, x_idx)])
        return col_scores_idx, col_aas_list

    for j in range(m_cols):
        aas = [s[j] for s in prot_aln_seqs if s[j] not in ("-", "X", "*")]
        col_aas_list.append(set(aas))
        is_term_stop_col = has_stop_col and (j == m_cols - 1)
        if is_term_stop_col:
            col_scores_idx.append(term_scores)
        elif not aas:
            col_scores_idx.append(gap_scores)
        else:
            n_aas = len(aas)
            aa_indices = [aa_to_idx.get(ref_aa, x_idx) for ref_aa in aas]
            row = []
            for a_idx in range(n_alpha):
                if a_idx == _DP_STOP_IDX:
                    row.append(-8)
                elif a_idx == x_idx:
                    row.append(-1)
                else:
                    b_row = b62_flat[a_idx]
                    row.append(round(sum(b_row[r_idx] for r_idx in aa_indices) / n_aas))
            col_scores_idx.append(tuple(row))

    return col_scores_idx, col_aas_list


def _build_profile_score_table(
    prot_aln_seqs: List[str],
    has_stop_col: bool,
) -> Tuple[List[Dict[str, int]], List[Set[str]]]:
    """
    Precomputes per-column BLOSUM62 score lookup dicts and non-gap residue sets.
    """
    col_scores_idx, col_aas_list = _build_profile_score_table_idx(
        prot_aln_seqs, has_stop_col=has_stop_col
    )
    col_scores: List[Dict[str, int]] = [
        {aa: row[idx] for idx, aa in enumerate(_DP_AA_ALPHA)}
        for row in col_scores_idx
    ]
    return col_scores, col_aas_list


def _solve_3frame_dp_pass(
    L: int,
    M: int,
    codons3_idx: List[int],
    is_n1: List[bool],
    is_nn2: List[bool],
    col_scores_idx: List[Tuple[int, ...]],
    half_w: int,
    use_full: bool,
    d_min: Optional[int] = None,
    d_max: Optional[int] = None,
) -> Tuple[int, List[bytearray], List[int], List[int]]:
    neg_inf = _NEG_INF
    neg_thresh = _NEG_INF // 2
    g_open = _G_OPEN
    g_ext = _G_EXT
    fs_p = _FS_PENALTY
    fs_p_m1 = _FS_PENALTY - 1
    fs_n1 = _FS_N_PENALTY_1
    fs_n2 = _FS_N_PENALTY_2
    has_diag_bounds = (not use_full) and (d_min is not None) and (d_max is not None)
    d_lo = d_min if d_min is not None else 0
    d_hi = d_max if d_max is not None else 0

    row_len = L + 4
    dp_prev = [neg_inf] * row_len
    dp_curr = [neg_inf] * row_len
    bt_prev = bytearray(row_len)
    bt_curr = bytearray(row_len)

    bt_cols: List[bytearray] = [bytearray()] * (M + 1)
    col_los: List[int] = [0] * (M + 1)
    col_his: List[int] = [0] * (M + 1)

    # j == 0
    lo_0 = 0
    if use_full:
        hi_0 = L
    elif has_diag_bounds:
        hi_0 = min(L, max(0, d_hi + half_w))
    else:
        hi_0 = min(L, half_w)
    col_los[0] = lo_0
    col_his[0] = hi_0
    bt_0 = bytearray(hi_0 - lo_0 + 1)
    dp_curr[3] = 0
    for i in range(1, hi_0 + 1):
        p = i + 3
        best = neg_thresh
        op = 0
        cand = dp_curr[p - 3] + g_open
        if cand > best:
            best = cand
            op = 3
        cand = dp_curr[p - 1] + (fs_n1 if is_n1[i] else fs_p)
        if cand > best:
            best = cand
            op = 6
        cand = dp_curr[p - 2] + (fs_n2 if is_nn2[i] else fs_p_m1)
        if cand > best:
            best = cand
            op = 7
        if op:
            dp_curr[p] = best
            bt_curr[p] = op
            bt_0[i] = op
    bt_cols[0] = bt_0
    dp_prev, dp_curr = dp_curr, dp_prev
    bt_prev, bt_curr = bt_curr, bt_prev
    prev_lo = lo_0
    prev_hi = hi_0

    for j in range(1, M + 1):
        if use_full:
            lo_i = 0
            hi_i = L
        elif has_diag_bounds:
            lo_i = 3 * j + d_lo - half_w
            if lo_i < 0:
                lo_i = 0
            elif lo_i > L:
                lo_i = L
            hi_i = L if j == M else (3 * j + d_hi + half_w)
            if hi_i < 0:
                hi_i = 0
            elif hi_i > L:
                hi_i = L
        else:
            center = int(round(j * L / M))
            lo_i = center - half_w
            if lo_i < 0:
                lo_i = 0
            hi_i = center + half_w
            if hi_i > L:
                hi_i = L
        col_los[j] = lo_i
        col_his[j] = hi_i
        bt_j = bytearray(hi_i - lo_i + 1)
        sc_row = col_scores_idx[j - 1]

        for i in range(lo_i, hi_i + 1):
            p = i + 3
            best = neg_thresh
            op = 0

            # 1. Codon match/sub (i-3, j-1)
            cand = dp_prev[p - 3] + sc_row[codons3_idx[i]]
            if cand > best:
                best = cand
                op = 1

            # 2. Codon deletion (i, j-1)
            cand = dp_prev[p] + (g_ext if bt_prev[p] == 2 else g_open)
            if cand > best:
                best = cand
                op = 2

            # 3. Codon insertion (i-3, j)
            cand = dp_curr[p - 3] + (g_ext if bt_curr[p - 3] == 3 else g_open)
            if cand > best:
                best = cand
                op = 3

            # 4. 1-nt FS deletion (2 nt consumed, 1 gap in codon col j-1)
            cand = dp_prev[p - 2] + (fs_n2 if is_nn2[i] else fs_p)
            if cand > best:
                best = cand
                op = 4

            # 5. 2-nt FS deletion (1 nt consumed, 2 gaps in codon col j-1)
            cand = dp_prev[p - 1] + (fs_n1 if is_n1[i] else fs_p_m1)
            if cand > best:
                best = cand
                op = 5

            # 6. 1-nt FS insertion (1 nt consumed, '---' in cohort)
            cand = dp_curr[p - 1] + (fs_n1 if is_n1[i] else fs_p)
            if cand > best:
                best = cand
                op = 6

            # 7. 2-nt FS insertion (2 nt consumed, '---' in cohort)
            cand = dp_curr[p - 2] + (fs_n2 if is_nn2[i] else fs_p_m1)
            if cand > best:
                best = cand
                op = 7

            if op:
                dp_curr[p] = best
                bt_curr[p] = op
                bt_j[i - lo_i] = op

        bt_cols[j] = bt_j
        if j < M:
            clr_len = prev_hi - prev_lo + 1
            dp_prev[prev_lo + 3 : prev_hi + 4] = [neg_inf] * clr_len
            bt_prev[prev_lo + 3 : prev_hi + 4] = bytearray(clr_len)
            dp_prev, dp_curr = dp_curr, dp_prev
            bt_prev, bt_curr = bt_curr, bt_prev
            prev_lo = lo_i
            prev_hi = hi_i

    total_score = dp_curr[L + 3] if (col_los[M] <= L <= col_his[M] and dp_curr[L + 3] > neg_thresh) else neg_inf
    return total_score, bt_cols, col_los, col_his


def _run_3frame_dp(
    nt_seq: str,
    prot_aln_seqs: List[str],
    table: int,
    has_stop_col: bool = False,
) -> Dict[str, Any]:
    """
    Banded (or exact for L*M <= 400_000) 3-frame codon-to-protein-profile DP.
    Uses flat integer/tuple BLOSUM62 lookups and 2-row list + bytearray traceback
    with automatic widened/unbanded fallback if the optimal path approaches a band edge.
    Returns classification metrics plus MACSE-style 3-char codon tokens aligned to
    the profile columns and per-slot insertions.
    """
    L = len(nt_seq)
    M = len(prot_aln_seqs[0]) if prot_aln_seqs else 0
    if L == 0 or M == 0:
        return {
            "score": _NEG_INF,
            "single_score": _NEG_INF,
            "fs_count": 0,
            "aa_identity": 0.0,
            "coverage": 0.0,
            "internal_stops": 0,
            "aligned_codons": 0,
            "col_tokens": ["---"] * M,
            "insertions": [[] for _ in range(M + 1)],
        }

    col_scores_idx, col_aas_list = _build_profile_score_table_idx(
        prot_aln_seqs, has_stop_col=has_stop_col
    )

    nt_u = nt_seq.upper().replace("U", "T")
    code_map = get_genetic_code_table(table)
    aa_to_idx = _DP_AA_TO_IDX
    x_idx = _DP_X_IDX

    codons3: List[str] = ["X"] * (L + 1)
    codons3_idx: List[int] = [x_idx] * (L + 1)
    for i in range(3, L + 1):
        cod = nt_u[i - 3 : i]
        aa = code_map.get(cod)
        if aa is None:
            aa = translate_codon(cod, table=table)
        codons3[i] = aa
        codons3_idx[i] = aa_to_idx.get(aa, x_idx)

    use_full = (L * M) <= 400_000
    half_w = max(80, abs(L - 3 * M) + int(0.05 * max(L, 3 * M)) + 30)
    d_min: Optional[int] = None
    d_max: Optional[int] = None

    if not use_full and M >= 20 and L >= 60:
        # O(L + M) unique 3-frame AA 5-mer diagonal check along i - 3*j:
        # Tracks actual coding diagonal offsets (works for partial/prefix CDSs like
        # ORF1a vs ORF1ab) and automatically widens when off-diagonal indels exist.
        p0 = prot_aln_seqs[0]
        p0_5mers: Dict[str, int] = {}
        for j_p in range(M - 4):
            km = p0[j_p : j_p + 5]
            if "-" not in km and "X" not in km and "*" not in km:
                p0_5mers[km] = -1 if km in p0_5mers else j_p
        if p0_5mers:
            diag_buckets: Dict[int, int] = {}
            for fr in (0, 1, 2):
                fr_aas = "".join(codons3[3 + fr : L + 1 : 3])
                n_fr = len(fr_aas)
                for idx_a in range(n_fr - 4):
                    j_hit = p0_5mers.get(fr_aas[idx_a : idx_a + 5], -1)
                    if j_hit >= 0:
                        bkt = ((fr + idx_a * 3) - 3 * j_hit) // 30
                        diag_buckets[bkt] = diag_buckets.get(bkt, 0) + 1
            min_cnt = 4 if M >= 100 else 2
            good_bkts = [bkt for bkt, cnt in diag_buckets.items() if cnt >= min_cnt]
            if good_bkts:
                d_min = min(good_bkts) * 30
                d_max = max(good_bkts) * 30 + 29
                half_w = min(350, max(80, int(0.03 * max(L, 3 * M)) + 40))
                if (d_max - d_min) + 2 * half_w >= L:
                    use_full = True

    is_n1 = [False] + [ch == "N" for ch in nt_seq]
    is_nn2 = [False, False] + [is_n1[k - 1] and is_n1[k] for k in range(2, L + 1)]

    eff_half_w = half_w
    eff_use_full = use_full
    eff_d_min = d_min
    eff_d_max = d_max

    total_score, bt_cols, col_los, col_his = _solve_3frame_dp_pass(
        L, M, codons3_idx, is_n1, is_nn2, col_scores_idx, half_w, use_full, d_min=d_min, d_max=d_max
    )

    def _trace_hits_band_edge(
        _bt_cols: List[bytearray],
        _col_los: List[int],
        _col_his: List[int],
    ) -> bool:
        ti, tj = L, M
        while ti > 0 or tj > 0:
            lo_t, hi_t = _col_los[tj], _col_his[tj]
            if not (lo_t <= ti <= hi_t):
                return True
            if ti > 0 and tj > 0:
                lo_cut = (0 < lo_t < L) and (ti < L - 3) and (ti <= lo_t + 4)
                if lo_cut and d_min is not None and hi_t == L and (3 * tj + d_min > L):
                    lo_cut = False
                hi_cut = (0 < hi_t < L) and (ti > 3) and (ti >= hi_t - 4)
                if hi_cut and d_max is not None and lo_t == 0 and (3 * tj + d_max < 0):
                    hi_cut = False
                if lo_cut or hi_cut:
                    return True
            op = _bt_cols[tj][ti - lo_t]
            if op == 1:
                ti -= 3
                tj -= 1
            elif op == 2:
                tj -= 1
            elif op == 3:
                ti -= 3
            elif op == 4:
                ti -= 2
                tj -= 1
            elif op == 5:
                ti -= 1
                tj -= 1
            elif op == 6:
                ti -= 1
            elif op == 7:
                ti -= 2
            else:
                return True
        return False

    if not use_full and (total_score <= _NEG_INF // 2 or _trace_hits_band_edge(bt_cols, col_los, col_his)):
        wide_hw = max(half_w * 3, int(0.20 * max(L, 3 * M)) + 120)
        wide_full = (L * M) <= 2_500_000 or (
            wide_hw >= L if d_min is None else ((d_max - d_min) + 2 * wide_hw >= L)
        )
        eff_half_w = wide_hw
        eff_use_full = wide_full
        total_score, bt_cols, col_los, col_his = _solve_3frame_dp_pass(
            L, M, codons3_idx, is_n1, is_nn2, col_scores_idx, wide_hw, wide_full, d_min=d_min, d_max=d_max
        )
        if not wide_full and (total_score <= _NEG_INF // 2 or _trace_hits_band_edge(bt_cols, col_los, col_his)):
            eff_half_w = L + 1
            eff_use_full = True
            eff_d_min = None
            eff_d_max = None
            total_score, bt_cols, col_los, col_his = _solve_3frame_dp_pass(
                L, M, codons3_idx, is_n1, is_nn2, col_scores_idx, L + 1, True
            )

    # Single-frame baseline score (no frameshift jumps) for FS_MIN_GAIN comparison,
    # computed once using the settled band/full mode after any fallback.
    n_sf = L // 3
    if n_sf > 0:
        g_ext = _G_EXT
        neg_inf = _NEG_INF
        sf_aa_idx = [0] + [codons3_idx[i_sf * 3] for i_sf in range(1, n_sf + 1)]
        if eff_d_min is not None and eff_d_max is not None and not eff_use_full:
            d_sf_lo = (eff_d_min // 3) - 2
            d_sf_hi = (eff_d_max // 3) + 2
            sf_hw = (eff_half_w // 3) + 40
            sf_prev = [neg_inf] * (n_sf + 1)
            sf_curr = [neg_inf] * (n_sf + 1)
            hi_0 = min(n_sf, max(0, d_sf_hi + sf_hw))
            sf_prev[0] = 0
            for i_sf in range(1, hi_0 + 1):
                sf_prev[i_sf] = i_sf * g_ext
            prev_lo_sf = 0
            prev_hi_sf = hi_0
            for j in range(1, M + 1):
                sc_row = col_scores_idx[j - 1]
                lo_sf = j + d_sf_lo - sf_hw
                if lo_sf < 0:
                    lo_sf = 0
                elif lo_sf > n_sf:
                    lo_sf = n_sf
                hi_sf = n_sf if j == M else (j + d_sf_hi + sf_hw)
                if hi_sf < 0:
                    hi_sf = 0
                elif hi_sf > n_sf:
                    hi_sf = n_sf
                if lo_sf == 0:
                    sf_curr[0] = sf_prev[0] + g_ext
                i_start_sf = 1 if lo_sf == 0 else lo_sf
                for i_sf in range(i_start_sf, hi_sf + 1):
                    v1 = sf_prev[i_sf - 1] + sc_row[sf_aa_idx[i_sf]]
                    v2 = sf_prev[i_sf] + g_ext
                    v3 = sf_curr[i_sf - 1] + g_ext
                    sf_curr[i_sf] = v1 if (v1 >= v2 and v1 >= v3) else (v2 if v2 >= v3 else v3)
                if j < M:
                    sf_prev[prev_lo_sf : prev_hi_sf + 1] = [neg_inf] * (prev_hi_sf - prev_lo_sf + 1)
                    sf_prev, sf_curr = sf_curr, sf_prev
                    prev_lo_sf = lo_sf
                    prev_hi_sf = hi_sf
            single_score = sf_curr[n_sf]
        else:
            if eff_use_full:
                sf_half_w = max(n_sf, M) + 5
            else:
                sf_half_w = max(80, abs(n_sf - M) + 40, (eff_half_w // 3) + 40)
            prev_row = [neg_inf] * (M + 1)
            curr_row = [neg_inf] * (M + 1)
            prev_row[0] = 0
            hi_0 = min(M, sf_half_w)
            for j in range(1, hi_0 + 1):
                prev_row[j] = j * g_ext
            prev_lo_sf = 0
            prev_hi_sf = hi_0
            for i_sf in range(1, n_sf + 1):
                aa_idx = sf_aa_idx[i_sf]
                c_center = int(round(i_sf * M / n_sf))
                j_lo = max(0, c_center - sf_half_w)
                j_hi = min(M, c_center + sf_half_w)
                if j_lo == 0:
                    curr_row[0] = prev_row[0] + g_ext
                for j in range(max(1, j_lo), j_hi + 1):
                    sc = col_scores_idx[j - 1][aa_idx]
                    v1 = prev_row[j - 1] + sc
                    v2 = prev_row[j] + g_ext
                    v3 = curr_row[j - 1] + g_ext
                    curr_row[j] = v1 if (v1 >= v2 and v1 >= v3) else (v2 if v2 >= v3 else v3)
                if i_sf < n_sf:
                    prev_row[prev_lo_sf : prev_hi_sf + 1] = [neg_inf] * (prev_hi_sf - prev_lo_sf + 1)
                    prev_row, curr_row = curr_row, prev_row
                    prev_lo_sf = j_lo
                    prev_hi_sf = j_hi
            single_score = curr_row[M]
    else:
        single_score = _NEG_INF

    if total_score <= _NEG_INF // 2:
        return {
            "score": _NEG_INF,
            "single_score": single_score,
            "fs_count": 0,
            "aa_identity": 0.0,
            "coverage": 0.0,
            "internal_stops": 0,
            "aligned_codons": 0,
            "col_tokens": ["---"] * M,
            "insertions": [[] for _ in range(M + 1)],
        }

    # Backtrack from (L, M) to (0, 0)
    col_tokens = ["---"] * M
    insertions: List[List[str]] = [[] for _ in range(M + 1)]
    fs_count = 0
    aa_matches = 0
    aligned_codons = 0
    internal_stops = 0
    covered_cols = 0

    i, j = L, M
    while i > 0 or j > 0:
        lo_t, hi_t = col_los[j], col_his[j]
        op = bt_cols[j][i - lo_t] if (lo_t <= i <= hi_t) else 0
        if op == 1:  # CODON_MATCH
            tok = nt_seq[i - 3:i]
            col_tokens[j - 1] = tok
            aa = codons3[i]
            aligned_codons += 1
            covered_cols += 1
            is_last_stop = has_stop_col and (j == M)
            if aa == "*" and not is_last_stop:
                internal_stops += 1
            if aa != "*" and aa in col_aas_list[j - 1]:
                aa_matches += 1
            i -= 3
            j -= 1
        elif op == 2:  # CODON_DEL
            col_tokens[j - 1] = "---"
            j -= 1
        elif op == 3:  # CODON_INS
            tok = nt_seq[i - 3:i]
            insertions[j].append(tok)
            aa = codons3[i]
            aligned_codons += 1
            if aa == "*":
                internal_stops += 1
            i -= 3
        elif op == 4:  # FS_DEL_1 (2 nt)
            col_tokens[j - 1] = nt_seq[i - 2:i] + "-"
            fs_count += 1
            covered_cols += 1
            i -= 2
            j -= 1
        elif op == 5:  # FS_DEL_2 (1 nt)
            col_tokens[j - 1] = nt_seq[i - 1:i] + "--"
            fs_count += 1
            covered_cols += 1
            i -= 1
            j -= 1
        elif op == 6:  # FS_INS_1 (1 nt)
            insertions[j].append(nt_seq[i - 1:i] + "--")
            fs_count += 1
            i -= 1
        elif op == 7:  # FS_INS_2 (2 nt)
            insertions[j].append(nt_seq[i - 2:i] + "-")
            fs_count += 1
            i -= 2
        else:
            break

    for slot in range(M + 1):
        if len(insertions[slot]) > 1:
            insertions[slot].reverse()

    # If terminal stop was aligned at end without has_stop_col, exclude last stop from internal_stops
    if not has_stop_col and col_tokens and "-" not in col_tokens[-1]:
        if is_stop_codon(col_tokens[-1], table=table, allow_ambiguous=True) and internal_stops > 0:
            internal_stops -= 1

    eff_m = M - 1 if (has_stop_col and M > 1) else M
    aa_identity = aa_matches / max(1, max(aligned_codons, eff_m if aligned_codons > 0 else 1))
    # Use aligned codon identity for sensitivity on partial fragments too
    aa_identity_local = aa_matches / max(1, aligned_codons)
    coverage = covered_cols / max(1, M)

    return {
        "score": total_score,
        "single_score": single_score,
        "fs_count": fs_count,
        "aa_identity": max(aa_identity, aa_identity_local) if coverage >= 0.4 else aa_identity_local * min(1.0, coverage / 0.25),
        "aa_identity_raw": aa_identity_local,
        "coverage": coverage,
        "internal_stops": internal_stops,
        "aligned_codons": aligned_codons,
        "col_tokens": col_tokens,
        "insertions": insertions,
    }


def _count_frameshift_runs_macse(seq: str) -> int:
    runs = 0
    in_bang = False
    for ch in seq:
        if ch == "!":
            if not in_bang:
                runs += 1
                in_bang = True
        else:
            in_bang = False
    if runs > 0:
        return runs
    # Fallback: count non-triplet gap runs
    i = 0
    n = len(seq)
    while i < n:
        if seq[i] == "-":
            j = i
            while j < n and seq[j] == "-":
                j += 1
            if (j - i) % 3 != 0:
                runs += 1
            i = j
        else:
            i += 1
    return runs


def align_nucleotide_block(
    block: GenomeBlock,
    mafft_bin: str = "mafft",
    algorithm: str = "auto",  # "auto", "genafpair", "localpair"
    extra_flags: Optional[List[str]] = None,
    threads: int = 1,
    accuracy: str = "default",
    scale_mode: bool = False,
    core_size: int = 100,
    core_ids: Optional[Set[str]] = None,
) -> AlignedBlock:
    """
    Aligns a non-coding nucleotide block (e.g. UTR, intergenic, or overlap) using MAFFT.
    """
    seqs = block.sequences
    active_seqs = {k: v for k, v in seqs.items() if v}

    if not active_seqs:
        aligned = {k: "" for k in seqs}
        return AlignedBlock(
            name=block.name,
            block_type=block.block_type,
            aligned_seqs=aligned,
            aligned_length=0,
            metrics=_block_overlap_metrics(block),
            ref_start=block.ref_start,
            ref_end=block.ref_end,
            strand=block.strand,
            reading_frame=block.reading_frame,
        )

    unique_seqs = set(active_seqs.values())
    if len(unique_seqs) == 1:
        single_val = next(iter(unique_seqs))
        aln_len = len(single_val)
        aligned = {k: (active_seqs[k] if k in active_seqs else "-" * aln_len) for k in seqs}
        return AlignedBlock(
            name=block.name,
            block_type=block.block_type,
            aligned_seqs=aligned,
            aligned_length=aln_len,
            metrics=_block_overlap_metrics(block),
            ref_start=block.ref_start,
            ref_end=block.ref_end,
            strand=block.strand,
            reading_frame=block.reading_frame,
        )

    if len(active_seqs) == 1:
        act_id, act_seq = next(iter(active_seqs.items()))
        aln_len = len(act_seq)
        aligned = {k: (act_seq if k == act_id else "-" * aln_len) for k in seqs}
        return AlignedBlock(
            name=block.name,
            block_type=block.block_type,
            aligned_seqs=aligned,
            aligned_length=aln_len,
            metrics=_block_overlap_metrics(block),
            ref_start=block.ref_start,
            ref_end=block.ref_end,
            strand=block.strand,
            reading_frame=block.reading_frame,
        )

    if scale_mode and len(active_seqs) > max(1, core_size):
        aligned_dict = _align_with_core_and_add(
            active_seqs,
            is_protein=False,
            core_ids=core_ids,
            core_size=core_size,
            anchor_id=None,
            mafft_bin=mafft_bin,
            algorithm=algorithm,
            accuracy=accuracy,
            protein_aligner="mafft",
            famsa_bin="famsa",
            extra_flags=extra_flags,
            threads=threads,
            context=f"Nucleotide alignment ({block.name})",
        )
    else:
        with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fasta") as f:
            for k, v in active_seqs.items():
                f.write(f">{k}\n{v}\n")
            tmp_in = f.name

        cmd = [mafft_bin, "--quiet"]
        cmd.extend(
            _resolve_mafft_flags(
                algorithm,
                accuracy,
                n_seqs=len(active_seqs),
                max_seq_len=max((len(v) for v in active_seqs.values()), default=0),
                is_protein=False,
            )
        )

        _append_thread_flag(cmd, threads, extra_flags)
        if extra_flags:
            cmd.extend(extra_flags)
        cmd.append(tmp_in)

        try:
            proc = run_external_command(cmd, context=f"Nucleotide alignment ({block.name})")
            out_aln = proc.stdout
            stderr_text = (proc.stderr or "").strip()
        finally:
            try:
                Path(tmp_in).unlink()
            except Exception:
                pass

        aligned_dict = _parse_fasta_dict(out_aln)
        if not aligned_dict:
            raise ExternalToolError(
                f"Nucleotide alignment ({block.name}): MAFFT exited 0 but returned empty alignment output."
                + (f"\nStderr:\n{stderr_text}" if stderr_text else ""),
                cmd=cmd,
                returncode=0,
                stderr=stderr_text,
            )
    aln_len = len(next(iter(aligned_dict.values())))

    full_aligned: Dict[str, str] = {}
    for k in seqs:
        if k in aligned_dict:
            full_aligned[k] = aligned_dict[k]
        else:
            full_aligned[k] = "-" * aln_len

    return AlignedBlock(
        name=block.name,
        block_type=block.block_type,
        aligned_seqs=full_aligned,
        aligned_length=aln_len,
        metrics=_block_overlap_metrics(block),
        ref_start=block.ref_start,
        ref_end=block.ref_end,
        strand=block.strand,
        reading_frame=block.reading_frame,
    )


def _init_qc_entry(raw_seq: str, binfo: Dict[str, Any], chosen_frame: int) -> Dict[str, Any]:
    nt_len = len(raw_seq)
    pct_n = (100.0 * raw_seq.count("N") / nt_len) if nt_len > 0 else 0.0
    tier = binfo.get("tier", "LIFTOVER")
    if binfo.get("boundary_refined") and "+REFINED_STOP" not in tier:
        tier = f"{tier}+REFINED_STOP"
    resolved_span = binfo.get("resolved_span")
    seq_start = resolved_span[0] if resolved_span else 0
    seq_end = resolved_span[1] if resolved_span else nt_len
    return {
        "classification": "INTACT" if nt_len > 0 else "ABSENT",
        "internal_stops": 0,
        "frameshifts": 0,
        "overrun_nt": 0,
        "has_terminal_stop": False,
        "pct_n": round(pct_n, 2),
        "aa_identity": 100.0 if nt_len > 0 else 0.0,
        "chosen_frame": chosen_frame,
        "boundary_source": tier,
        "seq_start": seq_start,
        "seq_end": seq_end,
        "seq_nt_len": nt_len,
        "liftover_identity": binfo.get("liftover_identity"),
        "boundary_delta_5p": binfo.get("delta_5p"),
        "boundary_delta_3p": binfo.get("delta_3p"),
        "liftover_delta_5p": binfo.get("liftover_delta_5p", 0),
        "liftover_delta_3p": binfo.get("liftover_delta_3p", 0),
        "non_collinear": bool(binfo.get("non_collinear", False)),
        "non_collinear_reason": str(binfo.get("non_collinear_reason") or ""),
    }


def _block_gene_name(block: GenomeBlock) -> str:
    meta = block.metadata or {}
    return str(meta.get("priority_gene") or meta.get("gene") or block.name)


def align_codon_block(
    block: GenomeBlock,
    mafft_bin: str = "mafft",
    genetic_code: int = 1,
    algorithm: str = "auto",
    extra_flags: Optional[List[str]] = None,
    threads: int = 1,
    frameshift_backend: str = "builtin",
    macse_bin: str = "macse",
    accuracy: str = "default",
    protein_aligner: str = "mafft",
    famsa_bin: str = "famsa",
    scale_mode: bool = False,
    core_size: int = 100,
    core_ids: Optional[Set[str]] = None,
    _timing_acc: Optional[Dict[str, Any]] = None,
) -> AlignedBlock:
    """
    Aligns a coding block (CDS or CDS_OVERLAP) with:
    - H4: Forced terminal stop column enforcement (`stop_cols`)
    - H1/R4: Explicit 4-case classification (BOUNDARY_TRIMMED, PREMATURE_STOP,
      FRAMESHIFT_REPAIRED via builtin 3-frame BLOSUM62 DP or MACSE v2, and
      ABSENT / DEGRADED routed cleanly without wrong-frame codon corruption).
    """
    if frameshift_backend not in ("builtin", "macse"):
        raise ValueError(f"Invalid frameshift_backend '{frameshift_backend}'. Must be 'builtin' or 'macse'.")

    seqs = block.sequences
    raw_active_seqs = {k: v for k, v in seqs.items() if v}
    is_minus = block.strand == -1
    active_seqs = (
        {k: reverse_complement(v) for k, v in raw_active_seqs.items()}
        if is_minus
        else dict(raw_active_seqs)
    )
    boundary_info_map: Dict[str, Dict[str, Any]] = (block.metadata or {}).get("boundary_info", {})

    qc_per_seq: Dict[str, Dict[str, Any]] = {}
    for k in seqs:
        binfo = boundary_info_map.get(k, {})
        if k in block.seq_coords and "resolved_span" not in binfo:
            binfo = dict(binfo)
            binfo["resolved_span"] = block.seq_coords[k]
        seq_offset = block.seq_frames.get(k, block.reading_frame) % 3
        qc_per_seq[k] = _init_qc_entry(seqs.get(k, ""), binfo, seq_offset)

    if not active_seqs:
        aligned = {k: "" for k in seqs}
        metrics = _block_overlap_metrics(block)
        metrics.update(
            {
                "gene_name": _block_gene_name(block),
                "rep_nt_len": int((block.metadata or {}).get("union_rep_len") or 0),
                "prefix_cols": 0,
                "suffix_cols": 0,
                "stop_cols": [],
                "has_terminal_stop_col": False,
                "case4_insertion_cols": [],
                "strand": block.strand,
                "reading_frame": block.reading_frame,
                "frameshifted_sequences": [],
                "boundary_trimmed_sequences": [],
                "overrun_sequences": [],
                "overrun_tails": {},
                "premature_stop_sequences": [],
                "absent_sequences": list(seqs.keys()),
                "degraded_sequences": [],
                "qc_per_seq": qc_per_seq,
            }
        )
        return AlignedBlock(
            name=block.name,
            block_type=block.block_type,
            aligned_seqs=aligned,
            aligned_length=0,
            protein_seqs={},
            metrics=metrics,
            ref_start=block.ref_start,
            ref_end=block.ref_end,
            strand=block.strand,
            reading_frame=block.reading_frame,
        )

    # Step 1: Build clean cohort anchor protein (preferring REFERENCE, then longest clean OWN_CDS/sequence)
    anchor_candidates: List[Tuple[int, int, int, int, str, str, str, bool, bool]] = []
    for k, raw_seq in active_seqs.items():
        seq_offset = block.seq_frames.get(k, block.reading_frame) % 3
        seq_ref_pfx = (3 - seq_offset) % 3
        if len(raw_seq) - seq_ref_pfx < 3:
            continue
        rem = raw_seq[seq_ref_pfx:]
        n_trip = len(rem) // 3
        core = rem[:n_trip * 3]
        sfx = rem[n_trip * 3:]
        prot = translate_dna(core, table=genetic_code, allow_partial=False)
        has_term = (
            len(core) >= 3
            and sfx == ""
            and is_stop_codon(core[-3:], table=genetic_code, allow_ambiguous=True)
        )
        istops = prot[:-1].count("*") if (has_term and prot) else prot.count("*")
        pct_n = 100.0 * raw_seq.count("N") / max(1, len(raw_seq))
        binfo = boundary_info_map.get(k, {})
        if istops == 0 and pct_n < 50.0:
            if not binfo.get("is_split_gene") and not binfo.get("lacks_priority_union_gene"):
                is_ref = 1 if binfo.get("tier") == "REFERENCE" else 0
                is_own = 1 if binfo.get("own_cds_matched") else 0
                is_mod3 = 1 if sfx == "" else 0
                aa_no_term = prot[:-1] if has_term else prot
                if aa_no_term:
                    anchor_candidates.append(
                        (is_mod3, is_ref, is_own, len(core), k, aa_no_term, core, has_term, sfx != "")
                    )

    anchor_id = ""
    anchor_aa = ""
    anchor_nt_len = 0
    anchor_has_term = False
    anchor_has_sfx = False
    if anchor_candidates:
        _, _, _, anchor_nt_len, anchor_id, anchor_aa, _, anchor_has_term, anchor_has_sfx = max(
            anchor_candidates, key=lambda x: (x[0], x[1], x[2], x[3], x[4])
        )
    else:
        # Fallback anchor if all sequences have >= 1 stop or partial (prefer carriers of priority gene)
        for pref_carrier in (True, False):
            for k, raw_seq in sorted(active_seqs.items()):
                if pref_carrier and boundary_info_map.get(k, {}).get("lacks_priority_union_gene"):
                    continue
                seq_offset = block.seq_frames.get(k, block.reading_frame) % 3
                seq_ref_pfx = (3 - seq_offset) % 3
                if len(raw_seq) - seq_ref_pfx >= 3:
                    rem = raw_seq[seq_ref_pfx:]
                    core = rem[:(len(rem) // 3) * 3]
                    sfx_fb = rem[(len(rem) // 3) * 3:]
                    prot = translate_dna(core, table=genetic_code, allow_partial=False)
                    if len(core) > anchor_nt_len and prot:
                        anchor_id = k
                        anchor_nt_len = len(core)
                        has_t = sfx_fb == "" and is_stop_codon(core[-3:], table=genetic_code, allow_ambiguous=True)
                        anchor_has_term = has_t and len(prot) > 1
                        anchor_aa = prot[:-1] if anchor_has_term else prot
                        anchor_has_sfx = sfx_fb != ""
            if anchor_id:
                break

    rep_nt_len = int(
        (block.metadata or {}).get("union_rep_len")
        or (len(raw_active_seqs[anchor_id]) if anchor_id in raw_active_seqs else 0)
        or max((len(v) for v in raw_active_seqs.values()), default=0)
    )
    ref_span_len = block.ref_end - block.ref_start
    is_micro_overlap = (
        (0 < ref_span_len < 3)
        or (ref_span_len <= 0 and 0 < rep_nt_len < 3)
    )

    # Step 2: 4-Case per-sequence classification
    prefixes: Dict[str, str] = {}
    shifted_5p_prefixes: Dict[str, str] = {}
    core_dna: Dict[str, str] = {}
    suffixes: Dict[str, str] = {}
    is_case1_overrun: Dict[str, bool] = {}
    overrun_tails: Dict[str, str] = {}

    frameshifted_seqs: Dict[str, str] = {}
    frameshifted_pfx: Dict[str, str] = {}
    case4_seqs: Dict[str, str] = {}
    premature_stop_seqs: List[str] = []
    overrun_seqs: List[str] = []
    absent_seqs: List[str] = [k for k in seqs if k not in active_seqs]
    degraded_seqs: List[str] = []

    for k, raw_seq in active_seqs.items():
        binfo = boundary_info_map.get(k, {})
        own_cds_matched = bool(binfo.get("own_cds_matched", False))
        coords = block.seq_coords.get(k)
        is_5p_partial = bool(
            binfo.get("is_5p_partial", False if is_minus else (coords is not None and coords[0] == 0))
        )
        seq_offset = block.seq_frames.get(k, block.reading_frame) % 3
        seq_ref_pfx = (3 - seq_offset) % 3

        if len(raw_seq) <= seq_ref_pfx or (len(raw_seq) - seq_ref_pfx) < 3:
            # Too short for a single complete codon
            if (
                (
                    is_micro_overlap
                    and not binfo.get("is_split_gene")
                    and not binfo.get("lacks_priority_union_gene")
                )
                or len(active_seqs) == 1
                or all((len(v) - ((3 - (block.seq_frames.get(kid, block.reading_frame) % 3)) % 3)) < 3 for kid, v in active_seqs.items())
            ):
                prefixes[k] = raw_seq
                core_dna[k] = ""
                suffixes[k] = ""
                qc_per_seq[k]["classification"] = "INTACT"
                continue
            case4_seqs[k] = raw_seq
            cls = "ABSENT" if (not own_cds_matched and len(raw_seq) < 15) else "DEGRADED"
            qc_per_seq[k]["classification"] = cls
            qc_per_seq[k]["aa_identity"] = 0.0
            if cls == "ABSENT":
                absent_seqs.append(k)
            else:
                degraded_seqs.append(k)
            continue

        if is_micro_overlap:
            # Reference <3 nt micro-overlap where an aberrant record expanded >= 3 nt
            if binfo.get("is_split_gene") or binfo.get("lacks_priority_union_gene") or len(raw_seq) >= 3:
                case4_seqs[k] = raw_seq
                qc_per_seq[k]["classification"] = "DEGRADED"
                qc_per_seq[k]["aa_identity"] = 0.0
                degraded_seqs.append(k)
                continue

        # Evaluate expected reading frame
        chosen_pfx_len = seq_ref_pfx
        rem_ref = raw_seq[seq_ref_pfx:]
        core_ref = rem_ref[:(len(rem_ref) // 3) * 3]
        sfx_ref = rem_ref[(len(rem_ref) // 3) * 3:]
        prot_ref = translate_dna(core_ref, table=genetic_code, allow_partial=False)
        has_term_ref = (
            len(core_ref) >= 3
            and sfx_ref == ""
            and is_stop_codon(core_ref[-3:], table=genetic_code, allow_ambiguous=True)
        )
        istops_ref = prot_ref[:-1].count("*") if (has_term_ref and prot_ref) else prot_ref.count("*")

        # Split-gene architecture (e.g., WPDV NC_026811/JN116253 GP4+GP5) or annotated non-carrier
        # of an accessory union priority gene in CDS_OVERLAP: route to Case 4 DEGRADED
        if (binfo.get("is_split_gene") or binfo.get("lacks_priority_union_gene")) and len(active_seqs) > 1:
            case4_seqs[k] = raw_seq
            qc_per_seq[k]["classification"] = "DEGRADED"
            qc_per_seq[k]["frameshifts"] = 0
            qc_per_seq[k]["internal_stops"] = istops_ref
            if anchor_aa:
                core_ref_no_term = core_ref[:-3] if has_term_ref else core_ref
                _, sf_id, _ = _score_single_frame(core_ref_no_term, anchor_aa, genetic_code)
                qc_per_seq[k]["aa_identity"] = round(100.0 * sf_id, 2)
            else:
                qc_per_seq[k]["aa_identity"] = 0.0
            degraded_seqs.append(k)
            continue

        # Justified 5'-partial frame check ONLY when >= 30 nt, not own-CDS anchored,
        # and either at 5' genome boundary or expected-frame 5' prefix fails to match anchor.
        n_5p_matches = (
            sum(1 for a, b in zip(prot_ref[:5], anchor_aa[:5]) if a == b)
            if (anchor_aa and prot_ref)
            else 0
        )
        starts_in_frame_atg = bool(
            prot_ref
            and anchor_aa
            and prot_ref[0] == anchor_aa[0]
            and raw_seq[seq_ref_pfx:seq_ref_pfx + 3] in ("ATG", "AUG")
        )
        prefix_already_in_frame = (n_5p_matches >= 2) or starts_in_frame_atg
        if (
            len(raw_seq) >= 9
            and not own_cds_matched
            and not starts_in_frame_atg
            and (is_5p_partial or (istops_ref > 0 and not prefix_already_in_frame))
        ):
            is_short_cand = bool(anchor_aa and len(raw_seq) < 0.5 * anchor_nt_len)
            best_cand_score = (
                (_score_short_fragment_local(core_ref, anchor_aa, genetic_code)[0] if is_short_cand else _score_single_frame(core_ref, anchor_aa, genetic_code)[0])
                if anchor_aa
                else -10**6
            )
            for cand_pfx in (0, 1, 2):
                if cand_pfx == seq_ref_pfx or len(raw_seq) - cand_pfx < 3:
                    continue
                rem_c = raw_seq[cand_pfx:]
                core_c = rem_c[:(len(rem_c) // 3) * 3]
                sfx_c = rem_c[(len(rem_c) // 3) * 3:]
                prot_c = translate_dna(core_c, table=genetic_code, allow_partial=False)
                if (
                    not is_5p_partial
                    and prot_ref
                    and anchor_aa
                    and prot_ref[0] == anchor_aa[0]
                    and (
                        not prot_c
                        or prot_c[0] != anchor_aa[0]
                        or sum(1 for a, b in zip(prot_c[:5], anchor_aa[:5]) if a == b) <= n_5p_matches
                    )
                ):
                    continue
                has_t_c = (
                    len(core_c) >= 3
                    and sfx_c == ""
                    and is_stop_codon(core_c[-3:], table=genetic_code, allow_ambiguous=True)
                )
                stops_c = prot_c[:-1].count("*") if (has_t_c and prot_c) else prot_c.count("*")
                if stops_c == 0:
                    if anchor_aa:
                        if is_short_cand:
                            cand_sc, cand_frag_frac, cand_n_q, _cand_m, cand_q_ins = _score_short_fragment_local(
                                core_c, anchor_aa, genetic_code
                            )
                            cand_id = _cand_m / max(1, len(anchor_aa))
                            is_short_frag_ok = cand_n_q >= 3 and cand_q_ins == 0 and cand_frag_frac >= 0.85
                        else:
                            cand_sc, cand_id, _ = _score_single_frame(core_c, anchor_aa, genetic_code)
                            is_short_frag_ok = False
                        if (cand_id >= 0.40 or is_short_frag_ok) and cand_sc > best_cand_score:
                            best_cand_score = cand_sc
                            chosen_pfx_len = cand_pfx
                    elif istops_ref > 0:
                        chosen_pfx_len = cand_pfx
                        break

        pfx = raw_seq[:chosen_pfx_len] if chosen_pfx_len > 0 else ""
        rem = raw_seq[chosen_pfx_len:]
        n_triplets = len(rem) // 3
        core = rem[:n_triplets * 3]
        sfx = rem[n_triplets * 3:]
        prot = translate_dna(core, table=genetic_code, allow_partial=False)
        has_term = (
            len(core) >= 3
            and sfx == ""
            and is_stop_codon(core[-3:], table=genetic_code, allow_ambiguous=True)
        )
        prot_internal = prot[:-1] if (has_term and prot) else prot
        istops = prot_internal.count("*")
        pct_n = 100.0 * raw_seq.count("N") / max(1, len(raw_seq))

        is_3p_partial = bool(binfo.get("is_3p_partial", False))
        ref_pfx = (3 - (block.reading_frame % 3)) % 3
        expected_mod3_blk = (
            block.ref_end == block.ref_start
            or (block.ref_end - block.ref_start - ref_pfx) % 3 == 0
            or (
                (block.metadata or {}).get("priority_union_cluster") is not None
                and not any(
                    bi.get("tier") == "REFERENCE" and bi.get("own_cds_matched")
                    for bi in boundary_info_map.values()
                )
                and bool(anchor_id)
                and not anchor_has_sfx
            )
        )

        # Check short non-homologous / high-N degraded fragments even if istops == 0
        if istops == 0:
            if pct_n >= 50.0:
                case4_seqs[k] = raw_seq
                qc_per_seq[k]["classification"] = "DEGRADED"
                qc_per_seq[k]["aa_identity"] = 0.0
                degraded_seqs.append(k)
                continue

            if anchor_aa and not own_cds_matched and len(raw_seq) < 0.5 * anchor_nt_len:
                _, sf_id, n_q_frag, frag_matches, frag_q_ins = _score_single_frame_detail(
                    core, anchor_aa, genetic_code
                )
                frag_match_frac = (frag_matches / max(1, n_q_frag)) if n_q_frag > 0 else 0.0
                _, loc_frag_id, loc_n_q, _, loc_indels = _score_short_fragment_local(
                    core, anchor_aa, genetic_code
                )
                is_verified_short_frag = (
                    loc_n_q >= 3
                    and loc_indels == 0
                    and loc_frag_id >= 0.85
                    and len(raw_seq) >= 9
                )
                if (
                    (sf_id < 0.35 and not is_verified_short_frag)
                    or (len(raw_seq) < 15 and len(raw_seq) < 0.2 * anchor_nt_len and not is_verified_short_frag)
                    or frag_q_ins >= 2
                    or (n_q_frag > 0 and frag_match_frac < 0.85 and not is_verified_short_frag)
                ):
                    case4_seqs[k] = raw_seq
                    cls = "ABSENT" if (len(raw_seq) < 15 or sf_id < 0.30) else "DEGRADED"
                    qc_per_seq[k]["classification"] = cls
                    qc_per_seq[k]["aa_identity"] = round(100.0 * sf_id, 2)
                    if cls == "ABSENT":
                        absent_seqs.append(k)
                    else:
                        degraded_seqs.append(k)
                    continue

            # Check for frameshift indels near 3' end that leave sfx != "" without hitting a stop codon
            if (
                sfx
                and anchor_aa
                and k != anchor_id
                and not is_3p_partial
                and len(raw_seq) >= 30
                and expected_mod3_blk
            ):
                dp_target = anchor_aa + ("*" if anchor_has_term else "")
                dp_sfx = _run_3frame_dp(rem, [dp_target], table=genetic_code, has_stop_col=anchor_has_term)
                if (
                    dp_sfx["fs_count"] >= 1
                    and dp_sfx["aa_identity"] >= 0.35
                    and (dp_sfx["score"] - dp_sfx["single_score"]) >= _FS_MIN_GAIN
                    and not (dp_sfx["internal_stops"] >= 2 and (dp_sfx["internal_stops"] / max(1, dp_sfx["aligned_codons"])) > 0.15)
                ):
                    frameshifted_seqs[k] = rem
                    frameshifted_pfx[k] = pfx
                    prefixes[k] = pfx
                    qc_per_seq[k]["classification"] = "FRAMESHIFT_REPAIRED"
                    qc_per_seq[k]["frameshifts"] = dp_sfx["fs_count"]
                    qc_per_seq[k]["internal_stops"] = dp_sfx["internal_stops"]
                    qc_per_seq[k]["aa_identity"] = round(100.0 * dp_sfx["aa_identity"], 2)
                    qc_per_seq[k]["chosen_frame"] = (3 - chosen_pfx_len) % 3
                    continue

            # Never classify a non-partial, non-internal-cut, non-mod-3 CDS as INTACT with suffix_cols > 0
            if (
                sfx
                and boundary_info_map
                and not is_3p_partial
                and expected_mod3_blk
                and (own_cds_matched or len(active_seqs) == 1 or not anchor_has_sfx)
            ):
                case4_seqs[k] = raw_seq
                if anchor_aa and k != anchor_id:
                    _, sf_id_sfx, _ = _score_single_frame(core, anchor_aa, genetic_code)
                    qc_per_seq[k]["aa_identity"] = round(100.0 * sf_id_sfx, 2)
                else:
                    qc_per_seq[k]["aa_identity"] = 0.0
                qc_per_seq[k]["classification"] = "DEGRADED"
                qc_per_seq[k]["internal_stops"] = 0
                degraded_seqs.append(k)
                continue

            # Check for compensatory (+1/-1 or -1/+1) double frameshifts with 0 internal stops
            if not sfx and anchor_aa and k != anchor_id and len(core) >= 45 and len(anchor_aa) >= 7:
                n_runs = [(m.start(), m.end()) for m in re.finditer(r"N+", rem)]
                non_mod3_n_runs = [(s_n, e_n) for s_n, e_n in n_runs if (e_n - s_n) % 3 != 0]
                has_comp_n_runs = len(non_mod3_n_runs) >= 2
                # Length-universal out-of-frame homology-run pre-screen before _score_single_frame / _run_3frame_dp:
                # Require EITHER >=1 contiguous 7-mer AA hit in alt1/alt2 not in frame-0 prot0_7, OR
                # >=2 distinct 5-mer AA hits from the same alternative frame (alt1 or alt2, not in prot0_5)
                # within <=25 codons along anchor_aa and monotonic 0 < j2 - j1 <= 30 along that alt frame
                # (excluding lone 6-mer collisions where i2 - i1 == 1 and j2 - j1 == 1),
                # OR >=2 non-mod-3 N runs (compensating N-gap frameshifts flanking short coding islands).
                if has_comp_n_runs:
                    run_comp_dp = True
                else:
                    prot0_7 = {prot_internal[i:i + 7] for i in range(len(prot_internal) - 6)}
                    alt1 = translate_dna(core[1:], table=genetic_code, allow_partial=False)
                    alt2 = translate_dna(core[2:], table=genetic_code, allow_partial=False)
                    alt1_7 = {alt1[i:i + 7] for i in range(len(alt1) - 6)}
                    alt2_7 = {alt2[i:i + 7] for i in range(len(alt2) - 6)}
                    alt_7 = alt1_7 | alt2_7
                    run_comp_dp = any(
                        (kmer := anchor_aa[i:i + 7]) not in prot0_7 and kmer in alt_7
                        for i in range(len(anchor_aa) - 6)
                    )
                    if not run_comp_dp:
                        prot0_5 = {prot_internal[i:i + 5] for i in range(len(prot_internal) - 4)}
                        for alt_str in (alt1, alt2):
                            alt_pos: Dict[str, List[int]] = {}
                            for j_alt in range(len(alt_str) - 4):
                                alt_pos.setdefault(alt_str[j_alt:j_alt + 5], []).append(j_alt)
                            recent_hits: List[Tuple[int, int]] = []
                            for i_anc in range(len(anchor_aa) - 4):
                                k5 = anchor_aa[i_anc:i_anc + 5]
                                if k5 in prot0_5 or k5 not in alt_pos:
                                    continue
                                recent_hits = [(i1, j1) for i1, j1 in recent_hits if i_anc - i1 <= 25]
                                for j2 in alt_pos[k5]:
                                    if any(
                                        (i_anc - i1 >= 2 or j2 - j1 >= 2) and 0 < j2 - j1 <= 30
                                        for i1, j1 in recent_hits
                                    ):
                                        run_comp_dp = True
                                        break
                                if run_comp_dp:
                                    break
                                for j2 in alt_pos[k5]:
                                    recent_hits.append((i_anc, j2))
                            if run_comp_dp:
                                break
                    if not run_comp_dp:
                        prot0_3 = {prot_internal[i:i + 3] for i in range(len(prot_internal) - 2)}
                        for alt_str in (alt1, alt2):
                            alt3_pos: Dict[str, List[int]] = {}
                            for j_alt in range(len(alt_str) - 2):
                                k3 = alt_str[j_alt:j_alt + 3]
                                if "X" not in k3 and "*" not in k3 and k3 not in prot0_3:
                                    alt3_pos.setdefault(k3, []).append(j_alt)
                            if not alt3_pos:
                                continue
                            diag_hits: Dict[int, List[Tuple[int, int]]] = {}
                            for i_anc in range(len(anchor_aa) - 2):
                                k3 = anchor_aa[i_anc:i_anc + 3]
                                if k3 not in alt3_pos:
                                    continue
                                for j_alt in alt3_pos[k3]:
                                    d = j_alt - i_anc
                                    window_hits: List[Tuple[int, int]] = []
                                    for dd in range(d - 2, d + 3):
                                        lst = diag_hits.get(dd)
                                        if lst:
                                            pruned = [h for h in lst if i_anc - h[0] <= 24]
                                            if len(pruned) != len(lst):
                                                if pruned:
                                                    diag_hits[dd] = pruned
                                                else:
                                                    del diag_hits[dd]
                                            window_hits.extend(pruned)
                                    if len(window_hits) >= 2:
                                        window_hits.append((i_anc, j_alt))
                                        window_hits.sort()
                                        cnt24 = 0
                                        prev_i = -10
                                        prev_j = -10
                                        for hi, hj in window_hits:
                                            if hi - prev_i >= 3 and hj - prev_j >= 3:
                                                cnt24 += 1
                                                prev_i, prev_j = hi, hj
                                        if cnt24 >= 4:
                                            run_comp_dp = True
                                            break
                                        cnt14 = 0
                                        prev_i = -10
                                        prev_j = -10
                                        for hi, hj in window_hits:
                                            if i_anc - hi <= 14 and hi - prev_i >= 3 and hj - prev_j >= 3:
                                                cnt14 += 1
                                                prev_i, prev_j = hi, hj
                                        if cnt14 >= 3:
                                            run_comp_dp = True
                                            break
                                    diag_hits.setdefault(d, []).append((i_anc, j_alt))
                                if run_comp_dp:
                                    break
                            if run_comp_dp:
                                break
                if run_comp_dp:
                    core_no_term = core[:-3] if has_term else core
                    _, sf_id, _ = _score_single_frame(core_no_term, anchor_aa, genetic_code)
                    if sf_id < 0.90 or has_comp_n_runs:
                        dp_target = anchor_aa + ("*" if anchor_has_term else "")
                        dp_comp = _run_3frame_dp(rem, [dp_target], table=genetic_code, has_stop_col=anchor_has_term)
                        min_aa_req = 0.35 if has_comp_n_runs else max(0.35, sf_id + 0.05)
                        if (
                            dp_comp["fs_count"] >= 1
                            and (dp_comp["score"] - dp_comp["single_score"]) >= _FS_MIN_GAIN
                            and dp_comp["aa_identity"] >= min_aa_req
                            and not (
                                dp_comp["internal_stops"] >= 2
                                and (dp_comp["internal_stops"] / max(1, dp_comp["aligned_codons"])) > 0.15
                            )
                        ):
                            frameshifted_seqs[k] = rem
                            frameshifted_pfx[k] = pfx
                            prefixes[k] = pfx
                            qc_per_seq[k]["classification"] = "FRAMESHIFT_REPAIRED"
                            qc_per_seq[k]["frameshifts"] = dp_comp["fs_count"]
                            qc_per_seq[k]["internal_stops"] = dp_comp["internal_stops"]
                            qc_per_seq[k]["aa_identity"] = round(100.0 * dp_comp["aa_identity"], 2)
                            qc_per_seq[k]["chosen_frame"] = (3 - chosen_pfx_len) % 3
                            continue

            # Intact coding sequence (aa_identity populated O(M) from prot_aln after MAFFT)
            if chosen_pfx_len != seq_ref_pfx and seq_ref_pfx == 0:
                prefixes[k] = ""
                shifted_5p_prefixes[k] = pfx
            else:
                prefixes[k] = pfx
            core_dna[k] = core
            suffixes[k] = sfx
            qc_per_seq[k]["chosen_frame"] = (3 - chosen_pfx_len) % 3
            continue

        # istops >= 1: Evaluate Case 1 (Boundary Overrun) first
        first_stop_idx = prot_internal.find("*")
        stop_nt_end = chosen_pfx_len + (first_stop_idx + 1) * 3
        overrun_tail = raw_seq[stop_nt_end:]
        tail_len = len(overrun_tail)
        min_coding_codons = (
            (min(3, len(anchor_aa)) if len(anchor_aa) < 6 else max(3, int(0.50 * len(anchor_aa))))
            if anchor_aa
            else 3
        )
        is_near_3p = (first_stop_idx >= max(3, int(0.80 * len(prot)))) or (tail_len <= 30)
        dp_eval_cached: Optional[Dict[str, Any]] = None
        if first_stop_idx >= 1 and first_stop_idx >= min_coding_codons and is_near_3p and tail_len > 0:
            prefix_homolog_ok = True
            if anchor_aa:
                prefix_aa = prot_internal[:first_stop_idx]
                anchor_sub = anchor_aa[:max(len(prefix_aa), min(len(anchor_aa), first_stop_idx + 5))]
                _, ov_id, _ = _score_single_frame(raw_seq[chosen_pfx_len:stop_nt_end - 3], anchor_sub, genetic_code)
                prefix_homolog_ok = ov_id >= 0.45
            if prefix_homolog_ok:
                is_case3_3p_fs = False
                if (
                    anchor_aa
                    and k != anchor_id
                    and pct_n < 50.0
                    and len(rem) >= 30
                ):
                    dp_target = anchor_aa + ("*" if anchor_has_term else "")
                    dp_eval_cached = _run_3frame_dp(rem, [dp_target], table=genetic_code, has_stop_col=anchor_has_term)
                    if (
                        dp_eval_cached["fs_count"] >= 1
                        and (dp_eval_cached["score"] - dp_eval_cached["single_score"]) >= _FS_MIN_GAIN
                        and dp_eval_cached["aa_identity"] >= 0.35
                        and dp_eval_cached["coverage"] >= 0.25
                        and not (
                            dp_eval_cached["internal_stops"] >= 2
                            and (dp_eval_cached["internal_stops"] / max(1, dp_eval_cached["aligned_codons"])) > 0.15
                        )
                    ):
                        is_case3_3p_fs = True
                if not is_case3_3p_fs:
                    # Case 1: BOUNDARY_TRIMMED
                    if chosen_pfx_len != seq_ref_pfx and seq_ref_pfx == 0:
                        prefixes[k] = ""
                        shifted_5p_prefixes[k] = pfx
                    else:
                        prefixes[k] = pfx
                    core_dna[k] = raw_seq[chosen_pfx_len:stop_nt_end]
                    suffixes[k] = overrun_tail
                    is_case1_overrun[k] = True
                    overrun_tails[k] = (
                        (raw_active_seqs[k][:len(overrun_tail)] if is_minus else raw_active_seqs[k][-len(overrun_tail):])
                        if overrun_tail
                        else ""
                    )
                    overrun_seqs.append(k)
                    qc_per_seq[k]["classification"] = "BOUNDARY_TRIMMED"
                    qc_per_seq[k]["overrun_nt"] = tail_len
                    qc_per_seq[k]["chosen_frame"] = (3 - chosen_pfx_len) % 3
                    continue

        non_partial_non_mod3 = bool(
            sfx
            and boundary_info_map
            and not is_3p_partial
            and expected_mod3_blk
            and (own_cds_matched or len(active_seqs) == 1 or not anchor_has_sfx)
        )

        # Distinguish Case 2 (PREMATURE_STOP) vs Case 3 (FRAMESHIFT_REPAIRED) vs Case 4 (ABSENT/DEGRADED)
        if not anchor_aa:
            stop_density = istops / max(1, len(prot_internal))
            if not non_partial_non_mod3 and len(raw_seq) >= 15 and stop_density <= 0.15 and pct_n < 50.0:
                prefixes[k] = pfx
                core_dna[k] = core
                suffixes[k] = sfx
                premature_stop_seqs.append(k)
                qc_per_seq[k]["classification"] = "PREMATURE_STOP"
                qc_per_seq[k]["internal_stops"] = istops
            else:
                case4_seqs[k] = raw_seq
                cls = "ABSENT" if (not own_cds_matched and len(raw_seq) < 15) else "DEGRADED"
                qc_per_seq[k]["classification"] = cls
                qc_per_seq[k]["internal_stops"] = istops
                if cls == "ABSENT":
                    absent_seqs.append(k)
                else:
                    degraded_seqs.append(k)
            continue

        dp_target = anchor_aa + ("*" if anchor_has_term else "")
        dp_eval = (
            dp_eval_cached
            if dp_eval_cached is not None
            else _run_3frame_dp(rem, [dp_target], table=genetic_code, has_stop_col=anchor_has_term)
        )
        dp_sc = dp_eval["score"]
        sf_sc = dp_eval["single_score"]
        fs_cnt = dp_eval["fs_count"]
        aa_ident = dp_eval["aa_identity"]
        cov = dp_eval["coverage"]
        dp_stops = dp_eval["internal_stops"]
        dp_codons = dp_eval["aligned_codons"]

        if (
            pct_n >= 50.0
            or aa_ident < 0.35
            or cov < 0.25
            or (dp_stops >= 2 and (dp_stops / max(1, dp_codons)) > 0.15)
            or dp_sc <= 0
        ):
            # Case 4: ABSENT or DEGRADED
            case4_seqs[k] = raw_seq
            cls = (
                "ABSENT"
                if (not own_cds_matched and pct_n < 20.0 and len(raw_seq) < 0.5 * max(1, anchor_nt_len))
                else "DEGRADED"
            )
            qc_per_seq[k]["classification"] = cls
            qc_per_seq[k]["internal_stops"] = istops
            qc_per_seq[k]["aa_identity"] = round(100.0 * aa_ident, 2)
            if cls == "ABSENT":
                absent_seqs.append(k)
            else:
                degraded_seqs.append(k)
        elif non_partial_non_mod3 and (fs_cnt == 0 or (dp_sc - sf_sc) < _FS_MIN_GAIN):
            # Non-partial non-mod-3 CDS cannot be classified as in-frame PREMATURE_STOP with suffix_cols > 0
            case4_seqs[k] = raw_seq
            qc_per_seq[k]["classification"] = "DEGRADED"
            qc_per_seq[k]["internal_stops"] = istops
            qc_per_seq[k]["aa_identity"] = round(100.0 * aa_ident, 2) if k != anchor_id else 0.0
            degraded_seqs.append(k)
        elif fs_cnt == 0 or (dp_sc - sf_sc) < _FS_MIN_GAIN:
            # Case 2: Genuine in-frame premature stop (keep codon-aligned!)
            if chosen_pfx_len != seq_ref_pfx and seq_ref_pfx == 0:
                prefixes[k] = ""
                shifted_5p_prefixes[k] = pfx
            else:
                prefixes[k] = pfx
            core_dna[k] = core
            suffixes[k] = sfx
            premature_stop_seqs.append(k)
            qc_per_seq[k]["classification"] = "PREMATURE_STOP"
            qc_per_seq[k]["internal_stops"] = istops
            qc_per_seq[k]["chosen_frame"] = (3 - chosen_pfx_len) % 3
        else:
            # Case 3: True indel frameshift -> repair via builtin DP or MACSE
            frameshifted_seqs[k] = rem
            frameshifted_pfx[k] = pfx
            prefixes[k] = pfx
            qc_per_seq[k]["classification"] = "FRAMESHIFT_REPAIRED"
            qc_per_seq[k]["frameshifts"] = fs_cnt
            qc_per_seq[k]["internal_stops"] = dp_stops
            qc_per_seq[k]["aa_identity"] = round(100.0 * aa_ident, 2)
            qc_per_seq[k]["chosen_frame"] = (3 - chosen_pfx_len) % 3

    # Step 3: Check if any complete codons remain for protein MSA
    non_empty_cores = {k: v for k, v in core_dna.items() if len(v) >= 3}
    if is_micro_overlap or (not non_empty_cores and not frameshifted_seqs):
        fallback_res = align_nucleotide_block(
            block,
            mafft_bin=mafft_bin,
            algorithm=algorithm,
            extra_flags=extra_flags,
            threads=threads,
            accuracy=accuracy,
            scale_mode=scale_mode,
            core_size=core_size,
            core_ids=core_ids,
        )
        has_intact_micro = is_micro_overlap and any(
            qc_per_seq[k_fb].get("classification") == "INTACT"
            for k_fb in active_seqs
        )
        if not case4_seqs or has_intact_micro:
            fallback_res.metrics["codon_fallback"] = "no_complete_codons"
            if not case4_seqs:
                for k_fb, seq_fb in seqs.items():
                    if seq_fb and qc_per_seq[k_fb].get("classification") in ("ABSENT", "DEGRADED"):
                        qc_per_seq[k_fb]["classification"] = "INTACT"
                fb_absent = [k_fb for k_fb, s_fb in seqs.items() if not s_fb]
                fb_degraded: List[str] = []
            else:
                fb_absent = absent_seqs
                fb_degraded = degraded_seqs
        else:
            fallback_res.metrics["codon_fallback"] = "all_case4"
            fb_absent = absent_seqs
            fb_degraded = degraded_seqs
        fallback_res.metrics.update(
            {
                "gene_name": _block_gene_name(block),
                "rep_nt_len": rep_nt_len,
                "prefix_cols": 0,
                "suffix_cols": 0,
                "stop_cols": [],
                "has_terminal_stop_col": False,
                "case4_insertion_cols": [],
                "strand": block.strand,
                "reading_frame": block.reading_frame,
                "frameshifted_sequences": [],
                "boundary_trimmed_sequences": overrun_seqs,
                "overrun_sequences": overrun_seqs,
                "overrun_tails": overrun_tails,
                "premature_stop_sequences": premature_stop_seqs,
                "absent_sequences": fb_absent,
                "degraded_sequences": fb_degraded,
                "qc_per_seq": qc_per_seq,
            }
        )
        return fallback_res

    if not non_empty_cores and frameshifted_seqs and frameshift_backend == "builtin":
        fallback_res = align_nucleotide_block(
            block,
            mafft_bin=mafft_bin,
            algorithm=algorithm,
            extra_flags=extra_flags,
            threads=threads,
            accuracy=accuracy,
            scale_mode=scale_mode,
            core_size=core_size,
            core_ids=core_ids,
        )
        fallback_res.metrics["codon_fallback"] = "all_frameshifted"
        fallback_res.metrics.update(
            {
                "gene_name": _block_gene_name(block),
                "rep_nt_len": rep_nt_len,
                "prefix_cols": 0,
                "suffix_cols": 0,
                "stop_cols": [],
                "has_terminal_stop_col": False,
                "case4_insertion_cols": [],
                "strand": block.strand,
                "reading_frame": block.reading_frame,
                "frameshifted_sequences": list(frameshifted_seqs.keys()),
                "boundary_trimmed_sequences": overrun_seqs,
                "overrun_sequences": overrun_seqs,
                "overrun_tails": overrun_tails,
                "premature_stop_sequences": premature_stop_seqs,
                "absent_sequences": absent_seqs,
                "degraded_sequences": degraded_seqs,
                "qc_per_seq": qc_per_seq,
            }
        )
        return fallback_res

    # Step 4 (H4): Strip complete terminal stop codons before protein MSA
    term_stop_codons: Dict[str, Optional[str]] = {}
    for k, core in core_dna.items():
        sfx_k = suffixes.get(k, "")
        has_t = (
            len(core) >= 3
            and (sfx_k == "" or is_case1_overrun.get(k, False))
            and is_stop_codon(core[-3:], table=genetic_code, allow_ambiguous=True)
        )
        if has_t:
            term_stop_codons[k] = core[-3:]
            qc_per_seq[k]["has_terminal_stop"] = True
        else:
            term_stop_codons[k] = None

    enforce_stop_col = any(v is not None for v in term_stop_codons.values())
    core_body: Dict[str, str] = {}
    prot_body: Dict[str, str] = {}
    for k, core in core_dna.items():
        if enforce_stop_col and term_stop_codons.get(k) is not None:
            body_nt = core[:-3]
        else:
            body_nt = core
        core_body[k] = body_nt
        prot_body[k] = translate_dna(body_nt, table=genetic_code, allow_partial=False) if body_nt else ""

    active_prots = {k: v for k, v in prot_body.items() if v}
    prot_aln: Dict[str, str] = {}
    if active_prots:
        unique_prots = set(active_prots.values())
        if len(unique_prots) == 1:
            single_prot = next(iter(unique_prots))
            prot_aln = {k: single_prot for k in active_prots}
        elif scale_mode and len(active_prots) > max(1, core_size):
            prot_aln = _align_with_core_and_add(
                active_prots,
                is_protein=True,
                core_ids=core_ids,
                core_size=core_size,
                anchor_id=anchor_id,
                mafft_bin=mafft_bin,
                algorithm=algorithm,
                accuracy=accuracy,
                protein_aligner=protein_aligner,
                famsa_bin=famsa_bin,
                extra_flags=extra_flags,
                threads=threads,
                context=f"Protein codon alignment ({block.name})",
            )
        elif protein_aligner == "famsa":
            prot_aln = _run_famsa_protein_msa(
                active_prots,
                famsa_bin=famsa_bin,
                threads=threads,
                context=f"Protein codon alignment ({block.name})",
            )
        else:
            with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fasta") as f:
                for k, p in active_prots.items():
                    f.write(f">{k}\n{p.replace('*', 'X')}\n")
                tmp_in = f.name

            cmd = [mafft_bin, "--amino", "--quiet"]
            cmd.extend(
                _resolve_mafft_flags(
                    algorithm,
                    accuracy,
                    n_seqs=len(active_prots),
                    max_seq_len=max((len(v) for v in active_prots.values()), default=0),
                    is_protein=True,
                )
            )

            _append_thread_flag(cmd, threads, extra_flags)
            if extra_flags:
                cmd.extend(extra_flags)
            cmd.append(tmp_in)

            try:
                proc = run_external_command(cmd, context=f"Protein codon alignment ({block.name})")
                out_aln = proc.stdout
                stderr_text = (proc.stderr or "").strip()
            finally:
                try:
                    Path(tmp_in).unlink()
                except Exception:
                    pass

            prot_aln = _parse_fasta_dict(out_aln)
            if not prot_aln:
                raise ExternalToolError(
                    f"Protein codon alignment ({block.name}): MAFFT exited 0 but returned empty alignment output."
                    + (f"\nStderr:\n{stderr_text}" if stderr_text else ""),
                    cmd=cmd,
                    returncode=0,
                    stderr=stderr_text,
                )
            prot_aln = _restore_masked_stars(prot_aln, active_prots)

    prot_len = len(next(iter(prot_aln.values()))) if prot_aln else 0
    if prot_aln and anchor_id in prot_aln:
        anchor_aln = prot_aln[anchor_id]
        for k_p, p_aln in prot_aln.items():
            if k_p == anchor_id:
                qc_per_seq[k_p]["aa_identity"] = 100.0
                continue
            matches = 0
            cols = 0
            for a1, a2 in zip(anchor_aln, p_aln):
                if a1 != "-" or a2 != "-":
                    cols += 1
                    if a1 == a2:
                        matches += 1
            qc_per_seq[k_p]["aa_identity"] = round(100.0 * matches / cols, 2) if cols > 0 else 0.0

    aligned_body, _ = align_codons_with_gaps(prot_aln, core_body) if prot_aln else ({}, 0)

    # Handle sequences whose body became empty after stripping a standalone terminal stop codon
    body_len = max((len(v) for v in aligned_body.values()), default=prot_len * 3)
    for k in core_body:
        if k not in aligned_body:
            aligned_body[k] = "-" * body_len
            prot_aln[k] = "-" * prot_len

    # Place any 5'-truncated partial codon bases into rightmost leading gaps
    placed_5p_prefixes: Dict[str, str] = {}
    for k, spfx in shifted_5p_prefixes.items():
        if k in aligned_body and spfx:
            c_str = aligned_body[k]
            stripped = c_str.lstrip("-")
            n_lead_gaps = len(c_str) - len(stripped)
            if n_lead_gaps >= len(spfx):
                aligned_body[k] = ("-" * (n_lead_gaps - len(spfx))) + spfx + stripped
                placed_5p_prefixes[k] = spfx
            else:
                prefixes[k] = spfx

    # Append forced terminal stop column onto aligned_body (and prot_aln) before Case 3/4
    if enforce_stop_col:
        for k in list(aligned_body.keys()):
            st = term_stop_codons.get(k)
            aligned_body[k] += st if st is not None else "---"
            prot_aln[k] = prot_aln.get(k, "-" * prot_len) + ("*" if st is not None else "-")
        stop_col_rel_idx = body_len
        body_len += 3
        stop_cols = [stop_col_rel_idx, stop_col_rel_idx + 1, stop_col_rel_idx + 2]
    else:
        stop_cols = []

    # Step 5 (Case 3): Repair frameshifted sequences via builtin 3-frame DP or MACSE v2
    if frameshifted_seqs:
        t_fs_0 = time.perf_counter()
        if frameshift_backend == "macse":
            aligned_body, body_len, stop_cols, prot_aln = _repair_frameshifts_macse(
                block_name=block.name,
                macse_bin=macse_bin,
                genetic_code=genetic_code,
                aligned_body=aligned_body,
                prot_aln=prot_aln,
                frameshifted_seqs=frameshifted_seqs,
                stop_cols=stop_cols,
                qc_per_seq=qc_per_seq,
                shifted_5p_prefixes=placed_5p_prefixes,
            )
        else:
            aligned_body, body_len, stop_cols, prot_aln = _repair_frameshifts_builtin(
                genetic_code=genetic_code,
                aligned_body=aligned_body,
                prot_aln=prot_aln,
                frameshifted_seqs=frameshifted_seqs,
                stop_cols=stop_cols,
                enforce_stop_col=enforce_stop_col,
                qc_per_seq=qc_per_seq,
            )
        t_fs_1 = time.perf_counter()
        if _timing_acc is not None:
            with _timing_acc["lock"]:
                _timing_acc["frameshift_dp_thread_sec"] += max(0.0, t_fs_1 - t_fs_0)
                _timing_acc["frameshift_intervals"].append((t_fs_0, t_fs_1))

    # Combine prefix + aligned_body (incl. stop_cols) + suffix
    max_pfx = max((len(v) for v in prefixes.values()), default=0)
    max_sfx = max((len(v) for v in suffixes.values()), default=0)

    clean_aligned: Dict[str, str] = {}
    for k in active_seqs:
        if k in case4_seqs:
            continue
        p = prefixes.get(k, "").rjust(max_pfx, "-")
        b_str = aligned_body.get(k, "-" * body_len).ljust(body_len, "-")
        s = suffixes.get(k, "").ljust(max_sfx, "-")
        clean_aligned[k] = p + b_str + s

    stop_cols = [c + max_pfx for c in stop_cols]
    actual_max_len = max((len(v) for v in clean_aligned.values()), default=max_pfx + body_len + max_sfx)
    remapped_prefix_cols = max_pfx
    remapped_suffix_cols = max_sfx

    # Step 6 (Case 4): Integrate non-empty ABSENT / DEGRADED sequences via nucleotide mafft --add
    case4_insertion_cols: List[int] = []
    already_genomic_forward = False
    if case4_seqs:
        if clean_aligned:
            clean_keys = list(clean_aligned.keys())
            l_before = len(clean_aligned[clean_keys[0]])
            non_allgap_cols = [
                c for c in range(l_before)
                if any(clean_aligned[cid][c] != "-" for cid in clean_keys)
            ]

            if not non_allgap_cols:
                c4_only_block = GenomeBlock(
                    name=block.name,
                    block_type="NON_CODING",
                    sequences=dict(case4_seqs),
                )
                nuc_c4 = align_nucleotide_block(
                    c4_only_block,
                    mafft_bin=mafft_bin,
                    algorithm=algorithm,
                    extra_flags=extra_flags,
                    threads=threads,
                    accuracy=accuracy,
                    scale_mode=scale_mode,
                    core_size=core_size,
                    core_ids=core_ids,
                )
                c4_len = nuc_c4.aligned_length
                merged_empty: Dict[str, str] = {}
                for k in clean_keys:
                    merged_empty[k] = clean_aligned[k] + ("-" * c4_len)
                for k in case4_seqs:
                    merged_empty[k] = ("-" * l_before) + nuc_c4.aligned_seqs.get(k, "-" * c4_len)
                clean_aligned = merged_empty
                case4_insertion_cols = list(range(l_before, l_before + c4_len))
                actual_max_len = l_before + c4_len
                remapped_suffix_cols = max_sfx + c4_len
            else:
                stripped_clean = {
                    k: "".join(clean_aligned[k][c] for c in non_allgap_cols)
                    for k in clean_keys
                }
                with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fasta") as f_clean:
                    for k, s in stripped_clean.items():
                        f_clean.write(f">{k}\n{s}\n")
                    tmp_clean = f_clean.name

                with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fasta") as f_c4:
                    for k, s in case4_seqs.items():
                        f_c4.write(f">{k}\n{s}\n")
                    tmp_c4 = f_c4.name

                try:
                    c4_flags = ["--retree", "2"] if accuracy == "fast" else ["--auto"]
                    cmd_add = [mafft_bin, *c4_flags, "--quiet"]
                    _append_thread_flag(cmd_add, threads, extra_flags)
                    cmd_add.extend(["--add", tmp_c4, tmp_clean])
                    proc_add = run_external_command(cmd_add, context=f"Case-4 nucleotide integration ({block.name})")
                    merged_raw = _parse_fasta_dict(proc_add.stdout)
                    stderr_add = (proc_add.stderr or "").strip()
                    if not merged_raw:
                        raise ExternalToolError(
                            f"Case-4 nucleotide integration ({block.name}): MAFFT exited 0 but returned empty alignment output."
                            + (f"\nStderr:\n{stderr_add}" if stderr_add else ""),
                            cmd=cmd_add,
                            returncode=0,
                            stderr=stderr_add,
                        )

                    # Map non_allgap_cols -> merged_raw columns and collect Case-4 insertions
                    n_strip = len(non_allgap_cols)
                    l_raw = len(next(iter(merged_raw.values())))
                    strip_to_raw: Dict[int, int] = {}
                    raw_c4_ins_after: Dict[int, List[int]] = {}
                    k_strip = 0
                    for c_raw in range(l_raw):
                        if k_strip < n_strip and all(
                            merged_raw[cid][c_raw] == stripped_clean[cid][k_strip].upper()
                            for cid in clean_keys
                        ):
                            strip_to_raw[k_strip] = c_raw
                            k_strip += 1
                        else:
                            raw_c4_ins_after.setdefault(k_strip - 1, []).append(c_raw)

                    if k_strip != n_strip:
                        raise ExternalToolError(
                            f"Case-4 nucleotide integration ({block.name}): MAFFT --add altered seed columns "
                            f"(matched {k_strip}/{n_strip} non-gap seed columns).",
                            cmd=cmd_add,
                            returncode=0,
                            stderr=stderr_add,
                        )

                    # Re-insert stripped all-gap columns alongside non-allgap and Case-4 insertion columns
                    all_ids = clean_keys + [k for k in merged_raw if k not in clean_aligned]
                    col_builders: Dict[str, List[str]] = {k: [] for k in all_ids}
                    old_to_new: Dict[int, int] = {}
                    new_idx = 0

                    for c_raw_ins in raw_c4_ins_after.get(-1, []):
                        for k in all_ids:
                            col_builders[k].append(merged_raw[k][c_raw_ins])
                        case4_insertion_cols.append(new_idx)
                        new_idx += 1

                    for old_c in range(0, non_allgap_cols[0]):
                        for k in all_ids:
                            col_builders[k].append(clean_aligned[k][old_c] if k in clean_aligned else "-")
                        old_to_new[old_c] = new_idx
                        new_idx += 1

                    for s_idx, old_c in enumerate(non_allgap_cols):
                        c_raw = strip_to_raw[s_idx]
                        for k in all_ids:
                            col_builders[k].append(
                                clean_aligned[k][old_c] if k in clean_aligned else merged_raw[k][c_raw]
                            )
                        old_to_new[old_c] = new_idx
                        new_idx += 1

                        next_non_allgap = non_allgap_cols[s_idx + 1] if (s_idx + 1 < n_strip) else l_before
                        for ag_c in range(old_c + 1, next_non_allgap):
                            for k in all_ids:
                                col_builders[k].append(clean_aligned[k][ag_c] if k in clean_aligned else "-")
                            old_to_new[ag_c] = new_idx
                            new_idx += 1

                        for c_raw_ins in raw_c4_ins_after.get(s_idx, []):
                            for k in all_ids:
                                col_builders[k].append(merged_raw[k][c_raw_ins])
                            case4_insertion_cols.append(new_idx)
                            new_idx += 1

                    clean_aligned = {k: "".join(chars) for k, chars in col_builders.items()}
                    actual_max_len = new_idx
                    stop_cols = [old_to_new[c] for c in stop_cols if c in old_to_new]
                    if l_before > 0:
                        remapped_prefix_cols = old_to_new[max_pfx] if max_pfx < l_before else actual_max_len
                        if max_sfx > 0:
                            remapped_suffix_cols = actual_max_len - old_to_new[l_before - max_sfx]
                        else:
                            remapped_suffix_cols = actual_max_len - (old_to_new[l_before - 1] + 1)
                finally:
                    for p_tmp in (tmp_clean, tmp_c4):
                        try:
                            Path(p_tmp).unlink()
                        except Exception:
                            pass
        else:
            nuc_res = align_nucleotide_block(
                block,
                mafft_bin=mafft_bin,
                algorithm=algorithm,
                extra_flags=extra_flags,
                threads=threads,
                accuracy=accuracy,
                scale_mode=scale_mode,
                core_size=core_size,
                core_ids=core_ids,
            )
            clean_aligned = nuc_res.aligned_seqs
            actual_max_len = nuc_res.aligned_length
            stop_cols = []
            remapped_prefix_cols = 0
            remapped_suffix_cols = 0
            already_genomic_forward = True

    full_aligned: Dict[str, str] = {}
    for k in seqs:
        if k in clean_aligned:
            s_aln = clean_aligned[k].ljust(actual_max_len, "-")
            s_out = reverse_complement(s_aln) if (is_minus and not already_genomic_forward) else s_aln
            raw_orig = raw_active_seqs.get(k)
            if raw_orig and "U" in raw_orig.upper():
                chars_r: List[str] = []
                pos_r = 0
                for ch_r in s_out:
                    if ch_r == "-":
                        chars_r.append("-")
                    elif pos_r < len(raw_orig):
                        orig_ch = raw_orig[pos_r]
                        if ch_r.upper().replace("U", "T") == orig_ch.upper().replace("U", "T"):
                            chars_r.append(orig_ch)
                        else:
                            chars_r.append(ch_r)
                        pos_r += 1
                    else:
                        chars_r.append(ch_r)
                s_out = "".join(chars_r)
            full_aligned[k] = s_out
        else:
            full_aligned[k] = "-" * actual_max_len

    if is_minus and not already_genomic_forward:
        remapped_prefix_cols, remapped_suffix_cols = remapped_suffix_cols, remapped_prefix_cols
        stop_cols = sorted(actual_max_len - 1 - c for c in stop_cols)
        case4_insertion_cols = sorted(actual_max_len - 1 - c for c in case4_insertion_cols)

    metrics = _block_overlap_metrics(block)
    metrics.update(
        {
            "gene_name": _block_gene_name(block),
            "rep_nt_len": rep_nt_len,
            "prefix_cols": remapped_prefix_cols,
            "suffix_cols": remapped_suffix_cols,
            "stop_cols": stop_cols,
            "has_terminal_stop_col": bool(stop_cols),
            "case4_insertion_cols": case4_insertion_cols,
            "strand": block.strand,
            "reading_frame": block.reading_frame,
            "frameshifted_sequences": list(frameshifted_seqs.keys()),
            "boundary_trimmed_sequences": overrun_seqs,
            "overrun_sequences": overrun_seqs,
            "overrun_tails": overrun_tails,
            "premature_stop_sequences": premature_stop_seqs,
            "absent_sequences": absent_seqs,
            "degraded_sequences": degraded_seqs,
            "qc_per_seq": qc_per_seq,
        }
    )

    return AlignedBlock(
        name=block.name,
        block_type=block.block_type,
        aligned_seqs=full_aligned,
        aligned_length=actual_max_len,
        protein_seqs=prot_aln,
        metrics=metrics,
        ref_start=block.ref_start,
        ref_end=block.ref_end,
        strand=block.strand,
        reading_frame=block.reading_frame,
    )


def _repair_frameshifts_builtin(
    genetic_code: int,
    aligned_body: Dict[str, str],
    prot_aln: Dict[str, str],
    frameshifted_seqs: Dict[str, str],
    stop_cols: List[int],
    enforce_stop_col: bool,
    qc_per_seq: Dict[str, Dict[str, Any]],
) -> Tuple[Dict[str, str], int, List[int], Dict[str, str]]:
    """
    Repairs Case 3 frameshifted sequences against the clean codon-aligned cohort using
    the built-in 3-frame BLOSUM62 DP, producing triplet-preserving MACSE-style codon columns.
    """
    prot_list = list(prot_aln.values())
    m_cols = len(prot_list[0]) if prot_list else 0
    clean_keys = list(aligned_body.keys())

    dp_results: Dict[str, Dict[str, Any]] = {}
    max_ins = [0] * (m_cols + 1)
    for fs_id, fs_nt in frameshifted_seqs.items():
        res = _run_3frame_dp(fs_nt, prot_list, table=genetic_code, has_stop_col=enforce_stop_col)
        dp_results[fs_id] = res
        for slot in range(m_cols + 1):
            if len(res["insertions"][slot]) > max_ins[slot]:
                max_ins[slot] = len(res["insertions"][slot])

        # Check whether repaired sequence actually has terminal stop aligned into stop_col
        if enforce_stop_col and m_cols > 0:
            last_tok = res["col_tokens"][m_cols - 1]
            if "-" not in last_tok and is_stop_codon(last_tok, table=genetic_code, allow_ambiguous=True):
                qc_per_seq[fs_id]["has_terminal_stop"] = True
        qc_per_seq[fs_id]["frameshifts"] = max(1, res["fs_count"])
        qc_per_seq[fs_id]["internal_stops"] = res["internal_stops"]
        qc_per_seq[fs_id]["aa_identity"] = round(100.0 * res["aa_identity"], 2)

    # Rebuild cohort aligned_body and prot_aln with triplet insertion columns
    def _tok_to_aa(tok: str) -> str:
        if tok == "---":
            return "-"
        if "-" in tok:
            return "X"
        return translate_codon(tok, table=genetic_code)

    new_body: Dict[str, str] = {}
    new_prot_aln: Dict[str, str] = {}
    for cid in clean_keys:
        c_str = aligned_body[cid]
        p_str = prot_aln.get(cid, "")
        parts: List[str] = []
        p_parts: List[str] = []
        for slot in range(m_cols):
            if max_ins[slot] > 0:
                parts.append("---" * max_ins[slot])
                p_parts.append("-" * max_ins[slot])
            parts.append(c_str[slot * 3:(slot + 1) * 3])
            p_parts.append(p_str[slot] if slot < len(p_str) else "-")
        if max_ins[m_cols] > 0:
            parts.append("---" * max_ins[m_cols])
            p_parts.append("-" * max_ins[m_cols])
        new_body[cid] = "".join(parts)
        new_prot_aln[cid] = "".join(p_parts)

    for fs_id, res in dp_results.items():
        parts = []
        p_parts = []
        for slot in range(m_cols):
            ins_toks = res["insertions"][slot]
            parts.extend(ins_toks)
            p_parts.extend(_tok_to_aa(tok) for tok in ins_toks)
            if len(ins_toks) < max_ins[slot]:
                diff = max_ins[slot] - len(ins_toks)
                parts.append("---" * diff)
                p_parts.append("-" * diff)
            ctok = res["col_tokens"][slot]
            parts.append(ctok)
            p_parts.append(_tok_to_aa(ctok))
        ins_end = res["insertions"][m_cols]
        parts.extend(ins_end)
        p_parts.extend(_tok_to_aa(tok) for tok in ins_end)
        if len(ins_end) < max_ins[m_cols]:
            diff_end = max_ins[m_cols] - len(ins_end)
            parts.append("---" * diff_end)
            p_parts.append("-" * diff_end)
        repaired = "".join(parts)
        if repaired.replace("-", "") != frameshifted_seqs[fs_id]:
            raise AssertionError(
                f"3-frame DP lossless invariant failed for '{fs_id}': "
                f"expected len={len(frameshifted_seqs[fs_id])}, got len={len(repaired.replace('-', ''))}"
            )
        new_body[fs_id] = repaired
        new_prot_aln[fs_id] = "".join(p_parts)

    new_stop_cols: List[int] = []
    if enforce_stop_col and m_cols > 0:
        stop_codon_idx = (m_cols - 1) + sum(max_ins[:m_cols])
        s0 = stop_codon_idx * 3
        new_stop_cols = [s0, s0 + 1, s0 + 2]

    new_body_len = len(next(iter(new_body.values()))) if new_body else 0
    return new_body, new_body_len, new_stop_cols, new_prot_aln


def _repair_frameshifts_macse(
    block_name: str,
    macse_bin: str,
    genetic_code: int,
    aligned_body: Dict[str, str],
    prot_aln: Dict[str, str],
    frameshifted_seqs: Dict[str, str],
    stop_cols: List[int],
    qc_per_seq: Dict[str, Dict[str, Any]],
    shifted_5p_prefixes: Optional[Dict[str, str]] = None,
) -> Tuple[Dict[str, str], int, List[int], Dict[str, str]]:
    """
    Repairs Case 3 frameshifted sequences via MACSE v2 (`alignSequences`).
    Converts MACSE frameshift '!' markers to '-' and verifies lossless reconstruction.
    """
    clean_keys = list(aligned_body.keys())
    stripped_spfx: Dict[str, str] = {}
    spfx_map = shifted_5p_prefixes or {}
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".nt.fasta") as f_out_nt:
        tmp_out_nt = f_out_nt.name
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".aa.fasta") as f_out_aa:
        tmp_out_aa = f_out_aa.name
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".seq.fasta") as f_seq:
        for k, s in aligned_body.items():
            ungapped = s.replace("-", "")
            spfx = spfx_map.get(k, "")
            if spfx and ungapped.startswith(spfx) and len(ungapped) > len(spfx):
                stripped_spfx[k] = spfx
                ungapped = ungapped[len(spfx):]
            if ungapped:
                f_seq.write(f">{k}\n{ungapped}\n")
        for k, s in frameshifted_seqs.items():
            f_seq.write(f">{k}\n{s}\n")
        tmp_seq = f_seq.name

    try:
        cmd = [
            macse_bin,
            "-prog", "alignSequences",
            "-seq", tmp_seq,
            "-gc_def", str(genetic_code),
            "-out_NT", tmp_out_nt,
            "-out_AA", tmp_out_aa,
        ]

        proc = run_external_command(cmd, context=f"MACSE frameshift repair ({block_name})")
        nt_text = Path(tmp_out_nt).read_text(encoding="utf-8") if Path(tmp_out_nt).exists() else ""
        if not nt_text.strip():
            nt_text = proc.stdout
        parsed_nt = _parse_fasta_dict(nt_text)
        if not parsed_nt:
            stderr_t = (proc.stderr or "").strip()
            raise ExternalToolError(
                f"MACSE frameshift repair ({block_name}): MACSE produced empty NT output."
                + (f"\nStderr:\n{stderr_t}" if stderr_t else ""),
                cmd=cmd,
                returncode=0,
                stderr=stderr_t,
            )

        aa_text = Path(tmp_out_aa).read_text(encoding="utf-8") if Path(tmp_out_aa).exists() else ""
        parsed_aa = _parse_fasta_dict(aa_text) if aa_text.strip() else prot_aln
    finally:
        for p_tmp in (tmp_out_nt, tmp_out_aa, tmp_seq):
            if p_tmp:
                try:
                    Path(p_tmp).unlink()
                except Exception:
                    pass

    # Count '!' frameshift runs before replacing '!' -> '-' and verify lossless reconstruction
    converted: Dict[str, str] = {}
    for k, seq in parsed_nt.items():
        norm_seq = seq.replace("!", "-")
        converted[k] = norm_seq

    if stripped_spfx:
        for k_sp, spfx in list(stripped_spfx.items()):
            if k_sp not in converted:
                continue
            cur_s = converted[k_sp]
            stripped_s = cur_s.lstrip("-")
            n_lead = len(cur_s) - len(stripped_s)
            if n_lead < len(spfx):
                for ck in list(converted.keys()):
                    converted[ck] = "---" + converted[ck]
                for ak in list(parsed_aa.keys()):
                    parsed_aa[ak] = "-" + parsed_aa[ak]
                cur_s = converted[k_sp]
                stripped_s = cur_s.lstrip("-")
                n_lead = len(cur_s) - len(stripped_s)
            converted[k_sp] = ("-" * (n_lead - len(spfx))) + spfx + stripped_s

    for k, norm_seq in converted.items():
        expected_raw = aligned_body[k].replace("-", "") if k in aligned_body else frameshifted_seqs.get(k, "")
        if norm_seq.replace("-", "") != expected_raw:
            raise ExternalToolError(
                f"MACSE frameshift repair ({block_name}): lossless verification failed for '{k}'.",
                cmd=[macse_bin],
                returncode=0,
            )
        if k in frameshifted_seqs:
            qc_per_seq[k]["frameshifts"] = max(1, _count_frameshift_runs_macse(parsed_nt[k]))

    missing_keys = [
        k for k in clean_keys if k not in converted and aligned_body[k].replace("-", "")
    ] + [
        k for k in frameshifted_seqs if k not in converted and frameshifted_seqs[k]
    ]
    if missing_keys:
        raise ExternalToolError(
            f"MACSE frameshift repair ({block_name}): missing sequences in MACSE output: {missing_keys}.",
            cmd=[macse_bin],
            returncode=0,
        )

    # Remap stop_cols across any columns inserted by MACSE into aligned_body
    new_stop_cols = list(stop_cols)
    new_body_len = len(next(iter(converted.values()))) if converted else 0
    if stop_cols and clean_keys and all(k in converted for k in clean_keys):
        l_before = len(aligned_body[clean_keys[0]])
        old_to_new: Dict[int, int] = {}
        c_old = 0
        for c_new in range(new_body_len):
            if c_old < l_before and all(converted[cid][c_new] == aligned_body[cid][c_old] for cid in clean_keys):
                old_to_new[c_old] = c_new
                c_old += 1
        if len(old_to_new) == l_before:
            new_stop_cols = [old_to_new[c] for c in stop_cols if c in old_to_new]
        elif new_body_len >= 3:
            mapped_stop_cols: List[int] = []
            for c_stop in stop_cols:
                anchor_cid = next(
                    (
                        cid
                        for cid in clean_keys
                        if 0 <= c_stop < len(aligned_body[cid]) and aligned_body[cid][c_stop] != "-"
                    ),
                    None,
                )
                if anchor_cid is None:
                    mapped_stop_cols = []
                    break
                u_idx = sum(1 for i in range(c_stop) if aligned_body[anchor_cid][i] != "-")
                seen_u = 0
                found_c: Optional[int] = None
                for c_new, ch in enumerate(converted[anchor_cid]):
                    if ch != "-":
                        if seen_u == u_idx:
                            found_c = c_new
                            break
                        seen_u += 1
                if found_c is None:
                    mapped_stop_cols = []
                    break
                mapped_stop_cols.append(found_c)
            if len(mapped_stop_cols) == len(stop_cols):
                new_stop_cols = mapped_stop_cols
            elif (
                l_before >= 3
                and stop_cols == [l_before - 3, l_before - 2, l_before - 1]
            ):
                new_stop_cols = [new_body_len - 3, new_body_len - 2, new_body_len - 1]
        for k in frameshifted_seqs:
            if k in converted and len(new_stop_cols) == 3:
                st_tok = "".join(converted[k][c] for c in new_stop_cols)
                if "-" not in st_tok and is_stop_codon(st_tok, table=genetic_code, allow_ambiguous=True):
                    qc_per_seq[k]["has_terminal_stop"] = True

    return converted, new_body_len, new_stop_cols, parsed_aa


def _align_pair_protein_blosum62(p1: str, p2: str) -> Tuple[str, str]:
    """Pure-Python global Needleman-Wunsch alignment for two short protein sequences."""
    n, m = len(p1), len(p2)
    gap_p = -6
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    bt = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i * gap_p
        bt[i][0] = 1
    for j in range(1, m + 1):
        dp[0][j] = j * gap_p
        bt[0][j] = 2
    for i in range(1, n + 1):
        a1 = p1[i - 1]
        dp_i = dp[i]
        dp_prev = dp[i - 1]
        bt_i = bt[i]
        for j in range(1, m + 1):
            sc_diag = dp_prev[j - 1] + blosum62_score(a1, p2[j - 1])
            sc_up = dp_prev[j] + gap_p
            sc_left = dp_i[j - 1] + gap_p
            if sc_diag >= sc_up and sc_diag >= sc_left:
                dp_i[j] = sc_diag
                bt_i[j] = 0
            elif sc_up >= sc_left:
                dp_i[j] = sc_up
                bt_i[j] = 1
            else:
                dp_i[j] = sc_left
                bt_i[j] = 2
    a_out: List[str] = []
    b_out: List[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        op = bt[i][j]
        if op == 0 and i > 0 and j > 0:
            a_out.append(p1[i - 1])
            b_out.append(p2[j - 1])
            i -= 1
            j -= 1
        elif op == 1 and i > 0:
            a_out.append(p1[i - 1])
            b_out.append("-")
            i -= 1
        else:
            a_out.append("-")
            b_out.append(p2[j - 1])
            j -= 1
    return "".join(reversed(a_out)), "".join(reversed(b_out))


def _align_seam_proteins(
    prot_seqs: Dict[str, str],
    anc_id: str,
    mafft_bin: str = "mafft",
) -> Dict[str, str]:
    """Aligns short seam-window protein sequences (deduplicated, with pure-Python fallback)."""
    unique_map: Dict[str, str] = {}
    id_to_rep: Dict[str, str] = {}
    for k, p in prot_seqs.items():
        if p not in unique_map:
            unique_map[p] = k
        id_to_rep[k] = unique_map[p]
    if len(unique_map) <= 1:
        return dict(prot_seqs)

    rep_seqs = {rep_k: p for p, rep_k in unique_map.items()}
    resolved_mafft = resolve_executable(mafft_bin)
    if resolved_mafft:
        with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fasta") as f_in:
            for rk, rp in rep_seqs.items():
                f_in.write(f">{rk}\n{rp.replace('*', 'X')}\n")
            tmp_in = f_in.name
        cmd = [resolved_mafft, "--amino", "--quiet", "--localpair", "--maxiterate", "1000", "--thread", "1", tmp_in]
        try:
            proc = run_external_command(cmd, context="Split-codon seam protein alignment")
            rep_aln = _parse_fasta_dict(proc.stdout)
            if rep_aln and all(rk in rep_aln for rk in rep_seqs):
                rep_aln = _restore_masked_stars(rep_aln, rep_seqs)
                return {k: rep_aln[id_to_rep[k]] for k in prot_seqs}
        finally:
            try:
                Path(tmp_in).unlink()
            except Exception:
                pass

    # Pure-Python star-alignment fallback against anchor protein
    anc_rep = id_to_rep[anc_id]
    anc_prot = rep_seqs[anc_rep]
    anc_len = len(anc_prot)
    ins_slots: Dict[str, Dict[int, List[str]]] = {}
    ref_chars: Dict[str, Dict[int, str]] = {}
    for rk, rp in rep_seqs.items():
        if rk == anc_rep:
            continue
        aln_a, aln_b = _align_pair_protein_blosum62(anc_prot, rp)
        r_map: Dict[int, str] = {}
        i_map: Dict[int, List[str]] = defaultdict(list)
        anc_pos = 0
        for ca, cb in zip(aln_a, aln_b):
            if ca == "-":
                i_map[anc_pos].append(cb)
            else:
                anc_pos += 1
                r_map[anc_pos] = cb
        ins_slots[rk] = i_map
        ref_chars[rk] = r_map
    max_ins = [
        max((len(ins_slots[rk].get(slot, ())) for rk in ins_slots), default=0)
        for slot in range(anc_len + 1)
    ]
    rep_aln_fb: Dict[str, str] = {}
    for rk in rep_seqs:
        parts: List[str] = []
        if max_ins[0] > 0:
            ins0 = "".join(ins_slots.get(rk, {}).get(0, ()))
            parts.append(ins0.ljust(max_ins[0], "-"))
        for pos in range(1, anc_len + 1):
            parts.append(anc_prot[pos - 1] if rk == anc_rep else ref_chars[rk].get(pos, "-"))
            if max_ins[pos] > 0:
                ins_p = "".join(ins_slots.get(rk, {}).get(pos, ()))
                parts.append(ins_p.ljust(max_ins[pos], "-"))
        rep_aln_fb[rk] = "".join(parts)
    return {k: rep_aln_fb[id_to_rep[k]] for k in prot_seqs}


def _restore_ungapped_chars(aln_str: str, orig_ungapped: str) -> str:
    chars: List[str] = []
    pos = 0
    n_orig = len(orig_ungapped)
    for ch in aln_str:
        if ch == "-":
            chars.append("-")
        elif pos < n_orig:
            chars.append(orig_ungapped[pos])
            pos += 1
        else:
            chars.append(ch)
    return "".join(chars)


def _translate_codon_cols(nt_str: str, genetic_code: int) -> str:
    chars: List[str] = []
    for pos in range(0, len(nt_str) - (len(nt_str) % 3), 3):
        cod = nt_str[pos:pos + 3]
        if cod == "---":
            chars.append("-")
        elif "-" in cod:
            chars.append("X")
        else:
            chars.append(translate_codon(cod, table=genetic_code))
    return "".join(chars)


def reconcile_split_codon_seams(
    blocks: Optional[List[GenomeBlock]],
    aligned_blocks: List[AlignedBlock],
    genetic_code: int = 1,
    mafft_bin: str = "mafft",
    threads: int = 1,
) -> None:
    """
    Jointly reconciles split-codon seams (suffix_cols | prefix_cols) across adjacent
    continuous non-slippage CDS / CDS_OVERLAP blocks belonging to the same exon.
    """
    if len(aligned_blocks) < 2:
        return

    for j in range(len(aligned_blocks) - 1):
        left_ab = aligned_blocks[j]
        right_ab = aligned_blocks[j + 1]
        if left_ab.block_type not in ("CDS", "CDS_OVERLAP") or right_ab.block_type not in ("CDS", "CDS_OVERLAP"):
            continue
        if left_ab.strand != right_ab.strand or left_ab.strand not in (1, -1):
            continue
        strand = left_ab.strand
        left_m = left_ab.metrics if left_ab.metrics is not None else {}
        right_m = right_ab.metrics if right_ab.metrics is not None else {}
        if left_m.get("codon_fallback") or right_m.get("codon_fallback"):
            continue
        L_left = left_ab.aligned_length
        L_right = right_ab.aligned_length
        if L_left <= 0 or L_right <= 0:
            continue
        if strand == 1 and left_m.get("has_terminal_stop_col"):
            continue
        if strand == -1 and right_m.get("has_terminal_stop_col"):
            continue

        left_gb = blocks[j] if (blocks is not None and j < len(blocks)) else None
        right_gb = blocks[j + 1] if (blocks is not None and (j + 1) < len(blocks)) else None

        left_gene = str(
            left_m.get("priority_gene")
            or left_m.get("gene_name")
            or ((left_gb.metadata or {}).get("priority_gene") or (left_gb.metadata or {}).get("gene") if left_gb else "")
            or ""
        ).strip()
        right_gene = str(
            right_m.get("priority_gene")
            or right_m.get("gene_name")
            or ((right_gb.metadata or {}).get("priority_gene") or (right_gb.metadata or {}).get("gene") if right_gb else "")
            or ""
        ).strip()

        if left_gb is not None and right_gb is not None:
            lm = left_gb.metadata or {}
            rm = right_gb.metadata or {}
            l_fi, r_fi = lm.get("feat_idx"), rm.get("feat_idx")
            l_si = lm.get("priority_sub_idx" if left_gb.block_type == "CDS_OVERLAP" else "sub_idx", 0)
            r_si = rm.get("priority_sub_idx" if right_gb.block_type == "CDS_OVERLAP" else "sub_idx", 0)
            l_feat = lm.get("feature") or lm.get("union_rep_feat")
            r_feat = rm.get("feature") or rm.get("union_rep_feat")

            same_feat = l_fi is not None and l_fi == r_fi
            same_union = lm.get("union_cluster_id") is not None and lm.get("union_cluster_id") == rm.get("union_cluster_id")
            same_gene = bool(left_gene and right_gene and left_gene.lower() == right_gene.lower())
            if not (same_feat or same_union or same_gene):
                continue

            if l_si != r_si:
                if (l_feat is not None and l_feat.has_ribosomal_slippage) or (
                    r_feat is not None and r_feat.has_ribosomal_slippage
                ):
                    continue

            if not lm.get("ref_absent") and not rm.get("ref_absent"):
                if left_gb.ref_end != right_gb.ref_start:
                    continue
                if left_gb.ref_end > left_gb.ref_start and right_gb.ref_end > right_gb.ref_start:
                    if strand == 1:
                        exp_rf = (left_gb.reading_frame + (left_gb.ref_end - left_gb.ref_start)) % 3
                        if exp_rf != right_gb.reading_frame:
                            continue
                    else:
                        exp_lf = (right_gb.reading_frame + (right_gb.ref_end - right_gb.ref_start)) % 3
                        if exp_lf != left_gb.reading_frame:
                            continue

            shared_coord_keys = [
                k for k in left_gb.seq_coords
                if k in right_gb.seq_coords and (left_gb.sequences.get(k) or right_gb.sequences.get(k))
            ]
            if shared_coord_keys:
                if any(abs(left_gb.seq_coords[k][1] - right_gb.seq_coords[k][0]) != 0 for k in shared_coord_keys):
                    continue
        else:
            if not (left_gene and right_gene and left_gene.lower() == right_gene.lower()):
                continue
            if (
                left_ab.ref_end > left_ab.ref_start
                and right_ab.ref_end > right_ab.ref_start
            ):
                if left_ab.ref_end != right_ab.ref_start:
                    continue
                if strand == 1:
                    if ((left_ab.reading_frame + (left_ab.ref_end - left_ab.ref_start)) % 3) != right_ab.reading_frame:
                        continue
                else:
                    if ((right_ab.reading_frame + (right_ab.ref_end - right_ab.ref_start)) % 3) != left_ab.reading_frame:
                        continue

        left_sfx_total = int(left_m.get("suffix_cols", 0))
        right_pfx_total = int(right_m.get("prefix_cols", 0))
        if left_sfx_total == 0 and right_pfx_total == 0:
            continue

        left_pfx_total = int(left_m.get("prefix_cols", 0))
        right_sfx_total = int(right_m.get("suffix_cols", 0))
        left_c4 = {int(c) for c in (left_m.get("case4_insertion_cols") or ())}
        right_c4 = {int(c) for c in (right_m.get("case4_insertion_cols") or ())}
        left_stops = {int(c) for c in (left_m.get("stop_cols") or ())}
        right_stops = {int(c) for c in (right_m.get("stop_cols") or ())}

        left_body_start = left_pfx_total
        left_body_end = max(left_body_start, L_left - left_sfx_total)
        right_body_start = right_pfx_total
        right_body_end = max(right_body_start, L_right - right_sfx_total)

        left_sfx_cols = [c for c in range(left_body_end, L_left) if c not in left_c4]
        left_tail_c4_cols = [c for c in range(left_body_end, L_left) if c in left_c4]
        right_pfx_cols = [c for c in range(0, right_body_start) if c not in right_c4]
        right_head_c4_cols = [c for c in range(0, right_body_start) if c in right_c4]

        n_lsfx = len(left_sfx_cols)
        n_rpfx = len(right_pfx_cols)
        if n_lsfx == 0 and n_rpfx == 0:
            continue

        left_qc = left_m.get("qc_per_seq") or {}
        right_qc = right_m.get("qc_per_seq") or {}
        all_rids = list(dict.fromkeys(list(left_ab.aligned_seqs.keys()) + list(right_ab.aligned_seqs.keys())))
        if not all_rids:
            continue

        if left_gb is None or right_gb is None:
            # Verify no slippage/intron gap in AlignedBlock-only mode using qc_per_seq coordinates
            slip_or_gap = False
            for k in all_rids:
                lq = left_qc.get(k, {})
                rq = right_qc.get(k, {})
                if "seq_end" in lq and "seq_start" in rq:
                    l_s_end = int(lq["seq_end"])
                    r_s_start = int(rq["seq_start"])
                    if l_s_end != r_s_start and (
                        left_ab.aligned_seqs.get(k, "").replace("-", "")
                        or right_ab.aligned_seqs.get(k, "").replace("-", "")
                    ):
                        slip_or_gap = True
                        break
            if slip_or_gap:
                continue

        l_binfo_map = (left_gb.metadata or {}).get("boundary_info", {}) if left_gb else {}
        r_binfo_map = (right_gb.metadata or {}).get("boundary_info", {}) if right_gb else {}

        eligible: List[str] = []
        edge_counts: Dict[str, Tuple[int, int]] = {}
        needs_reconcile = (n_lsfx + n_rpfx) % 3 != 0

        for k in all_rids:
            l_seq = left_ab.aligned_seqs.get(k, "-" * L_left)
            r_seq = right_ab.aligned_seqs.get(k, "-" * L_right)
            l_ug = l_seq.replace("-", "")
            r_ug = r_seq.replace("-", "")
            if not l_ug or not r_ug:
                continue
            lq = left_qc.get(k, {})
            rq = right_qc.get(k, {})
            l_cls = lq.get("classification", "INTACT")
            r_cls = rq.get("classification", "INTACT")
            if l_cls not in ("INTACT", "PREMATURE_STOP") or r_cls not in ("INTACT", "PREMATURE_STOP"):
                continue
            if lq.get("boundary_source") == "OWN_CDS_SPLIT" or rq.get("boundary_source") == "OWN_CDS_SPLIT":
                continue
            l_bi = l_binfo_map.get(k, {})
            r_bi = r_binfo_map.get(k, {})
            if l_bi.get("is_split_gene") or r_bi.get("is_split_gene"):
                continue
            if l_bi.get("lacks_priority_union_gene") or r_bi.get("lacks_priority_union_gene"):
                continue

            n_l = sum(1 for c in left_sfx_cols if l_seq[c] != "-")
            n_r = sum(1 for c in right_pfx_cols if r_seq[c] != "-")
            if (n_l + n_r) % 3 != 0:
                continue
            eligible.append(k)
            edge_counts[k] = (n_l, n_r)
            total_seam_cols = n_lsfx + n_rpfx
            seam_bases = n_l + n_r
            if 0 < seam_bases < total_seam_cols:
                needs_reconcile = True

        if not needs_reconcile or not eligible:
            continue

        # Determine target split phase (tgt_sfx, tgt_pfx) from modal highest-tier intact carrier
        def _carrier_tier_group(
            rid: str,
            _lqc: Dict[str, Dict[str, Any]] = left_qc,
            _rqc: Dict[str, Dict[str, Any]] = right_qc,
        ) -> int:
            ls = str(_lqc.get(rid, {}).get("boundary_source", ""))
            rs = str(_rqc.get(rid, {}).get("boundary_source", ""))
            if ls in ("REFERENCE", "OWN_CDS") and rs in ("REFERENCE", "OWN_CDS"):
                return 2
            if ls in ("REFERENCE", "OWN_CDS", "MINIPROT", "CODON_SNAPPED") and rs in (
                "REFERENCE",
                "OWN_CDS",
                "MINIPROT",
                "CODON_SNAPPED",
            ):
                return 1
            return 0

        best_tg = max(_carrier_tier_group(k) for k in eligible)
        tg_carriers = [k for k in eligible if _carrier_tier_group(k) == best_tg]
        nonzero_pairs: Dict[Tuple[int, int], int] = defaultdict(int)
        zero_count = 0
        ref_pair_bonus: Dict[Tuple[int, int], int] = defaultdict(int)
        for k in tg_carriers:
            nl, nr = edge_counts[k]
            if nl == 0 and nr == 0:
                zero_count += 1
            elif nl + nr == 3:
                nonzero_pairs[(nl, nr)] += 1
                if (
                    left_qc.get(k, {}).get("boundary_source") == "REFERENCE"
                    or right_qc.get(k, {}).get("boundary_source") == "REFERENCE"
                ):
                    ref_pair_bonus[(nl, nr)] += 1

        if nonzero_pairs:
            tgt_sfx, tgt_pfx = max(
                nonzero_pairs.keys(),
                key=lambda pr: (nonzero_pairs[pr], ref_pair_bonus[pr], pr[0] == n_lsfx),
            )
        elif zero_count > 0:
            tgt_sfx, tgt_pfx = 0, 0
        else:
            continue

        # Collect up to K=3 contiguous body codon triplets adjacent to the seam,
        # stopping before any case4_insertion_cols or stop_cols so their indices stay clean.
        max_k_codons = 3
        left_win_start = left_body_end
        k_left_taken = 0
        pos_l = left_body_end
        while k_left_taken < max_k_codons and pos_l - 3 >= left_body_start:
            trip = (pos_l - 3, pos_l - 2, pos_l - 1)
            if any(c in left_c4 or c in left_stops for c in trip):
                break
            left_win_start = pos_l - 3
            pos_l -= 3
            k_left_taken += 1

        right_win_end = right_body_start
        k_right_taken = 0
        pos_r = right_body_start
        while k_right_taken < max_k_codons and pos_r + 3 <= right_body_end:
            trip = (pos_r, pos_r + 1, pos_r + 2)
            if any(c in right_c4 or c in right_stops for c in trip):
                break
            right_win_end = pos_r + 3
            pos_r += 3
            k_right_taken += 1

        left_win_body_cols = list(range(left_win_start, left_body_end))
        right_win_body_cols = list(range(right_body_start, right_win_end))
        left_replace_cols = left_win_body_cols + left_sfx_cols
        right_replace_cols = right_pfx_cols + right_win_body_cols

        seam_carriers: List[str] = []
        bio_seam_nt: Dict[str, str] = {}
        orig_seam_raw: Dict[str, str] = {}
        left_raw_map: Dict[str, str] = {}
        right_raw_map: Dict[str, str] = {}
        bio_5p_len: Dict[str, int] = {}

        for k in eligible:
            l_seq = left_ab.aligned_seqs.get(k, "-" * L_left)
            r_seq = right_ab.aligned_seqs.get(k, "-" * L_right)
            l_raw_k = "".join(l_seq[c] for c in left_replace_cols).replace("-", "")
            r_raw_k = "".join(r_seq[c] for c in right_replace_cols).replace("-", "")
            comb_k = l_raw_k + r_raw_k
            if not comb_k or len(comb_k) % 3 != 0:
                continue
            seam_carriers.append(k)
            left_raw_map[k] = l_raw_k
            right_raw_map[k] = r_raw_k
            orig_seam_raw[k] = comb_k
            if strand == 1:
                bio_seam_nt[k] = comb_k.upper().replace("U", "T")
                bio_5p_len[k] = len(l_raw_k)
            else:
                bio_seam_nt[k] = reverse_complement(comb_k).upper().replace("U", "T")
                bio_5p_len[k] = len(r_raw_k)

        if not seam_carriers:
            continue

        # Select anchor carrier matching (tgt_sfx, tgt_pfx)
        anc_candidates = [
            k for k in seam_carriers
            if edge_counts[k] == (tgt_sfx, tgt_pfx)
            and (
                (tgt_sfx == 0 and tgt_pfx == 0)
                or (bio_5p_len[k] > 0 and (len(bio_seam_nt[k]) - bio_5p_len[k]) > 0)
            )
        ]
        if not anc_candidates:
            anc_candidates = [k for k in seam_carriers if edge_counts[k] == (tgt_sfx, tgt_pfx)]
        if not anc_candidates:
            continue
        anc_id = max(
            anc_candidates,
            key=lambda k: (
                _carrier_tier_group(k),
                1 if left_qc.get(k, {}).get("boundary_source") == "REFERENCE" else 0,
                len(bio_seam_nt[k]),
            ),
        )

        # Codon-align the seam window in biological 5'->3' order
        if len(set(bio_seam_nt.values())) <= 1:
            bio_seam_aln = dict(bio_seam_nt)
        else:
            prot_map = {
                k: translate_dna(nt_s, table=genetic_code, allow_partial=False)
                for k, nt_s in bio_seam_nt.items()
            }
            prot_aln = _align_seam_proteins(prot_map, anc_id=anc_id, mafft_bin=mafft_bin)
            bio_seam_aln, _ = align_codons_with_gaps(prot_aln, bio_seam_nt)

        bio_win_len = len(next(iter(bio_seam_aln.values())))
        bio_tgt_5p_sfx = tgt_sfx if strand == 1 else tgt_pfx
        bio_tgt_3p_pfx = tgt_pfx if strand == 1 else tgt_sfx

        # Locate split column immediately after bio_5p_len[anc_id]-th non-gap base of anc_id
        target_5p_bases = bio_5p_len[anc_id]
        if target_5p_bases == 0:
            bio_split_col = 0
        else:
            seen_b = 0
            bio_split_col = bio_win_len
            for ci, ch in enumerate(bio_seam_aln[anc_id]):
                if ch != "-":
                    seen_b += 1
                    if seen_b == target_5p_bases:
                        bio_split_col = ci + 1
                        break

        if (bio_split_col % 3) != bio_tgt_5p_sfx or ((bio_win_len - bio_split_col) % 3) != bio_tgt_3p_pfx:
            continue

        new_left_seam: Dict[str, str] = {}
        new_right_seam: Dict[str, str] = {}
        for k in seam_carriers:
            b_aln = bio_seam_aln[k]
            b_5p = b_aln[:bio_split_col]
            b_3p = b_aln[bio_split_col:]
            if strand == 1:
                gen_l, gen_r = b_5p, b_3p
            else:
                gen_l = reverse_complement(b_3p)
                gen_r = reverse_complement(b_5p)
            n_l_new = len(gen_l.replace("-", ""))
            orig_k = orig_seam_raw[k]
            new_left_seam[k] = _restore_ungapped_chars(gen_l, orig_k[:n_l_new])
            new_right_seam[k] = _restore_ungapped_chars(gen_r, orig_k[n_l_new:])

        new_left_win_len = (bio_win_len - bio_split_col) if strand == -1 else bio_split_col
        new_right_win_len = bio_split_col if strand == -1 else (bio_win_len - bio_split_col)

        # Preserve non-seam_carriers 100% losslessly
        extra_left = 0
        extra_right = 0
        non_seam_left_raw: Dict[str, str] = {}
        non_seam_right_raw: Dict[str, str] = {}
        for k in all_rids:
            if k in new_left_seam:
                continue
            l_seq = left_ab.aligned_seqs.get(k, "-" * L_left)
            r_seq = right_ab.aligned_seqs.get(k, "-" * L_right)
            lr = "".join(l_seq[c] for c in left_replace_cols).replace("-", "")
            rr = "".join(r_seq[c] for c in right_replace_cols).replace("-", "")
            non_seam_left_raw[k] = lr
            non_seam_right_raw[k] = rr
            if len(lr) > new_left_win_len:
                extra_left = max(extra_left, len(lr) - new_left_win_len)
            if len(rr) > new_right_win_len:
                extra_right = max(extra_right, len(rr) - new_right_win_len)

        for k in all_rids:
            if k in new_left_seam:
                if extra_left > 0:
                    new_left_seam[k] = ("-" * extra_left) + new_left_seam[k]
                if extra_right > 0:
                    new_right_seam[k] = new_right_seam[k] + ("-" * extra_right)
            else:
                lr = non_seam_left_raw[k]
                rr = non_seam_right_raw[k]
                new_left_seam[k] = lr.ljust(extra_left + new_left_win_len, "-")
                new_right_seam[k] = rr.rjust(new_right_win_len + extra_right, "-")

        # Rebuild left_ab and right_ab aligned_seqs and update all indices/metrics
        new_left_aligned: Dict[str, str] = {}
        new_right_aligned: Dict[str, str] = {}
        for k in all_rids:
            old_l = left_ab.aligned_seqs.get(k, "-" * L_left)
            old_r = right_ab.aligned_seqs.get(k, "-" * L_right)
            tail_c4_s = "".join(old_l[c] for c in left_tail_c4_cols)
            head_c4_s = "".join(old_r[c] for c in right_head_c4_cols)
            nl_s = old_l[:left_win_start] + new_left_seam[k] + tail_c4_s
            nr_s = head_c4_s + new_right_seam[k] + old_r[right_win_end:]
            if nl_s.replace("-", "") + nr_s.replace("-", "") != old_l.replace("-", "") + old_r.replace("-", ""):
                raise AssertionError(
                    f"Split-codon seam reconciliation lossless check failed for '{k}' "
                    f"at '{left_ab.name}' | '{right_ab.name}'."
                )
            if k in left_ab.aligned_seqs:
                new_left_aligned[k] = nl_s
            if k in right_ab.aligned_seqs:
                new_right_aligned[k] = nr_s

        new_L_left = left_win_start + extra_left + new_left_win_len + len(left_tail_c4_cols)
        new_L_right = len(right_head_c4_cols) + new_right_win_len + extra_right + (L_right - right_win_end)

        left_ab.aligned_seqs = new_left_aligned
        left_ab.aligned_length = new_L_left
        right_ab.aligned_seqs = new_right_aligned
        right_ab.aligned_length = new_L_right

        # Update case4_insertion_cols & stop_cols & prefix/suffix/reading_frame
        new_left_c4 = [c for c in left_c4 if c < left_win_start]
        for idx_el in range(extra_left):
            new_left_c4.append(left_win_start + idx_el)
        tail_c4_base = left_win_start + extra_left + new_left_win_len
        for idx_tc in range(len(left_tail_c4_cols)):
            new_left_c4.append(tail_c4_base + idx_tc)
        left_m["case4_insertion_cols"] = sorted(new_left_c4)
        left_m["suffix_cols"] = tgt_sfx + len(left_tail_c4_cols)

        delta_right = (len(right_head_c4_cols) + new_right_win_len + extra_right) - right_win_end
        new_right_c4: List[int] = list(range(len(right_head_c4_cols)))
        extra_r_base = len(right_head_c4_cols) + new_right_win_len
        for idx_er in range(extra_right):
            new_right_c4.append(extra_r_base + idx_er)
        for c in right_c4:
            if c >= right_win_end:
                new_right_c4.append(c + delta_right)
        right_m["case4_insertion_cols"] = sorted(new_right_c4)
        if "stop_cols" in right_m:
            right_m["stop_cols"] = [c + delta_right for c in right_stops if c >= right_win_end]
        right_m["prefix_cols"] = len(right_head_c4_cols) + tgt_pfx

        if strand == 1:
            new_r_rf = (3 - tgt_pfx) % 3
            right_ab.reading_frame = new_r_rf
            right_m["reading_frame"] = new_r_rf
            if right_gb is not None:
                right_gb.reading_frame = new_r_rf
        else:
            new_l_rf = (3 - tgt_sfx) % 3
            left_ab.reading_frame = new_l_rf
            left_m["reading_frame"] = new_l_rf
            if left_gb is not None:
                left_gb.reading_frame = new_l_rf

        # Update protein_seqs so protein_seqs remains synchronized with body columns
        k_left_new_codons = (new_left_win_len - tgt_sfx) // 3
        k_right_new_codons = (new_right_win_len - tgt_pfx) // 3
        if left_ab.protein_seqs is not None:
            for k, old_p in list(left_ab.protein_seqs.items()):
                l_seam_str = new_left_seam.get(k, "")
                l_body_nt = l_seam_str[extra_left: extra_left + 3 * k_left_new_codons]
                if strand == -1:
                    l_body_nt = reverse_complement(l_body_nt)
                    new_p_seg = _translate_codon_cols(l_body_nt, genetic_code)
                    left_ab.protein_seqs[k] = new_p_seg + old_p[k_left_taken:]
                else:
                    new_p_seg = _translate_codon_cols(l_body_nt, genetic_code)
                    end_keep = len(old_p) - k_left_taken if k_left_taken > 0 else len(old_p)
                    left_ab.protein_seqs[k] = old_p[:end_keep] + new_p_seg
        if right_ab.protein_seqs is not None:
            for k, old_p in list(right_ab.protein_seqs.items()):
                r_seam_str = new_right_seam.get(k, "")
                r_body_nt = r_seam_str[tgt_pfx: tgt_pfx + 3 * k_right_new_codons]
                if strand == -1:
                    r_body_nt = reverse_complement(r_body_nt)
                    new_p_seg = _translate_codon_cols(r_body_nt, genetic_code)
                    end_keep = len(old_p) - k_right_taken if k_right_taken > 0 else len(old_p)
                    right_ab.protein_seqs[k] = old_p[:end_keep] + new_p_seg
                else:
                    new_p_seg = _translate_codon_cols(r_body_nt, genetic_code)
                    right_ab.protein_seqs[k] = new_p_seg + old_p[k_right_taken:]

        # Update per-sequence seq_coords, seq_frames, boundary_info, and qc_per_seq
        for k in seam_carriers:
            old_l_len = len(left_raw_map[k])
            new_l_len = len(new_left_seam[k].replace("-", ""))
            shift_to_right = old_l_len - new_l_len

            if k in left_qc:
                left_qc[k]["seq_nt_len"] = len(left_ab.aligned_seqs.get(k, "").replace("-", ""))
                if "seq_end" in left_qc[k]:
                    left_qc[k]["seq_end"] = int(left_qc[k]["seq_end"]) - shift_to_right
                if strand == -1:
                    old_cf = int(left_qc[k].get("chosen_frame", left_ab.reading_frame))
                    left_qc[k]["chosen_frame"] = (old_cf + shift_to_right) % 3
            if k in right_qc:
                right_qc[k]["seq_nt_len"] = len(right_ab.aligned_seqs.get(k, "").replace("-", ""))
                if "seq_start" in right_qc[k]:
                    right_qc[k]["seq_start"] = int(right_qc[k]["seq_start"]) - shift_to_right
                if strand == 1:
                    old_cf = int(right_qc[k].get("chosen_frame", right_ab.reading_frame))
                    right_qc[k]["chosen_frame"] = (old_cf - shift_to_right) % 3

            if left_gb is not None and right_gb is not None:
                left_gb.sequences[k] = left_ab.aligned_seqs.get(k, "").replace("-", "")
                right_gb.sequences[k] = right_ab.aligned_seqs.get(k, "").replace("-", "")
                if k in left_gb.seq_coords:
                    l_qs, l_qe = left_gb.seq_coords[k]
                    left_gb.seq_coords[k] = (l_qs, l_qe - shift_to_right)
                    if k in l_binfo_map:
                        l_binfo_map[k]["resolved_span"] = left_gb.seq_coords[k]
                if k in right_gb.seq_coords:
                    r_qs, r_qe = right_gb.seq_coords[k]
                    right_gb.seq_coords[k] = (r_qs - shift_to_right, r_qe)
                    if k in r_binfo_map:
                        r_binfo_map[k]["resolved_span"] = right_gb.seq_coords[k]
                if strand == 1:
                    old_rf = right_gb.seq_frames.get(k, right_gb.reading_frame)
                    right_gb.seq_frames[k] = (old_rf - shift_to_right) % 3
                else:
                    old_lf = left_gb.seq_frames.get(k, left_gb.reading_frame)
                    left_gb.seq_frames[k] = (old_lf + shift_to_right) % 3

        left_ab.metrics = left_m
        right_ab.metrics = right_m


def align_block(
    block: GenomeBlock,
    mafft_bin: str = "mafft",
    genetic_code: int = 1,
    algorithm: str = "auto",
    extra_flags: Optional[List[str]] = None,
    threads: int = 1,
    frameshift_backend: str = "builtin",
    macse_bin: str = "macse",
    accuracy: str = "default",
    protein_aligner: str = "mafft",
    famsa_bin: str = "famsa",
    scale_mode: bool = False,
    core_size: int = 100,
    core_ids: Optional[Set[str]] = None,
    _timing_acc: Optional[Dict[str, Any]] = None,
) -> AlignedBlock:
    """Dispatches a GenomeBlock to the appropriate aligner based on its type."""
    if block.block_type in ("CDS", "CDS_OVERLAP"):
        kwargs: Dict[str, Any] = {}
        if frameshift_backend != "builtin":
            kwargs["frameshift_backend"] = frameshift_backend
        if macse_bin != "macse":
            kwargs["macse_bin"] = macse_bin
        if accuracy != "default":
            kwargs["accuracy"] = accuracy
        if protein_aligner != "mafft":
            kwargs["protein_aligner"] = protein_aligner
        if famsa_bin != "famsa":
            kwargs["famsa_bin"] = famsa_bin
        if scale_mode:
            kwargs["scale_mode"] = scale_mode
            kwargs["core_size"] = core_size
            kwargs["core_ids"] = core_ids
        if _timing_acc is not None:
            kwargs["_timing_acc"] = _timing_acc
        return align_codon_block(
            block,
            mafft_bin=mafft_bin,
            genetic_code=genetic_code,
            algorithm=algorithm,
            extra_flags=extra_flags,
            threads=threads,
            **kwargs,
        )
    else:
        nc_kwargs: Dict[str, Any] = {}
        if accuracy != "default":
            nc_kwargs["accuracy"] = accuracy
        if scale_mode:
            nc_kwargs["scale_mode"] = scale_mode
            nc_kwargs["core_size"] = core_size
            nc_kwargs["core_ids"] = core_ids
        return align_nucleotide_block(
            block,
            mafft_bin=mafft_bin,
            algorithm=algorithm,
            extra_flags=extra_flags,
            threads=threads,
            **nc_kwargs,
        )


def align_all_blocks_parallel(
    blocks: List[GenomeBlock],
    threads: int = 4,
    mafft_bin: str = "mafft",
    genetic_code: int = 1,
    algorithm: str = "auto",
    frameshift_backend: str = "builtin",
    macse_bin: str = "macse",
    accuracy: str = "default",
    protein_aligner: str = "mafft",
    famsa_bin: str = "famsa",
    scale_mode: bool = False,
    core_size: int = 100,
    core_ids: Optional[Set[str]] = None,
    _timing_out: Optional[Dict[str, Any]] = None,
) -> List[AlignedBlock]:
    """
    Aligns all blocks largest-first with proportional MAFFT --thread allocation
    under a deadlock-free thread-budget Condition. Maintains original block order.
    """
    if not blocks:
        return []

    t_wall_0 = time.perf_counter()
    timing_acc: Optional[Dict[str, Any]] = (
        {"lock": threading.Lock(), "frameshift_dp_thread_sec": 0.0, "frameshift_intervals": []}
        if _timing_out is not None
        else None
    )

    def _finalize_timing() -> None:
        if _timing_out is None or timing_acc is None:
            return
        wall_sec = max(0.0, time.perf_counter() - t_wall_0)
        fs_thread_sec = timing_acc["frameshift_dp_thread_sec"]
        fs_wall_equiv = min(wall_sec, _merge_time_intervals_sec(timing_acc["frameshift_intervals"]))
        _timing_out["block_msa_wall_sec"] = _timing_out.get("block_msa_wall_sec", 0.0) + wall_sec
        _timing_out["frameshift_dp_thread_sec"] = _timing_out.get("frameshift_dp_thread_sec", 0.0) + fs_thread_sec
        _timing_out["frameshift_dp_wall_sec"] = _timing_out.get("frameshift_dp_wall_sec", 0.0) + fs_wall_equiv

    total_threads = max(1, threads)
    work: List[int] = []
    is_heavy: List[bool] = []
    for b in blocks:
        active = [v for v in b.sequences.values() if v]
        if len(set(active)) <= 1:
            work.append(0)
            is_heavy.append(False)
        else:
            work.append(sum(len(v) for v in active))
            max_seq_l = max((len(v) for v in active), default=0)
            is_heavy.append(len(active) >= 40 and max_seq_l > 3000)

    extra_kw: Dict[str, Any] = {}
    if frameshift_backend != "builtin":
        extra_kw["frameshift_backend"] = frameshift_backend
    if macse_bin != "macse":
        extra_kw["macse_bin"] = macse_bin
    if accuracy != "default":
        extra_kw["accuracy"] = accuracy
    if protein_aligner != "mafft":
        extra_kw["protein_aligner"] = protein_aligner
    if famsa_bin != "famsa":
        extra_kw["famsa_bin"] = famsa_bin
    if scale_mode:
        extra_kw["scale_mode"] = scale_mode
        extra_kw["core_size"] = core_size
        extra_kw["core_ids"] = core_ids
    if timing_acc is not None:
        extra_kw["_timing_acc"] = timing_acc

    if len(blocks) == 1:
        res_single = [
            align_block(
                blocks[0],
                mafft_bin=mafft_bin,
                genetic_code=genetic_code,
                algorithm=algorithm,
                threads=total_threads,
                **extra_kw,
            )
        ]
        _finalize_timing()
        return res_single

    order = sorted(range(len(blocks)), key=lambda i: (-work[i], i))
    total_work = sum(work)
    k_alloc: List[int] = []
    for w in work:
        if w == 0 or total_work == 0 or total_threads == 1:
            k_alloc.append(1)
        else:
            k_alloc.append(max(1, min(total_threads, round((w / total_work) * total_threads))))

    if total_threads == 1:
        aligned_blocks: List[Optional[AlignedBlock]] = [None] * len(blocks)
        for idx in order:
            aligned_blocks[idx] = align_block(
                blocks[idx],
                mafft_bin=mafft_bin,
                genetic_code=genetic_code,
                algorithm=algorithm,
                threads=1,
                **extra_kw,
            )
        res_list = [b for b in aligned_blocks if b is not None]
        reconcile_split_codon_seams(
            blocks,
            res_list,
            genetic_code=genetic_code,
            mafft_bin=mafft_bin,
            threads=1,
        )
        _finalize_timing()
        return res_list

    aligned_blocks = [None] * len(blocks)
    budget_cond = threading.Condition()
    avail_threads = total_threads
    max_heavy = 1 if total_threads <= 4 else max(1, total_threads // 4)
    heavy_sem = threading.Semaphore(max_heavy)

    def _run_block(idx: int) -> AlignedBlock:
        nonlocal avail_threads
        b = blocks[idx]
        heavy = is_heavy[idx]
        need = 1 if work[idx] == 0 else k_alloc[idx]
        if heavy:
            heavy_sem.acquire()
        try:
            with budget_cond:
                while avail_threads < need:
                    budget_cond.wait()
                avail_threads -= need
            try:
                return align_block(
                    b,
                    mafft_bin=mafft_bin,
                    genetic_code=genetic_code,
                    algorithm=algorithm,
                    threads=need,
                    **extra_kw,
                )
            finally:
                with budget_cond:
                    avail_threads += need
                    budget_cond.notify_all()
        finally:
            if heavy:
                heavy_sem.release()

    max_workers = min(total_threads, len(blocks))
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_idx = {
            executor.submit(_run_block, idx): idx
            for idx in order
        }
        for future in concurrent.futures.as_completed(future_to_idx):
            idx = future_to_idx[future]
            aligned_blocks[idx] = future.result()

    res_list = [b for b in aligned_blocks if b is not None]
    reconcile_split_codon_seams(
        blocks,
        res_list,
        genetic_code=genetic_code,
        mafft_bin=mafft_bin,
        threads=total_threads,
    )
    _finalize_timing()
    return res_list


def refine_block_boundaries_pass2(
    blocks: List[GenomeBlock],
    aligned_blocks: List[AlignedBlock],
    threads: int = 4,
    mafft_bin: str = "mafft",
    genetic_code: int = 1,
    algorithm: str = "auto",
    frameshift_backend: str = "builtin",
    macse_bin: str = "macse",
    accuracy: str = "default",
    protein_aligner: str = "mafft",
    famsa_bin: str = "famsa",
    scale_mode: bool = False,
    core_size: int = 100,
    core_ids: Optional[Set[str]] = None,
    _timing_out: Optional[Dict[str, Any]] = None,
) -> Tuple[List[GenomeBlock], List[AlignedBlock]]:
    """
    Pass-2 stop-column boundary refinement (--refine-boundaries).
    Reconciles Case-1 3' overrun tails and 3' underruns (where <= 30 nt pull from
    an adjacent non-overlap NON_CODING block reaches an in-frame terminal stop)
    losslessly and re-aligns only dirty block pairs.
    """
    t_p2_0 = time.perf_counter()
    dirty_indices: Set[int] = set()
    num_blocks = len(blocks)

    for j in range(num_blocks):
        blk = blocks[j]
        if blk.block_type not in ("CDS", "CDS_OVERLAP"):
            continue

        aln_b = aligned_blocks[j]
        metrics = aln_b.metrics or {}
        binfo_map = blk.metadata.setdefault("boundary_info", {})
        overrun_tails: Dict[str, str] = metrics.get("overrun_tails", {})
        qc_per_seq: Dict[str, Dict[str, Any]] = metrics.get("qc_per_seq", {})
        has_stop_col = bool(metrics.get("has_terminal_stop_col"))

        if blk.strand == -1:
            if j == 0:
                continue
            prev = blocks[j - 1]
            if prev.block_type != "NON_CODING" or prev.metadata.get("overlapping_genes"):
                continue

            # 1. Reconcile Case-1 overrun tails into upstream (3' coding) NON_CODING block
            for rid, tail in overrun_tails.items():
                if not tail:
                    continue
                cur_seq = blk.sequences.get(rid, "")
                if not cur_seq.startswith(tail):
                    continue
                n_trim = len(tail)
                qs, qe = blk.seq_coords[rid]
                p_qs, p_qe = prev.seq_coords[rid]
                new_qs = qs + n_trim
                if new_qs > qe or p_qe != qs:
                    continue
                blk.seq_coords[rid] = (new_qs, qe)
                blk.sequences[rid] = cur_seq[n_trim:]
                prev.seq_coords[rid] = (p_qs, new_qs)
                prev.sequences[rid] = prev.sequences.get(rid, "") + tail
                if rid in binfo_map:
                    binfo_map[rid]["resolved_span"] = (new_qs, qe)
                    binfo_map[rid]["boundary_refined"] = True
                    binfo_map[rid]["overrun_trimmed_nt_pass1"] = n_trim
                    if binfo_map[rid].get("own_start") is not None:
                        binfo_map[rid]["delta_3p"] = new_qs - binfo_map[rid]["own_start"]
                    if binfo_map[rid].get("lifted_span") is not None:
                        binfo_map[rid]["liftover_delta_3p"] = binfo_map[rid]["lifted_span"][0] - new_qs
                dirty_indices.add(j)
                dirty_indices.add(j - 1)

            # 2. Reconcile 3' underruns when cohort has a terminal stop column
            if has_stop_col:
                for rid, qc in qc_per_seq.items():
                    if rid in overrun_tails:
                        continue
                    if qc.get("has_terminal_stop"):
                        continue
                    if qc.get("classification") not in ("INTACT", "PREMATURE_STOP"):
                        continue
                    binfo = binfo_map.get(rid, {})
                    if binfo.get("own_cds_matched"):
                        continue
                    cur_seq = blk.sequences.get(rid, "")
                    prev_seq = prev.sequences.get(rid, "")
                    if not cur_seq or not prev_seq:
                        continue

                    chosen_frame = qc.get("chosen_frame", blk.seq_frames.get(rid, blk.reading_frame)) % 3
                    pfx_len = (3 - chosen_frame) % 3
                    max_pull = min(30, len(prev_seq))
                    found_pull: Optional[int] = None
                    for pull_nt in range(1, max_pull + 1):
                        cand_rc = reverse_complement(prev_seq[-pull_nt:] + cur_seq)
                        body = cand_rc[pfx_len:]
                        if len(body) >= 3 and len(body) % 3 == 0:
                            if is_stop_codon(body[-3:], table=genetic_code, allow_ambiguous=True):
                                body_stops = translate_dna(body[:-3], table=genetic_code, allow_partial=False).count("*")
                                if body_stops == qc.get("internal_stops", 0):
                                    found_pull = pull_nt
                                    break

                    if found_pull is not None:
                        qs, qe = blk.seq_coords[rid]
                        p_qs, p_qe = prev.seq_coords[rid]
                        new_qs = qs - found_pull
                        if p_qe != qs or new_qs < p_qs:
                            continue
                        blk.seq_coords[rid] = (new_qs, qe)
                        blk.sequences[rid] = prev_seq[-found_pull:] + cur_seq
                        prev.seq_coords[rid] = (p_qs, new_qs)
                        prev.sequences[rid] = prev_seq[:-found_pull]
                        if rid in binfo_map:
                            binfo_map[rid]["resolved_span"] = (new_qs, qe)
                            binfo_map[rid]["boundary_refined"] = True
                            if binfo_map[rid].get("own_start") is not None:
                                binfo_map[rid]["delta_3p"] = new_qs - binfo_map[rid]["own_start"]
                            if binfo_map[rid].get("lifted_span") is not None:
                                binfo_map[rid]["liftover_delta_3p"] = binfo_map[rid]["lifted_span"][0] - new_qs
                        dirty_indices.add(j)
                        dirty_indices.add(j - 1)
            continue

        if j + 1 >= num_blocks:
            continue
        nxt = blocks[j + 1]
        if nxt.block_type != "NON_CODING" or nxt.metadata.get("overlapping_genes"):
            continue

        # 1. Reconcile Case-1 overrun tails into downstream NON_CODING block
        for rid, tail in overrun_tails.items():
            if not tail:
                continue
            cur_seq = blk.sequences.get(rid, "")
            if not cur_seq.endswith(tail):
                continue
            n_trim = len(tail)
            qs, qe = blk.seq_coords[rid]
            n_qs, n_qe = nxt.seq_coords[rid]
            new_qe = qe - n_trim
            if new_qe < qs or n_qs != qe:
                continue
            blk.seq_coords[rid] = (qs, new_qe)
            blk.sequences[rid] = cur_seq[:-n_trim]
            nxt.seq_coords[rid] = (new_qe, n_qe)
            nxt.sequences[rid] = tail + nxt.sequences.get(rid, "")
            if rid in binfo_map:
                binfo_map[rid]["resolved_span"] = (qs, new_qe)
                binfo_map[rid]["boundary_refined"] = True
                binfo_map[rid]["overrun_trimmed_nt_pass1"] = n_trim
                if binfo_map[rid].get("own_end") is not None:
                    binfo_map[rid]["delta_3p"] = new_qe - binfo_map[rid]["own_end"]
                if binfo_map[rid].get("lifted_span") is not None:
                    binfo_map[rid]["liftover_delta_3p"] = binfo_map[rid]["lifted_span"][1] - new_qe
            dirty_indices.add(j)
            dirty_indices.add(j + 1)

        # 2. Reconcile 3' underruns when cohort has a terminal stop column
        if has_stop_col:
            for rid, qc in qc_per_seq.items():
                if rid in overrun_tails:
                    continue
                if qc.get("has_terminal_stop"):
                    continue
                if qc.get("classification") not in ("INTACT", "PREMATURE_STOP"):
                    continue
                binfo = binfo_map.get(rid, {})
                if binfo.get("own_cds_matched"):
                    continue
                cur_seq = blk.sequences.get(rid, "")
                nxt_seq = nxt.sequences.get(rid, "")
                if not cur_seq or not nxt_seq:
                    continue

                chosen_frame = qc.get("chosen_frame", blk.seq_frames.get(rid, blk.reading_frame)) % 3
                pfx_len = (3 - chosen_frame) % 3
                max_pull = min(30, len(nxt_seq))
                found_pull = None
                for pull_nt in range(1, max_pull + 1):
                    cand = cur_seq + nxt_seq[:pull_nt]
                    body = cand[pfx_len:]
                    if len(body) >= 3 and len(body) % 3 == 0:
                        if is_stop_codon(body[-3:], table=genetic_code, allow_ambiguous=True):
                            body_stops = translate_dna(body[:-3], table=genetic_code, allow_partial=False).count("*")
                            if body_stops == qc.get("internal_stops", 0):
                                found_pull = pull_nt
                                break

                if found_pull is not None:
                    qs, qe = blk.seq_coords[rid]
                    n_qs, n_qe = nxt.seq_coords[rid]
                    new_qe = qe + found_pull
                    if n_qs != qe or new_qe > n_qe:
                        continue
                    blk.seq_coords[rid] = (qs, new_qe)
                    blk.sequences[rid] = cur_seq + nxt_seq[:found_pull]
                    nxt.seq_coords[rid] = (new_qe, n_qe)
                    nxt.sequences[rid] = nxt_seq[found_pull:]
                    if rid in binfo_map:
                        binfo_map[rid]["resolved_span"] = (qs, new_qe)
                        binfo_map[rid]["boundary_refined"] = True
                        if binfo_map[rid].get("own_end") is not None:
                            binfo_map[rid]["delta_3p"] = new_qe - binfo_map[rid]["own_end"]
                        if binfo_map[rid].get("lifted_span") is not None:
                            binfo_map[rid]["liftover_delta_3p"] = binfo_map[rid]["lifted_span"][1] - new_qe
                    dirty_indices.add(j)
                    dirty_indices.add(j + 1)

    if not dirty_indices:
        reconcile_split_codon_seams(
            blocks,
            aligned_blocks,
            genetic_code=genetic_code,
            mafft_bin=mafft_bin,
            threads=threads,
        )
        if _timing_out is not None:
            _timing_out["block_msa_wall_sec"] = _timing_out.get("block_msa_wall_sec", 0.0) + max(
                0.0, time.perf_counter() - t_p2_0
            )
        return blocks, aligned_blocks

    dirty_list = sorted(dirty_indices)
    p2_msa_timing: Optional[Dict[str, Any]] = {} if _timing_out is not None else None
    realigned = align_all_blocks_parallel(
        blocks=[blocks[idx] for idx in dirty_list],
        threads=threads,
        mafft_bin=mafft_bin,
        genetic_code=genetic_code,
        algorithm=algorithm,
        frameshift_backend=frameshift_backend,
        macse_bin=macse_bin,
        accuracy=accuracy,
        protein_aligner=protein_aligner,
        famsa_bin=famsa_bin,
        scale_mode=scale_mode,
        core_size=core_size,
        core_ids=core_ids,
        _timing_out=p2_msa_timing,
    )
    updated_aligned = list(aligned_blocks)
    for idx, new_aln in zip(dirty_list, realigned):
        # Preserve Pass-1 overrun metadata if Pass 2 trimmed it into NON_CODING
        if blocks[idx].block_type in ("CDS", "CDS_OVERLAP"):
            binfo_map = blocks[idx].metadata.get("boundary_info", {})
            qc_map = (new_aln.metrics or {}).get("qc_per_seq", {})
            trimmed_list = list((new_aln.metrics or {}).get("boundary_trimmed_sequences", []))
            for rid, binfo in binfo_map.items():
                if binfo.get("boundary_refined") and binfo.get("overrun_trimmed_nt_pass1"):
                    if rid in qc_map:
                        qc_map[rid]["overrun_nt"] = binfo["overrun_trimmed_nt_pass1"]
                        if qc_map[rid].get("classification") == "INTACT":
                            qc_map[rid]["classification"] = "BOUNDARY_TRIMMED"
                    if rid not in trimmed_list:
                        trimmed_list.append(rid)
            if new_aln.metrics is not None:
                new_aln.metrics["boundary_trimmed_sequences"] = trimmed_list
                new_aln.metrics["overrun_sequences"] = trimmed_list
        updated_aligned[idx] = new_aln

    reconcile_split_codon_seams(
        blocks,
        updated_aligned,
        genetic_code=genetic_code,
        mafft_bin=mafft_bin,
        threads=threads,
    )

    if _timing_out is not None and p2_msa_timing is not None:
        p2_wall = max(0.0, time.perf_counter() - t_p2_0)
        _timing_out["block_msa_wall_sec"] = _timing_out.get("block_msa_wall_sec", 0.0) + p2_wall
        _timing_out["frameshift_dp_thread_sec"] = _timing_out.get("frameshift_dp_thread_sec", 0.0) + p2_msa_timing.get(
            "frameshift_dp_thread_sec", 0.0
        )
        _timing_out["frameshift_dp_wall_sec"] = _timing_out.get("frameshift_dp_wall_sec", 0.0) + min(
            p2_wall, p2_msa_timing.get("frameshift_dp_wall_sec", 0.0)
        )

    return blocks, updated_aligned
