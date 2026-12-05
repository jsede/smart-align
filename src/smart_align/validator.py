"""
Built-in alignment validator for Smart-Align (`smart-align validate`).
Verifies uniform sequence length, lossless round-trip reconstruction (with optional
manifest reverse-complement/rotation provenance), and codon-column phase consistency.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union
from urllib.parse import unquote

from smart_align.codon import get_genetic_code_table, reverse_complement, translate_dna
from smart_align.io import parse_fasta, parse_genbank, parse_gff3
from smart_align.liftover import PairwiseLiftover
from smart_align.models import (
    FeatureSpan,
    TransformRecord,
    ViralRecord,
    bio_order_indices,
    is_origin_wrapped_feature,
    resolve_executable,
    resolve_feature_bio_5p_phase,
)
from smart_align.partitioner import (
    GenomePartitioner,
    _detect_partial_or_short_inversion,
    _extract_acgt_11mers,
    _extract_cds_segments,
    _feature_matches_name,
)
from smart_align.preprocess import rotate_record, transform_record_rc, untransform_sequence
from smart_align.stitcher import build_raw_to_aln_map

_EXCLUDE_QC_STATUSES = frozenset(
    {
        "ABSENT",
        "DEGRADED",
        "FRAMESHIFT",
        "FRAMESHIFT_REPAIRED",
        "SKIPPED",
        "LIFTOVER_FAILED",
    }
)


_C4_QC_STATUSES = frozenset(
    {
        "ABSENT",
        "DEGRADED",
        "HIGH_N_DEGRADED",
        "SPLIT_GENE_DEGRADED",
    }
)


def _parse_int_list(val: Any) -> List[int]:
    if not val:
        return []
    if isinstance(val, str):
        out: List[int] = []
        for tok in val.split(","):
            s = tok.strip()
            if s and (s.isdigit() or (s.startswith("-") and s[1:].isdigit())):
                out.append(int(s))
        return out
    if isinstance(val, (list, tuple, set)):
        out = []
        for item in val:
            try:
                out.append(int(item))
            except (TypeError, ValueError):
                continue
        return out
    return []


def _parse_geneious_for_validation(
    geneious_path: Path,
    metadata_out: Optional[Dict[str, Any]] = None,
) -> Tuple[Dict[str, str], Dict[str, List[FeatureSpan]], List[Dict[str, Any]], List[str]]:
    try:
        with zipfile.ZipFile(geneious_path, "r") as zf:
            xml_names = [n for n in zf.namelist() if not n.endswith("/")]
            if not xml_names:
                raise ValueError(f"Geneious archive '{geneious_path}' is empty.")
            root = ET.fromstring(zf.read(xml_names[0]))
    except (zipfile.BadZipFile, ET.ParseError) as exc:
        raise ValueError(f"Malformed Geneious archive '{geneious_path}': {exc}") from exc

    doc_circular = (root.findtext(".//fields/topology") or "").strip().lower() == "circular"
    if metadata_out is not None:
        metadata_out["circular"] = doc_circular

    aln_seqs: Dict[str, str] = {}
    feats_by_id: Dict[str, List[FeatureSpan]] = {}
    dup_ids: List[str] = []

    for seq_el in root.findall(".//sequences/seq"):
        sid = (seq_el.findtext("name") or "").strip()
        cseq = (seq_el.findtext("charSequence") or "").strip().upper()
        if not sid:
            continue
        if sid in aln_seqs:
            if sid not in dup_ids:
                dup_ids.append(sid)
            continue
        aln_seqs[sid] = cseq
        seq_feats: List[FeatureSpan] = []
        for ann in seq_el.findall("./sequenceAnnotations/annotation"):
            ann_type = (ann.findtext("type") or "").strip()
            if not ann_type or ann_type.startswith("Smart-Align:"):
                continue
            quals: Dict[str, List[str]] = {}
            for q_el in ann.findall("./qualifiers/qualifier"):
                qk = (q_el.findtext("name") or "").strip()
                qv = (q_el.findtext("value") or "").strip()
                if qk:
                    quals.setdefault(qk, []).append(qv)
            desc = (ann.findtext("description") or "").strip()
            if desc and "gene" not in quals:
                quals["gene"] = [desc]
            subs: List[Tuple[int, int]] = []
            begins_flags: List[bool] = []
            ends_flags: List[bool] = []
            strand = 1
            for iv in ann.findall("./intervals/interval"):
                try:
                    mn = int(iv.findtext("minimumIndex") or "1") - 1
                    mx = int(iv.findtext("maximumIndex") or "0")
                except ValueError:
                    continue
                if (iv.findtext("direction") or "") == "rightToLeft":
                    strand = -1
                subs.append((mn, mx))
                begins_flags.append(
                    (iv.attrib.get("beginsBeforeMinimumIndex") or "").strip().lower() == "true"
                )
                ends_flags.append(
                    (iv.attrib.get("endsAfterMaximumIndex") or "").strip().lower() == "true"
                )
            if not subs:
                continue
            is_p_start = bool(begins_flags[0])
            is_p_end = bool(ends_flags[-1])
            if len(subs) > 1:
                if not is_p_start:
                    is_p_start = any(begins_flags)
                if not is_p_end:
                    is_p_end = any(ends_flags)
            is_orig_wrap = any(
                v.lower() in ("true", "1", "yes")
                for v in quals.pop("origin_wrapped", [])
            )
            if len(subs) > 1 and any(subs[i][0] > subs[i + 1][0] for i in range(len(subs) - 1)):
                is_orig_wrap = True
                if strand == -1:
                    subs = list(reversed(subs))
            phase = 0
            if "codon_start" in quals and quals["codon_start"]:
                try:
                    phase = (int(quals["codon_start"][0]) - 1) % 3
                except ValueError:
                    phase = 0
            feat_obj = FeatureSpan(
                feature_type=ann_type,
                start=min(s for s, _ in subs),
                end=max(e for _, e in subs),
                strand=strand,
                qualifiers=quals,
                is_partial_start=is_p_start,
                is_partial_end=is_p_end,
                sub_locations=subs if len(subs) > 1 else [],
                phase=phase,
                origin_wrapped=is_orig_wrap,
            )
            if doc_circular and not feat_obj.origin_wrapped and len(subs) > 1:
                if is_origin_wrapped_feature(feat_obj, seq_len=len(cseq), circular=True):
                    feat_obj.origin_wrapped = True
            seq_feats.append(feat_obj)
        feats_by_id[sid] = seq_feats

    blocks: List[Dict[str, Any]] = []
    for ann in root.findall(".//annotationsOnConsensus/annotation"):
        ann_type = (ann.findtext("type") or "").strip()
        if "Codon" not in ann_type:
            continue
        iv = ann.find("./intervals/interval")
        if iv is None:
            continue
        try:
            c0 = int(iv.findtext("minimumIndex") or "1") - 1
            c1 = int(iv.findtext("maximumIndex") or "0")
        except ValueError:
            continue
        desc = (ann.findtext("description") or "").strip()
        quals_map: Dict[str, str] = {}
        for q_el in ann.findall("./qualifiers/qualifier"):
            qk = (q_el.findtext("name") or "").strip()
            qv = (q_el.findtext("value") or "").strip()
            if qk:
                quals_map[qk] = qv
        fallback = quals_map.get("codon_fallback", "").strip()
        if fallback:
            continue
        strand = -1 if (iv.findtext("direction") or "") == "rightToLeft" else 1
        btype = quals_map.get("block_type", "").strip()
        if not btype:
            btype = "CDS_OVERLAP" if "Overlap" in desc or "OVERLAP" in quals_map.get("block_name", "") else "CDS"
        if btype not in ("CDS", "CDS_OVERLAP"):
            continue
        try:
            pref = int(quals_map.get("prefix_cols", "0") or 0)
        except ValueError:
            pref = 0
        try:
            suff = int(quals_map.get("suffix_cols", "0") or 0)
        except ValueError:
            suff = 0
        c4_cols = _parse_int_list(quals_map.get("case4_insertion_cols"))
        blocks.append(
            {
                "block_name": quals_map.get("block_name") or desc or f"block_{c0}_{c1}",
                "block_type": btype,
                "strand": strand,
                "aln_start": c0,
                "aln_end": c1,
                "prefix_cols": pref,
                "suffix_cols": suff,
                "case4_insertion_cols": c4_cols,
                "priority_gene": quals_map.get("priority_gene", ""),
                "codon_fallback": fallback,
                "_has_case4_meta": ("case4_insertion_cols" in quals_map),
            }
        )

    return aln_seqs, feats_by_id, blocks, dup_ids


def _gff_has_only_smart_align_source(gff_path: Path) -> bool:
    seen_feat = False
    for raw_line in gff_path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) >= 8:
            seen_feat = True
            if cols[1].strip() != "smart-align":
                return False
    return seen_feat


def _score_gff_coord_fit(
    features_by_id: Dict[str, List[FeatureSpan]],
    seq_by_id: Dict[str, str],
    transformed_rids: Sequence[str],
    *,
    genetic_code: int = 1,
    circular: bool = False,
) -> int:
    cand_feats = {
        rid: [f.copy() for f in features_by_id.get(rid, [])]
        for rid in transformed_rids
    }
    cand_seqs = {rid: seq_by_id.get(rid, "") for rid in transformed_rids}
    cand_lens = {rid: len(s) for rid, s in cand_seqs.items()}
    _resolve_wrapped_gff_features(
        cand_feats,
        cand_seqs,
        cand_lens,
        features_are_gapped=False,
        genetic_code=genetic_code,
        circular=circular,
    )
    score = 0
    for rid in transformed_rids:
        seq_s = cand_seqs.get(rid, "")
        seq_len = len(seq_s)
        if not seq_len:
            continue
        for feat in cand_feats.get(rid, []):
            if feat.feature_type != "CDS":
                continue
            subs = feat.sub_locations or [(feat.start, feat.end)]
            if any(s < 0 or e > seq_len or e <= s for s, e in subs):
                score -= 100
                continue
            wrapped = is_origin_wrapped_feature(feat, seq_len=seq_len, circular=circular)
            order = bio_order_indices(feat, seq_len=seq_len, circular=wrapped) if feat.sub_locations else [0]
            eff_p = resolve_feature_bio_5p_phase(feat, seq_len=seq_len, circular=wrapped)
            parts: List[str] = []
            for idx in order:
                s_i, e_i = subs[idx]
                seg_nt = seq_s[s_i:e_i]
                if feat.strand == -1:
                    seg_nt = reverse_complement(seg_nt)
                parts.append(seg_nt)
            full_nt = "".join(parts)[eff_p:]
            cod_len = (len(full_nt) // 3) * 3
            if cod_len < 3:
                continue
            aa = translate_dna(full_nt[:cod_len], table=genetic_code, allow_partial=False)
            istops = aa[:-1].count("*") if aa.endswith("*") else aa.count("*")
            is_5p_p = feat.is_partial_end if feat.strand == -1 else feat.is_partial_start
            is_3p_p = feat.is_partial_start if feat.strand == -1 else feat.is_partial_end
            has_start = 1 if (not is_5p_p and eff_p == 0 and full_nt[:3] in ("ATG", "AUG")) else 0
            has_stop = 1 if (not is_3p_p and (len(full_nt) % 3 == 0) and aa.endswith("*")) else 0
            mod3_ok = 1 if (is_3p_p or (len(full_nt) % 3 == 0)) else 0
            score += (10 if istops == 0 else -5 * istops) + 2 * has_start + 2 * has_stop + mod3_ok
    return score


def _detect_gff_is_gapped(
    gff_path: Path,
    aln_seqs: Dict[str, str],
    has_raw: bool,
) -> bool:
    del has_raw
    ungapped_lens = {rid: len(s.replace("-", "")) for rid, s in aln_seqs.items()}
    aln_lens = {rid: len(s) for rid, s in aln_seqs.items()}
    has_gaps = any(aln_lens[rid] != ungapped_lens[rid] for rid in aln_seqs)
    if not has_gaps:
        return False

    region_matches_aln = False
    region_matches_ungapped = False
    max_end_by_seq: Dict[str, int] = defaultdict(int)
    for raw_line in gff_path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("##sequence-region"):
            parts = line.split()
            if len(parts) >= 4:
                sid = unquote(parts[1])
                try:
                    reg_end = int(parts[3])
                except ValueError:
                    continue
                if sid in aln_lens and reg_end == aln_lens[sid] and reg_end > ungapped_lens[sid]:
                    region_matches_aln = True
                elif sid in ungapped_lens and reg_end == ungapped_lens[sid] and reg_end < aln_lens[sid]:
                    region_matches_ungapped = True
            continue
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) >= 5:
            sid = unquote(cols[0])
            try:
                end_v = int(cols[4])
            except ValueError:
                continue
            if end_v > max_end_by_seq[sid]:
                max_end_by_seq[sid] = end_v

    if region_matches_aln:
        return True
    if region_matches_ungapped:
        return False
    for sid, max_e in max_end_by_seq.items():
        if sid in ungapped_lens and max_e > ungapped_lens[sid] and max_e <= aln_lens[sid]:
            return True
    return False


def _raw_codon_pos_maps(
    feat: FeatureSpan,
    seq_len: int,
    circular: bool = False,
) -> Tuple[Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]:
    subs = list(feat.sub_locations) if feat.sub_locations else [(feat.start, feat.end)]
    wrapped = is_origin_wrapped_feature(feat, seq_len=seq_len, circular=circular)
    order = bio_order_indices(feat, seq_len=seq_len, circular=wrapped) if feat.sub_locations else [0]
    ordered_subs = [subs[i] for i in order]
    eff_phase = resolve_feature_bio_5p_phase(feat, seq_len=seq_len, circular=wrapped)

    full_map: Dict[int, int] = {}
    per_seg: List[Tuple[int, int, Dict[int, int]]] = []
    t = 0
    for s, e in ordered_subs:
        seg_map: Dict[int, int] = {}
        positions = range(e - 1, s - 1, -1) if feat.strand == -1 else range(s, e)
        for idx in positions:
            pos_val = (t - eff_phase) % 3
            full_map[idx] = pos_val
            seg_map[idx] = pos_val
            t += 1
        per_seg.append((s, e, seg_map))
    return full_map, per_seg


def _gapped_codon_pos_maps(
    feat: FeatureSpan,
    aln_seq: str,
    circular: bool = False,
) -> Tuple[Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]:
    seq_len = len(aln_seq)
    subs = list(feat.sub_locations) if feat.sub_locations else [(feat.start, feat.end)]
    wrapped = is_origin_wrapped_feature(feat, seq_len=seq_len, circular=circular)
    order = bio_order_indices(feat, seq_len=seq_len, circular=wrapped) if feat.sub_locations else [0]
    ordered_subs = [subs[i] for i in order]
    eff_phase = resolve_feature_bio_5p_phase(feat, seq_len=seq_len, circular=wrapped)

    full_map: Dict[int, int] = {}
    per_seg: List[Tuple[int, int, Dict[int, int]]] = []
    t = 0
    for s, e in ordered_subs:
        seg_map: Dict[int, int] = {}
        positions = range(e - 1, s - 1, -1) if feat.strand == -1 else range(s, e)
        for ci in positions:
            if 0 <= ci < seq_len and aln_seq[ci] != "-":
                pos_val = (t - eff_phase) % 3
                full_map[ci] = pos_val
                seg_map[ci] = pos_val
                t += 1
        per_seg.append((s, e, seg_map))
    return full_map, per_seg


def _select_matching_seg_map(
    per_seg: List[Tuple[int, int, Dict[int, int]]],
    full_m: Dict[int, int],
    c0: int,
    c1: int,
) -> Dict[int, int]:
    if not per_seg:
        return full_m
    if len(per_seg) == 1:
        return per_seg[0][2]
    best_sm = full_m
    best_score = (-1, -1)
    for s_c, e_c, sm in per_seg:
        ov = max(0, min(e_c, c1) - max(s_c, c0))
        contains = 1 if (s_c <= c0 and e_c >= c1) else 0
        sc = (contains, ov)
        if sc > best_score and ov > 0:
            best_score = sc
            best_sm = sm
    return best_sm


def _compute_boundary_trim_from_pos_map(
    feat: FeatureSpan,
    full_m: Dict[int, int],
    seg_map: Dict[int, int],
    c0: int,
    c1: int,
    c4_gap_cols: Optional[Set[int]] = None,
    per_seg: Optional[List[Tuple[int, int, Dict[int, int]]]] = None,
) -> Tuple[int, int]:
    seg_cols = sorted(seg_map)
    full_cols = sorted(full_m)
    blk_cols = [ci for ci in seg_cols if c0 <= ci < c1]
    if not blk_cols or not full_cols:
        return 0, 0
    first_ci = blk_cols[0]
    last_ci = blk_cols[-1]
    non_empty_sms = [sm for _s, _e, sm in (per_seg or ()) if sm]
    if feat.strand == -1:
        outer_3p_col = min(non_empty_sms[-1]) if non_empty_sms else full_cols[0]
        outer_5p_col = max(non_empty_sms[0]) if non_empty_sms else full_cols[-1]
        p_3p = seg_map[first_ci]
        p_5p = seg_map[last_ci]
        raw_pref = (p_3p + 1) % 3
        raw_suff = (3 - p_5p) % 3
        allow_pref = (
            (first_ci != outer_3p_col)
            or (first_ci > seg_cols[0])
            or feat.is_partial_start
        )
        allow_suff = (
            (last_ci != outer_5p_col)
            or (last_ci < seg_cols[-1])
            or ((feat.phase % 3) != 0)
            or feat.is_partial_end
        )
    else:
        outer_5p_col = min(non_empty_sms[0]) if non_empty_sms else full_cols[0]
        outer_3p_col = max(non_empty_sms[-1]) if non_empty_sms else full_cols[-1]
        p_5p = seg_map[first_ci]
        p_3p = seg_map[last_ci]
        raw_pref = (3 - p_5p) % 3
        raw_suff = (p_3p + 1) % 3
        allow_pref = (
            (first_ci != outer_5p_col)
            or (first_ci > seg_cols[0])
            or ((feat.phase % 3) != 0)
            or feat.is_partial_start
        )
        allow_suff = (
            (last_ci != outer_3p_col)
            or (last_ci < seg_cols[-1])
            or feat.is_partial_end
        )
    pref_bases = raw_pref if allow_pref else 0
    suff_bases = raw_suff if allow_suff else 0
    c4_set = c4_gap_cols or set()
    if pref_bases > 0 and len(blk_cols) >= pref_bases:
        pref_span_cols = [
            ci for ci in range(blk_cols[0], blk_cols[pref_bases - 1] + 1) if ci not in c4_set
        ]
        if len(pref_span_cols) == pref_bases:
            pref = (blk_cols[pref_bases - 1] + 1) - c0
        else:
            pref = (blk_cols[0] - c0) + pref_bases
    else:
        pref = pref_bases
    if suff_bases > 0 and len(blk_cols) >= suff_bases:
        suff_span_cols = [
            ci for ci in range(blk_cols[-suff_bases], blk_cols[-1] + 1) if ci not in c4_set
        ]
        if len(suff_span_cols) == suff_bases:
            suff = c1 - blk_cols[-suff_bases]
        else:
            suff = ((c1 - 1) - blk_cols[-1]) + suff_bases
    else:
        suff = suff_bases
    if (c1 - c0) == 1 and (pref + suff) > 1:
        pref, suff = 1, 0
    elif (pref + suff) > (c1 - c0):
        pref, suff = pref_bases, suff_bases
        if (c1 - c0) == 1 and (pref + suff) > 1:
            pref, suff = 1, 0
    return pref, suff


def _feat_matches_any_target(feat: FeatureSpan, targets: Sequence[str]) -> bool:
    for tgt in targets:
        t_clean = str(tgt or "").strip()
        if not t_clean:
            continue
        if _feature_matches_name(feat, t_clean) or feat.gene_name.lower() == t_clean.lower():
            return True
    return False


def _bname_has_gene_token(bname: str, gene_name: str) -> bool:
    g_low = (gene_name or "").strip().lower()
    if not g_low or not bname:
        return False
    core = bname.strip().lower()
    if core.startswith("cds_"):
        core = core[4:]
    elif core.startswith("overlap_"):
        core = core[8:]
    core = re.sub(r"_\d+_\d+$", "", core)
    return bool(re.search(rf"(?:^|_){re.escape(g_low)}(?:_|$)", core))


def _feature_per_seg_is_intact(
    feat: FeatureSpan,
    per_seg: List[Tuple[int, int, Dict[int, int]]],
    seq_len: int,
    circular: bool = False,
) -> bool:
    if feat.is_partial_start or feat.is_partial_end:
        return True
    spliced_len = sum(len(sm) for _s, _e, sm in per_seg) if per_seg else 0
    if spliced_len <= 0:
        return False
    wrapped = is_origin_wrapped_feature(feat, seq_len=seq_len, circular=circular)
    eff_phase = resolve_feature_bio_5p_phase(feat, seq_len=seq_len, circular=wrapped)
    return ((spliced_len - eff_phase) % 3) == 0


def _collect_c4_only_gap_cols(
    aln_seqs: Dict[str, str],
    c0: int,
    c1: int,
    b_name: str,
    b_strand: int,
    r_s: Any,
    r_e: Any,
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    *,
    b_type: str = "",
    pri_gene: str = "",
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
) -> Set[int]:
    if not aln_seqs or c1 <= c0:
        return set()
    non_pri_names = _collect_non_pri_cohort_names(cds_maps_by_id, b_type, pri_gene, c0, c1)
    c4_excluded: List[str] = []
    non_excl_rids: List[str] = []
    for rid_c, aln_c in aln_seqs.items():
        excl_st = _check_record_exclusion_for_block(
            rid_c,
            aln_c,
            c0,
            c1,
            b_name,
            b_strand,
            r_s,
            r_e,
            cds_maps_by_id.get(rid_c, []),
            qc_by_bname,
            qc_by_ref_span,
            b_type=b_type,
            pri_gene=pri_gene,
            non_pri_names=non_pri_names,
            qc_by_aln_span=qc_by_aln_span,
        )
        if excl_st is None:
            non_excl_rids.append(rid_c)
        elif excl_st in _C4_QC_STATUSES:
            c4_excluded.append(rid_c)
    if not c4_excluded or not non_excl_rids:
        return set()
    return {
        ci
        for ci in range(c0, c1)
        if all(aln_seqs[rid_n][ci] == "-" for rid_n in non_excl_rids)
        and any(aln_seqs[rid_x][ci] != "-" for rid_x in c4_excluded)
    }


def _safe_boundary_trim_from_source(
    feat: FeatureSpan,
    full_m: Dict[int, int],
    seg_map: Dict[int, int],
    per_seg: List[Tuple[int, int, Dict[int, int]]],
    seq_len: int,
    c0: int,
    c1: int,
    c4_gap_cols: Optional[Set[int]] = None,
    circular: bool = False,
) -> Tuple[int, int, bool]:
    if not _feature_per_seg_is_intact(feat, per_seg, seq_len, circular=circular):
        return 0, 0, False
    pref, suff = _compute_boundary_trim_from_pos_map(
        feat, full_m, seg_map, c0, c1, c4_gap_cols=c4_gap_cols, per_seg=per_seg
    )
    return pref, suff, True


def _refine_edge_trims_from_cohort(
    pref: int,
    suff: int,
    f0: FeatureSpan,
    sm0: Dict[int, int],
    c0: int,
    c1: int,
    b_name: str,
    b_strand: int,
    r_s: Any,
    r_e: Any,
    b_type: str,
    pri_gene: str,
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    seq_len_by_id: Dict[str, int],
    aln_len: int,
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    circular: bool = False,
) -> Tuple[int, int]:
    blk_cols = sorted(ci for ci in sm0 if c0 <= ci < c1)
    if not blk_cols:
        return pref, suff
    need_left = blk_cols[0] > c0
    need_right = blk_cols[-1] < (c1 - 1)
    if not need_left and not need_right:
        return pref, suff

    non_pri_names = _collect_non_pri_cohort_names(cds_maps_by_id, b_type, pri_gene, c0, c1)
    c4_gap_cols = _collect_c4_only_gap_cols(
        aln_seqs,
        c0,
        c1,
        b_name,
        b_strand,
        r_s,
        r_e,
        cds_maps_by_id,
        qc_by_bname,
        qc_by_ref_span,
        b_type=b_type,
        pri_gene=pri_gene,
        qc_by_aln_span=qc_by_aln_span,
    )
    max_left_trim = max(pref, blk_cols[0] - c0)
    max_right_trim = max(suff, (c1 - 1) - blk_cols[-1])
    best_left: Optional[Tuple[Tuple[int, int, int], int]] = None
    best_right: Optional[Tuple[Tuple[int, int, int], int]] = None

    for rid_e, cds_list_e in cds_maps_by_id.items():
        if not cds_list_e or rid_e not in aln_seqs:
            continue
        if (
            _check_record_exclusion_for_block(
                rid_e,
                aln_seqs[rid_e],
                c0,
                c1,
                b_name,
                b_strand,
                r_s,
                r_e,
                cds_list_e,
                qc_by_bname,
                qc_by_ref_span,
                b_type=b_type,
                pri_gene=pri_gene,
                non_pri_names=non_pri_names,
                qc_by_aln_span=qc_by_aln_span,
            )
            is not None
        ):
            continue
        seq_len_e = seq_len_by_id.get(rid_e, aln_len)
        for fe, fme, pse in cds_list_e:
            if fe.strand != f0.strand:
                continue
            if not _feature_per_seg_is_intact(fe, pse, seq_len_e, circular=circular):
                continue
            sme = _select_matching_seg_map(pse, fme, c0, c1)
            ecols = sorted(ci for ci in sme if c0 <= ci < c1)
            if not ecols:
                continue
            shared_e = [ci for ci in ecols if ci in sm0]
            if not shared_e:
                continue
            if sum(1 for ci in shared_e if sme[ci] == sm0[ci]) < max(1, int(0.8 * len(shared_e))):
                continue
            g_hit = 1 if (
                (pri_gene and _feature_matches_name(fe, pri_gene))
                or (fe.gene_name and _bname_has_gene_token(b_name, fe.gene_name))
            ) else 0
            if need_left and ecols[0] < blk_cols[0]:
                sc_l = (1 if ecols[0] == c0 else 0, -ecols[0], g_hit)
                if best_left is None or sc_l > best_left[0]:
                    p_e, _s_e = _compute_boundary_trim_from_pos_map(
                        fe, fme, sme, c0, c1, c4_gap_cols=c4_gap_cols, per_seg=pse
                    )
                    if p_e <= max_left_trim:
                        best_left = (sc_l, p_e)
            if need_right and ecols[-1] > blk_cols[-1]:
                sc_r = (1 if ecols[-1] == (c1 - 1) else 0, ecols[-1], g_hit)
                if best_right is None or sc_r > best_right[0]:
                    _p_e, s_e = _compute_boundary_trim_from_pos_map(
                        fe, fme, sme, c0, c1, c4_gap_cols=c4_gap_cols, per_seg=pse
                    )
                    if s_e <= max_right_trim:
                        best_right = (sc_r, s_e)

    if best_left is not None:
        pref = best_left[1]
    if best_right is not None:
        suff = best_right[1]
    return pref, suff


def _collect_non_pri_cohort_names(
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    b_type: str,
    pri_gene: str,
    c0: int,
    c1: int,
) -> Set[str]:
    non_pri: Set[str] = set()
    if b_type == "CDS_OVERLAP" and pri_gene:
        blk_span = max(1, c1 - c0)
        for cds_c in cds_maps_by_id.values():
            pri_cols_list = [
                {ci for ci in fm_c if c0 <= ci < c1}
                for f_c, fm_c, _ in cds_c
                if _feat_matches_any_target(f_c, [pri_gene])
            ]
            pri_cols_list = [cs for cs in pri_cols_list if cs]
            if not pri_cols_list:
                continue
            has_full_pri = any(len(cs) / blk_span >= 0.90 for cs in pri_cols_list)
            for f_c, fm_c, _ in cds_c:
                if _feat_matches_any_target(f_c, [pri_gene]):
                    continue
                c_cols = {ci for ci in fm_c if c0 <= ci < c1}
                if not c_cols:
                    continue
                ov_with_pri = has_full_pri or any(
                    len(c_cols & pcs) / max(1, min(len(c_cols), len(pcs))) > 0.30
                    for pcs in pri_cols_list
                )
                if ov_with_pri and f_c.gene_name:
                    non_pri.add(f_c.gene_name.lower())
    return non_pri


def _check_record_exclusion_for_block(
    rid: str,
    aln_seq: str,
    c0: int,
    c1: int,
    b_name: str,
    b_strand: int,
    blk_ref_s: Any,
    blk_ref_e: Any,
    cds_list: List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]],
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    *,
    b_type: str = "",
    pri_gene: str = "",
    non_pri_names: Optional[Set[str]] = None,
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
) -> Optional[str]:
    st: Optional[str] = qc_by_bname.get((rid, b_name)) if qc_by_bname else None
    if st is None and qc_by_ref_span and blk_ref_s is not None and blk_ref_e is not None:
        rs_i, re_i = int(blk_ref_s), int(blk_ref_e)
        if re_i > rs_i:
            best_ov = 0
            for q_rs, q_re, q_st in qc_by_ref_span.get(rid, ()):
                ov = max(0, min(q_re, re_i) - max(q_rs, rs_i))
                if ov > best_ov and ov >= 0.5 * (re_i - rs_i):
                    best_ov = ov
                    st = q_st
    if st is None and qc_by_aln_span and c1 > c0:
        span_c = c1 - c0
        best_ov_a = 0
        for q_c0, q_c1, q_gene, q_st in qc_by_aln_span.get(rid, ()):
            if b_type == "CDS_OVERLAP" and pri_gene and q_gene and pri_gene.lower() != q_gene.lower():
                continue
            ov_a = max(0, min(q_c1, c1) - max(q_c0, c0))
            q_span = max(1, q_c1 - q_c0)
            if ov_a > best_ov_a and ov_a >= 0.5 * q_span and (
                ov_a >= 0.5 * span_c
                or (
                    ov_a >= 0.8 * q_span
                    and q_gene
                    and (
                        (pri_gene and pri_gene.lower() == q_gene.lower())
                        or _bname_has_gene_token(b_name, q_gene)
                    )
                )
            ):
                best_ov_a = ov_a
                st = q_st
    if st in _EXCLUDE_QC_STATUSES:
        return st

    block_slice = aln_seq[c0:c1]
    non_gap_set = {c0 + idx for idx, ch in enumerate(block_slice) if ch != "-"}
    if not non_gap_set:
        return "ABSENT"

    if st is None:
        ungapped_b = block_slice.replace("-", "")
        if ungapped_b and (100.0 * ungapped_b.count("N") / len(ungapped_b)) >= 50.0:
            return "HIGH_N_DEGRADED"

    if st is None and cds_list:
        same_strand = [item for item in cds_list if item[0].strand == b_strand]
        n_bases_blk = len(non_gap_set)
        if same_strand and n_bases_blk > 0:
            cov_items: List[Tuple[FeatureSpan, Set[int], float]] = []
            ps_by_fid: Dict[int, List[Tuple[int, int, Dict[int, int]]]] = {}
            for feat, fm, ps in same_strand:
                cov_cols = non_gap_set & fm.keys()
                frac = len(cov_cols) / n_bases_blk
                cov_items.append((feat, cov_cols, frac))
                ps_by_fid[id(feat)] = ps

            if b_type == "CDS_OVERLAP" and pri_gene:
                cand_items = [
                    it
                    for it in cov_items
                    if _feat_matches_any_target(it[0], [pri_gene])
                    or not (
                        non_pri_names
                        and (
                            (it[0].gene_name and it[0].gene_name.lower() in non_pri_names)
                            or _feat_matches_any_target(it[0], list(non_pri_names))
                        )
                    )
                ]
                has_partial_pri = any(
                    frac < 0.95 and _feat_matches_any_target(f, [pri_gene])
                    for f, _, frac in cand_items
                )
                if any(
                    frac >= 0.95
                    and (_feat_matches_any_target(f, [pri_gene]) or not has_partial_pri)
                    for f, _, frac in cand_items
                ):
                    return None
            else:
                cand_items = cov_items
                if any(frac >= 0.95 for _, _, frac in cand_items):
                    return None

            part_covs: List[Tuple[FeatureSpan, Set[int]]] = []
            union_cov: Set[int] = set()
            for feat, cov_cols, frac in cand_items:
                if 0.05 <= frac < 0.95:
                    part_covs.append((feat, cov_cols))
                    union_cov |= cov_cols
            if len(part_covs) >= 2 and (len(union_cov) / n_bases_blk) >= 0.80:
                part_covs.sort(key=lambda x: len(x[1]), reverse=True)
                min_unique = max(3, int(0.05 * n_bases_blk))
                for i in range(len(part_covs)):
                    cov_a = part_covs[i][1]
                    for j in range(i + 1, len(part_covs)):
                        cov_b = part_covs[j][1]
                        ov_ab = len(cov_a & cov_b)
                        min_ab = min(len(cov_a), len(cov_b))
                        if (
                            len(cov_a - cov_b) >= min_unique
                            and len(cov_b - cov_a) >= min_unique
                            and min_ab > 0
                            and (ov_ab / min_ab) <= 0.30
                        ):
                            non_mod3_gaps: List[Tuple[int, int]] = []
                            g_pos = c0
                            while g_pos < c1:
                                if aln_seq[g_pos] == "-":
                                    gs_b = g_pos
                                    while gs_b > 0 and aln_seq[gs_b - 1] == "-":
                                        gs_b -= 1
                                    ge_b = g_pos + 1
                                    while ge_b < len(aln_seq) and aln_seq[ge_b] == "-":
                                        ge_b += 1
                                    if ((ge_b - gs_b) % 3) != 0:
                                        non_mod3_gaps.append((gs_b, ge_b))
                                    g_pos = ge_b
                                else:
                                    g_pos += 1
                            if not non_mod3_gaps:
                                return "SPLIT_GENE_DEGRADED"
                            slen_b = sum(1 for ch in aln_seq if ch != "-")
                            if any(
                                not _feature_mod3_intact_strict(fp, ps_by_fid[id(fp)], slen_b)
                                or not _feature_has_zero_internal_stops(
                                    fp, ps_by_fid[id(fp)], aln_seq, slen_b
                                )
                                for fp in (part_covs[i][0], part_covs[j][0])
                            ):
                                return "SPLIT_GENE_DEGRADED"
                            if len(non_mod3_gaps) == 1 and ov_ab > 0:
                                gs0, ge0 = non_mod3_gaps[0]
                                min_a, max_a = min(cov_a), max(cov_a)
                                min_b, max_b = min(cov_b), max(cov_b)
                                if (min_a < gs0 and ge0 - 1 < max_a) or (
                                    min_b < gs0 and ge0 - 1 < max_b
                                ):
                                    return "SPLIT_GENE_DEGRADED"
    return None


def _select_intact_cds_source_for_span(
    preferred_rid: str,
    c0: int,
    c1: int,
    b_name: str,
    b_strand: int,
    blk_ref_s: Any,
    blk_ref_e: Any,
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    target_genes: Sequence[str] = (),
    *,
    b_type: str = "",
    pri_gene: str = "",
    seq_len_by_id: Optional[Dict[str, int]] = None,
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    circular: bool = False,
) -> Tuple[
    str,
    List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]],
]:
    clean_targets = [str(t).strip() for t in target_genes if str(t or "").strip()]
    eff_pri = pri_gene or (clean_targets[0] if len(clean_targets) == 1 else "")
    non_pri_names = _collect_non_pri_cohort_names(cds_maps_by_id, b_type, eff_pri, c0, c1)

    best_rid = preferred_rid
    best_cds = cds_maps_by_id.get(preferred_rid, [])
    best_sc = (-1, -1, -1, -1, -1, -1)
    for rid, cds_list in cds_maps_by_id.items():
        if not cds_list or rid not in aln_seqs:
            continue
        if (
            _check_record_exclusion_for_block(
                rid,
                aln_seqs[rid],
                c0,
                c1,
                b_name,
                b_strand,
                blk_ref_s,
                blk_ref_e,
                cds_list,
                qc_by_bname,
                qc_by_ref_span,
                b_type=b_type,
                pri_gene=eff_pri,
                non_pri_names=non_pri_names,
                qc_by_aln_span=qc_by_aln_span,
            )
            is not None
        ):
            continue
        seq_len_r = seq_len_by_id.get(rid, len(aln_seqs[rid])) if seq_len_by_id else len(aln_seqs[rid])
        best_feat_sc = (-1, -1, -1, -1)
        for feat, full_m, per_seg in cds_list:
            sm = _select_matching_seg_map(per_seg, full_m, c0, c1)
            ov = sum(1 for ci in sm if c0 <= ci < c1)
            if ov <= 0:
                continue
            matches_t = 1 if (not clean_targets or _feat_matches_any_target(feat, clean_targets)) else 0
            intact_f = 1 if _feature_per_seg_is_intact(feat, per_seg, seq_len_r, circular=circular) else 0
            same_s = 1 if feat.strand == b_strand else 0
            f_sc = (
                (matches_t, intact_f, same_s, ov)
                if clean_targets
                else (intact_f, matches_t, same_s, ov)
            )
            if f_sc > best_feat_sc:
                best_feat_sc = f_sc
        if best_feat_sc[3] <= 0:
            continue
        sc = (
            best_feat_sc[0],
            best_feat_sc[1],
            best_feat_sc[2],
            best_feat_sc[3],
            1 if rid == preferred_rid else 0,
            len(cds_list),
        )
        if sc > best_sc:
            best_sc = sc
            best_rid = rid
            best_cds = cds_list
    return best_rid, best_cds


def _resolve_block_anchor_cols(
    blk: Dict[str, Any],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    aln_len: int,
    manifest_ref_id: str = "",
    get_ungapped_r2a: Optional[Callable[[str], Optional[List[int]]]] = None,
    aln_seqs: Optional[Dict[str, str]] = None,
    qc_by_bname: Optional[Dict[Tuple[str, str], str]] = None,
    qc_by_ref_span: Optional[Dict[str, List[Tuple[int, int, str]]]] = None,
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
) -> Tuple[Set[int], Dict[int, int]]:
    c0 = max(0, int(blk["aln_start"]))
    c1 = min(aln_len, int(blk["aln_end"]))
    if c1 <= c0:
        return set(), {}
    b_name = str(blk.get("block_name") or "")
    b_type = str(blk.get("block_type") or "")
    b_strand = int(blk.get("strand", 1))
    pref = int(blk.get("prefix_cols", 0))
    suff = int(blk.get("suffix_cols", 0))
    pri_gene = str(blk.get("priority_gene") or "").strip()
    blk_ref_s = blk.get("ref_start")
    blk_ref_e = blk.get("ref_end")
    non_pri_names = _collect_non_pri_cohort_names(cds_maps_by_id, b_type, pri_gene, c0, c1)
    c4_gap_cols = (
        _collect_c4_only_gap_cols(
            aln_seqs,
            c0,
            c1,
            b_name,
            b_strand,
            blk_ref_s,
            blk_ref_e,
            cds_maps_by_id,
            qc_by_bname or {},
            qc_by_ref_span or {},
            b_type=b_type,
            pri_gene=pri_gene,
            qc_by_aln_span=qc_by_aln_span,
        )
        if aln_seqs is not None
        else set()
    )

    best_cols: Set[int] = set()
    best_map: Dict[int, int] = {}
    best_score: Optional[Tuple[int, int, int, int, int, int, int, int]] = None

    for rid, cds_list in cds_maps_by_id.items():
        if not cds_list:
            continue
        is_intact = 1
        if aln_seqs is not None and rid in aln_seqs:
            excl_st = _check_record_exclusion_for_block(
                rid,
                aln_seqs[rid],
                c0,
                c1,
                b_name,
                b_strand,
                blk_ref_s,
                blk_ref_e,
                cds_list,
                qc_by_bname or {},
                qc_by_ref_span or {},
                b_type=b_type,
                pri_gene=pri_gene,
                non_pri_names=non_pri_names,
                qc_by_aln_span=qc_by_aln_span,
            )
            if excl_st is not None:
                is_intact = 0
        is_manifest_ref = 1 if (manifest_ref_id and rid == manifest_ref_id) else 0
        r2a_span_match = 0
        if blk_ref_s is not None and blk_ref_e is not None and get_ungapped_r2a is not None:
            rs_i, re_i = int(blk_ref_s), int(blk_ref_e)
            r2a_r = get_ungapped_r2a(rid)
            if r2a_r and re_i > rs_i and re_i <= len(r2a_r) - 1:
                mapped_c0 = r2a_r[max(0, min(rs_i, len(r2a_r) - 1))]
                mapped_c1 = r2a_r[max(0, min(re_i - 1, len(r2a_r) - 1))] + 1
                if mapped_c0 == c0 and mapped_c1 == c1:
                    r2a_span_match = 1

        for feat, full_m, per_seg in cds_list:
            seg_map = _select_matching_seg_map(per_seg, full_m, c0, c1)
            ov_blk = sum(1 for ci in seg_map if c0 <= ci < c1)
            if ov_blk <= 0:
                continue
            strand_match = 1 if feat.strand == b_strand else 0
            trim_match = (
                1
                if _compute_boundary_trim_from_pos_map(
                    feat, full_m, seg_map, c0, c1, c4_gap_cols=c4_gap_cols, per_seg=per_seg
                )
                == (pref, suff)
                else 0
            )
            name_tier = 0
            if pri_gene:
                if feat.gene_name == pri_gene:
                    name_tier = 3
                elif _feature_matches_name(feat, pri_gene):
                    name_tier = 2
                else:
                    pg_low = pri_gene.lower()
                    if feat.gene_name.lower() == pg_low or any(
                        v.lower() == pg_low
                        for k in (
                            "gene",
                            "gene_name",
                            "Name",
                            "name",
                            "product",
                            "standard_name",
                            "note",
                            "locus_tag",
                            "ID",
                            "id",
                        )
                        for v in feat.qualifiers.get(k, [])
                    ):
                        name_tier = 1
            sc = (
                is_intact,
                strand_match,
                name_tier,
                is_manifest_ref,
                r2a_span_match,
                trim_match,
                ov_blk,
                len(seg_map),
            )
            if best_score is None or sc > best_score:
                best_score = sc
                best_cols = set(seg_map.keys())
                best_map = dict(seg_map)

    return best_cols, best_map


def _is_prf_seam_gap(
    feat: Optional[FeatureSpan],
    per_seg: Sequence[Tuple[int, int, Dict[int, int]]],
    g_s: int,
    g_e: int,
    non_excl_gap_len: int,
    at_blk_edge: bool = False,
) -> bool:
    """
    Returns True when a 1-2 nt edge/seam gap [g_s, g_e) occurs at (or within <= 60 cols
    at a block edge of) the internal ribosomal-slippage junction of a multi-segment
    PRF feature (`has_ribosomal_slippage=True`).
    """
    if feat is None or not feat.has_ribosomal_slippage or len(per_seg) < 2:
        return False
    if not (1 <= non_excl_gap_len <= 2):
        return False
    for idx in range(len(per_seg) - 1):
        _sa, _ea, sm_a = per_seg[idx]
        _sb, _eb, sm_b = per_seg[idx + 1]
        if not sm_a or not sm_b:
            continue
        if feat.strand == -1:
            jc_a, jc_b = min(sm_a), max(sm_b)
        else:
            jc_a, jc_b = max(sm_a), min(sm_b)
        if (g_s - 2 <= jc_a <= g_e + 2) or (g_s - 2 <= jc_b <= g_e + 2):
            return True
        if at_blk_edge and (
            abs(jc_a - g_s) <= 60
            or abs(jc_b - g_s) <= 60
            or abs(jc_a - g_e) <= 60
            or abs(jc_b - g_e) <= 60
        ):
            return True
    return False


def _audit_coding_block(
    blk: Dict[str, Any],
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    aln_len: int,
    manifest_ref_id: str = "",
    get_ungapped_r2a: Optional[Callable[[str], Optional[List[int]]]] = None,
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    seq_len_by_id: Optional[Dict[str, int]] = None,
    circular: bool = False,
    qc_bsrc_by_bname: Optional[Dict[Tuple[str, str], str]] = None,
    qc_bsrc_by_ref_span: Optional[Dict[str, List[Tuple[int, int, str]]]] = None,
    genetic_code: int = 1,
) -> Optional[Dict[str, Any]]:
    b_name = str(blk["block_name"])
    b_type = str(blk["block_type"])
    b_strand = int(blk.get("strand", 1))
    c0 = max(0, int(blk["aln_start"]))
    c1 = min(aln_len, int(blk["aln_end"]))
    pref = int(blk.get("prefix_cols", 0))
    suff = int(blk.get("suffix_cols", 0))
    pri_gene = str(blk.get("priority_gene") or "")
    blk_ref_s = blk.get("ref_start")
    blk_ref_e = blk.get("ref_end")

    if c1 <= c0:
        return None

    anchor_seg_cols: Set[int] = set(blk.get("_ref_seg_cols") or ())
    anchor_seg_map: Dict[int, int] = dict(blk.get("_ref_seg_map") or {})
    if not anchor_seg_cols or not anchor_seg_map:
        resolved_cols, resolved_map = _resolve_block_anchor_cols(
            blk,
            cds_maps_by_id=cds_maps_by_id,
            aln_len=aln_len,
            manifest_ref_id=manifest_ref_id,
            get_ungapped_r2a=get_ungapped_r2a,
            aln_seqs=aln_seqs,
            qc_by_bname=qc_by_bname,
            qc_by_ref_span=qc_by_ref_span,
            qc_by_aln_span=qc_by_aln_span,
        )
        if not anchor_seg_cols:
            anchor_seg_cols = resolved_cols
        if not anchor_seg_map:
            anchor_seg_map = resolved_map

    c_body_start = c0 + pref
    c_body_end = max(c_body_start, c1 - suff)
    raw_c4_rel = _parse_int_list(blk.get("case4_insertion_cols"))
    interior_c4_cols: Set[int] = {
        c0 + rel for rel in raw_c4_rel if c_body_start <= (c0 + rel) < c_body_end
    }

    colpos: Dict[int, Dict[str, int]] = defaultdict(dict)
    matched_feat_by_rid: Dict[
        str,
        Tuple[FeatureSpan, Dict[int, int], Dict[int, int], List[Tuple[int, int, Dict[int, int]]]],
    ] = {}
    excluded_records: Dict[str, str] = {}
    has_pri_match_in_cohort = bool(
        b_type == "CDS_OVERLAP"
        and pri_gene
        and any(
            _feat_matches_any_target(f_c, [pri_gene])
            and any(c0 <= ci < c1 for ci in fm_c)
            for cds_c in cds_maps_by_id.values()
            for f_c, fm_c, _ in cds_c
        )
    )
    non_pri_cohort_names = _collect_non_pri_cohort_names(
        cds_maps_by_id, b_type, pri_gene, c0, c1
    )

    for rid, aln_seq in aln_seqs.items():
        cds_list = cds_maps_by_id.get(rid, [])
        excl_st = _check_record_exclusion_for_block(
            rid,
            aln_seq,
            c0,
            c1,
            b_name,
            b_strand,
            blk_ref_s,
            blk_ref_e,
            cds_list,
            qc_by_bname,
            qc_by_ref_span,
            b_type=b_type,
            pri_gene=pri_gene,
            non_pri_names=non_pri_cohort_names,
            qc_by_aln_span=qc_by_aln_span,
        )
        if excl_st is not None:
            if excl_st != "ABSENT" or (
                qc_by_bname.get((rid, b_name)) in _EXCLUDE_QC_STATUSES
                or any(
                    q_st in _EXCLUDE_QC_STATUSES
                    for _q_rs, _q_re, q_st in qc_by_ref_span.get(rid, ())
                )
                or any(
                    q_st in _EXCLUDE_QC_STATUSES
                    for _q_c0, _q_c1, _q_gn, q_st in (qc_by_aln_span or {}).get(rid, ())
                )
            ):
                if excl_st != "ABSENT":
                    excluded_records[rid] = excl_st
                else:
                    st_qc = qc_by_bname.get((rid, b_name)) if qc_by_bname else None
                    if st_qc in _EXCLUDE_QC_STATUSES:
                        excluded_records[rid] = st_qc
                    elif qc_by_ref_span and blk_ref_s is not None and blk_ref_e is not None:
                        rs_i, re_i = int(blk_ref_s), int(blk_ref_e)
                        if re_i > rs_i:
                            for q_rs, q_re, q_st in qc_by_ref_span.get(rid, ()):
                                ov = max(0, min(q_re, re_i) - max(q_rs, rs_i))
                                if ov >= 0.5 * (re_i - rs_i) and q_st in _EXCLUDE_QC_STATUSES:
                                    excluded_records[rid] = q_st
                                    break
                    if rid not in excluded_records and qc_by_aln_span and c1 > c0:
                        for q_c0, q_c1, q_gene, q_st in qc_by_aln_span.get(rid, ()):
                            ov_a = max(0, min(q_c1, c1) - max(q_c0, c0))
                            if (
                                q_st in _EXCLUDE_QC_STATUSES
                                and ov_a >= 0.5 * max(1, q_c1 - q_c0)
                                and (
                                    ov_a >= 0.5 * (c1 - c0)
                                    or (
                                        q_gene
                                        and (
                                            (pri_gene and pri_gene.lower() == q_gene.lower())
                                            or _bname_has_gene_token(b_name, q_gene)
                                        )
                                    )
                                )
                            ):
                                excluded_records[rid] = q_st
                                break
            continue

        block_slice = aln_seq[c0:c1]
        non_gap_cols = [c0 + idx for idx, ch in enumerate(block_slice) if ch != "-"]
        if not non_gap_cols:
            continue

        if not cds_list:
            continue

        non_gap_set = set(non_gap_cols)
        overlapping_cds = [item for item in cds_list if non_gap_set & item[1].keys()]
        if not overlapping_cds:
            continue
        same_strand = [item for item in overlapping_cds if item[0].strand == b_strand]
        pool = same_strand
        if not pool:
            if (
                b_type == "CDS_OVERLAP"
                and has_pri_match_in_cohort
                and overlapping_cds
                and not any(
                    _feat_matches_any_target(f_c, [pri_gene]) and (non_gap_set & fm_c.keys())
                    for f_c, fm_c, _ in cds_list
                )
            ):
                excluded_records[rid] = "DEGRADED"
            continue

        bsrc_r = ""
        if qc_bsrc_by_bname:
            bsrc_r = qc_bsrc_by_bname.get((rid, b_name), "")
        if not bsrc_r and qc_bsrc_by_ref_span and blk_ref_s is not None and blk_ref_e is not None:
            rs_i, re_i = int(blk_ref_s), int(blk_ref_e)
            for r_s0, r_e0, bsrc0 in qc_bsrc_by_ref_span.get(rid, ()):
                ov_bs = max(0, min(re_i, r_e0) - max(rs_i, r_s0))
                if ov_bs / max(1, min(re_i - rs_i, r_e0 - r_s0)) >= 0.50:
                    bsrc_r = bsrc0
                    break

        scored: List[
            Tuple[
                Tuple[Any, ...],
                FeatureSpan,
                Dict[int, int],
                Dict[int, int],
                List[Tuple[int, int, Dict[int, int]]],
            ]
        ] = []
        has_non_pri_overlap = False
        rejected_pri_cand = False
        for feat, full_m, per_seg in pool:
            if len(per_seg) > 1:
                best_seg_map = full_m
                best_seg_sc = (-1, -1)
                for _s_c, _e_c, sm in per_seg:
                    ov_s = len(non_gap_set & sm.keys())
                    anc_s = len(sm.keys() & anchor_seg_cols) if anchor_seg_cols else 0
                    sc_s = (ov_s, anc_s)
                    if ov_s > 0 and sc_s > best_seg_sc:
                        best_seg_sc = sc_s
                        best_seg_map = sm
                best_ov = (
                    best_seg_sc[0]
                    if best_seg_sc[0] > 0
                    else len(non_gap_set & full_m.keys())
                )
            else:
                best_seg_map = per_seg[0][2] if per_seg else full_m
                best_ov = len(non_gap_set & best_seg_map.keys())
            if best_ov <= 0:
                continue

            name_bonus = 0
            if pri_gene:
                if feat.gene_name == pri_gene:
                    name_bonus = 2
                elif (
                    _feature_matches_name(feat, pri_gene)
                    or feat.gene_name.lower() == pri_gene.lower()
                ):
                    name_bonus = 1

            if anchor_seg_cols:
                cand_cols = set(best_seg_map.keys())
                anc_ov = len(cand_cols & anchor_seg_cols)
                anc_jacc = anc_ov / max(1, len(cand_cols | anchor_seg_cols))
                if b_type == "CDS_OVERLAP":
                    is_known_non_pri = bool(
                        non_pri_cohort_names
                        and (
                            (feat.gene_name and feat.gene_name.lower() in non_pri_cohort_names)
                            or _feat_matches_any_target(feat, list(non_pri_cohort_names))
                        )
                    )
                    tight_span_match = (
                        (anc_ov / max(1, len(cand_cols))) >= 0.80
                        and (anc_ov / max(1, len(anchor_seg_cols))) >= 0.80
                    )
                    if anchor_seg_map:
                        shared_cols = [
                            ci for ci in best_seg_map if ci in anchor_seg_map
                        ]
                        if shared_cols:
                            frame_matches = sum(
                                1
                                for ci in shared_cols
                                if best_seg_map[ci] == anchor_seg_map[ci]
                            )
                            if (
                                (frame_matches / len(shared_cols)) < 0.50
                                or (is_known_non_pri and frame_matches < len(shared_cols))
                            ) and name_bonus == 0:
                                if (
                                    feat.strand != b_strand
                                    or is_known_non_pri
                                    or (frame_matches == 0 and not tight_span_match)
                                ):
                                    has_non_pri_overlap = True
                                    continue
                                rejected_pri_cand = True
                    max_frac = max(
                        anc_ov / max(1, len(cand_cols)),
                        anc_ov / max(1, len(anchor_seg_cols)),
                    )
                    if anc_jacc < 0.50 and max_frac < 0.85:
                        has_non_pri_overlap = True
                        continue
                elif b_type == "CDS" and name_bonus == 0:
                    shared_cols = (
                        [ci for ci in best_seg_map if ci in anchor_seg_map]
                        if anchor_seg_map
                        else []
                    )
                    frame_ratio = (
                        (
                            sum(
                                1
                                for ci in shared_cols
                                if best_seg_map[ci] == anchor_seg_map[ci]
                            )
                            / len(shared_cols)
                        )
                        if shared_cols
                        else 1.0
                    )
                    anc_cov_of_anchor = anc_ov / max(1, len(anchor_seg_cols))
                    if bsrc_r:
                        is_unanchored_bsrc = bsrc_r in ("LIFTOVER", "CODON_SNAPPED")
                    elif anc_jacc < 0.50 and anc_cov_of_anchor < 0.85 and cand_cols:
                        # Without qc.tsv, only skip gap-free alternative-frame isoforms
                        # (never mask frameshifted overlapping features containing non-mod-3 gaps).
                        c_min_f, c_max_f = min(cand_cols), max(cand_cols)
                        has_non_mod3_gap_in_f = False
                        gf_pos = c_min_f
                        while gf_pos <= c_max_f:
                            if aln_seq[gf_pos] == "-":
                                gs_f = gf_pos
                                while gs_f > 0 and aln_seq[gs_f - 1] == "-":
                                    gs_f -= 1
                                ge_f = gf_pos + 1
                                while ge_f < len(aln_seq) and aln_seq[ge_f] == "-":
                                    ge_f += 1
                                if ((ge_f - gs_f) % 3) != 0:
                                    has_non_mod3_gap_in_f = True
                                    break
                                gf_pos = ge_f
                            else:
                                gf_pos += 1
                        is_unanchored_bsrc = not has_non_mod3_gap_in_f
                    else:
                        is_unanchored_bsrc = False
                    feat_matches_blk = bool(
                        feat.gene_name and _bname_has_gene_token(b_name, feat.gene_name)
                    )
                    if (
                        is_unanchored_bsrc
                        and not feat_matches_blk
                        and shared_cols
                        and frame_ratio < 0.50
                    ):
                        continue
                rank_key: Tuple[Any, ...] = (round(anc_jacc, 6), name_bonus, best_ov)
            else:
                rank_key = (name_bonus, best_ov)
            scored.append((rank_key, feat, full_m, best_seg_map, per_seg))

        if not scored:
            if (
                b_type == "CDS_OVERLAP"
                and has_pri_match_in_cohort
                and has_non_pri_overlap
                and not rejected_pri_cand
                and overlapping_cds
                and not any(
                    _feat_matches_any_target(f_c, [pri_gene]) and (non_gap_set & fm_c.keys())
                    for f_c, fm_c, _ in cds_list
                )
            ):
                excluded_records[rid] = "DEGRADED"
            continue

        _rk, _best_f, _best_full_m, best_map, _best_per_seg = max(scored, key=lambda x: x[0])
        matched_feat_by_rid[rid] = (_best_f, _best_full_m, best_map, _best_per_seg)
        for ci in non_gap_cols:
            if ci in interior_c4_cols:
                continue
            if ci in best_map:
                colpos[ci][rid] = best_map[ci]

    # Detect Case-4 insertion columns when metadata wasn't supplied alongside DEGRADED/ABSENT records
    if not interior_c4_cols and not bool(blk.get("_has_case4_meta")) and c_body_end > c_body_start:
        c4_excluded = {rid for rid, st_val in excluded_records.items() if st_val in _C4_QC_STATUSES}
        non_excl_rids = [rid for rid in aln_seqs if rid not in excluded_records]
        if c4_excluded and non_excl_rids:
            for ci in range(c_body_start, c_body_end):
                if all(aln_seqs[rid][ci] == "-" for rid in non_excl_rids) and any(
                    aln_seqs[rid][ci] != "-" for rid in c4_excluded
                ):
                    interior_c4_cols.add(ci)
                    colpos.pop(ci, None)

    body_cols = [
        ci for ci in range(c_body_start, c_body_end)
        if ci not in interior_c4_cols
    ]
    coding_width = (c1 - c0) - pref - suff - len(interior_c4_cols)
    coding_width_ok = coding_width >= 0 and (coding_width % 3 == 0)
    fs_trim_src = str(blk.get("_frameshifted_trim_source") or "")
    frameshift_source_unexcluded = bool(fs_trim_src and fs_trim_src not in excluded_records)
    if frameshift_source_unexcluded:
        coding_width_ok = False

    col_consistent: Dict[int, bool] = {}
    discordant_cols: Dict[int, Set[str]] = defaultdict(set)
    col_mode: Dict[int, int] = {}

    for ci in sorted(colpos):
        d = colpos[ci]
        mode, cnt = Counter(d.values()).most_common(1)[0]
        col_mode[ci] = mode
        if cnt == len(d):
            col_consistent[ci] = True
        else:
            col_consistent[ci] = False
            for rid, pos_val in d.items():
                if pos_val != mode:
                    discordant_cols[ci].add(rid)

    expected_slot_pos = (0, 1, 2) if b_strand == 1 else (2, 1, 0)
    triplets: List[Tuple[int, int, int]] = []

    if coding_width_ok and len(body_cols) >= 3:
        triplets = [
            (body_cols[i], body_cols[i + 1], body_cols[i + 2])
            for i in range(0, len(body_cols), 3)
        ]
        for t_idx, t_cols in enumerate(triplets):
            occ_cols = [ci for ci in t_cols if ci in colpos]
            if 0 < len(occ_cols) < 3:
                # Allow right-aligned (+1) or left-aligned (-1) 5'-edge partial codon
                # (aligner.py shifted_5p_prefixes) only when no non-excluded sequence
                # has earlier 5' coding bases in body_cols.
                is_valid_5p_partial = False
                if b_strand == 1 and occ_cols == list(t_cols[-len(occ_cols) :]):
                    earlier_cols = body_cols[: t_idx * 3]
                    if not any(
                        aln_seqs[rid][ci] != "-"
                        for rid in aln_seqs
                        if rid not in excluded_records
                        for ci in earlier_cols
                    ):
                        is_valid_5p_partial = True
                elif b_strand == -1 and occ_cols == list(t_cols[: len(occ_cols)]):
                    later_cols = body_cols[(t_idx + 1) * 3 :]
                    if not any(
                        aln_seqs[rid][ci] != "-"
                        for rid in aln_seqs
                        if rid not in excluded_records
                        for ci in later_cols
                    ):
                        is_valid_5p_partial = True
                if not is_valid_5p_partial:
                    for ci in occ_cols:
                        col_consistent[ci] = False
                        for rid in colpos[ci]:
                            discordant_cols[ci].add(rid)
            for slot_idx, ci in enumerate(t_cols):
                d = colpos.get(ci)
                if not d:
                    continue
                exp_p = expected_slot_pos[slot_idx]
                for rid, pos_val in d.items():
                    if pos_val != exp_p:
                        col_consistent[ci] = False
                        discordant_cols[ci].add(rid)
    elif not coding_width_ok and body_cols:
        matched_body: Set[int] = set()
        if len(body_cols) >= 3 and col_mode:
            body_in_mode = [ci for ci in body_cols if ci in col_mode]
            idx = 0
            while idx + 2 < len(body_in_mode):
                c_a, c_b, c_c = body_in_mode[idx], body_in_mode[idx + 1], body_in_mode[idx + 2]
                if (col_mode[c_a], col_mode[c_b], col_mode[c_c]) == expected_slot_pos:
                    triplets.append((c_a, c_b, c_c))
                    matched_body.update((c_a, c_b, c_c))
                    idx += 3
                else:
                    idx += 1
        for ci in body_cols:
            if ci not in matched_body:
                if ci in col_consistent:
                    col_consistent[ci] = False
                    for rid in colpos.get(ci, ()):
                        discordant_cols[ci].add(rid)
                else:
                    present_rids = [
                        rid
                        for rid, aln_seq in aln_seqs.items()
                        if rid not in excluded_records and aln_seq[ci] != "-"
                    ]
                    if present_rids:
                        col_consistent[ci] = False
                        for rid in present_rids:
                            discordant_cols[ci].add(rid)

    if triplets:
        all_c4_cols_t = set(interior_c4_cols)
        for rel in raw_c4_rel:
            ci_rel = c0 + rel
            if c0 <= ci_rel < c1:
                all_c4_cols_t.add(ci_rel)

        def _is_non_mod3_continuous_edge_gap(
            aln_s: str,
            seg_maps_list: List[Dict[int, int]],
            gap_col_start: int,
            gap_col_end: int,
            feat_edge: Optional[FeatureSpan] = None,
            per_seg_edge: Optional[Sequence[Tuple[int, int, Dict[int, int]]]] = None,
        ) -> bool:
            if not seg_maps_list or gap_col_end <= gap_col_start:
                return False
            g_s = gap_col_start
            while g_s > 0 and aln_s[g_s - 1] == "-":
                g_s -= 1
            g_e = gap_col_end
            while g_e < len(aln_s) and aln_s[g_e] == "-":
                g_e += 1
            if not any(
                any(cs < g_s for cs in sm_seg) and any(cs >= g_e for cs in sm_seg)
                for sm_seg in seg_maps_list
            ):
                return False
            non_excl_gap_len = sum(
                1
                for cg in range(g_s, g_e)
                if cg not in all_c4_cols_t
                and any(
                    r_o not in excluded_records
                    and aln_seqs[r_o][cg] != "-"
                    and matched_feat_by_rid[r_o][0].strand == b_strand
                    and cg in matched_feat_by_rid[r_o][2]
                    for r_o in matched_feat_by_rid
                )
            )
            if per_seg_edge is not None and _is_prf_seam_gap(
                feat_edge, per_seg_edge, g_s, g_e, non_excl_gap_len, at_blk_edge=True
            ):
                return False
            return (non_excl_gap_len % 3) != 0

        for rid, aln_seq in aln_seqs.items():
            if rid in excluded_records:
                continue
            non_gap_c = [ci for ci in body_cols if aln_seq[ci] != "-"]
            if not non_gap_c:
                continue
            first_c, last_c = non_gap_c[0], non_gap_c[-1]
            matched_info = matched_feat_by_rid.get(rid)
            full_cols_r: List[int] = []
            seg_cols_r: List[int] = []
            seg_maps_r: List[Dict[int, int]] = []
            eff_phase_r = 0
            mod3_intact_r = False
            f_m: Optional[FeatureSpan] = None
            outer_5p_r: Optional[int] = None
            outer_3p_r: Optional[int] = None
            if matched_info is not None:
                f_m, full_m_r, seg_m_r, per_seg_r = matched_info
                full_cols_r = sorted(full_m_r)
                seg_cols_r = sorted(seg_m_r)
                seg_maps_r = [sm_seg for _sg_s, _sg_e, sm_seg in per_seg_r if sm_seg] or (
                    [full_m_r] if full_m_r else []
                )
                non_empty_sms_r = [sm for _s, _e, sm in per_seg_r if sm]
                if non_empty_sms_r:
                    if f_m.strand == -1:
                        outer_3p_r = min(non_empty_sms_r[-1])
                        outer_5p_r = max(non_empty_sms_r[0])
                    else:
                        outer_5p_r = min(non_empty_sms_r[0])
                        outer_3p_r = max(non_empty_sms_r[-1])
                elif full_cols_r:
                    outer_5p_r = full_cols_r[-1] if f_m.strand == -1 else full_cols_r[0]
                    outer_3p_r = full_cols_r[0] if f_m.strand == -1 else full_cols_r[-1]
                seq_len_r = (
                    seq_len_by_id.get(rid, 0)
                    if seq_len_by_id
                    else len(aln_seq.replace("-", ""))
                )
                wrapped_r = is_origin_wrapped_feature(f_m, seq_len=seq_len_r, circular=circular)
                eff_phase_r = resolve_feature_bio_5p_phase(
                    f_m, seq_len=seq_len_r, circular=wrapped_r
                )
                mod3_intact_r = ((len(full_m_r) - eff_phase_r) % 3) == 0
            for t_cols in triplets:
                cod = aln_seq[t_cols[0]] + aln_seq[t_cols[1]] + aln_seq[t_cols[2]]
                if "-" in cod and cod != "---":
                    is_valid_edge_partial = False
                    if t_cols[0] < first_c <= t_cols[2] and last_c >= t_cols[2]:
                        if all(aln_seq[c_t] != "-" for c_t in t_cols if c_t >= first_c):
                            if f_m is not None:
                                left_outer_r = outer_3p_r if f_m.strand == -1 else outer_5p_r
                                is_interior_left = (
                                    (left_outer_r is not None and first_c != left_outer_r)
                                    or (bool(seg_cols_r) and first_c > seg_cols_r[0])
                                )
                                if is_interior_left:
                                    is_valid_edge_partial = not _is_non_mod3_continuous_edge_gap(
                                        aln_seq,
                                        seg_maps_r,
                                        first_c - 1,
                                        first_c,
                                        feat_edge=f_m,
                                        per_seg_edge=per_seg_r,
                                    )
                                elif f_m.strand == -1:
                                    is_valid_edge_partial = bool(f_m.is_partial_start)
                                else:
                                    is_valid_edge_partial = bool(
                                        f_m.is_partial_start
                                        or (eff_phase_r != 0 and mod3_intact_r)
                                    )
                            else:
                                is_valid_edge_partial = True
                    elif t_cols[0] <= last_c < t_cols[2] and first_c <= t_cols[0]:
                        if all(aln_seq[c_t] != "-" for c_t in t_cols if c_t <= last_c):
                            if f_m is not None:
                                right_outer_r = outer_5p_r if f_m.strand == -1 else outer_3p_r
                                is_interior_right = (
                                    (right_outer_r is not None and last_c != right_outer_r)
                                    or (bool(seg_cols_r) and last_c < seg_cols_r[-1])
                                )
                                if is_interior_right:
                                    is_valid_edge_partial = not _is_non_mod3_continuous_edge_gap(
                                        aln_seq,
                                        seg_maps_r,
                                        last_c + 1,
                                        last_c + 2,
                                        feat_edge=f_m,
                                        per_seg_edge=per_seg_r,
                                    )
                                elif f_m.strand == 1:
                                    is_valid_edge_partial = bool(f_m.is_partial_end)
                                else:
                                    is_valid_edge_partial = bool(
                                        f_m.is_partial_end
                                        or (eff_phase_r != 0 and mod3_intact_r)
                                    )
                            else:
                                is_valid_edge_partial = True
                    if not is_valid_edge_partial:
                        has_audited = any(c_t in col_consistent for c_t in t_cols)
                        for c_t in t_cols:
                            if c_t in col_consistent or aln_seq[c_t] != "-" or not has_audited:
                                col_consistent[c_t] = False
                            if c_t in colpos and rid in colpos[c_t]:
                                if colpos[c_t].get(rid) == col_mode.get(c_t):
                                    discordant_cols[c_t].add(rid)
                            elif aln_seq[c_t] != "-" or not has_audited:
                                discordant_cols[c_t].add(rid)

    if c1 > c0:
        for rid_g, aln_g in aln_seqs.items():
            if rid_g in excluded_records or not aln_g:
                continue
            if any(aln_g[ci] != "-" for ci in range(c0, c1)):
                continue
            cds_g = cds_maps_by_id.get(rid_g, [])
            if not cds_g:
                continue
            has_spanning_same_cds = False
            spanning_prf_cands: List[
                Tuple[FeatureSpan, List[Tuple[int, int, Dict[int, int]]]]
            ] = []
            for feat_g, full_mg, per_seg_g in cds_g:
                if feat_g.strand != b_strand:
                    continue
                if pri_gene and feat_g.gene_name and not (
                    _feature_matches_name(feat_g, pri_gene)
                    or feat_g.gene_name.lower() == pri_gene.lower()
                ):
                    continue
                seg_maps_g = [sm_seg for _sg_s, _sg_e, sm_seg in per_seg_g if sm_seg] or (
                    [full_mg] if full_mg else []
                )
                if any(
                    any(ci < c0 for ci in sm_seg) and any(ci >= c1 for ci in sm_seg)
                    for sm_seg in seg_maps_g
                ):
                    has_spanning_same_cds = True
                    spanning_prf_cands.append((feat_g, per_seg_g))
                    break
            if not has_spanning_same_cds:
                continue
            g_s = c0
            while g_s > 0 and aln_g[g_s - 1] == "-":
                g_s -= 1
            g_e = c1
            while g_e < len(aln_g) and aln_g[g_e] == "-":
                g_e += 1
            non_excl_gap_len = sum(
                1
                for ci in range(g_s, g_e)
                if ci not in interior_c4_cols
                and any(
                    aln_seqs[r_o][ci] != "-"
                    for r_o in aln_seqs
                    if r_o not in excluded_records
                )
            )
            if (non_excl_gap_len % 3) != 0 and not any(
                _is_prf_seam_gap(fg_p, ps_p, g_s, g_e, non_excl_gap_len, at_blk_edge=True)
                for fg_p, ps_p in spanning_prf_cands
            ):
                for ci in range(c0, c1):
                    if ci in col_consistent or any(
                        aln_seqs[r_o][ci] != "-"
                        for r_o in aln_seqs
                        if r_o not in excluded_records
                    ):
                        col_consistent[ci] = False
                        discordant_cols[ci].add(rid_g)

    edge_cols = list(range(c0, c_body_start)) + list(range(c_body_end, c1))
    if edge_cols and c1 > c0:
        all_c4_cols = set(interior_c4_cols)
        for rel in raw_c4_rel:
            ci_rel = c0 + rel
            if c0 <= ci_rel < c1:
                all_c4_cols.add(ci_rel)
        for rid_e, matched_info_e in matched_feat_by_rid.items():
            if rid_e in excluded_records:
                continue
            aln_e = aln_seqs.get(rid_e, "")
            if not aln_e:
                continue
            _f_e, full_me, _best_me, per_seg_e = matched_info_e
            seg_maps_e = [sm_seg for _sg_s, _sg_e, sm_seg in per_seg_e if sm_seg] or (
                [full_me] if full_me else []
            )
            if not seg_maps_e:
                continue
            seen_edge_runs: List[Tuple[int, int]] = []
            for ci_e in edge_cols:
                if aln_e[ci_e] != "-":
                    continue
                if any(rs <= ci_e < re for rs, re in seen_edge_runs):
                    continue
                g_s = ci_e
                while g_s > 0 and aln_e[g_s - 1] == "-":
                    g_s -= 1
                g_e = ci_e + 1
                while g_e < len(aln_e) and aln_e[g_e] == "-":
                    g_e += 1
                seen_edge_runs.append((g_s, g_e))
                if not any(
                    any(cs < g_s for cs in sm_seg) and any(cs >= g_e for cs in sm_seg)
                    for sm_seg in seg_maps_e
                ):
                    continue
                non_excl_gap_len = sum(
                    1
                    for cg in range(g_s, g_e)
                    if cg not in all_c4_cols
                    and any(
                        r_o not in excluded_records
                        and aln_seqs[r_o][cg] != "-"
                        and matched_feat_by_rid[r_o][0].strand == b_strand
                        and cg in matched_feat_by_rid[r_o][2]
                        for r_o in matched_feat_by_rid
                    )
                )
                if _is_prf_seam_gap(_f_e, per_seg_e, g_s, g_e, non_excl_gap_len, at_blk_edge=True):
                    continue
                if (non_excl_gap_len % 3) != 0:
                    for cg in range(max(c0, g_s), min(c1, g_e)):
                        if cg in col_consistent or (
                            cg not in all_c4_cols
                            and any(
                                r_o not in excluded_records
                                and aln_seqs[r_o][cg] != "-"
                                and matched_feat_by_rid[r_o][0].strand == b_strand
                                and cg in matched_feat_by_rid[r_o][2]
                                for r_o in matched_feat_by_rid
                            )
                        ):
                            col_consistent[cg] = False
                            discordant_cols[cg].add(rid_e)

    if (
        b_type == "CDS"
        and not qc_by_bname
        and not qc_by_ref_span
        and not qc_by_aln_span
        and c1 > c0
    ):
        has_stop_free_pri_peer = False
        partial_pri_cands: List[
            Tuple[str, FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]], str, int]
        ] = []
        for rid_s, (f_s, _fm_s, bm_s, ps_s) in matched_feat_by_rid.items():
            if rid_s in excluded_records:
                continue
            has_name_match_s = bool(pri_gene) and (
                _feature_matches_name(f_s, pri_gene)
                or f_s.gene_name.lower() == pri_gene.lower()
            )
            if not has_name_match_s:
                continue
            aln_s = aln_seqs.get(rid_s, "")
            seq_len_s = (
                seq_len_by_id.get(rid_s, 0)
                if seq_len_by_id
                else len(aln_s.replace("-", ""))
            )
            if not _feature_per_seg_is_intact(f_s, ps_s, seq_len_s, circular=circular):
                continue
            if _feature_has_zero_internal_stops(
                f_s,
                ps_s,
                aln_s,
                seq_len_s,
                genetic_code=genetic_code,
                circular=circular,
            ):
                has_stop_free_pri_peer = True
                continue
            if f_s.is_partial_start or f_s.is_partial_end:
                partial_pri_cands.append((rid_s, f_s, bm_s, ps_s, aln_s, seq_len_s))
        if has_stop_free_pri_peer and partial_pri_cands:
            for rid_s, f_s, bm_s, ps_s, aln_s, seq_len_s in partial_pri_cands:
                wrapped_s = is_origin_wrapped_feature(f_s, seq_len=seq_len_s, circular=circular)
                eff_ph_s = resolve_feature_bio_5p_phase(f_s, seq_len=seq_len_s, circular=wrapped_s)
                bio_cols: List[int] = []
                ps_iter = reversed(ps_s) if f_s.strand == -1 else ps_s
                for _sg_s, _sg_e, sm_sg in ps_iter:
                    if not sm_sg:
                        continue
                    ordered_c = (
                        sorted(sm_sg.keys(), reverse=True)
                        if f_s.strand == -1
                        else sorted(sm_sg.keys())
                    )
                    for ci_b in ordered_c:
                        if 0 <= ci_b < len(aln_s) and aln_s[ci_b] != "-":
                            bio_cols.append(ci_b)
                bio_cols = bio_cols[eff_ph_s:]
                n_cod_s = len(bio_cols) // 3
                is_bio_3p_p = f_s.is_partial_start if f_s.strand == -1 else f_s.is_partial_end
                flagged_stop = False
                for k_c in range(n_cod_s):
                    trip = bio_cols[k_c * 3 : k_c * 3 + 3]
                    cod_nt = "".join(aln_s[ci_t] for ci_t in trip)
                    if f_s.strand == -1:
                        cod_nt = reverse_complement(cod_nt)
                    aa_c = translate_dna(cod_nt, table=genetic_code, allow_partial=False)
                    if aa_c == "*" and (k_c < n_cod_s - 1 or is_bio_3p_p):
                        for ci_t in trip:
                            if c0 <= ci_t < c1:
                                col_consistent[ci_t] = False
                                discordant_cols[ci_t].add(rid_s)
                                flagged_stop = True
                if not flagged_stop:
                    for ci_b in body_cols:
                        if ci_b in bm_s and aln_s[ci_b] != "-":
                            col_consistent[ci_b] = False
                            discordant_cols[ci_b].add(rid_s)

    discordant: Counter = Counter()
    for rids in discordant_cols.values():
        for rid in rids:
            discordant[rid] += 1

    audited_cols = len(col_consistent)
    consistent_cols = sum(1 for ok in col_consistent.values() if ok)
    consistency_pct = (100.0 * consistent_cols / audited_cols) if audited_cols > 0 else 100.0
    return {
        "block_name": b_name,
        "block_type": b_type,
        "strand": b_strand,
        "aln_start": c0,
        "aln_end": c1,
        "prefix_cols": pref,
        "suffix_cols": suff,
        "case4_ins_count": len(interior_c4_cols),
        "coding_width": coding_width,
        "coding_width_ok": coding_width_ok,
        "frameshift_source_unexcluded": frameshift_source_unexcluded,
        "frameshifted_trim_source": fs_trim_src,
        "audited_cols": audited_cols,
        "consistent_cols": consistent_cols,
        "consistency_pct": consistency_pct,
        "discordant": discordant,
        "excluded_records": excluded_records,
    }


def _resolve_overlap_candidate(
    candidates: List[Tuple[FeatureSpan, Dict[int, int], Dict[int, int]]],
    c0: int,
    c1: int,
    bname: str,
    ref_start: Optional[int],
    ref_end: Optional[int],
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    aln_len: int,
    overlap_mode: str = "auto",
    priority_genes: Optional[Sequence[str]] = None,
    min_codon_consistency: float = 100.0,
    manifest_ref_id: str = "",
    get_ungapped_r2a: Optional[Callable[[str], Optional[List[int]]]] = None,
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    seq_len_by_id: Optional[Dict[str, int]] = None,
    circular: bool = False,
) -> Optional[Dict[str, Any]]:
    """
    Resolves a multi-CDS overlap interval when explicit block metadata is absent.
    Skips overlaps under overlap_mode=='nucleotide' or when every candidate has < 3
    coding reference nucleotides (< 1 codon nucleotide fallback). Never discards a
    candidate >= 3 coding nt due to low consistency or non-triplet width.
    """
    if overlap_mode == "nucleotide":
        return None

    per_seg_by_feat_id: Dict[int, List[Tuple[int, int, Dict[int, int]]]] = {
        id(f_c): ps_c
        for cds_c in cds_maps_by_id.values()
        for f_c, _fm_c, ps_c in cds_c
    }
    coding_candidates: List[Tuple[FeatureSpan, Dict[int, int], Dict[int, int], int, int]] = []
    for feat, full_m, seg_map in candidates:
        c4_gap_cols = _collect_c4_only_gap_cols(
            aln_seqs,
            c0,
            c1,
            bname,
            feat.strand,
            ref_start,
            ref_end,
            cds_maps_by_id,
            qc_by_bname,
            qc_by_ref_span,
            b_type="CDS_OVERLAP",
            pri_gene=feat.gene_name,
            qc_by_aln_span=qc_by_aln_span,
        )
        pref, suff = _compute_boundary_trim_from_pos_map(
            feat,
            full_m,
            seg_map,
            c0,
            c1,
            c4_gap_cols=c4_gap_cols,
            per_seg=per_seg_by_feat_id.get(id(feat)),
        )
        body_s = c0 + pref
        body_e = max(body_s, c1 - suff)
        ref_coding_len = sum(1 for ci in seg_map if body_s <= ci < body_e)
        if ref_coding_len >= 3:
            coding_candidates.append((feat, full_m, seg_map, pref, suff))

    if not coding_candidates:
        return None

    def _make_cand_blk(
        feat: FeatureSpan, seg_map: Dict[int, int], pref: int, suff: int
    ) -> Dict[str, Any]:
        cand_blk: Dict[str, Any] = {
            "block_name": bname,
            "block_type": "CDS_OVERLAP",
            "strand": feat.strand,
            "aln_start": c0,
            "aln_end": c1,
            "prefix_cols": pref,
            "suffix_cols": suff,
            "priority_gene": feat.gene_name,
            "codon_fallback": "",
            "_ref_seg_cols": set(seg_map.keys()),
            "_ref_seg_map": dict(seg_map),
        }
        if ref_start is not None and ref_end is not None:
            cand_blk["ref_start"] = ref_start
            cand_blk["ref_end"] = ref_end
        return cand_blk

    if priority_genes:
        for pg in priority_genes:
            pg_clean = str(pg).strip()
            if not pg_clean:
                continue
            for feat, _full_m, seg_map, pref, suff in coding_candidates:
                if _feature_matches_name(feat, pg_clean) or feat.gene_name.lower() == pg_clean.lower():
                    return _make_cand_blk(feat, seg_map, pref, suff)

    best_passing_blk: Optional[Dict[str, Any]] = None
    best_passing_score: Tuple[float, int, int] = (-1.0, -1, 0)
    best_any_blk: Optional[Dict[str, Any]] = None
    best_any_score: Tuple[int, float, int, int] = (-1, -1.0, -1, 0)

    for feat, _full_m, seg_map, pref, suff in coding_candidates:
        cand_blk = _make_cand_blk(feat, seg_map, pref, suff)
        audit = _audit_coding_block(
            cand_blk,
            aln_seqs=aln_seqs,
            cds_maps_by_id=cds_maps_by_id,
            qc_by_bname=qc_by_bname,
            qc_by_ref_span=qc_by_ref_span,
            aln_len=aln_len,
            manifest_ref_id=manifest_ref_id,
            get_ungapped_r2a=get_ungapped_r2a,
            qc_by_aln_span=qc_by_aln_span,
            seq_len_by_id=seq_len_by_id,
            circular=circular,
        )
        if audit is None:
            continue
        is_passing = (
            audit["coding_width_ok"]
            and audit["coding_width"] >= 3
            and (audit["audited_cols"] == 0 or audit["consistency_pct"] >= min_codon_consistency)
        )
        if is_passing:
            sc = (float(audit["consistency_pct"]), feat.length, -feat.start)
            if sc > best_passing_score:
                best_passing_score = sc
                best_passing_blk = cand_blk
        any_sc = (
            1 if audit["coding_width_ok"] else 0,
            float(audit["consistency_pct"]),
            feat.length,
            -feat.start,
        )
        if any_sc > best_any_score:
            best_any_score = any_sc
            best_any_blk = cand_blk

    return best_passing_blk if best_passing_blk is not None else best_any_blk


def _infer_blocks_from_cds(
    ref_record: ViralRecord,
    r2a: Optional[List[int]],
    aln_len: int,
    ref_cds_maps: List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]],
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    overlap_mode: str = "auto",
    priority_genes: Optional[Sequence[str]] = None,
    min_codon_consistency: float = 100.0,
    manifest_ref_id: str = "",
    get_ungapped_r2a: Optional[Callable[[str], Optional[List[int]]]] = None,
    seq_len_by_id: Optional[Dict[str, int]] = None,
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    circular: bool = False,
) -> List[Dict[str, Any]]:
    cds_feats = ref_record.get_cds_features()
    if not cds_feats:
        return []

    map_by_feat_id = {id(f): (fm, per_seg) for f, fm, per_seg in ref_cds_maps}
    seq_len_ref = len(ref_record.seq)
    eff_seq_len_by_id: Dict[str, int] = (
        dict(seq_len_by_id)
        if seq_len_by_id is not None
        else {
            rid: len(s) if r2a is None else len(s.replace("-", ""))
            for rid, s in aln_seqs.items()
        }
    )
    eff_seq_len_by_id.setdefault(ref_record.id, seq_len_ref)

    blocks: List[Dict[str, Any]] = []

    if r2a is not None:
        # Collect breakpoints in reference coordinates first to prevent overlap-gap padding leaks
        spans_ref: List[
            Tuple[int, int, FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]
        ] = []
        ref_bps: Set[int] = set()
        for f in cds_feats:
            fm, per_seg = map_by_feat_id.get(id(f), ({}, []))
            adj_subs = _extract_cds_segments(f, seq_len=seq_len_ref, circular=circular)
            for phys_s, phys_e, _frame_o, _seg_p in adj_subs:
                if phys_e > phys_s:
                    spans_ref.append((phys_s, phys_e, f, fm, per_seg))
                    ref_bps.add(phys_s)
                    ref_bps.add(phys_e)

        sorted_ref_bp = sorted(ref_bps)
        for i in range(len(sorted_ref_bp) - 1):
            rs, re_ = sorted_ref_bp[i], sorted_ref_bp[i + 1]
            if re_ <= rs:
                continue
            covering_ref = [
                (f, fm, per_seg, rs0, re0)
                for rs0, re0, f, fm, per_seg in spans_ref
                if rs0 <= rs and re0 >= re_
            ]
            if not covering_ref:
                continue
            s_b = max(0, min(rs, len(r2a) - 1))
            e_b = max(0, min(re_, len(r2a) - 1))
            c0 = r2a[s_b]
            c1 = r2a[e_b - 1] + 1 if e_b > s_b else c0
            if c1 <= c0:
                continue

            covering = [
                (f, fm, _select_matching_seg_map(per_seg, fm, c0, c1), rs0, re0)
                for f, fm, per_seg, rs0, re0 in covering_ref
            ]
            frames: Set[Tuple[int, int]] = set()
            for f, _fm, sm, _rs0, _re0 in covering:
                cols_in = sorted(ci for ci in sm if c0 <= ci < c1)
                if cols_in:
                    anchor_ci = cols_in[-1] if f.strand == -1 else cols_in[0]
                    frames.add((f.strand, sm[anchor_ci]))
                else:
                    frames.add((f.strand, 0))

            if len(covering) == 1 or len(frames) == 1:
                f0, fm0, sm0, _rs0, _re0 = covering[0]
                btype = "CDS" if len(covering) == 1 else "CDS_OVERLAP"
                bname = f"CDS_{f0.gene_name or rs}_{rs}_{re_}"
                trim_rid, trim_cds_list = _select_intact_cds_source_for_span(
                    ref_record.id,
                    c0,
                    c1,
                    bname,
                    f0.strand,
                    rs,
                    re_,
                    aln_seqs,
                    cds_maps_by_id,
                    qc_by_bname,
                    qc_by_ref_span,
                    b_type=btype,
                    pri_gene=f0.gene_name,
                    seq_len_by_id=eff_seq_len_by_id,
                    qc_by_aln_span=qc_by_aln_span,
                    circular=circular,
                )
                ps0 = map_by_feat_id.get(id(f0), ({}, []))[1]
                f_t, fm_t, sm_t, ps_t = f0, fm0, sm0, ps0
                trim_seq_len = eff_seq_len_by_id.get(ref_record.id, seq_len_ref)
                if trim_rid != ref_record.id and trim_cds_list:
                    pool_t = [it for it in trim_cds_list if it[0].strand == f0.strand] or trim_cds_list
                    best_t = None
                    best_sc_t = (-1, -1, -1)
                    trim_len_cand = eff_seq_len_by_id.get(trim_rid, aln_len)
                    for ft, fmt, per_segt in pool_t:
                        smt = _select_matching_seg_map(per_segt, fmt, c0, c1)
                        ov_t = sum(1 for ci in smt if c0 <= ci < c1)
                        if ov_t > 0:
                            intact_t = (
                                1
                                if _feature_per_seg_is_intact(
                                    ft, per_segt, trim_len_cand, circular=circular
                                )
                                else 0
                            )
                            gm = 1 if (f0.gene_name and _feature_matches_name(ft, f0.gene_name)) else 0
                            if (intact_t, ov_t, gm) > best_sc_t:
                                best_sc_t = (intact_t, ov_t, gm)
                                best_t = (ft, fmt, smt, per_segt)
                    if best_t is not None:
                        f_t, fm_t, sm_t, ps_t = best_t
                        trim_seq_len = trim_len_cand
                c4_gap_cols = _collect_c4_only_gap_cols(
                    aln_seqs,
                    c0,
                    c1,
                    bname,
                    f0.strand,
                    rs,
                    re_,
                    cds_maps_by_id,
                    qc_by_bname,
                    qc_by_ref_span,
                    b_type=btype,
                    pri_gene=f0.gene_name,
                    qc_by_aln_span=qc_by_aln_span,
                )
                pref, suff, ft_intact = _safe_boundary_trim_from_source(
                    f_t,
                    fm_t,
                    sm_t,
                    ps_t,
                    trim_seq_len,
                    c0,
                    c1,
                    c4_gap_cols=c4_gap_cols,
                    circular=circular,
                )
                if ft_intact:
                    pref, suff = _refine_edge_trims_from_cohort(
                        pref,
                        suff,
                        f_t,
                        sm_t,
                        c0,
                        c1,
                        bname,
                        f0.strand,
                        rs,
                        re_,
                        btype,
                        f0.gene_name,
                        aln_seqs,
                        cds_maps_by_id,
                        qc_by_bname,
                        qc_by_ref_span,
                        eff_seq_len_by_id,
                        aln_len,
                        qc_by_aln_span=qc_by_aln_span,
                        circular=circular,
                    )
                blk_out: Dict[str, Any] = {
                    "block_name": bname,
                    "block_type": btype,
                    "strand": f0.strand,
                    "ref_start": rs,
                    "ref_end": re_,
                    "aln_start": c0,
                    "aln_end": c1,
                    "prefix_cols": pref,
                    "suffix_cols": suff,
                    "priority_gene": f0.gene_name,
                    "codon_fallback": "",
                    "_ref_seg_cols": set(sm_t.keys()),
                    "_ref_seg_map": dict(sm_t),
                }
                if not ft_intact and trim_rid:
                    blk_out["_frameshifted_trim_source"] = trim_rid
                blocks.append(blk_out)
            else:
                bname = f"OVERLAP_{'_'.join(f.gene_name or 'CDS' for f, *_ in covering)}_{rs}_{re_}"
                ov_blk = _resolve_overlap_candidate(
                    [(f, fm, sm) for f, fm, sm, _rs0, _re0 in covering],
                    c0=c0,
                    c1=c1,
                    bname=bname,
                    ref_start=rs,
                    ref_end=re_,
                    aln_seqs=aln_seqs,
                    cds_maps_by_id=cds_maps_by_id,
                    qc_by_bname=qc_by_bname,
                    qc_by_ref_span=qc_by_ref_span,
                    aln_len=aln_len,
                    overlap_mode=overlap_mode,
                    priority_genes=priority_genes,
                    min_codon_consistency=min_codon_consistency,
                    manifest_ref_id=manifest_ref_id,
                    get_ungapped_r2a=get_ungapped_r2a,
                    qc_by_aln_span=qc_by_aln_span,
                    seq_len_by_id=eff_seq_len_by_id,
                    circular=circular,
                )
                if ov_blk is not None:
                    blocks.append(ov_blk)
        return blocks

    # Gapped features (r2a is None): trim overlap-gap padding at interior overlap seams
    spans_aln: List[Tuple[int, int, int, int, FeatureSpan, Dict[int, int], Dict[int, int]]] = []
    bps: Set[int] = set()
    for f in cds_feats:
        fm, per_seg = map_by_feat_id.get(id(f), ({}, []))
        adj_subs = _extract_cds_segments(f, seq_len=seq_len_ref, circular=circular)
        for phys_s, phys_e, _frame_o, _seg_p in adj_subs:
            c0 = max(0, min(phys_s, aln_len))
            c1 = max(0, min(phys_e, aln_len))
            if c1 > c0:
                seg_map = _select_matching_seg_map(per_seg, fm, c0, c1)
                spans_aln.append((c0, c1, phys_s, phys_e, f, fm, seg_map))
                bps.add(c0)
                bps.add(c1)

    seg_starts = {s0 for s0, _e0, *_ in spans_aln}
    seg_ends = {e0 for _s0, e0, *_ in spans_aln}
    sorted_bp = sorted(bps)
    for i in range(len(sorted_bp) - 1):
        c0, c1 = sorted_bp[i], sorted_bp[i + 1]
        if c1 <= c0:
            continue
        covering = [
            (f, fm, sm, rs, re_)
            for s0, e0, rs, re_, f, fm, sm in spans_aln
            if s0 <= c0 and e0 >= c1
        ]
        if not covering:
            continue

        frames_g: Set[Tuple[int, int]] = set()
        for f, _fm, sm, _rs, _re in covering:
            cols_in = sorted(ci for ci in sm if c0 <= ci < c1)
            if cols_in:
                anchor_ci = cols_in[-1] if f.strand == -1 else cols_in[0]
                frames_g.add((f.strand, sm[anchor_ci]))
            else:
                frames_g.add((f.strand, 0))

        if len(covering) == 1 or len(frames_g) == 1:
            f0, fm0, sm0, rs0, re0 = covering[0]
            if len(covering) == 1:
                cols_in = sorted(ci for ci in sm0 if c0 <= ci < c1)
                if cols_in:
                    if c0 in seg_ends and c0 > rs0:
                        c0 = cols_in[0]
                    if c1 in seg_starts and c1 < re0:
                        c1 = cols_in[-1] + 1
                if c1 <= c0:
                    continue
            btype = "CDS" if len(covering) == 1 else "CDS_OVERLAP"
            bname = f"CDS_{f0.gene_name or c0}_{c0}_{c1}"
            trim_rid, trim_cds_list = _select_intact_cds_source_for_span(
                ref_record.id,
                c0,
                c1,
                bname,
                f0.strand,
                None,
                None,
                aln_seqs,
                cds_maps_by_id,
                qc_by_bname,
                qc_by_ref_span,
                b_type=btype,
                pri_gene=f0.gene_name,
                seq_len_by_id=eff_seq_len_by_id,
                qc_by_aln_span=qc_by_aln_span,
                circular=circular,
            )
            ps0 = map_by_feat_id.get(id(f0), ({}, []))[1]
            f_t, fm_t, sm_t, ps_t = f0, fm0, sm0, ps0
            trim_seq_len = eff_seq_len_by_id.get(ref_record.id, seq_len_ref)
            if trim_rid != ref_record.id and trim_cds_list:
                pool_t = [it for it in trim_cds_list if it[0].strand == f0.strand] or trim_cds_list
                best_t = None
                best_sc_t = (-1, -1, -1)
                trim_len_cand = eff_seq_len_by_id.get(trim_rid, aln_len)
                for ft, fmt, per_segt in pool_t:
                    smt = _select_matching_seg_map(per_segt, fmt, c0, c1)
                    ov_t = sum(1 for ci in smt if c0 <= ci < c1)
                    if ov_t > 0:
                        intact_t = (
                            1
                            if _feature_per_seg_is_intact(
                                ft, per_segt, trim_len_cand, circular=circular
                            )
                            else 0
                        )
                        gm = 1 if (f0.gene_name and _feature_matches_name(ft, f0.gene_name)) else 0
                        if (intact_t, ov_t, gm) > best_sc_t:
                            best_sc_t = (intact_t, ov_t, gm)
                            best_t = (ft, fmt, smt, per_segt)
                if best_t is not None:
                    f_t, fm_t, sm_t, ps_t = best_t
                    trim_seq_len = trim_len_cand
            c4_gap_cols = _collect_c4_only_gap_cols(
                aln_seqs,
                c0,
                c1,
                bname,
                f0.strand,
                None,
                None,
                cds_maps_by_id,
                qc_by_bname,
                qc_by_ref_span,
                b_type=btype,
                pri_gene=f0.gene_name,
                qc_by_aln_span=qc_by_aln_span,
            )
            pref, suff, ft_intact = _safe_boundary_trim_from_source(
                f_t,
                fm_t,
                sm_t,
                ps_t,
                trim_seq_len,
                c0,
                c1,
                c4_gap_cols=c4_gap_cols,
                circular=circular,
            )
            if ft_intact:
                pref, suff = _refine_edge_trims_from_cohort(
                    pref,
                    suff,
                    f_t,
                    sm_t,
                    c0,
                    c1,
                    bname,
                    f0.strand,
                    None,
                    None,
                    btype,
                    f0.gene_name,
                    aln_seqs,
                    cds_maps_by_id,
                    qc_by_bname,
                    qc_by_ref_span,
                    eff_seq_len_by_id,
                    aln_len,
                    qc_by_aln_span=qc_by_aln_span,
                    circular=circular,
                )
            blk_out_g: Dict[str, Any] = {
                "block_name": bname,
                "block_type": btype,
                "strand": f0.strand,
                "aln_start": c0,
                "aln_end": c1,
                "prefix_cols": pref,
                "suffix_cols": suff,
                "priority_gene": f0.gene_name,
                "codon_fallback": "",
                "_ref_seg_cols": set(sm_t.keys()),
                "_ref_seg_map": dict(sm_t),
            }
            if not ft_intact and trim_rid:
                blk_out_g["_frameshifted_trim_source"] = trim_rid
            blocks.append(blk_out_g)
        else:
            bname = f"OVERLAP_{'_'.join(f.gene_name or 'CDS' for f, *_ in covering)}_{c0}_{c1}"
            ov_blk = _resolve_overlap_candidate(
                [(f, fm, sm) for f, fm, sm, _rs, _re in covering],
                c0=c0,
                c1=c1,
                bname=bname,
                ref_start=None,
                ref_end=None,
                aln_seqs=aln_seqs,
                cds_maps_by_id=cds_maps_by_id,
                qc_by_bname=qc_by_bname,
                qc_by_ref_span=qc_by_ref_span,
                aln_len=aln_len,
                overlap_mode=overlap_mode,
                priority_genes=priority_genes,
                min_codon_consistency=min_codon_consistency,
                manifest_ref_id=manifest_ref_id,
                get_ungapped_r2a=get_ungapped_r2a,
                qc_by_aln_span=qc_by_aln_span,
                seq_len_by_id=eff_seq_len_by_id,
                circular=circular,
            )
            if ov_blk is not None:
                blocks.append(ov_blk)
    return blocks


def _load_qc_non_collinear(qc_tsv_path: Path) -> Set[str]:
    rearranged: Set[str] = set()
    with qc_tsv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rid = (row.get("record_id") or "").strip()
            flags = (row.get("outlier_flags") or "").strip()
            if rid and flags and "NON_COLLINEAR" in {f.strip().upper() for f in flags.split(",")}:
                rearranged.add(rid)
    return rearranged


def _load_qc_statuses(
    qc_tsv_path: Path,
) -> Tuple[Dict[Tuple[str, str], str], Dict[str, List[Tuple[int, int, str]]]]:
    by_bname: Dict[Tuple[str, str], str] = {}
    by_ref_span: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    with qc_tsv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rid = (row.get("record_id") or "").strip()
            bname = (row.get("block_name") or "").strip()
            st = (row.get("classification") or row.get("status") or "").strip().upper()
            if rid and bname and st:
                prev_st = by_bname.get((rid, bname))
                if prev_st is None:
                    by_bname[(rid, bname)] = st
                elif prev_st != st and st != "ABSENT" and (
                    prev_st == "ABSENT"
                    or (st in _EXCLUDE_QC_STATUSES and prev_st not in _EXCLUDE_QC_STATUSES)
                ):
                    by_bname[(rid, bname)] = st
            if rid and st:
                try:
                    rs = int(row.get("ref_start") or 0)
                    re = int(row.get("ref_end") or 0)
                    if re > rs:
                        by_ref_span[rid].append((rs, re, st))
                except ValueError:
                    pass
    return by_bname, dict(by_ref_span)


def _load_qc_boundary_sources(
    qc_tsv_path: Path,
) -> Tuple[Dict[Tuple[str, str], str], Dict[str, List[Tuple[int, int, str]]]]:
    by_bname: Dict[Tuple[str, str], str] = {}
    by_ref_span: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    with qc_tsv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rid = (row.get("record_id") or "").strip()
            bname = (row.get("block_name") or "").strip()
            bsrc = (row.get("boundary_source") or "").strip().upper()
            if not (rid and bsrc):
                continue
            if bname:
                by_bname[(rid, bname)] = bsrc
            try:
                rs = int(row.get("ref_start") or 0)
                re = int(row.get("ref_end") or 0)
                if re > rs:
                    by_ref_span[rid].append((rs, re, bsrc))
            except ValueError:
                pass
    return by_bname, dict(by_ref_span)


def _load_qc_boundary_deltas(
    qc_tsv_path: Path,
) -> Tuple[Dict[Tuple[str, str], int], Dict[Tuple[str, str], int]]:
    bdelta_5p: Dict[Tuple[str, str], int] = {}
    bdelta_3p: Dict[Tuple[str, str], int] = {}
    with qc_tsv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rid = (row.get("record_id") or "").strip()
            bname = (row.get("block_name") or "").strip()
            if not (rid and bname):
                continue
            raw_d5 = (row.get("boundary_delta_5p") or "").strip()
            if raw_d5 and raw_d5.upper() != "NA":
                try:
                    bdelta_5p[(rid, bname)] = int(raw_d5)
                except ValueError:
                    pass
            raw_d3 = (row.get("boundary_delta_3p") or "").strip()
            if raw_d3 and raw_d3.upper() != "NA":
                try:
                    bdelta_3p[(rid, bname)] = int(raw_d3)
                except ValueError:
                    pass
    return bdelta_5p, bdelta_3p


def _load_qc_row_metadata(
    qc_tsv_path: Path,
) -> List[Tuple[str, str, str, Optional[int], Optional[int], Optional[int], Optional[int], str]]:
    rows: List[
        Tuple[str, str, str, Optional[int], Optional[int], Optional[int], Optional[int], str]
    ] = []
    with qc_tsv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rid = (row.get("record_id") or "").strip()
            bname = (row.get("block_name") or "").strip()
            gene_n = (row.get("gene_name") or "").strip()
            st = (row.get("classification") or row.get("status") or "").strip().upper()
            if not (rid and bname):
                continue
            rs_val: Optional[int] = None
            re_val: Optional[int] = None
            ss_val: Optional[int] = None
            se_val: Optional[int] = None
            try:
                if (row.get("ref_start") or "").strip():
                    rs_val = int(str(row["ref_start"]).strip())
                if (row.get("ref_end") or "").strip():
                    re_val = int(str(row["ref_end"]).strip())
            except ValueError:
                rs_val, re_val = None, None
            try:
                if (row.get("seq_start") or "").strip():
                    ss_val = int(str(row["seq_start"]).strip())
                if (row.get("seq_end") or "").strip():
                    se_val = int(str(row["seq_end"]).strip())
            except ValueError:
                ss_val, se_val = None, None
            rows.append((rid, bname, gene_n, rs_val, re_val, ss_val, se_val, st))
    return rows


def _load_blocks_tsv(tsv_path: Path) -> List[Dict[str, Any]]:
    blocks: List[Dict[str, Any]] = []
    with tsv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = set(reader.fieldnames or ())
        required_cols = {"block_type", "aln_start", "aln_end"}
        missing_cols = sorted(required_cols - fieldnames)
        if missing_cols:
            raise ValueError(
                f"Malformed blocks TSV '{tsv_path}': missing required column(s) {', '.join(missing_cols)}."
            )
        for row in reader:
            btype = (row.get("block_type") or "").strip()
            if btype not in ("CDS", "CDS_OVERLAP"):
                continue
            fallback = (row.get("codon_fallback") or "").strip()
            if fallback:
                continue
            raw_s = row.get("aln_start")
            raw_e = row.get("aln_end")
            if raw_s is None or raw_e is None:
                raise ValueError(
                    f"Malformed blocks TSV '{tsv_path}': missing 'aln_start'/'aln_end' value."
                )
            blk_item: Dict[str, Any] = {
                "block_name": (row.get("block_name") or "").strip(),
                "block_type": btype,
                "strand": int(row.get("strand") or 1),
                "aln_start": int(raw_s),
                "aln_end": int(raw_e),
                "prefix_cols": int(row.get("prefix_cols") or 0),
                "suffix_cols": int(row.get("suffix_cols") or 0),
                "case4_insertion_cols": _parse_int_list(row.get("case4_insertion_cols")),
                "priority_gene": (row.get("priority_gene") or "").strip(),
                "codon_fallback": fallback,
                "_has_case4_meta": (
                    "case4_insertion_cols" in fieldnames
                    and row.get("case4_insertion_cols") is not None
                ),
            }
            rs_raw = (row.get("ref_start") or "").strip()
            re_raw = (row.get("ref_end") or "").strip()
            if rs_raw and re_raw:
                try:
                    blk_item["ref_start"] = int(rs_raw)
                    blk_item["ref_end"] = int(re_raw)
                except ValueError:
                    pass
            blocks.append(blk_item)
    return blocks


def _resolve_wrapped_gff_features(
    features_by_id: Dict[str, List[FeatureSpan]],
    seq_by_id: Dict[str, str],
    gff_lens: Dict[str, int],
    *,
    features_are_gapped: bool = False,
    genetic_code: int = 1,
    circular: bool = False,
) -> None:
    """
    Disambiguates multi-segment GFF3 CDS features (both 0..seq_len on linear inputs and
    gap-wrapped origin features when circular=True) by comparing linear vs origin-wrapped
    biological order against cumulative GFF3 sub_phases and translation.
    """
    for rid, feats in features_by_id.items():
        seq_r = seq_by_id.get(rid, "")
        seq_len = gff_lens.get(rid, len(seq_r))
        if not seq_len or seq_len <= 0:
            continue
        for feat in feats:
            if feat.feature_type != "CDS" or feat.origin_wrapped or len(feat.sub_locations) < 2:
                continue
            asc = sorted(feat.sub_locations, key=lambda x: (x[0], x[1]))
            has_gap = any(asc[i][1] < asc[i + 1][0] for i in range(len(asc) - 1))
            if not has_gap:
                continue
            if not circular and not (
                asc[0][0] == 0
                and asc[-1][1] == seq_len
                and not (feat.is_partial_start and feat.is_partial_end)
            ):
                continue

            has_sub_ph = len(feat.sub_phases) == len(feat.sub_locations)

            def _score_mode(
                is_wrapped: bool,
                feat: FeatureSpan = feat,
                seq_len: int = seq_len,
                seq_r: str = seq_r,
                has_sub_ph: bool = has_sub_ph,
            ) -> Tuple[int, int, int, int]:
                order = bio_order_indices(feat, seq_len=seq_len, circular=is_wrapped)
                if not order:
                    return (0, 0, 0, 0)
                phase_ok = 0
                if has_sub_ph:
                    curr_p = feat.sub_phases[order[0]] % 3
                    all_ok = True
                    for pos_i in range(len(order) - 1):
                        ps, pe = feat.sub_locations[order[pos_i]]
                        if features_are_gapped and seq_r:
                            seg_len = sum(1 for ch in seq_r[ps:pe] if ch != "-")
                        else:
                            seg_len = max(0, pe - ps)
                        exp_p = (3 - ((seg_len - curr_p) % 3)) % 3
                        nxt_p = feat.sub_phases[order[pos_i + 1]] % 3
                        if nxt_p != exp_p:
                            all_ok = False
                            break
                        curr_p = exp_p
                    phase_ok = 1 if all_ok else 0

                ends_stop = 0
                neg_stops = 0
                clean_cds = 0
                if seq_r:
                    eff_p = (feat.sub_phases[order[0]] % 3) if has_sub_ph else (feat.phase % 3)
                    parts: List[str] = []
                    for idx in order:
                        s_i, e_i = feat.sub_locations[idx]
                        seg_nt = seq_r[s_i:e_i].replace("-", "")
                        if feat.strand == -1:
                            seg_nt = reverse_complement(seg_nt)
                        parts.append(seg_nt)
                    full_nt = "".join(parts)[eff_p:]
                    cod_len = (len(full_nt) // 3) * 3
                    if cod_len >= 3:
                        aa = translate_dna(full_nt[:cod_len], table=genetic_code, allow_partial=False)
                        if aa:
                            ends_stop = 1 if aa.endswith("*") else 0
                            neg_stops = -aa[:-1].count("*")
                            clean_cds = 1 if (ends_stop == 1 and neg_stops == 0) else 0
                return (clean_cds, phase_ok, ends_stop, neg_stops)

            if _score_mode(True) > _score_mode(False):
                feat.origin_wrapped = True
                feat.phase = resolve_feature_bio_5p_phase(feat, seq_len=seq_len, circular=True)


_NON_META_PROSE_PREFIX_RE = re.compile(
    r"^(?:Note|Notes|Comment|Comments|Reference|References|Summary|Warning|Warnings|"
    r"URL|Details|Description|Remark|Remarks|Author|Authors|Title|Journal|PubMed|"
    r"Source|Organism|Assembly|Disclaimer|See|Citation|Contact|Date|Version|Method|"
    r"Pipeline|Tool|ReferenceSequence|RefSeq)\s*:",
    re.IGNORECASE,
)

_UNREC_TITLE_LABEL_RE = re.compile(
    r"^(?:[A-Z][a-z]+(?:\s+[A-Za-z][a-z0-9_-]*)*|"
    r"[A-Z][A-Za-z0-9_-]*\s+[A-Za-z][a-z0-9_-]*(?:\s+[A-Za-z][a-z0-9_-]*)*):\s"
)


def _is_non_meta_comment_line(
    line_txt: str,
    *,
    prev_line: str = "",
    has_clean_semi_continuation: bool = False,
    in_priority_genes: bool = False,
) -> bool:
    if re.search(r"https?://", line_txt, re.IGNORECASE):
        return True
    stripped_known = re.sub(
        r"(?:^|(?<=[\s;]))(?:overlap_mode|block_mode|priority_genes)=",
        "",
        line_txt,
    )
    if "=" in stripped_known:
        return True
    if _NON_META_PROSE_PREFIX_RE.match(line_txt):
        if prev_line.endswith(";"):
            return True
        if prev_line.endswith((",", "=", ":")):
            return False
        ln_r = line_txt.rstrip()
        if (
            in_priority_genes
            and line_txt[:1].islower()
            and (
                ln_r.endswith((",", ";"))
                or re.match(
                    r"^[^;]+;\s*(?:$|(?=overlap_mode=|block_mode=|priority_genes=))",
                    ln_r,
                )
                or has_clean_semi_continuation
            )
        ):
            return False
        return True
    if re.match(r"^[A-Za-z][A-Za-z0-9 _-]*:\s", line_txt):
        if prev_line.endswith(";"):
            return True
        if prev_line.endswith((",", "=", ":")):
            return False
        if _UNREC_TITLE_LABEL_RE.match(line_txt):
            return True
        ln_r = line_txt.rstrip()
        if ln_r.endswith((",", ";")) or re.match(
            r"^[^;]+;\s*(?:$|(?=overlap_mode=|block_mode=|priority_genes=))",
            ln_r,
        ):
            return False
        if has_clean_semi_continuation:
            return False
        return True
    return False


def _split_covered_runs(
    cov_cols: Iterable[int],
    ref_cols: Iterable[int],
    gap_thresh: int = 1,
) -> List[Tuple[int, int]]:
    sorted_cov = sorted(set(cov_cols))
    if not sorted_cov:
        return []
    ref_set = set(ref_cols)
    runs: List[Tuple[int, int]] = []
    run_s = sorted_cov[0]
    prev_c = sorted_cov[0]
    for cur_c in sorted_cov[1:]:
        if cur_c - prev_c > 1:
            gap_ref = sum(1 for ci in range(prev_c + 1, cur_c) if ci in ref_set)
            if gap_ref >= gap_thresh:
                runs.append((run_s, prev_c + 1))
                run_s = cur_c
        prev_c = cur_c
    runs.append((run_s, prev_c + 1))
    return runs


def _feature_has_zero_internal_stops(
    feat: FeatureSpan,
    per_seg: List[Tuple[int, int, Dict[int, int]]],
    aln_seq: str,
    seq_len: int,
    *,
    genetic_code: int = 1,
    circular: bool = False,
) -> bool:
    if not aln_seq or not per_seg:
        return False
    wrapped = is_origin_wrapped_feature(feat, seq_len=seq_len, circular=circular)
    eff_phase = resolve_feature_bio_5p_phase(feat, seq_len=seq_len, circular=wrapped)
    parts: List[str] = []
    aln_len = len(aln_seq)
    for _s_seg, _e_seg, sm_seg in per_seg:
        if not sm_seg:
            continue
        cols_ordered = sorted(sm_seg.keys())
        seg_nt = "".join(
            aln_seq[ci] for ci in cols_ordered if 0 <= ci < aln_len and aln_seq[ci] != "-"
        )
        if feat.strand == -1:
            seg_nt = reverse_complement(seg_nt)
        parts.append(seg_nt)
    full_nt = "".join(parts)[eff_phase:]
    cod_len = (len(full_nt) // 3) * 3
    if cod_len < 3:
        return True
    aa = translate_dna(full_nt[:cod_len], table=genetic_code, allow_partial=False)
    if not aa:
        return True
    is_bio_3p_partial = feat.is_partial_start if feat.strand == -1 else feat.is_partial_end
    istops = (
        aa[:-1].count("*") if (aa.endswith("*") and not is_bio_3p_partial) else aa.count("*")
    )
    return istops == 0


def _get_record_qc_status_for_block(
    rid: str,
    b_name: str,
    blk_ref_s: Any,
    blk_ref_e: Any,
    c0: int,
    c1: int,
    pri_gene: str,
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
) -> Optional[str]:
    if qc_by_bname and (rid, b_name) in qc_by_bname:
        return qc_by_bname[(rid, b_name)]
    if qc_by_ref_span and blk_ref_s is not None and blk_ref_e is not None:
        rs_i, re_i = int(blk_ref_s), int(blk_ref_e)
        if re_i > rs_i:
            best_ov = 0
            best_st: Optional[str] = None
            for q_rs, q_re, q_st in qc_by_ref_span.get(rid, ()):
                ov = max(0, min(q_re, re_i) - max(q_rs, rs_i))
                if ov > best_ov and ov >= 0.5 * (re_i - rs_i):
                    best_ov = ov
                    best_st = q_st
            if best_st is not None:
                return best_st
    if qc_by_aln_span and c1 > c0:
        span_c = c1 - c0
        best_ov_a = 0
        best_st_a: Optional[str] = None
        for q_c0, q_c1, q_gene, q_st in qc_by_aln_span.get(rid, ()):
            ov_a = max(0, min(q_c1, c1) - max(q_c0, c0))
            q_span = max(1, q_c1 - q_c0)
            if ov_a > best_ov_a and ov_a >= 0.5 * q_span and (
                ov_a >= 0.5 * span_c
                or (
                    ov_a >= 0.8 * q_span
                    and q_gene
                    and (
                        (pri_gene and pri_gene.lower() == q_gene.lower())
                        or _bname_has_gene_token(b_name, q_gene)
                    )
                )
            ):
                best_ov_a = ov_a
                best_st_a = q_st
        if best_st_a is not None:
            return best_st_a
    return None


def _is_record_marked_intact_in_qc(
    rid: str,
    b_name: str,
    blk_ref_s: Any,
    blk_ref_e: Any,
    c0: int,
    c1: int,
    pri_gene: str,
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
) -> bool:
    return (
        _get_record_qc_status_for_block(
            rid,
            b_name,
            blk_ref_s,
            blk_ref_e,
            c0,
            c1,
            pri_gene,
            qc_by_bname,
            qc_by_ref_span,
            qc_by_aln_span=qc_by_aln_span,
        )
        == "INTACT"
    )


def _unshifted_blk_sm(
    blk_sm: Dict[int, int],
    c4_cols: Set[int],
    blk_strand: int,
) -> Dict[int, int]:
    if not c4_cols:
        return blk_sm
    ordered = sorted(blk_sm.keys(), reverse=(blk_strand == -1))
    cum = 0
    out: Dict[int, int] = {}
    for ci in ordered:
        if ci in c4_cols:
            cum += 1
        else:
            out[ci] = (blk_sm[ci] - cum) % 3
    return out


def _collect_blk_source_c4_cols(
    blk_c: Dict[str, Any],
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    seq_len_by_id: Dict[str, int],
    aln_len: int,
    circular: bool,
    ref_cand_id: str,
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    *,
    genetic_code: int = 1,
    feat_ov: Optional[FeatureSpan] = None,
    priority_genes: Optional[Sequence[str]] = None,
    overlap_mode: str = "auto",
) -> Set[int]:
    if not blk_sm or c1_b <= c0_b:
        return set()
    blk_g = str(blk_c.get("priority_gene") or "")
    blk_strand = int(blk_c.get("strand", 1))
    b_name = str(blk_c.get("block_name") or "")
    b_type = str(blk_c.get("block_type") or "CDS")
    blk_ref_s = blk_c.get("ref_start")
    blk_ref_e = blk_c.get("ref_end")
    c4_cols = _collect_c4_only_gap_cols(
        aln_seqs,
        c0_b,
        c1_b,
        b_name,
        blk_strand,
        blk_ref_s,
        blk_ref_e,
        cds_maps_by_id,
        qc_by_bname,
        qc_by_ref_span,
        b_type=b_type,
        pri_gene=blk_g,
        qc_by_aln_span=qc_by_aln_span,
    )
    blk_cols_in = sorted(ci for ci in blk_sm if c0_b <= ci < c1_b)
    if not blk_cols_in:
        return c4_cols
    blk_cols_set = set(blk_cols_in)
    bio_cols = list(reversed(blk_cols_in)) if blk_strand == -1 else blk_cols_in

    src_rid = ""
    src_feat: Optional[FeatureSpan] = None
    src_ps: List[Tuple[int, int, Dict[int, int]]] = []
    cand_order = ([ref_cand_id] if ref_cand_id in aln_seqs else []) + [
        rid for rid in aln_seqs if rid != ref_cand_id
    ]
    for rid_s in cand_order:
        s_aln = aln_seqs[rid_s]
        if all(0 <= ci < len(s_aln) and s_aln[ci] != "-" for ci in blk_cols_set):
            for ft_s, _fm_s, ps_s in cds_maps_by_id.get(rid_s, []):
                if any(
                    all(ci in sm_s and sm_s[ci] == blk_sm[ci] for ci in blk_cols_set)
                    for _ss, _ee, sm_s in ps_s
                ):
                    src_rid = rid_s
                    src_feat = ft_s
                    src_ps = ps_s
                    break
        if src_rid:
            break
    if not src_rid:
        src_rid = ref_cand_id
        best_cov_s = 0
        for ft_s, _fm_s, ps_s in cds_maps_by_id.get(src_rid, []):
            if ft_s.strand != blk_strand:
                continue
            ov_s = sum(
                1 for _ss, _ee, sm_s in ps_s for ci in sm_s if ci in blk_cols_set
            )
            if ov_s > best_cov_s:
                best_cov_s = ov_s
                src_feat = ft_s
                src_ps = ps_s
    other_rids = [rid for rid in aln_seqs if rid != src_rid]
    if not other_rids:
        return c4_cols

    non_pri_names = _collect_non_pri_cohort_names(cds_maps_by_id, b_type, blk_g, c0_b, c1_b)
    excl_src = _check_record_exclusion_for_block(
        src_rid,
        aln_seqs.get(src_rid, ""),
        c0_b,
        c1_b,
        b_name,
        blk_strand,
        blk_ref_s,
        blk_ref_e,
        cds_maps_by_id.get(src_rid, []),
        qc_by_bname,
        qc_by_ref_span,
        b_type=b_type,
        pri_gene=blk_g,
        non_pri_names=non_pri_names,
        qc_by_aln_span=qc_by_aln_span,
    )
    src_marked_intact = _is_record_marked_intact_in_qc(
        src_rid,
        b_name,
        blk_ref_s,
        blk_ref_e,
        c0_b,
        c1_b,
        blk_g,
        qc_by_bname,
        qc_by_ref_span,
        qc_by_aln_span=qc_by_aln_span,
    )
    if src_marked_intact and excl_src not in _C4_QC_STATUSES:
        return c4_cols

    src_len = seq_len_by_id.get(src_rid, aln_len)
    src_mod3_ok = (
        src_feat is not None
        and _feature_per_seg_is_intact(src_feat, src_ps, src_len, circular=circular)
    )
    src_has_stops = (
        src_feat is not None
        and src_mod3_ok
        and not _feature_has_zero_internal_stops(
            src_feat,
            src_ps,
            aln_seqs.get(src_rid, ""),
            src_len,
            genetic_code=genetic_code,
            circular=circular,
        )
    )

    def _pg_rank(feat_chk: Optional[FeatureSpan]) -> Optional[int]:
        if feat_chk is None or not priority_genes:
            return None
        for idx_p, pg_p in enumerate(priority_genes):
            pg_clean = str(pg_p or "").strip()
            if pg_clean and (
                _feature_matches_name(feat_chk, pg_clean)
                or feat_chk.gene_name.lower() == pg_clean.lower()
            ):
                return idx_p
        return None

    ov_rank = _pg_rank(feat_ov)
    src_rank = _pg_rank(src_feat)
    ov_priority_override = False
    if (
        feat_ov is not None
        and overlap_mode == "primary"
        and src_mod3_ok
        and ov_rank is not None
        and (src_rank is None or ov_rank < src_rank)
    ):
        src_has_ov_gene = False
        for ft_s, _fm_s, ps_s in cds_maps_by_id.get(src_rid, []):
            if ft_s.strand != feat_ov.strand:
                continue
            if feat_ov.gene_name and ft_s.gene_name and (
                _feature_matches_name(ft_s, feat_ov.gene_name)
                or ft_s.gene_name.lower() == feat_ov.gene_name.lower()
            ):
                if any(
                    c0_b <= ci < c1_b for _ss, _ee, sm_s in ps_s for ci in sm_s
                ):
                    src_has_ov_gene = True
                    break
        if not src_has_ov_gene:
            ov_priority_override = True

    if not (excl_src in _C4_QC_STATUSES or src_has_stops or ov_priority_override):
        return c4_cols

    need_co_carrier = (
        ov_priority_override
        and excl_src not in _C4_QC_STATUSES
        and not src_has_stops
    )

    for rid_ok, cds_ok in cds_maps_by_id.items():
        if rid_ok == src_rid or not aln_seqs.get(rid_ok):
            continue
        if (
            _check_record_exclusion_for_block(
                rid_ok,
                aln_seqs[rid_ok],
                c0_b,
                c1_b,
                b_name,
                blk_strand,
                blk_ref_s,
                blk_ref_e,
                cds_ok,
                qc_by_bname,
                qc_by_ref_span,
                b_type=b_type,
                pri_gene=blk_g,
                non_pri_names=non_pri_names,
                qc_by_aln_span=qc_by_aln_span,
            )
            is not None
        ):
            continue
        rid_ok_len = seq_len_by_id.get(rid_ok, aln_len)
        ov_cols_on_ok: Set[int] = set()
        if need_co_carrier:
            has_intact_ov_on_ok = False
            assert feat_ov is not None
            for ft_o, _fm_o, ps_o in cds_ok:
                if ft_o.strand != feat_ov.strand:
                    continue
                if feat_ov.gene_name and not (
                    ft_o.gene_name
                    and (
                        _feature_matches_name(ft_o, feat_ov.gene_name)
                        or ft_o.gene_name.lower() == feat_ov.gene_name.lower()
                    )
                ):
                    continue
                if ft_o.strand == blk_strand and blk_g and ft_o.gene_name and (
                    _feature_matches_name(ft_o, blk_g)
                    or ft_o.gene_name.lower() == blk_g.lower()
                ):
                    continue
                seg_cols_o = {
                    ci for _ss, _ee, sm_o in ps_o for ci in sm_o if c0_b <= ci < c1_b
                }
                if not seg_cols_o:
                    continue
                if _feature_per_seg_is_intact(
                    ft_o, ps_o, rid_ok_len, circular=circular
                ) and _feature_has_zero_internal_stops(
                    ft_o,
                    ps_o,
                    aln_seqs[rid_ok],
                    rid_ok_len,
                    genetic_code=genetic_code,
                    circular=circular,
                ):
                    has_intact_ov_on_ok = True
                    ov_cols_on_ok.update(seg_cols_o)
                    break
            if not has_intact_ov_on_ok:
                continue
        for feat_ok, _fm_ok, ps_ok in cds_ok:
            if feat_ok.strand != blk_strand:
                continue
            if blk_g and feat_ok.gene_name and not (
                _feature_matches_name(feat_ok, blk_g)
                or feat_ok.gene_name.lower() == blk_g.lower()
            ):
                continue
            if not _feature_per_seg_is_intact(feat_ok, ps_ok, rid_ok_len, circular=circular):
                continue
            if not _feature_has_zero_internal_stops(
                feat_ok,
                ps_ok,
                aln_seqs[rid_ok],
                rid_ok_len,
                genetic_code=genetic_code,
                circular=circular,
            ):
                continue
            for _s_ok, _e_ok, sm_ok in ps_ok:
                shared = [ci for ci in bio_cols if ci in sm_ok]
                if len(shared) < max(3, int(0.75 * len(blk_cols_in))):
                    continue
                src_only_ins = {
                    ci
                    for ci in bio_cols
                    if ci not in sm_ok
                    and all(
                        0 <= ci < len(aln_seqs[r_o]) and aln_seqs[r_o][ci] == "-"
                        for r_o in other_rids
                    )
                }
                if not src_only_ins:
                    continue
                n_match = sum(1 for ci in shared if sm_ok[ci] == blk_sm[ci])
                if n_match < 3 or n_match == len(shared):
                    continue
                cum_ins = 0
                explained_all = True
                max_clean_seg = 0
                cur_clean_seg = 0
                for ci in bio_cols:
                    if ci in src_only_ins:
                        cum_ins += 1
                        if cur_clean_seg > max_clean_seg:
                            max_clean_seg = cur_clean_seg
                        cur_clean_seg = 0
                        continue
                    if ci not in sm_ok:
                        continue
                    if ((blk_sm[ci] - sm_ok[ci] - cum_ins) % 3) != 0:
                        explained_all = False
                        break
                    if sm_ok[ci] == blk_sm[ci]:
                        cur_clean_seg += 1
                    else:
                        if cur_clean_seg > max_clean_seg:
                            max_clean_seg = cur_clean_seg
                        cur_clean_seg = 0
                if cur_clean_seg > max_clean_seg:
                    max_clean_seg = cur_clean_seg
                if not explained_all or max_clean_seg < 3:
                    continue
                if need_co_carrier and ov_cols_on_ok:
                    ov_lo, ov_hi = min(ov_cols_on_ok), max(ov_cols_on_ok)
                    if not all(ov_lo <= ci <= ov_hi for ci in src_only_ins):
                        continue
                c4_cols.update(src_only_ins)
    return c4_cols


def _feature_mod3_intact_strict(
    feat: FeatureSpan,
    per_seg: List[Tuple[int, int, Dict[int, int]]],
    seq_len: int,
    circular: bool = False,
) -> bool:
    spliced_len = sum(len(sm) for _s, _e, sm in per_seg) if per_seg else 0
    if spliced_len <= 0:
        return False
    is_bio_3p_partial = feat.is_partial_start if feat.strand == -1 else feat.is_partial_end
    if is_bio_3p_partial:
        return True
    wrapped = is_origin_wrapped_feature(feat, seq_len=seq_len, circular=circular)
    eff_phase = resolve_feature_bio_5p_phase(feat, seq_len=seq_len, circular=wrapped)
    return ((spliced_len - eff_phase) % 3) == 0


def _aggregate_feat_cols_in_block(
    ps_m: List[Tuple[int, int, Dict[int, int]]],
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
) -> Dict[int, int]:
    if not ps_m:
        return {}
    if len(ps_m) == 1:
        return {ci: p for ci, p in ps_m[0][2].items() if c0_b <= ci < c1_b}
    seg_scored: List[Tuple[int, int, Dict[int, int]]] = []
    for _s, _e, sm_m in ps_m:
        cols_in = {ci: p for ci, p in sm_m.items() if c0_b <= ci < c1_b}
        if not cols_in:
            continue
        frame_hits = sum(1 for ci, p in cols_in.items() if ci in blk_sm and p == blk_sm[ci])
        seg_scored.append((len(cols_in), frame_hits, cols_in))
    seg_scored.sort(key=lambda item: (item[0], item[1]))
    out: Dict[int, int] = {}
    for _n, _fh, cols_in in seg_scored:
        out.update(cols_in)
    return out


def _iter_ortho_blk_carriers(
    blk_c: Dict[str, Any],
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    seq_len_by_id: Dict[str, int],
    aln_len: int,
    circular: bool,
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    *,
    genetic_code: int = 1,
    c4_cols: Optional[Set[int]] = None,
) -> List[
    Tuple[
        str,
        str,
        int,
        FeatureSpan,
        List[Tuple[int, int, Dict[int, int]]],
        Dict[int, int],
        List[int],
        bool,
        bool,
    ]
]:
    blk_g = str(blk_c.get("priority_gene") or "")
    blk_strand = int(blk_c.get("strand", 1))
    b_name = str(blk_c.get("block_name") or "")
    b_type = str(blk_c.get("block_type") or "CDS")
    blk_ref_s = blk_c.get("ref_start")
    blk_ref_e = blk_c.get("ref_end")
    non_pri_names = _collect_non_pri_cohort_names(cds_maps_by_id, b_type, blk_g, c0_b, c1_b)
    blk_sm_in = [ci for ci in blk_sm if c0_b <= ci < c1_b]
    if not blk_sm_in:
        return []
    c4_set = c4_cols or set()
    min_shared = min(3, len(blk_sm_in))
    out: List[
        Tuple[
            str,
            str,
            int,
            FeatureSpan,
            List[Tuple[int, int, Dict[int, int]]],
            Dict[int, int],
            List[int],
            bool,
            bool,
        ]
    ] = []
    for rid_m, cds_m in cds_maps_by_id.items():
        aln_m = aln_seqs.get(rid_m, "")
        if not cds_m or not aln_m:
            continue
        excl_m = _check_record_exclusion_for_block(
            rid_m,
            aln_m,
            c0_b,
            c1_b,
            b_name,
            blk_strand,
            blk_ref_s,
            blk_ref_e,
            cds_m,
            qc_by_bname,
            qc_by_ref_span,
            b_type=b_type,
            pri_gene=blk_g,
            non_pri_names=non_pri_names,
            qc_by_aln_span=qc_by_aln_span,
        )
        rid_m_len = seq_len_by_id.get(rid_m, aln_len)
        qc_st_m = _get_record_qc_status_for_block(
            rid_m,
            b_name,
            blk_ref_s,
            blk_ref_e,
            c0_b,
            c1_b,
            blk_g,
            qc_by_bname,
            qc_by_ref_span,
            qc_by_aln_span=qc_by_aln_span,
        )
        qc_premature = qc_st_m == "PREMATURE_STOP"
        cands_m: List[
            Tuple[
                bool,
                FeatureSpan,
                List[Tuple[int, int, Dict[int, int]]],
                Dict[int, int],
                List[int],
                Set[int],
                bool,
                bool,
                bool,
            ]
        ] = []
        name_match_cols: Set[int] = set()
        for feat_m, _fm_m, ps_m in cds_m:
            if feat_m.strand != blk_strand:
                continue
            feat_cols_in = _aggregate_feat_cols_in_block(ps_m, blk_sm, c0_b, c1_b)
            shared_cols = sorted(ci for ci in feat_cols_in if ci in blk_sm)
            if len(shared_cols) < min_shared:
                continue
            name_match = bool(
                blk_g
                and feat_m.gene_name
                and (
                    _feature_matches_name(feat_m, blk_g)
                    or feat_m.gene_name.lower() == blk_g.lower()
                )
            )
            if name_match:
                name_match_cols.update(shared_cols)
            interior_non_mod3_gaps: Set[int] = set()
            for _s_seg, _e_seg, sm_seg in ps_m:
                seg_cols_in = sorted(ci for ci in sm_seg if c0_b <= ci < c1_b)
                if len(seg_cols_in) >= 2:
                    interior_non_mod3_gaps.update(
                        _non_mod3_blk_gap_cols(
                            aln_m, blk_sm, seg_cols_in[0], seg_cols_in[-1] + 1
                        )
                    )
            has_non_mod3_ins = _feat_has_non_mod3_extra_ins(
                feat_cols_in, blk_sm, c0_b, c1_b, c4_set
            )
            stops_ok_c = _feature_has_zero_internal_stops(
                feat_m,
                ps_m,
                aln_m,
                rid_m_len,
                genetic_code=genetic_code,
                circular=circular,
            )
            mod3_strict = _feature_mod3_intact_strict(
                feat_m, ps_m, rid_m_len, circular=circular
            )
            cands_m.append(
                (
                    name_match,
                    feat_m,
                    ps_m,
                    feat_cols_in,
                    shared_cols,
                    interior_non_mod3_gaps,
                    has_non_mod3_ins,
                    stops_ok_c,
                    mod3_strict,
                )
            )
        blk_gaps_m: Set[int] = (
            _non_mod3_blk_gap_cols(aln_m, blk_sm, c0_b, c1_b)
            if qc_st_m not in _C4_QC_STATUSES
            else set()
        )
        if excl_m in _C4_QC_STATUSES:
            allow_split_override = False
            if excl_m == "SPLIT_GENE_DEGRADED" and qc_st_m not in _C4_QC_STATUSES:
                cov_thresh = max(1, int(0.05 * len(blk_sm_in)))
                cov_cands = [item for item in cands_m if len(item[4]) >= cov_thresh]
                has_oof_cov_cand = any(
                    any(item[3][ci] != blk_sm[ci] for ci in item[4])
                    for item in cov_cands
                )
                split_edge_override = bool(blk_gaps_m) and has_oof_cov_cand
                if split_edge_override or any(
                    item[1].is_partial_start
                    or item[1].is_partial_end
                    or not item[8]
                    or (not item[7] and not qc_premature)
                    or item[6]
                    or (
                        bool(item[5])
                        and (
                            item[0]
                            or any(item[3][ci] == blk_sm[ci] for ci in item[4])
                            or len(item[4]) >= max(3, int(0.5 * len(blk_sm_in)))
                        )
                    )
                    for item in cov_cands
                ):
                    allow_split_override = True
            if not allow_split_override:
                continue
        for (
            name_match,
            feat_m,
            ps_m,
            feat_cols_in,
            shared_cols,
            interior_non_mod3_gaps,
            has_non_mod3_ins,
            stops_ok_c,
            mod3_strict,
        ) in cands_m:
            if not name_match:
                is_bio_3p_partial = (
                    feat_m.is_partial_start if feat_m.strand == -1 else feat_m.is_partial_end
                )
                is_defective = (
                    (not is_bio_3p_partial and not mod3_strict)
                    or bool(interior_non_mod3_gaps)
                    or has_non_mod3_ins
                    or (not stops_ok_c and not qc_premature)
                )
                has_adj_left_gap = bool(
                    blk_gaps_m
                    and any(
                        ci < shared_cols[0]
                        and all(aln_m[gk] == "-" for gk in range(ci + 1, shared_cols[0]))
                        for ci in blk_gaps_m
                    )
                    and not (
                        feat_m.is_partial_start
                        and all(aln_m[gk] == "-" for gk in range(c0_b, shared_cols[0]))
                    )
                )
                has_adj_right_gap = bool(
                    blk_gaps_m
                    and any(
                        ci > shared_cols[-1]
                        and all(aln_m[gk] == "-" for gk in range(shared_cols[-1] + 1, ci))
                        for ci in blk_gaps_m
                    )
                    and not (
                        feat_m.is_partial_end
                        and all(aln_m[gk] == "-" for gk in range(shared_cols[-1] + 1, c1_b))
                    )
                )
                has_adj_split_gap = bool(
                    qc_st_m not in _C4_QC_STATUSES
                    and (has_adj_left_gap or has_adj_right_gap)
                )
                if name_match_cols and not is_defective and not has_adj_split_gap:
                    ov_nm = len(set(shared_cols) & name_match_cols)
                    if ov_nm >= max(3, int(0.5 * len(shared_cols))) or (
                        len(name_match_cols) >= int(0.90 * len(blk_sm_in)) and ov_nm > 0
                    ):
                        continue
                same_frame_cnt = sum(
                    1 for ci in shared_cols if feat_cols_in[ci] == blk_sm[ci]
                )
                is_ortho = (
                    same_frame_cnt >= 3
                    or (
                        len(shared_cols) >= int(0.75 * len(blk_sm_in))
                        and same_frame_cnt >= 1
                    )
                    or is_defective
                    or has_adj_split_gap
                )
                if not is_ortho:
                    continue
            out.append(
                (
                    rid_m,
                    aln_m,
                    rid_m_len,
                    feat_m,
                    ps_m,
                    feat_cols_in,
                    shared_cols,
                    name_match,
                    qc_premature,
                )
            )
    return out


def _collect_non_c4_frameshift_cols(
    blk_c: Dict[str, Any],
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
    c4_cols: Set[int],
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    seq_len_by_id: Dict[str, int],
    aln_len: int,
    circular: bool,
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    *,
    genetic_code: int = 1,
) -> Set[int]:
    if not blk_sm or c1_b <= c0_b:
        return set()
    fs_cols: Set[int] = set()
    carriers = _iter_ortho_blk_carriers(
        blk_c,
        blk_sm,
        c0_b,
        c1_b,
        aln_seqs,
        cds_maps_by_id,
        seq_len_by_id,
        aln_len,
        circular,
        qc_by_bname,
        qc_by_ref_span,
        qc_by_aln_span=qc_by_aln_span,
        genetic_code=genetic_code,
        c4_cols=c4_cols,
    )
    for (
        _rid_m,
        aln_m,
        rid_m_len,
        feat_m,
        ps_m,
        feat_cols_in,
        shared_cols,
        _name_match,
        qc_premature,
    ) in carriers:
        extra_m = sorted(
            ci
            for ci in feat_cols_in
            if c0_b <= ci < c1_b and ci not in blk_sm and ci not in c4_cols
        )
        if not extra_m:
            continue
        mod3_m = _feature_per_seg_is_intact(feat_m, ps_m, rid_m_len, circular=circular)
        mod3_strict_m = _feature_mod3_intact_strict(feat_m, ps_m, rid_m_len, circular=circular)
        stops_ok_m = _feature_has_zero_internal_stops(
            feat_m,
            ps_m,
            aln_m,
            rid_m_len,
            genetic_code=genetic_code,
            circular=circular,
        )
        frame_disc = any(feat_cols_in[ci] != blk_sm[ci] for ci in shared_cols)
        if (
            not mod3_m
            or not mod3_strict_m
            or (not stops_ok_m and not qc_premature)
            or frame_disc
        ):
            fs_cols.update(extra_m)
            continue
        runs_m: List[List[int]] = [[extra_m[0]]]
        for ci in extra_m[1:]:
            if any(blk_c_col in blk_sm for blk_c_col in range(runs_m[-1][-1] + 1, ci)):
                runs_m.append([ci])
            else:
                runs_m[-1].append(ci)
        for r_m in runs_m:
            if (len(r_m) % 3) != 0:
                fs_cols.update(r_m)
    return fs_cols


def _non_mod3_blk_gap_cols(
    aln_seq: str,
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
) -> Set[int]:
    if not aln_seq:
        return {ci for ci in blk_sm if c0_b <= ci < c1_b}
    bad_cols: Set[int] = set()
    gap_run: List[int] = []
    for ci in sorted(ci for ci in blk_sm if c0_b <= ci < c1_b):
        if ci < 0 or ci >= len(aln_seq) or aln_seq[ci] == "-":
            gap_run.append(ci)
        else:
            if (len(gap_run) % 3) != 0:
                bad_cols.update(gap_run)
            gap_run.clear()
    if (len(gap_run) % 3) != 0:
        bad_cols.update(gap_run)
    return bad_cols


def _has_non_mod3_blk_gap(
    aln_seq: str,
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
) -> bool:
    return bool(_non_mod3_blk_gap_cols(aln_seq, blk_sm, c0_b, c1_b))


def _non_mod3_extra_ins_cols(
    feat_cols_in: Dict[int, int],
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
    c4_cols: Set[int],
) -> Set[int]:
    extra_m = sorted(
        ci for ci in feat_cols_in if c0_b <= ci < c1_b and ci not in blk_sm and ci not in c4_cols
    )
    if not extra_m:
        return set()
    runs_m: List[List[int]] = [[extra_m[0]]]
    for ci in extra_m[1:]:
        if any(blk_c_col in blk_sm for blk_c_col in range(runs_m[-1][-1] + 1, ci)):
            runs_m.append([ci])
        else:
            runs_m[-1].append(ci)
    out: Set[int] = set()
    for r_m in runs_m:
        if (len(r_m) % 3) != 0:
            out.update(r_m)
    return out


def _feat_has_non_mod3_extra_ins(
    feat_cols_in: Dict[int, int],
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
    c4_cols: Set[int],
) -> bool:
    return bool(_non_mod3_extra_ins_cols(feat_cols_in, blk_sm, c0_b, c1_b, c4_cols))


def _collect_non_excl_blk_gap_cols(
    blk_c: Dict[str, Any],
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    *,
    seq_len_by_id: Optional[Dict[str, int]] = None,
    aln_len: Optional[int] = None,
    circular: bool = False,
    genetic_code: int = 1,
    c4_cols: Optional[Set[int]] = None,
) -> Set[int]:
    if not blk_sm or c1_b <= c0_b:
        return set()
    blk_sm_in = sorted(ci for ci in blk_sm if c0_b <= ci < c1_b)
    if not blk_sm_in:
        return set()
    c4_set = c4_cols or set()
    eff_seq_lens = seq_len_by_id if seq_len_by_id is not None else {
        rid: len(s.replace("-", "")) for rid, s in aln_seqs.items()
    }
    eff_aln_len = (
        aln_len
        if aln_len is not None
        else max((len(s) for s in aln_seqs.values()), default=0)
    )
    bad_cols: Set[int] = set()
    carriers = _iter_ortho_blk_carriers(
        blk_c,
        blk_sm,
        c0_b,
        c1_b,
        aln_seqs,
        cds_maps_by_id,
        eff_seq_lens,
        eff_aln_len,
        circular,
        qc_by_bname,
        qc_by_ref_span,
        qc_by_aln_span=qc_by_aln_span,
        genetic_code=genetic_code,
        c4_cols=c4_set,
    )
    for (
        _rid_m,
        aln_m,
        rid_m_len,
        feat_m,
        ps_m,
        feat_cols_in,
        shared_cols,
        name_match,
        qc_premature,
    ) in carriers:
        mod3_m = _feature_per_seg_is_intact(feat_m, ps_m, rid_m_len, circular=circular)
        mod3_strict_m = _feature_mod3_intact_strict(feat_m, ps_m, rid_m_len, circular=circular)
        stops_ok_m = _feature_has_zero_internal_stops(
            feat_m,
            ps_m,
            aln_m,
            rid_m_len,
            genetic_code=genetic_code,
            circular=circular,
        )
        discordant_m = [ci for ci in shared_cols if feat_cols_in[ci] != blk_sm[ci]]
        is_clean_m = (
            (not discordant_m)
            and mod3_m
            and mod3_strict_m
            and (stops_ok_m or qc_premature)
        )
        left_p = bool(feat_m.is_partial_start)
        right_p = bool(feat_m.is_partial_end)
        lo_c = (
            shared_cols[0]
            if (
                left_p
                and is_clean_m
                and all(
                    0 <= ci < len(aln_m) and aln_m[ci] == "-"
                    for ci in blk_sm_in
                    if ci < shared_cols[0]
                )
            )
            else c0_b
        )
        hi_c = (
            (shared_cols[-1] + 1)
            if (
                right_p
                and is_clean_m
                and all(
                    0 <= ci < len(aln_m) and aln_m[ci] == "-"
                    for ci in blk_sm_in
                    if ci > shared_cols[-1]
                )
            )
            else c1_b
        )
        gaps_m = _non_mod3_blk_gap_cols(aln_m, blk_sm, lo_c, hi_c)
        bad_cols.update(gaps_m)
        extra_ins_cols_m = _non_mod3_extra_ins_cols(
            feat_cols_in, blk_sm, c0_b, c1_b, c4_set
        )
        has_interior_gap_m = any(shared_cols[0] <= ci <= shared_cols[-1] for ci in gaps_m)
        has_interior_ins_m = any(
            shared_cols[0] <= ci <= shared_cols[-1] for ci in extra_ins_cols_m
        )
        same_frame_cnt_m = sum(1 for ci in shared_cols if feat_cols_in[ci] == blk_sm[ci])
        if (
            (not gaps_m or (not has_interior_gap_m and (name_match or same_frame_cnt_m > 0)))
            and (
                not extra_ins_cols_m
                or (not has_interior_ins_m and (name_match or same_frame_cnt_m > 0))
            )
        ):
            if discordant_m:
                bad_cols.update(discordant_m)
            if not mod3_m or not mod3_strict_m or (not stops_ok_m and not qc_premature):
                bad_cols.update(shared_cols)
    return bad_cols


def _drop_flank_masked_runs(
    blk_c: Dict[str, Any],
    blk_sm: Dict[int, int],
    c0_b: int,
    c1_b: int,
    runs_in: List[Tuple[int, int]],
    aln_seqs: Dict[str, str],
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    qc_by_bname: Dict[Tuple[str, str], str],
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]],
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    *,
    seq_len_by_id: Optional[Dict[str, int]] = None,
    aln_len: Optional[int] = None,
    circular: bool = False,
    genetic_code: int = 1,
    c4_cols: Optional[Set[int]] = None,
    rid_ov: str = "",
) -> List[Tuple[int, int]]:
    if not runs_in or not blk_sm or c1_b <= c0_b:
        return runs_in
    blk_sm_in = sorted(ci for ci in blk_sm if c0_b <= ci < c1_b)
    if not blk_sm_in:
        return runs_in
    c4_set = c4_cols or set()
    eff_seq_lens = seq_len_by_id if seq_len_by_id is not None else {
        rid: len(s.replace("-", "")) for rid, s in aln_seqs.items()
    }
    eff_aln_len = (
        aln_len
        if aln_len is not None
        else max((len(s) for s in aln_seqs.values()), default=0)
    )
    rem_segs: List[Tuple[int, int]] = [(c0_b, c1_b)]
    for sb, eb in runs_in:
        if eb <= sb:
            continue
        next_segs: List[Tuple[int, int]] = []
        for s0, e0 in rem_segs:
            if eb <= s0 or sb >= e0:
                next_segs.append((s0, e0))
            else:
                if s0 < sb:
                    next_segs.append((s0, sb))
                if eb < e0:
                    next_segs.append((eb, e0))
        rem_segs = next_segs
    if not rem_segs:
        return runs_in

    blk_g = str(blk_c.get("priority_gene") or "")
    blk_strand = int(blk_c.get("strand", 1))
    non_pri_names = _collect_non_pri_cohort_names(cds_maps_by_id, "CDS", blk_g, c0_b, c1_b)
    src_cds_c = blk_c.get("_source_cds")
    flank_bodies: List[Tuple[int, int, int, int, str]] = []
    for fl_s, fl_e in rem_segs:
        if fl_e <= fl_s:
            continue
        pref_fl, suff_fl = 0, 0
        if src_cds_c is not None:
            f_rc, fm_rc, ps_rc, src_len_fb = src_cds_c
            sm_use = _select_matching_seg_map(ps_rc, fm_rc, fl_s, fl_e)
            pref_fl, suff_fl, ok_fl = _safe_boundary_trim_from_source(
                f_rc,
                fm_rc,
                sm_use,
                ps_rc,
                src_len_fb,
                fl_s,
                fl_e,
                c4_gap_cols=c4_set,
                circular=circular,
            )
            if not ok_fl:
                pref_fl, suff_fl = 0, 0
        else:
            fl_cols = [ci for ci in blk_sm_in if fl_s <= ci < fl_e]
            if fl_cols:
                if blk_strand == -1:
                    pref_fl = (blk_sm[fl_cols[0]] + 1) % 3
                    suff_fl = (3 - blk_sm[fl_cols[-1]]) % 3
                else:
                    pref_fl = (3 - blk_sm[fl_cols[0]]) % 3
                    suff_fl = (blk_sm[fl_cols[-1]] + 1) % 3
                if (pref_fl + suff_fl) > (fl_e - fl_s):
                    pref_fl, suff_fl = 0, 0
        b_s = fl_s + pref_fl
        b_e = max(b_s, fl_e - suff_fl)
        flank_bodies.append((fl_s, fl_e, b_s, b_e, f"CDS_{blk_g or fl_s}_{fl_s}_{fl_e}"))

    carriers = _iter_ortho_blk_carriers(
        blk_c,
        blk_sm,
        c0_b,
        c1_b,
        aln_seqs,
        cds_maps_by_id,
        eff_seq_lens,
        eff_aln_len,
        circular,
        qc_by_bname,
        qc_by_ref_span,
        qc_by_aln_span=qc_by_aln_span,
        genetic_code=genetic_code,
        c4_cols=c4_set,
    )
    masked_bad_cols: Set[int] = set()
    for (
        rid_m,
        aln_m,
        rid_m_len,
        feat_m,
        ps_m,
        feat_cols_in,
        shared_cols,
        name_match,
        qc_premature,
    ) in carriers:
        mod3_m = _feature_per_seg_is_intact(feat_m, ps_m, rid_m_len, circular=circular)
        mod3_strict_m = _feature_mod3_intact_strict(feat_m, ps_m, rid_m_len, circular=circular)
        stops_ok_m = _feature_has_zero_internal_stops(
            feat_m,
            ps_m,
            aln_m,
            rid_m_len,
            genetic_code=genetic_code,
            circular=circular,
        )
        discordant_m = [ci for ci in shared_cols if feat_cols_in[ci] != blk_sm[ci]]
        bad_intact = (not mod3_m) or (not mod3_strict_m) or (not stops_ok_m and not qc_premature)
        if not discordant_m and not bad_intact:
            continue
        non_mod3_ins_cols = _non_mod3_extra_ins_cols(
            feat_cols_in, blk_sm, c0_b, c1_b, c4_set
        )
        same_frame_cnt_m = sum(1 for ci in shared_cols if feat_cols_in[ci] == blk_sm[ci])
        is_clean_m = (not discordant_m) and not bad_intact
        left_p = bool(feat_m.is_partial_start)
        right_p = bool(feat_m.is_partial_end)
        lo_c = (
            shared_cols[0]
            if (
                left_p
                and is_clean_m
                and all(
                    0 <= ci < len(aln_m) and aln_m[ci] == "-"
                    for ci in blk_sm_in
                    if ci < shared_cols[0]
                )
            )
            else c0_b
        )
        hi_c = (
            (shared_cols[-1] + 1)
            if (
                right_p
                and is_clean_m
                and all(
                    0 <= ci < len(aln_m) and aln_m[ci] == "-"
                    for ci in blk_sm_in
                    if ci > shared_cols[-1]
                )
            )
            else c1_b
        )
        gaps_m = _non_mod3_blk_gap_cols(aln_m, blk_sm, lo_c, hi_c)
        has_adj_gap_ov = bool(
            gaps_m
            and (
                (
                    any(
                        ci < shared_cols[0]
                        and all(aln_m[gk] == "-" for gk in range(ci + 1, shared_cols[0]))
                        for ci in gaps_m
                    )
                    and not (
                        left_p
                        and all(aln_m[gk] == "-" for gk in range(c0_b, shared_cols[0]))
                    )
                )
                or (
                    any(
                        ci > shared_cols[-1]
                        and all(aln_m[gk] == "-" for gk in range(shared_cols[-1] + 1, ci))
                        for ci in gaps_m
                    )
                    and not (
                        right_p
                        and all(aln_m[gk] == "-" for gk in range(shared_cols[-1] + 1, c1_b))
                    )
                )
            )
        )
        if (
            not name_match
            and same_frame_cnt_m == 0
            and not has_adj_gap_ov
            and (
                (rid_ov and rid_m == rid_ov)
                or (not bad_intact and not non_mod3_ins_cols)
            )
        ):
            continue
        flank_defect_cols = gaps_m | non_mod3_ins_cols
        if not flank_defect_cols:
            continue
        caught_in_flank_body = False
        for fl_s, fl_e, b_s, b_e, fl_bname in flank_bodies:
            if not any(b_s <= ci < b_e and ci not in c4_set for ci in flank_defect_cols):
                continue
            if not any(aln_m[ci] != "-" for ci in range(fl_s, fl_e)):
                continue
            if (
                _check_record_exclusion_for_block(
                    rid_m,
                    aln_m,
                    fl_s,
                    fl_e,
                    fl_bname,
                    blk_strand,
                    None,
                    None,
                    cds_maps_by_id.get(rid_m, []),
                    qc_by_bname,
                    qc_by_ref_span,
                    b_type="CDS",
                    pri_gene=blk_g,
                    non_pri_names=non_pri_names,
                    qc_by_aln_span=qc_by_aln_span,
                )
                is None
            ):
                caught_in_flank_body = True
                break
        if not caught_in_flank_body:
            if discordant_m:
                masked_bad_cols.update(discordant_m)
            if bad_intact or non_mod3_ins_cols:
                masked_bad_cols.update(shared_cols)
    if not masked_bad_cols:
        return runs_in
    return [
        (rs_r, re_r)
        for rs_r, re_r in runs_in
        if not any(rs_r <= ci < re_r for ci in masked_bad_cols)
    ]


def _has_coexisting_dual_coding(
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ],
    aln_seqs: Dict[str, str],
    ref_cand_id: str,
    blk_strand: int,
    blk_sm: Dict[int, int],
    ov_s: int,
    ov_e: int,
    seq_len_by_id: Dict[str, int],
    aln_len: int,
    circular: bool,
    *,
    feat_ov_strand: int,
    cols_ov: Dict[int, int],
    rid_ov: str = "",
    c0_b: Optional[int] = None,
    c1_b: Optional[int] = None,
    extra_fs_cols: Optional[Set[int]] = None,
    blk_c: Optional[Dict[str, Any]] = None,
    qc_by_bname: Optional[Dict[Tuple[str, str], str]] = None,
    qc_by_ref_span: Optional[Dict[str, List[Tuple[int, int, str]]]] = None,
    qc_by_aln_span: Optional[Dict[str, List[Tuple[int, int, str, str]]]] = None,
    genetic_code: int = 1,
    c4_cols: Optional[Set[int]] = None,
) -> List[Tuple[int, int]]:
    if ov_e - ov_s < 3 or not blk_sm or len(cols_ov) < 3:
        return []
    extra_fs_set = set(extra_fs_cols or ())
    carrier_bad_gaps: Set[int] = set()
    if blk_c is not None and c0_b is not None and c1_b is not None:
        carrier_bad_gaps = _collect_non_excl_blk_gap_cols(
            blk_c,
            blk_sm,
            c0_b,
            c1_b,
            aln_seqs,
            cds_maps_by_id,
            qc_by_bname or {},
            qc_by_ref_span or {},
            qc_by_aln_span=qc_by_aln_span,
            seq_len_by_id=seq_len_by_id,
            aln_len=aln_len,
            circular=circular,
            genetic_code=genetic_code,
            c4_cols=c4_cols,
        )
    ov_bad_gaps: Set[int] = set()
    if rid_ov and c0_b is not None and c1_b is not None and aln_seqs.get(rid_ov):
        ov_bad_gaps = _non_mod3_blk_gap_cols(aln_seqs[rid_ov], blk_sm, c0_b, c1_b)
    base_bad_cols = carrier_bad_gaps | ov_bad_gaps | extra_fs_set
    min_req_cols = max(3, int(0.5 * len(cols_ov)))
    best_runs: List[Tuple[int, int]] = []
    best_cov = 0
    for rid_co, cds_co in cds_maps_by_id.items():
        if rid_co == ref_cand_id or not aln_seqs.get(rid_co) or len(cds_co) < 2:
            continue
        rid_co_len = seq_len_by_id.get(rid_co, aln_len)
        intact_co = [
            (fc, psc)
            for fc, _fm, psc in cds_co
            if _feature_per_seg_is_intact(fc, psc, rid_co_len, circular=circular)
        ]
        if len(intact_co) < 2:
            continue
        co_bad_gaps = (
            _non_mod3_blk_gap_cols(aln_seqs[rid_co], blk_sm, c0_b, c1_b)
            if (c0_b is not None and c1_b is not None)
            else set()
        )
        all_bad_cols = base_bad_cols | co_bad_gaps
        for fc1, psc1 in intact_co:
            if fc1.strand != blk_strand:
                continue
            for _s1, _e1, sm1 in psc1:
                cols1 = {ci: p1 for ci, p1 in sm1.items() if ov_s <= ci < ov_e}
                if len(cols1) < min_req_cols:
                    continue
                shared_blk1 = [ci for ci in cols1 if ci in blk_sm]
                if not shared_blk1 or not all(cols1[ci] == blk_sm[ci] for ci in shared_blk1):
                    continue
                edge_tol = min(24, max(2, int(0.10 * max(len(cols_ov), len(cols1)))))
                for fc2, psc2 in intact_co:
                    if fc2 is fc1 or fc2.strand != feat_ov_strand:
                        continue
                    for _s2, _e2, sm2 in psc2:
                        cols2 = {ci: p2 for ci, p2 in sm2.items() if ov_s <= ci < ov_e}
                        shared_12 = [ci for ci in cols2 if ci in cols1]
                        if len(shared_12) < min_req_cols:
                            continue
                        shared_12_ov = [ci for ci in shared_12 if ci in cols_ov]
                        if len(shared_12_ov) < min_req_cols:
                            continue
                        shared_2_ov = [ci for ci in cols2 if ci in cols_ov]
                        if len(shared_2_ov) < min_req_cols or not all(
                            cols2[ci] == cols_ov[ci] for ci in shared_2_ov
                        ):
                            continue
                        s_min = min(shared_12_ov)
                        s_max = max(shared_12_ov)
                        left_uncov = len(
                            {ci for ci in cols_ov if ci < s_min}
                            | {ci for ci in cols1 if ci < s_min}
                            | {ci for ci in blk_sm if ov_s <= ci < s_min}
                        )
                        right_uncov = len(
                            {ci for ci in cols_ov if ci > s_max}
                            | {ci for ci in cols1 if ci > s_max}
                            | {ci for ci in blk_sm if s_max < ci < ov_e}
                        )
                        if left_uncov > edge_tol or right_uncov > edge_tol:
                            continue
                        if feat_ov_strand == blk_strand and any(
                            (ci < s_min or ci > s_max)
                            and ci in blk_sm
                            and cols_ov[ci] == blk_sm[ci]
                            for ci in cols_ov
                        ):
                            continue
                        diff_from_blk = (fc2.strand != blk_strand) or any(
                            ci in blk_sm and cols2[ci] != blk_sm[ci] for ci in cols2
                        )
                        diff_from_fc1 = (fc2.strand != fc1.strand) or any(
                            cols2[ci] != cols1[ci] for ci in shared_12
                        )
                        if diff_from_blk and diff_from_fc1:
                            split_ref_cols = set(cols1) | set(blk_sm) | extra_fs_set
                            cand_runs = _split_covered_runs(
                                shared_12_ov, split_ref_cols, gap_thresh=1
                            )
                            has_outer_bad = any(
                                (ov_s <= ci < s_min) or (s_max < ci < ov_e)
                                for ci in all_bad_cols
                            )
                            if (
                                cand_runs
                                and (ov_s < s_min or ov_e > s_max + 1)
                                and not has_outer_bad
                                and all(
                                    (ci in cols_ov and aln_seqs[rid_co][ci] != "-")
                                    or (ci not in cols_ov and aln_seqs[rid_co][ci] == "-")
                                    for ci in blk_sm
                                    if (ov_s <= ci < s_min) or (s_max < ci < ov_e)
                                )
                                and all(
                                    ci in cols_ov and ci in cols1 and ci in cols2
                                    for rs_r, re_r in cand_runs
                                    for ci in blk_sm
                                    if rs_r <= ci < re_r
                                )
                                and (
                                    feat_ov_strand != blk_strand
                                    or not any(
                                        ci in blk_sm and cols_ov[ci] == blk_sm[ci]
                                        for ci in cols_ov
                                    )
                                )
                                and not ov_bad_gaps
                                and not co_bad_gaps
                            ):
                                if ov_s < s_min:
                                    left_cov = [
                                        ci
                                        for ci in range(ov_s, s_min)
                                        if ci in cols_ov and aln_seqs[rid_co][ci] != "-"
                                    ]
                                    left_runs = _split_covered_runs(
                                        left_cov, set(blk_sm) | extra_fs_set, gap_thresh=1
                                    )
                                    if left_runs:
                                        if not any(
                                            ci in blk_sm or ci in extra_fs_set
                                            for ci in range(left_runs[-1][1], s_min)
                                        ):
                                            cand_runs[0] = (
                                                left_runs[-1][0],
                                                cand_runs[0][1],
                                            )
                                            cand_runs = left_runs[:-1] + cand_runs
                                        else:
                                            cand_runs = left_runs + cand_runs
                                if ov_e > s_max + 1:
                                    right_cov = [
                                        ci
                                        for ci in range(s_max + 1, ov_e)
                                        if ci in cols_ov and aln_seqs[rid_co][ci] != "-"
                                    ]
                                    right_runs = _split_covered_runs(
                                        right_cov, set(blk_sm) | extra_fs_set, gap_thresh=1
                                    )
                                    if right_runs:
                                        if not any(
                                            ci in blk_sm or ci in extra_fs_set
                                            for ci in range(s_max + 1, right_runs[0][0])
                                        ):
                                            cand_runs[-1] = (
                                                cand_runs[-1][0],
                                                right_runs[0][1],
                                            )
                                            cand_runs = cand_runs + right_runs[1:]
                                        else:
                                            cand_runs = cand_runs + right_runs
                            if all_bad_cols and cand_runs:
                                cand_runs = [
                                    (rs_r, re_r)
                                    for rs_r, re_r in cand_runs
                                    if not any(rs_r <= ci < re_r for ci in all_bad_cols)
                                ]
                            if (
                                cand_runs
                                and blk_c is not None
                                and c0_b is not None
                                and c1_b is not None
                            ):
                                cand_runs = _drop_flank_masked_runs(
                                    blk_c,
                                    blk_sm,
                                    c0_b,
                                    c1_b,
                                    cand_runs,
                                    aln_seqs,
                                    cds_maps_by_id,
                                    qc_by_bname or {},
                                    qc_by_ref_span or {},
                                    qc_by_aln_span=qc_by_aln_span,
                                    seq_len_by_id=seq_len_by_id,
                                    aln_len=aln_len,
                                    circular=circular,
                                    genetic_code=genetic_code,
                                    c4_cols=c4_cols,
                                    rid_ov=rid_ov,
                                )
                            cand_cov = sum(e - s for s, e in cand_runs)
                            if cand_runs and cand_cov > best_cov:
                                best_cov = cand_cov
                                best_runs = cand_runs
    return best_runs


def validate_alignment(
    alignment_path: Union[str, Path],
    *,
    raw_path: Optional[Union[str, Path]] = None,
    gff_path: Optional[Union[str, Path]] = None,
    blocks_tsv_path: Optional[Union[str, Path]] = None,
    blocks_bed_path: Optional[Union[str, Path]] = None,
    manifest_path: Optional[Union[str, Path]] = None,
    qc_tsv_path: Optional[Union[str, Path]] = None,
    min_codon_consistency: float = 100.0,
    genetic_code: int = 1,
    segmented: bool = False,
    circular: bool = False,
    overlap_mode: str = "auto",
    priority_genes: Optional[Union[str, Sequence[str]]] = None,
    block_mode: str = "auto",
) -> Dict[str, Any]:
    """
    Validates an alignment output against lossless round-trip and codon-column consistency invariants.
    """
    if min_codon_consistency < 0.0 or min_codon_consistency > 100.0:
        raise ValueError(
            f"--min-codon-consistency must be between 0 and 100, got {min_codon_consistency}."
        )
    if overlap_mode not in ("auto", "nucleotide", "primary"):
        raise ValueError(
            f"--overlap-mode must be 'auto', 'nucleotide', or 'primary', got '{overlap_mode}'."
        )
    if block_mode not in ("auto", "reference", "union"):
        raise ValueError(
            f"--block-mode must be 'auto', 'reference', or 'union', got '{block_mode}'."
        )
    if isinstance(priority_genes, str):
        eff_priority_genes: List[str] = [
            g.strip() for g in priority_genes.split(",") if g.strip()
        ]
    elif priority_genes is not None:
        eff_priority_genes = [str(g).strip() for g in priority_genes if str(g).strip()]
    else:
        eff_priority_genes = []
    get_genetic_code_table(genetic_code)

    aln_p = Path(alignment_path)
    if not aln_p.is_file():
        raise FileNotFoundError(f"Alignment file '{alignment_path}' does not exist.")
    for label, p_opt in (
        ("--raw", raw_path),
        ("--gff", gff_path),
        ("--blocks-tsv", blocks_tsv_path),
        ("--blocks-bed", blocks_bed_path),
        ("--manifest", manifest_path),
        ("--qc-tsv", qc_tsv_path),
    ):
        if p_opt is not None and not Path(p_opt).is_file():
            raise FileNotFoundError(f"{label} file '{p_opt}' does not exist.")

    # 1. Load alignment
    suf = aln_p.suffix.lower()
    aln_features_by_id: Dict[str, List[FeatureSpan]] = {}
    geneious_blocks: List[Dict[str, Any]] = []
    dup_ids: List[str] = []
    gbk_overlap_mode: Optional[str] = None
    gbk_block_mode: Optional[str] = None
    gbk_priority_genes: List[str] = []
    eff_circular = bool(circular)
    if suf == ".geneious":
        geneious_meta: Dict[str, Any] = {}
        aln_seqs, aln_features_by_id, geneious_blocks, dup_ids = _parse_geneious_for_validation(
            aln_p, metadata_out=geneious_meta
        )
        if geneious_meta.get("circular") or any(
            f.origin_wrapped for feats in aln_features_by_id.values() for f in feats
        ):
            eff_circular = True
    elif suf in (".gb", ".gbk", ".genbank"):
        aln_recs = parse_genbank(aln_p, circular=eff_circular)
        aln_seqs = {}
        aln_features_by_id = {}
        for r in aln_recs:
            if "circular" in r.metadata.get("LOCUS", "").lower().split() or any(
                f.origin_wrapped for f in r.features
            ):
                eff_circular = True
            c_entries = r.metadata.get("comment_entries") or (
                [str(r.metadata.get("comment") or "")] if r.metadata.get("comment") else []
            )
            for c_entry in c_entries:
                if "Smart-Align:" not in str(c_entry):
                    continue
                sa_lines: List[str] = []
                in_sa = False
                c_lines = [
                    raw_ln.strip() for raw_ln in str(c_entry).splitlines() if raw_ln.strip()
                ]
                for idx_c, ln_s in enumerate(c_lines):
                    if not in_sa:
                        if "Smart-Align:" in ln_s:
                            sa_lines.append(ln_s[ln_s.index("Smart-Align:") :])
                            in_sa = True
                    else:
                        prev_ln = sa_lines[-1]
                        is_key_cont = bool(
                            re.match(r"^(?:overlap_mode|block_mode|priority_genes)=", ln_s)
                        )
                        prev_open = prev_ln.endswith((",", ":", "="))
                        cur_stmt = re.sub(
                            r"^Smart-Align:\s*",
                            "",
                            " ".join(sa_lines).split(";")[-1].strip(),
                        )
                        in_pg_cont = (not prev_ln.endswith(";")) and cur_stmt.startswith(
                            "priority_genes="
                        )
                        has_closing_semi_ahead = False
                        if not prev_ln.endswith(";"):
                            prev_look = prev_ln
                            for rem_ln in c_lines[idx_c:]:
                                if _is_non_meta_comment_line(
                                    rem_ln,
                                    prev_line=prev_look,
                                    has_clean_semi_continuation=in_pg_cont,
                                    in_priority_genes=in_pg_cont,
                                ):
                                    break
                                if rem_ln.rstrip().endswith(";") or re.search(
                                    r";\s*(?:$|(?=overlap_mode=|block_mode=|priority_genes=))",
                                    rem_ln,
                                ):
                                    has_closing_semi_ahead = True
                                    break
                                prev_look = rem_ln
                        if _is_non_meta_comment_line(
                            ln_s,
                            prev_line=prev_ln,
                            has_clean_semi_continuation=has_closing_semi_ahead,
                            in_priority_genes=in_pg_cont,
                        ):
                            break
                        if is_key_cont or prev_open or has_closing_semi_ahead:
                            sa_lines.append(ln_s)
                        else:
                            break
                flat_c = " ".join(sa_lines)
                m_om = re.search(r"overlap_mode=(nucleotide|primary)\b", flat_c)
                if m_om and not gbk_overlap_mode:
                    gbk_overlap_mode = m_om.group(1)
                m_bm = re.search(r"block_mode=(reference|union)\b", flat_c)
                if m_bm and not gbk_block_mode:
                    gbk_block_mode = m_bm.group(1)
                m_pg = re.search(r"priority_genes=([^;\n]+)", flat_c)
                if m_pg and not gbk_priority_genes:
                    gbk_priority_genes = [
                        g.strip() for g in m_pg.group(1).split(",") if g.strip()
                    ]
            if r.id in aln_seqs:
                if r.id not in dup_ids:
                    dup_ids.append(r.id)
                continue
            aln_seqs[r.id] = r.seq
            aln_features_by_id[r.id] = r.features
    else:
        aln_recs = parse_fasta(aln_p)
        aln_seqs = {}
        for r in aln_recs:
            if r.id in aln_seqs:
                if r.id not in dup_ids:
                    dup_ids.append(r.id)
                continue
            aln_seqs[r.id] = r.seq

    eff_overlap_mode = (
        gbk_overlap_mode
        if (overlap_mode == "auto" and gbk_overlap_mode is not None)
        else overlap_mode
    )
    if not eff_priority_genes and gbk_priority_genes:
        eff_priority_genes = gbk_priority_genes

    errors: List[str] = []
    lossless_errors: List[str] = []

    if dup_ids:
        errors.append(
            f"Duplicate record ID(s) detected in alignment '{aln_p}': {', '.join(dup_ids)}."
        )
        return {
            "passed": False,
            "uniform_length_ok": False,
            "lossless_ok": False,
            "alignment_length": 0,
            "num_sequences": len(aln_seqs),
            "min_codon_consistency": float(min_codon_consistency),
            "overall_consistency_pct": 0.0,
            "per_block": [],
            "lossless_errors": [],
            "errors": errors,
        }

    if not aln_seqs:
        errors.append(f"Alignment '{aln_p}' contains no sequences.")
        return {
            "passed": False,
            "uniform_length_ok": False,
            "lossless_ok": False,
            "alignment_length": 0,
            "num_sequences": 0,
            "min_codon_consistency": float(min_codon_consistency),
            "overall_consistency_pct": 0.0,
            "per_block": [],
            "lossless_errors": [],
            "errors": errors,
        }

    lengths = {len(s) for s in aln_seqs.values()}
    uniform_length_ok = len(lengths) == 1
    if not uniform_length_ok:
        errors.append(
            f"Unequal sequence lengths in alignment '{aln_p}': observed lengths {sorted(lengths)}."
        )
        return {
            "passed": False,
            "uniform_length_ok": False,
            "lossless_ok": False,
            "alignment_length": 0,
            "num_sequences": len(aln_seqs),
            "min_codon_consistency": float(min_codon_consistency),
            "overall_consistency_pct": 0.0,
            "per_block": [],
            "lossless_errors": [],
            "errors": errors,
        }

    aln_len = next(iter(lengths))

    # 2. Load manifest (transforms, block fallback, reference_id, block QC exclusions)
    transforms: Dict[str, TransformRecord] = {}
    manifest_blocks: List[Dict[str, Any]] = []
    manifest_ref_id: str = ""
    manifest_block_mode: Optional[str] = None
    manifest_qc_by_bname: Dict[Tuple[str, str], str] = {}
    manifest_qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    non_collinear_rids: Set[str] = set()
    if manifest_path is not None:
        man_data = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
        for rid_nc in (man_data.get("qc_summary") or {}).get("rearranged_records") or []:
            if str(rid_nc).strip():
                non_collinear_rids.add(str(rid_nc).strip())
        if bool((man_data.get("cli_args") or {}).get("circular")):
            eff_circular = True
        mbm = man_data.get("block_mode")
        if mbm in ("reference", "union"):
            manifest_block_mode = str(mbm)
        for rid, tf_dict in (man_data.get("transforms") or {}).items():
            raw_upos = tf_dict.get("u_positions")
            rot_off = int(tf_dict.get("rotation_offset", 0))
            if rot_off != 0:
                eff_circular = True
            transforms[rid] = TransformRecord(
                record_id=rid,
                flipped=bool(tf_dict.get("flipped", False)),
                rotation_offset=rot_off,
                segment_id=tf_dict.get("segment_id"),
                uses_uracil=bool(tf_dict.get("uses_uracil", False)),
                u_positions=[int(p) for p in raw_upos] if isinstance(raw_upos, list) else None,
            )
        raw_man_blocks = man_data.get("blocks")
        raw_man_ref = man_data.get("reference_id")
        if isinstance(raw_man_blocks, dict):
            aln_id_set = set(aln_seqs.keys())
            best_seg = None
            best_ov = -1
            for seg_tag in raw_man_blocks:
                seg_rids = {rid for rid, tf in transforms.items() if tf.segment_id == seg_tag}
                ov = len(seg_rids & aln_id_set)
                if ov > best_ov or (ov == best_ov and seg_tag in aln_p.stem):
                    best_ov = ov
                    best_seg = seg_tag
            if best_seg is not None:
                manifest_blocks = [
                    dict(b, _has_case4_meta=("case4_insertion_cols" in b))
                    for b in raw_man_blocks[best_seg]
                    if b.get("block_type") in ("CDS", "CDS_OVERLAP") and not b.get("codon_fallback")
                ]
                if isinstance(raw_man_ref, dict):
                    manifest_ref_id = str(raw_man_ref.get(best_seg, ""))
        elif isinstance(raw_man_blocks, list):
            manifest_blocks = [
                dict(b, _has_case4_meta=("case4_insertion_cols" in b))
                for b in raw_man_blocks
                if b.get("block_type") in ("CDS", "CDS_OVERLAP") and not b.get("codon_fallback")
            ]
            if isinstance(raw_man_ref, str):
                manifest_ref_id = raw_man_ref

        for mb in manifest_blocks:
            excl_dict = mb.get("excluded_records")
            if not isinstance(excl_dict, dict):
                continue
            mb_name = str(mb.get("block_name") or "").strip()
            rs_m = mb.get("ref_start")
            re_m = mb.get("ref_end")
            for rid_ex, st_ex in excl_dict.items():
                rid_s = str(rid_ex).strip()
                st_s = str(st_ex).strip().upper()
                if rid_s and st_s:
                    if mb_name:
                        manifest_qc_by_bname[(rid_s, mb_name)] = st_s
                    if rs_m is not None and re_m is not None:
                        try:
                            rs_i, re_i = int(rs_m), int(re_m)
                            if re_i > rs_i:
                                manifest_qc_by_ref_span[rid_s].append((rs_i, re_i, st_s))
                        except (TypeError, ValueError):
                            pass

    # 3. Lossless round-trip verification
    raw_map: Dict[str, ViralRecord] = {}
    lossless_ok = True
    if raw_path is not None:
        raw_p = Path(raw_path)
        if raw_p.suffix.lower() in (".gb", ".gbk", ".genbank"):
            raw_recs = parse_genbank(raw_p, circular=eff_circular)
            for rr in raw_recs:
                if "circular" in rr.metadata.get("LOCUS", "").lower().split() or any(
                    f.origin_wrapped for f in rr.features
                ):
                    eff_circular = True
        else:
            raw_recs = parse_fasta(raw_p)
        raw_map = {r.id: r for r in raw_recs}
        for rid, aln_seq in aln_seqs.items():
            if rid not in raw_map:
                msg = f"Lossless mismatch: record '{rid}' missing from raw file '{raw_p}'."
                lossless_errors.append(msg)
                lossless_ok = False
                continue
            tf = transforms.get(rid)
            recovered = untransform_sequence(
                aln_seq.replace("-", ""),
                flipped=tf.flipped if tf else False,
                rotation_offset=tf.rotation_offset if tf else 0,
                uses_uracil=tf.uses_uracil if tf else False,
                u_positions=tf.u_positions if tf else None,
            )
            if recovered != raw_map[rid].seq:
                msg = (
                    f"Lossless mismatch for record '{rid}': "
                    f"recovered {len(recovered)} bp != raw {len(raw_map[rid].seq)} bp."
                )
                lossless_errors.append(msg)
                lossless_ok = False

    # 4. Resolve features & gapped/ungapped coordinate systems
    features_by_id: Dict[str, List[FeatureSpan]] = {}
    features_are_gapped = False
    features_already_transformed = False
    if gff_path is not None:
        gff_p = Path(gff_path)
        features_are_gapped = _detect_gff_is_gapped(gff_p, aln_seqs, has_raw=bool(raw_map))
        if features_are_gapped:
            gff_lens = {rid: aln_len for rid in aln_seqs}
        elif raw_map:
            gff_lens = {rid: len(raw_map[rid].seq) for rid in raw_map}
            for rid, s in aln_seqs.items():
                gff_lens.setdefault(rid, len(s.replace("-", "")))
        else:
            gff_lens = {rid: len(s.replace("-", "")) for rid, s in aln_seqs.items()}
        features_by_id = parse_gff3(gff_p, seq_lengths=gff_lens, circular=eff_circular)
        if features_are_gapped:
            features_already_transformed = True
        else:
            transformed_rids = [
                rid
                for rid in aln_seqs
                if (tf_r := transforms.get(rid)) is not None
                and (tf_r.flipped or tf_r.rotation_offset != 0)
            ]
            if transformed_rids:
                post_seqs_chk = {rid: aln_seqs[rid].replace("-", "") for rid in transformed_rids}
                raw_seqs_chk = {
                    rid: (
                        raw_map[rid].seq
                        if rid in raw_map
                        else untransform_sequence(
                            post_seqs_chk[rid],
                            flipped=transforms[rid].flipped,
                            rotation_offset=transforms[rid].rotation_offset,
                            uses_uracil=transforms[rid].uses_uracil,
                            u_positions=transforms[rid].u_positions,
                        )
                    )
                    for rid in transformed_rids
                }
                post_fit = _score_gff_coord_fit(
                    features_by_id,
                    post_seqs_chk,
                    transformed_rids,
                    genetic_code=genetic_code,
                    circular=eff_circular,
                )
                raw_fit = _score_gff_coord_fit(
                    features_by_id,
                    raw_seqs_chk,
                    transformed_rids,
                    genetic_code=genetic_code,
                    circular=eff_circular,
                )
                if post_fit > raw_fit:
                    features_already_transformed = True
                elif raw_fit > post_fit:
                    features_already_transformed = False
                else:
                    features_already_transformed = (not bool(raw_map)) and _gff_has_only_smart_align_source(gff_p)
            elif (not bool(raw_map)) and _gff_has_only_smart_align_source(gff_p):
                features_already_transformed = True

        if features_are_gapped:
            seq_by_id_gff = dict(aln_seqs)
        elif features_already_transformed:
            seq_by_id_gff = {rid: aln_seqs[rid].replace("-", "") for rid in aln_seqs}
        else:
            seq_by_id_gff = {
                rid: (
                    raw_map[rid].seq
                    if rid in raw_map
                    else untransform_sequence(
                        aln_seqs[rid].replace("-", ""),
                        flipped=transforms[rid].flipped if rid in transforms else False,
                        rotation_offset=transforms[rid].rotation_offset if rid in transforms else 0,
                        uses_uracil=transforms[rid].uses_uracil if rid in transforms else False,
                        u_positions=transforms[rid].u_positions if rid in transforms else None,
                    )
                )
                for rid in aln_seqs
            }
        _resolve_wrapped_gff_features(
            features_by_id,
            seq_by_id_gff,
            gff_lens,
            features_are_gapped=features_are_gapped,
            genetic_code=genetic_code,
            circular=eff_circular,
        )
    elif raw_map and Path(raw_path).suffix.lower() in (".gb", ".gbk", ".genbank"):  # type: ignore[arg-type]
        features_by_id = {rid: r.features for rid, r in raw_map.items()}
        features_are_gapped = False
    elif aln_features_by_id:
        features_by_id = aln_features_by_id
        features_are_gapped = True
        features_already_transformed = True
        if suf == ".geneious" and eff_circular:
            _resolve_wrapped_gff_features(
                features_by_id,
                dict(aln_seqs),
                {rid: aln_len for rid in aln_seqs},
                features_are_gapped=True,
                genetic_code=genetic_code,
                circular=True,
            )

    # Build per-record ViralRecord & codon position maps
    work_records: Dict[str, ViralRecord] = {}
    r2a_by_id: Dict[str, Optional[List[int]]] = {}
    cds_maps_by_id: Dict[
        str, List[Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]
    ] = {}

    for rid, aln_seq in aln_seqs.items():
        if features_are_gapped:
            rec = ViralRecord(
                id=rid,
                seq=aln_seq,
                features=[f.copy() for f in features_by_id.get(rid, [])],
            )
            work_records[rid] = rec
            r2a_by_id[rid] = None
            cds_list = []
            for f in rec.get_cds_features():
                fm, per_seg = _gapped_codon_pos_maps(f, aln_seq, circular=eff_circular)
                cds_list.append((f, fm, per_seg))
            cds_maps_by_id[rid] = cds_list
        else:
            tf = transforms.get(rid)
            if features_already_transformed:
                rec = ViralRecord(
                    id=rid,
                    seq=aln_seq.replace("-", ""),
                    features=[f.copy() for f in features_by_id.get(rid, [])],
                )
            else:
                if rid in raw_map:
                    raw_seq_r = raw_map[rid].seq
                else:
                    raw_seq_r = untransform_sequence(
                        aln_seq.replace("-", ""),
                        flipped=tf.flipped if tf else False,
                        rotation_offset=tf.rotation_offset if tf else 0,
                        uses_uracil=tf.uses_uracil if tf else False,
                        u_positions=tf.u_positions if tf else None,
                    )
                rec = ViralRecord(
                    id=rid,
                    seq=raw_seq_r,
                    features=[f.copy() for f in features_by_id.get(rid, [])],
                )
                if tf and tf.flipped:
                    rec = transform_record_rc(rec, circular=eff_circular)
                if tf and tf.rotation_offset != 0:
                    rec = rotate_record(rec, tf.rotation_offset)
            work_records[rid] = rec
            ungapped_aln = aln_seq.replace("-", "")
            if len(rec.seq) == len(ungapped_aln):
                r2a = build_raw_to_aln_map(rec.seq, aln_seq)
            else:
                r2a = build_raw_to_aln_map(ungapped_aln, aln_seq)
            r2a_by_id[rid] = r2a
            cds_list = []
            for f in rec.get_cds_features():
                raw_fm, raw_per_seg = _raw_codon_pos_maps(f, len(rec.seq), circular=eff_circular)
                aln_fm: Dict[int, int] = {}
                for ri, pos_v in raw_fm.items():
                    if 0 <= ri < len(r2a) - 1:
                        aln_fm[r2a[ri]] = pos_v
                aln_per_seg: List[Tuple[int, int, Dict[int, int]]] = []
                for s_r, e_r, sm in raw_per_seg:
                    s_c = r2a[max(0, min(s_r, len(r2a) - 1))]
                    e_c = r2a[max(0, min(e_r - 1, len(r2a) - 1))] + 1 if e_r > s_r else s_c
                    aln_sm = {
                        r2a[ri]: pv for ri, pv in sm.items() if 0 <= ri < len(r2a) - 1
                    }
                    aln_per_seg.append((s_c, e_c, aln_sm))
                cds_list.append((f, aln_fm, aln_per_seg))
            cds_maps_by_id[rid] = cds_list

    ungapped_r2a_cache: Dict[str, List[int]] = {}

    def _get_ungapped_r2a(rid: str) -> Optional[List[int]]:
        if not rid or rid not in aln_seqs:
            return None
        cached = r2a_by_id.get(rid)
        if cached is not None:
            return cached
        if rid not in ungapped_r2a_cache:
            aln_s = aln_seqs[rid]
            ungapped_r2a_cache[rid] = build_raw_to_aln_map(aln_s.replace("-", ""), aln_s)
        return ungapped_r2a_cache[rid]

    qc_by_bname: Dict[Tuple[str, str], str] = dict(manifest_qc_by_bname)
    qc_by_ref_span: Dict[str, List[Tuple[int, int, str]]] = {
        k: list(v) for k, v in manifest_qc_by_ref_span.items()
    }
    qc_bdelta_5p: Dict[Tuple[str, str], int] = {}
    qc_bdelta_3p: Dict[Tuple[str, str], int] = {}
    qc_rows_meta: List[
        Tuple[str, str, str, Optional[int], Optional[int], Optional[int], Optional[int], str]
    ] = []
    qc_bsrc_by_bname: Dict[Tuple[str, str], str] = {}
    qc_bsrc_by_ref_span: Dict[str, List[Tuple[int, int, str]]] = {}
    qc_by_aln_span: Dict[str, List[Tuple[int, int, str, str]]] = defaultdict(list)
    if qc_tsv_path is not None:
        tsv_bname, tsv_rspan = _load_qc_statuses(Path(qc_tsv_path))
        qc_bsrc_by_bname, qc_bsrc_by_ref_span = _load_qc_boundary_sources(Path(qc_tsv_path))
        non_collinear_rids.update(_load_qc_non_collinear(Path(qc_tsv_path)))
        qc_by_bname.update(tsv_bname)
        for rid_t, spans_t in tsv_rspan.items():
            qc_by_ref_span.setdefault(rid_t, []).extend(spans_t)
        qc_bdelta_5p, qc_bdelta_3p = _load_qc_boundary_deltas(Path(qc_tsv_path))
        qc_rows_meta = _load_qc_row_metadata(Path(qc_tsv_path))
        for rid_q, _bn_q, gene_q, _rs_q, _re_q, ss_q, se_q, st_q in qc_rows_meta:
            if not st_q or ss_q is None or se_q is None or se_q <= ss_q:
                continue
            r2a_q = _get_ungapped_r2a(rid_q)
            if r2a_q and 0 <= ss_q < len(r2a_q) - 1 and se_q <= len(r2a_q) - 1:
                qc_c0 = r2a_q[ss_q]
                qc_c1 = r2a_q[se_q - 1] + 1
                if qc_c1 > qc_c0:
                    qc_by_aln_span[rid_q].append((qc_c0, qc_c1, gene_q, st_q))

    eff_block_mode = (
        manifest_block_mode
        if (block_mode == "auto" and manifest_block_mode is not None)
        else (
            gbk_block_mode
            if (block_mode == "auto" and gbk_block_mode is not None)
            else block_mode
        )
    )

    # 5. Resolve coding blocks (priority: --blocks-tsv > --manifest > .geneious > --blocks-bed > CDS inference)
    seq_len_by_id: Dict[str, int] = {
        rid_w: len(rec_w.seq) for rid_w, rec_w in work_records.items()
    }
    coding_blocks: List[Dict[str, Any]] = []
    if blocks_tsv_path is not None:
        coding_blocks = _load_blocks_tsv(Path(blocks_tsv_path))
    elif manifest_blocks:
        coding_blocks = manifest_blocks
    elif geneious_blocks:
        coding_blocks = geneious_blocks
    elif blocks_bed_path is not None:
        bed_p = Path(blocks_bed_path)
        sanitized_work: Dict[str, str] = {
            re.sub(r"\s+", "_", rid): rid for rid in work_records
        }
        annotated_recs = [r for r in work_records.values() if r.get_cds_features()]
        default_ref_cand = (
            work_records.get(manifest_ref_id)
            if manifest_ref_id in work_records
            else (
                GenomePartitioner._select_best_reference(annotated_recs)
                if annotated_recs
                else GenomePartitioner._select_best_reference(list(work_records.values()))
            )
        )
        bed_rows: List[Tuple[str, int, int, str, int, str, str, str, bool]] = []
        for ln in bed_p.read_text(encoding="utf-8").splitlines():
            ln_s = ln.strip()
            if not ln_s or ln_s.startswith("#") or ln_s.startswith("track"):
                continue
            parts = ln_s.split("\t")
            if len(parts) < 4:
                continue
            chrom_tok = parts[0].strip()
            if chrom_tok in work_records:
                bed_rid = chrom_tok
            elif chrom_tok in sanitized_work:
                bed_rid = sanitized_work[chrom_tok]
            else:
                bed_rid = default_ref_cand.id if default_ref_cand else ""

            r_s, r_e = int(parts[1]), int(parts[2])
            bname = parts[3]
            bed_btype = parts[6].strip() if len(parts) >= 7 else ""
            bed_pri_gene = parts[7].strip() if len(parts) >= 8 else ""
            if bed_pri_gene == ".":
                bed_pri_gene = ""
            bed_fallback = parts[8].strip() if len(parts) >= 9 else ""
            if bed_fallback == ".":
                bed_fallback = ""
            b_strand = -1 if (len(parts) >= 6 and parts[5] == "-") else 1

            is_coding_row = (
                bed_btype in ("CDS", "CDS_OVERLAP")
                if bed_btype in ("CDS", "CDS_OVERLAP", "NON_CODING")
                else (bname.startswith("CDS_") or bname.startswith("OVERLAP_"))
            )
            bed_rows.append(
                (bed_rid, r_s, r_e, bname, b_strand, bed_btype, bed_pri_gene, bed_fallback, is_coding_row)
            )

        # Group BED rows into non-zero-width ("NZ") and 0-width ("ZW") units
        bed_units: List[Tuple[Any, ...]] = []
        row_idx = 0
        while row_idx < len(bed_rows):
            row = bed_rows[row_idx]
            bed_rid, r_s, r_e, _bn, _bs, _bt, _bp, _fb, _ic = row
            ref_r2a = _get_ungapped_r2a(bed_rid)
            if r_e > r_s:
                if ref_r2a is not None:
                    nuc_c0 = ref_r2a[max(0, min(r_s, len(ref_r2a) - 1))]
                    nuc_c1 = ref_r2a[max(0, min(r_e - 1, len(ref_r2a) - 1))] + 1
                else:
                    nuc_c0, nuc_c1 = r_s, r_e
                bed_units.append(("NZ", row, nuc_c0, nuc_c1))
                row_idx += 1
            else:
                j_grp = row_idx + 1
                while (
                    j_grp < len(bed_rows)
                    and bed_rows[j_grp][0] == bed_rid
                    and bed_rows[j_grp][1] == r_s
                    and bed_rows[j_grp][2] <= bed_rows[j_grp][1]
                ):
                    j_grp += 1
                grp = bed_rows[row_idx:j_grp]
                row_idx = j_grp
                zw_cap = (
                    (ref_r2a[max(0, r_s)] if r_s < len(ref_r2a) else aln_len)
                    if ref_r2a is not None
                    else aln_len
                )
                bed_units.append(("ZW", grp, bed_rid, r_s, zw_cap))

        def _nz_eligible_rids(
            row_u: Tuple[str, int, int, str, int, str, str, str, bool],
            nuc_c0: int,
            nuc_c1: int,
        ) -> List[str]:
            if not cds_maps_by_id:
                return []
            _brid_u, rs_u, re_u, bname_u, b_strand_u, bed_btype_u, bed_pri_u, _fb_u, _ic_u = row_u
            is_ov_u = (bed_btype_u == "CDS_OVERLAP") or (
                not bed_btype_u and bname_u.startswith("OVERLAP_")
            )
            btype_u = "CDS_OVERLAP" if is_ov_u else "CDS"
            non_pri_u = _collect_non_pri_cohort_names(
                cds_maps_by_id, btype_u, bed_pri_u, nuc_c0, nuc_c1
            )
            elig_rids: List[str] = []
            for rid_c, cds_list_c in cds_maps_by_id.items():
                if not cds_list_c or not aln_seqs.get(rid_c):
                    continue
                if (
                    _check_record_exclusion_for_block(
                        rid_c,
                        aln_seqs[rid_c],
                        nuc_c0,
                        nuc_c1,
                        bname_u,
                        b_strand_u,
                        rs_u,
                        re_u,
                        cds_list_c,
                        qc_by_bname,
                        qc_by_ref_span,
                        b_type=btype_u,
                        pri_gene=bed_pri_u,
                        non_pri_names=non_pri_u,
                        qc_by_aln_span=qc_by_aln_span,
                    )
                    is not None
                ):
                    continue
                elig_rids.append(rid_c)
            if not elig_rids:
                elig_rids = [rid_c for rid_c in cds_maps_by_id if cds_maps_by_id[rid_c] and aln_seqs.get(rid_c)]
            return elig_rids

        def _nz_hole_coverage(
            row_u: Tuple[str, int, int, str, int, str, str, str, bool],
            nuc_c0: int,
            nuc_c1: int,
            h_s: int,
            h_e: int,
        ) -> Tuple[Set[int], Set[int]]:
            if h_e <= h_s or not cds_maps_by_id:
                return set(), set()
            _brid_u, _rs_u, _re_u, bname_u, b_strand_u, bed_btype_u, bed_pri_u, _fb_u, _ic_u = row_u
            is_ov_u = (bed_btype_u == "CDS_OVERLAP") or (
                not bed_btype_u and bname_u.startswith("OVERLAP_")
            )
            elig_rids = _nz_eligible_rids(row_u, nuc_c0, nuc_c1)

            if not is_ov_u:
                ov_thresh = min(3, max(1, nuc_c1 - nuc_c0))
                pri_cols: Set[int] = set()
                for rid_c in elig_rids:
                    all_cands_r: List[Tuple[FeatureSpan, Dict[int, int]]] = []
                    name_cands_r: List[Tuple[FeatureSpan, Dict[int, int]]] = []
                    for feat_c, _fm_c, per_seg_c in cds_maps_by_id[rid_c]:
                        if feat_c.strand != b_strand_u:
                            continue
                        for s_c, e_c, sm_c in per_seg_c:
                            if min(e_c, nuc_c1) - max(s_c, nuc_c0) >= ov_thresh:
                                all_cands_r.append((feat_c, sm_c))
                                if (
                                    (bed_pri_u and _feature_matches_name(feat_c, bed_pri_u))
                                    or (feat_c.gene_name and _bname_has_gene_token(bname_u, feat_c.gene_name))
                                ):
                                    name_cands_r.append((feat_c, sm_c))
                    use_cands = name_cands_r if name_cands_r else all_cands_r
                    for _fc, sm_c in use_cands:
                        for ci in sm_c:
                            if h_s <= ci < h_e:
                                pri_cols.add(ci)
                return pri_cols, pri_cols

            ov_cols: Set[int] = set()
            single_cols: Set[int] = set()
            for rid_c in elig_rids:
                segs_r: List[Tuple[FeatureSpan, int, int, Dict[int, int]]] = []
                for feat_c, _fm_c, per_seg_c in cds_maps_by_id[rid_c]:
                    for s_c, e_c, sm_c in per_seg_c:
                        if min(e_c, nuc_c1) - max(s_c, nuc_c0) >= 1:
                            segs_r.append((feat_c, s_c, e_c, sm_c))
                            for ci in sm_c:
                                if h_s <= ci < h_e:
                                    single_cols.add(ci)
                n_sr = len(segs_r)
                for i_a in range(n_sr):
                    fa, sa, ea, sma = segs_r[i_a]
                    min_a, max_a = (min(sma), max(sma) + 1) if sma else (sa, ea)
                    for i_b in range(i_a + 1, n_sr):
                        fb, sb, eb, smb = segs_r[i_b]
                        if fa.strand == fb.strand:
                            shared_ab = [
                                ci for ci in sma if nuc_c0 <= ci < nuc_c1 and ci in smb
                            ]
                            if not shared_ab or not any(sma[ci] != smb[ci] for ci in shared_ab):
                                continue
                        min_b, max_b = (min(smb), max(smb) + 1) if smb else (sb, eb)
                        ov_lo = max(h_s, min_a, min_b)
                        ov_hi = min(h_e, max_a, max_b)
                        for ci in range(ov_lo, ov_hi):
                            if ci in sma or ci in smb:
                                ov_cols.add(ci)
            return ov_cols, single_cols

        def _is_nc_overlap_unit(
            u: Optional[Tuple[Any, ...]],
            *,
            from_left: bool = False,
        ) -> Optional[Tuple[Tuple[str, int, int, str, int, str, str, str, bool], int, int]]:
            if u is None:
                return None
            if u[0] == "NZ":
                r_u = u[1]
                if (not r_u[8]) and r_u[3].startswith("OVERLAP_"):
                    return r_u, u[2], u[3]
            elif u[0] == "ZW" and u[1]:
                r_u = u[1][-1] if from_left else u[1][0]
                if (not r_u[8]) and r_u[3].startswith("OVERLAP_"):
                    return r_u, u[4], u[4]
            return None

        def _nc_overlap_hole_cols(
            target_row: Tuple[str, int, int, str, int, str, str, str, bool],
            t_c0: int,
            t_c1: int,
            adj_row: Tuple[str, int, int, str, int, str, str, str, bool],
            adj_c0: int,
            adj_c1: int,
            h_s: int,
            h_e: int,
            side: str,
        ) -> Set[int]:
            if h_e <= h_s or not cds_maps_by_id:
                return set()
            _tb, _trs, _tre, t_bname, _t_strand, _tbt, t_pri, _tfb, _tic = target_row
            adj_bname = adj_row[3]
            nc_cols: Set[int] = set()
            for rid_c, cds_list_c in cds_maps_by_id.items():
                if not cds_list_c or not aln_seqs.get(rid_c):
                    continue
                segs_r: List[Tuple[FeatureSpan, int, int, Dict[int, int]]] = []
                for feat_c, _fm_c, per_seg_c in cds_list_c:
                    for s_c, e_c, sm_c in per_seg_c:
                        if any(h_s <= ci < h_e for ci in sm_c):
                            segs_r.append((feat_c, s_c, e_c, sm_c))
                n_sr = len(segs_r)
                for i_a in range(n_sr):
                    fa, sa, ea, sma = segs_r[i_a]
                    for i_b in range(i_a + 1, n_sr):
                        fb, sb, eb, smb = segs_r[i_b]
                        if fa is fb:
                            continue
                        ov_ctx = (
                            (
                                adj_c1 > adj_c0
                                and (
                                    min(ea, adj_c1) - max(sa, adj_c0) >= 1
                                    or min(eb, adj_c1) - max(sb, adj_c0) >= 1
                                )
                            )
                            or min(ea, t_c1) - max(sa, t_c0) >= 1
                            or min(eb, t_c1) - max(sb, t_c0) >= 1
                        )
                        if not ov_ctx:
                            continue
                        for ci in sma:
                            if h_s <= ci < h_e and ci in smb:
                                if fa.strand != fb.strand or sma[ci] != smb[ci]:
                                    nc_cols.add(ci)
                for fb, sb, eb, smb in segs_r:
                    if min(eb, t_c1) - max(sb, t_c0) >= 1:
                        continue
                    if (t_pri and _feature_matches_name(fb, t_pri)) or (
                        fb.gene_name and _bname_has_gene_token(t_bname, fb.gene_name)
                    ):
                        continue
                    matches_adj = bool(
                        fb.gene_name and _bname_has_gene_token(adj_bname, fb.gene_name)
                    )
                    if adj_c1 > adj_c0:
                        ov_adj = min(eb, adj_c1) - max(sb, adj_c0) >= 1
                        sits_in_hole = (
                            (sb >= h_s and eb <= adj_c1)
                            if side == "right"
                            else (sb >= adj_c0 and eb <= h_e)
                        )
                        if not (ov_adj or matches_adj or sits_in_hole):
                            continue
                    else:
                        touches_zw = (
                            (eb >= adj_c0) if side == "right" else (sb <= adj_c0)
                        )
                        if not (matches_adj or touches_zw or (sb >= h_s and eb <= h_e)):
                            continue
                    for ci in smb:
                        if h_s <= ci < h_e:
                            nc_cols.add(ci)
            return nc_cols

        resolved_bed_items: List[
            Tuple[Tuple[str, int, int, str, int, str, str, str, bool], int, int]
        ] = []
        prev_aln_end = 0
        for u_idx, unit in enumerate(bed_units):
            if unit[0] == "NZ":
                _tag, row, nuc_c0, nuc_c1 = unit
                _brid, _rs, _re, bname, _bs, bed_btype, _bp, bed_fallback, is_coding_row = row
                c0 = max(prev_aln_end, nuc_c0)
                c1 = max(c0, nuc_c1)
                if is_coding_row and not bed_fallback and cds_maps_by_id:
                    row_is_ov = (bed_btype == "CDS_OVERLAP") or (
                        not bed_btype and bname.startswith("OVERLAP_")
                    )
                    if prev_aln_end < nuc_c0:
                        left_pri, left_sgl = _nz_hole_coverage(
                            row, nuc_c0, nuc_c1, prev_aln_end, nuc_c0
                        )
                        use_left = left_pri if left_pri else left_sgl
                        if use_left:
                            prev_unit = bed_units[u_idx - 1] if u_idx > 0 else None
                            nc_ov_prev = _is_nc_overlap_unit(prev_unit, from_left=True)
                            if nc_ov_prev is not None:
                                nc_cols_l = _nc_overlap_hole_cols(
                                    row,
                                    nuc_c0,
                                    nuc_c1,
                                    nc_ov_prev[0],
                                    nc_ov_prev[1],
                                    nc_ov_prev[2],
                                    prev_aln_end,
                                    nuc_c0,
                                    "left",
                                )
                                if nc_cols_l:
                                    start_l = max(nc_cols_l) + 1
                                    use_left = {ci for ci in use_left if ci >= start_l}
                            if use_left:
                                c0 = max(prev_aln_end, min(use_left))

                    nxt_unit = bed_units[u_idx + 1] if (u_idx + 1) < len(bed_units) else None
                    if nxt_unit is None:
                        next_limit = aln_len
                    elif nxt_unit[0] == "NZ":
                        next_limit = nxt_unit[2]
                    else:
                        next_limit = nxt_unit[4]

                    if next_limit > c1:
                        l_pri, l_sgl = _nz_hole_coverage(
                            row, nuc_c0, nuc_c1, c1, next_limit
                        )
                        l_max_e = (max(l_pri) + 1) if l_pri else c1
                        if (
                            nxt_unit is not None
                            and nxt_unit[0] == "NZ"
                            and nxt_unit[1][8]
                            and not nxt_unit[1][7]
                        ):
                            r_row = nxt_unit[1]
                            r_nuc0, r_nuc1 = nxt_unit[2], nxt_unit[3]
                            r_is_ov = (r_row[5] == "CDS_OVERLAP") or (
                                not r_row[5] and r_row[3].startswith("OVERLAP_")
                            )
                            r_pri, _r_sgl = _nz_hole_coverage(
                                r_row, r_nuc0, r_nuc1, c1, next_limit
                            )
                            r_min_s = min(r_pri) if r_pri else next_limit
                            if not row_is_ov and r_is_ov:
                                c1 = min(l_max_e, r_min_s)
                            elif row_is_ov and not r_is_ov:
                                if l_max_e > c1:
                                    c1 = l_max_e
                                elif r_min_s > c1 and l_sgl:
                                    s_in = [ci for ci in l_sgl if c1 <= ci < r_min_s]
                                    if s_in:
                                        c1 = max(s_in) + 1
                            else:
                                c1 = min(l_max_e, r_min_s) if l_max_e > r_min_s else l_max_e
                        elif (nc_ov_nxt := _is_nc_overlap_unit(nxt_unit)) is not None:
                            nc_cols_r = _nc_overlap_hole_cols(
                                row,
                                nuc_c0,
                                nuc_c1,
                                nc_ov_nxt[0],
                                nc_ov_nxt[1],
                                nc_ov_nxt[2],
                                c1,
                                next_limit,
                                "right",
                            )
                            if nc_cols_r:
                                stop_r = min(nc_cols_r)
                                l_pri_before = [ci for ci in l_pri if ci < stop_r]
                                c1 = (max(l_pri_before) + 1) if l_pri_before else c1
                            else:
                                c1 = l_max_e
                        else:
                            c1 = l_max_e

                prev_aln_end = max(prev_aln_end, c1)
                resolved_bed_items.append((row, c0, c1))
                continue

            _tag_zw, grp, zw_rid, zw_rs, win_c1 = unit
            zw_r2a = _get_ungapped_r2a(zw_rid)
            # zw_r2a has raw_len + 1 entries (raw_to_aln[raw_len] == aln_len), so
            # 0 < zw_rs < len(zw_r2a) covers 1 <= zw_rs <= raw_len including 3'-terminal ZW.
            zw_floor = (
                (zw_r2a[zw_rs - 1] + 1)
                if (zw_r2a is not None and 0 < zw_rs < len(zw_r2a))
                else 0
            )
            win_c0 = max(prev_aln_end, zw_floor) if zw_floor <= win_c1 else prev_aln_end

            def _row_matches_feat(
                row_x: Tuple[str, int, int, str, int, str, str, str, bool],
                feat_x: FeatureSpan,
            ) -> bool:
                pg_x = row_x[6].strip()
                bn_x = row_x[3]
                if pg_x and (_feature_matches_name(feat_x, pg_x) or feat_x.gene_name.lower() == pg_x.lower()):
                    return True
                return bool(feat_x.gene_name and _bname_has_gene_token(bn_x, feat_x.gene_name))

            def _run_matches_feat(
                r_rows: List[Tuple[str, int, int, str, int, str, str, str, bool]],
                feat_x: FeatureSpan,
            ) -> bool:
                return any(_row_matches_feat(it, feat_x) for it in r_rows)

            prev_unit_zw = bed_units[u_idx - 1] if u_idx > 0 else None
            nxt_unit_zw = bed_units[u_idx + 1] if (u_idx + 1) < len(bed_units) else None
            if (
                nxt_unit_zw is not None
                and nxt_unit_zw[0] == "NZ"
                and nxt_unit_zw[1][8]
                and not nxt_unit_zw[1][7]
                and win_c1 > win_c0
                and cds_maps_by_id
            ):
                r_row_nz = nxt_unit_zw[1]
                r_nuc0_nz, r_nuc1_nz = nxt_unit_zw[2], nxt_unit_zw[3]
                elig_rids_nz = _nz_eligible_rids(r_row_nz, r_nuc0_nz, r_nuc1_nz)
                r_pri_nz, _r_sgl_nz = _nz_hole_coverage(
                    r_row_nz, r_nuc0_nz, r_nuc1_nz, win_c0, win_c1
                )
                if r_pri_nz:
                    # Only reserve leading NZ ref-gap columns from records whose coding
                    # segment connects across r_nuc0_nz (not split across a large gap).
                    r_bname_nz = r_row_nz[3]
                    r_strand_nz = r_row_nz[4]
                    r_pri_gene_nz = r_row_nz[6]
                    r_is_ov_nz = (r_row_nz[5] == "CDS_OVERLAP") or (
                        not r_row_nz[5] and r_bname_nz.startswith("OVERLAP_")
                    )
                    ov_thresh_nz = min(3, max(1, r_nuc1_nz - r_nuc0_nz))
                    contig_named: Set[int] = set()
                    contig_any: Set[int] = set()
                    nz_seg_maps_by_rid: Dict[str, Dict[int, int]] = {}
                    nz_contig_feats: Set[int] = set()
                    for rid_c in elig_rids_nz:
                        cds_list_c = cds_maps_by_id.get(rid_c, [])
                        if not cds_list_c or not aln_seqs.get(rid_c):
                            continue
                        for feat_c, _fm_c, per_seg_c in cds_list_c:
                            if not r_is_ov_nz and feat_c.strand != r_strand_nz:
                                continue
                            name_hit_nz = (
                                (r_pri_gene_nz and _feature_matches_name(feat_c, r_pri_gene_nz))
                                or (feat_c.gene_name and _bname_has_gene_token(r_bname_nz, feat_c.gene_name))
                            )
                            for _s_c, _e_c, sm_c in per_seg_c:
                                hole_cs = [ci for ci in sm_c if ci in r_pri_nz]
                                nz_cs = [ci for ci in sm_c if r_nuc0_nz <= ci < r_nuc1_nz]
                                if not hole_cs or len(nz_cs) < ov_thresh_nz:
                                    continue
                                if (min(nz_cs) - r_nuc0_nz) <= 6 and (r_nuc0_nz - 1 - max(hole_cs)) <= 6:
                                    contig_any.update(hole_cs)
                                    nz_contig_feats.add(id(feat_c))
                                    if name_hit_nz:
                                        contig_named.update(hole_cs)
                                        nz_seg_maps_by_rid[rid_c] = sm_c
                                    elif rid_c not in nz_seg_maps_by_rid:
                                        nz_seg_maps_by_rid[rid_c] = sm_c
                    contig_r_cols = contig_named if contig_named else contig_any
                    if contig_r_cols:
                        d_s = max(win_c0, min(contig_r_cols))
                        clamp_c1 = max(win_c0, min(win_c1, d_s))
                        # Guard against over-clamping when the ZW block directly abuts nxt_unit_zw
                        # (or has only trailing INTERGENIC rows starting at/after zw_end_d),
                        # dual-covers [d_s, win_c1), and owns the disputed span structurally
                        # without excluding any NZ carrier that has coding bases in [d_s, zw_end_d).
                        coding_indices_zw = [
                            idx_g for idx_g, it_g in enumerate(grp) if it_g[8] and not it_g[7]
                        ]
                        last_coding_idx = coding_indices_zw[-1] if coding_indices_zw else -1
                        trail_after_zw = grp[last_coding_idx + 1 :] if last_coding_idx >= 0 else []
                        last_coding_zw = (
                            grp[last_coding_idx]
                            if (
                                last_coding_idx >= 0
                                and all(
                                    (not tr[8]) and (not tr[3].startswith("OVERLAP_"))
                                    for tr in trail_after_zw
                                )
                            )
                            else None
                        )
                        if last_coding_zw is not None and clamp_c1 < win_c1:
                            l_brid, l_rs, l_re, l_bname, l_strand, l_btype, l_pri, _l_fb, _l_ic = last_coding_zw
                            l_is_ov = (l_btype == "CDS_OVERLAP") or (
                                not l_btype and l_bname.startswith("OVERLAP_")
                            )
                            zw_d_cols: Set[int] = set()
                            zw_all_cols: Set[int] = set()
                            zw_seg_maps_by_rid: Dict[str, List[Dict[int, int]]] = defaultdict(list)
                            for rid_c, cds_list_c in cds_maps_by_id.items():
                                if not cds_list_c or not aln_seqs.get(rid_c):
                                    continue
                                for feat_c, _fm_c, per_seg_c in cds_list_c:
                                    if id(feat_c) in nz_contig_feats or _row_matches_feat(r_row_nz, feat_c):
                                        continue
                                    if not l_is_ov and feat_c.strand != l_strand:
                                        continue
                                    if not _row_matches_feat(last_coding_zw, feat_c):
                                        continue
                                    for _s_c, _e_c, sm_c in per_seg_c:
                                        zw_all_cols.update(sm_c.keys())
                                        has_d_ov = False
                                        for ci in sm_c:
                                            if d_s <= ci < win_c1:
                                                zw_d_cols.add(ci)
                                                has_d_ov = True
                                        if has_d_ov:
                                            zw_seg_maps_by_rid[rid_c].append(sm_c)
                            if zw_d_cols:
                                zw_end_d = min(win_c1, max(zw_d_cols) + 1)
                                zw_min_col = min(zw_all_cols) if zw_all_cols else None
                                zw_trail_ok = (not trail_after_zw) or (zw_end_d < win_c1)

                                excl_nz_has_bases = False
                                for rid_z in elig_rids_nz:
                                    seq_z = aln_seqs.get(rid_z, "")
                                    if not seq_z or not any(
                                        seq_z[ci] != "-" for ci in range(d_s, zw_end_d)
                                    ):
                                        continue
                                    st_z = qc_by_bname.get((rid_z, l_bname)) if qc_by_bname else None
                                    if st_z in _EXCLUDE_QC_STATUSES:
                                        excl_nz_has_bases = True
                                        break
                                    has_zw_cov = False
                                    for f_z, _fm_z, ps_z in cds_maps_by_id.get(rid_z, []):
                                        if not l_is_ov and f_z.strand != l_strand:
                                            continue
                                        if not _row_matches_feat(last_coding_zw, f_z):
                                            continue
                                        if any(
                                            d_s <= ci < zw_end_d
                                            for _s_z, _e_z, sm_z in ps_z
                                            for ci in sm_z
                                        ):
                                            has_zw_cov = True
                                            break
                                    if not has_zw_cov:
                                        excl_nz_has_bases = True
                                        break

                                left_bdelta_map = qc_bdelta_3p if r_strand_nz == -1 else qc_bdelta_5p
                                nz_has_bdelta_left = any(
                                    left_bdelta_map.get((rid_q, r_bname_nz), 0) > 0
                                    for rid_q in elig_rids_nz
                                )

                                nz_split_gap = False
                                exp_start_p = 0 if r_strand_nz == 1 else 2
                                exp_end_p = 2 if r_strand_nz == 1 else 0
                                zw_exp_start_p = 0 if l_strand == 1 else 2
                                zw_exp_end_p = 2 if l_strand == 1 else 0
                                for rid_g in elig_rids_nz:
                                    seq_g = aln_seqs.get(rid_g, "")
                                    if not seq_g:
                                        continue
                                    if not any(seq_g[ci] != "-" for ci in range(d_s, zw_end_d)):
                                        continue
                                    g_i = d_s
                                    while g_i < zw_end_d:
                                        if seq_g[g_i] == "-":
                                            g_j = g_i + 1
                                            while g_j < zw_end_d and seq_g[g_j] == "-":
                                                g_j += 1
                                            if (g_j - g_i) % 3 == 0:
                                                splits_nz = any(
                                                    rid_ref_n != rid_g
                                                    and all(ci in sm_ref_n for ci in range(g_i, g_j))
                                                    and (
                                                        sm_ref_n[g_i] != exp_start_p
                                                        or sm_ref_n[g_j - 1] != exp_end_p
                                                    )
                                                    for rid_ref_n, sm_ref_n in nz_seg_maps_by_rid.items()
                                                )
                                                if splits_nz:
                                                    matches_zw = nz_has_bdelta_left or any(
                                                        rid_zw != rid_g
                                                        and all(ci in sm_zw for ci in range(g_i, g_j))
                                                        and sm_zw[g_i] == zw_exp_start_p
                                                        and sm_zw[g_j - 1] == zw_exp_end_p
                                                        for rid_zw, sm_list_zw in zw_seg_maps_by_rid.items()
                                                        for sm_zw in sm_list_zw
                                                    )
                                                    if matches_zw:
                                                        nz_split_gap = True
                                                        break
                                            g_i = g_j
                                        else:
                                            g_i += 1
                                    if nz_split_gap:
                                        break

                                is_sandwiched_zw = bool(
                                    prev_aln_end > zw_floor
                                    and zw_min_col is not None
                                    and zw_min_col < win_c0
                                )
                                if (
                                    not excl_nz_has_bases
                                    and zw_trail_ok
                                    and (is_sandwiched_zw or nz_split_gap or nz_has_bdelta_left)
                                ):
                                    win_c1 = max(win_c0, min(win_c1, zw_end_d))
                                else:
                                    win_c1 = clamp_c1
                            else:
                                win_c1 = clamp_c1
                        else:
                            win_c1 = clamp_c1

            # Split 0-width group at NON_CODING / fallback spacers into contiguous coding sub-runs
            coding_runs: List[List[Tuple[str, int, int, str, int, str, str, str, bool]]] = []
            sep_nc_rows_after_run: List[
                List[Tuple[str, int, int, str, int, str, str, str, bool]]
            ] = []
            leading_nc_rows: List[Tuple[str, int, int, str, int, str, str, str, bool]] = []
            cur_run: List[Tuple[str, int, int, str, int, str, str, str, bool]] = []
            pending_nc: List[Tuple[str, int, int, str, int, str, str, str, bool]] = []
            for item in grp:
                if item[8] and not item[7]:
                    if coding_runs and not cur_run:
                        sep_nc_rows_after_run.append(pending_nc)
                        pending_nc = []
                    elif not coding_runs and pending_nc:
                        leading_nc_rows = pending_nc
                        pending_nc = []
                    cur_run.append(item)
                else:
                    if cur_run:
                        coding_runs.append(cur_run)
                        cur_run = []
                        pending_nc = [item] if not item[8] else []
                    elif not item[8]:
                        pending_nc.append(item)
            if cur_run:
                coding_runs.append(cur_run)
            trailing_nc_rows = pending_nc if coding_runs else []

            # Locate alignment windows for coding_runs when separated by internal NON_CODING rows
            n_runs = len(coding_runs)
            run_start_floor = [win_c0] * n_runs
            run_end_cap = [win_c1] * n_runs
            run_gap_end: Dict[int, int] = {}
            has_any_sep_nc = any(sep_nc_rows_after_run) or any(
                r[3].startswith("OVERLAP_") for r in (leading_nc_rows + trailing_nc_rows)
            )
            if n_runs >= 1 and has_any_sep_nc and win_c1 > win_c0:
                def _find_zw_nc_overlap_span(
                    left_r_rows: Optional[List[Tuple[str, int, int, str, int, str, str, str, bool]]],
                    right_r_rows: Optional[List[Tuple[str, int, int, str, int, str, str, str, bool]]],
                    ov_sep_rows: List[Tuple[str, int, int, str, int, str, str, str, bool]],
                    w_lo: int,
                    w_hi: int,
                    adj_nz_row: Optional[Tuple[str, int, int, str, int, str, str, str, bool]] = None,
                ) -> Optional[Tuple[int, int]]:
                    if w_hi <= w_lo or not cds_maps_by_id:
                        return None
                    ov_bnames = [r[3] for r in ov_sep_rows if r[3].startswith("OVERLAP_")]
                    ov_pris = [r[6].strip() for r in ov_sep_rows if r[6].strip()]

                    def _matches_ov_sep(f_x: FeatureSpan) -> bool:
                        return any(
                            _feature_matches_name(f_x, pg_x) or f_x.gene_name.lower() == pg_x.lower()
                            for pg_x in ov_pris
                        ) or bool(
                            f_x.gene_name
                            and any(_bname_has_gene_token(bn_x, f_x.gene_name) for bn_x in ov_bnames)
                        )

                    def _matches_missing_side(
                        known_rows: List[Tuple[str, int, int, str, int, str, str, str, bool]],
                        f_x: FeatureSpan,
                    ) -> bool:
                        if _run_matches_feat(known_rows, f_x):
                            return False
                        if _matches_ov_sep(f_x):
                            return True
                        return adj_nz_row is not None and _row_matches_feat(adj_nz_row, f_x)

                    ov_cols: Set[int] = set()
                    fallback_ov_cols: Set[int] = set()
                    left_cols: Set[int] = set()
                    right_cols: Set[int] = set()
                    for rid_c, cds_list_c in cds_maps_by_id.items():
                        if not cds_list_c or not aln_seqs.get(rid_c):
                            continue
                        segs_w: List[Tuple[FeatureSpan, Dict[int, int]]] = []
                        for feat_c, _fm_c, per_seg_c in cds_list_c:
                            for _s_c, _e_c, sm_c in per_seg_c:
                                cols_in = {ci for ci in sm_c if w_lo <= ci < w_hi}
                                if not cols_in:
                                    continue
                                segs_w.append((feat_c, sm_c))
                                if left_r_rows:
                                    if _run_matches_feat(left_r_rows, feat_c):
                                        left_cols.update(cols_in)
                                elif right_r_rows and _matches_missing_side(right_r_rows, feat_c):
                                    left_cols.update(cols_in)
                                if right_r_rows:
                                    if _run_matches_feat(right_r_rows, feat_c):
                                        right_cols.update(cols_in)
                                elif left_r_rows and _matches_missing_side(left_r_rows, feat_c):
                                    right_cols.update(cols_in)
                        n_sw = len(segs_w)
                        for i_a in range(n_sw):
                            fa, sma = segs_w[i_a]
                            for i_b in range(i_a + 1, n_sw):
                                fb, smb = segs_w[i_b]
                                if fa is fb:
                                    continue
                                if left_r_rows and right_r_rows:
                                    name_ok = (
                                        (_run_matches_feat(left_r_rows, fa) and _run_matches_feat(right_r_rows, fb))
                                        or (_run_matches_feat(left_r_rows, fb) and _run_matches_feat(right_r_rows, fa))
                                    )
                                    l_strands = {it[4] for it in left_r_rows}
                                    r_strands = {it[4] for it in right_r_rows}
                                    strand_ok = (
                                        (_matches_ov_sep(fa) and _matches_ov_sep(fb))
                                        or (fa.strand in l_strands and fb.strand in r_strands)
                                        or (fb.strand in l_strands and fa.strand in r_strands)
                                    )
                                else:
                                    known_rows = right_r_rows if right_r_rows else left_r_rows
                                    if known_rows:
                                        name_ok = (
                                            (
                                                _run_matches_feat(known_rows, fa)
                                                and _matches_missing_side(known_rows, fb)
                                            )
                                            or (
                                                _run_matches_feat(known_rows, fb)
                                                and _matches_missing_side(known_rows, fa)
                                            )
                                        )
                                    else:
                                        name_ok = _matches_ov_sep(fa) and _matches_ov_sep(fb)
                                    strand_ok = name_ok
                                if not name_ok and not strand_ok:
                                    continue
                                for ci in sma:
                                    if w_lo <= ci < w_hi and ci in smb:
                                        if fa.strand != fb.strand or sma[ci] != smb[ci]:
                                            if name_ok:
                                                ov_cols.add(ci)
                                            else:
                                                fallback_ov_cols.add(ci)

                    if left_cols and right_cols:
                        ov_cols.update(left_cols & right_cols)
                    use_ov = ov_cols if ov_cols else fallback_ov_cols
                    if not use_ov:
                        return None
                    return min(use_ov), max(use_ov) + 1

                internal_gaps: List[Tuple[int, int]] = []
                all_win_segs: List[Tuple[int, int, FeatureSpan]] = []
                if n_runs >= 2 and any(
                    not r_s[3].startswith("OVERLAP_")
                    for sr in sep_nc_rows_after_run
                    for r_s in sr
                ):
                    coded_cols: Set[int] = set()
                    for rid_c, cds_list_c in cds_maps_by_id.items():
                        if not aln_seqs.get(rid_c):
                            continue
                        for _f_c, fm_c, _ps_c in cds_list_c:
                            for ci_c in fm_c:
                                if win_c0 <= ci_c < win_c1:
                                    coded_cols.add(ci_c)
                    uncoded_gaps: List[Tuple[int, int]] = []
                    g_start_u: Optional[int] = None
                    for col_u in range(win_c0, win_c1):
                        is_unc_nongap = (col_u not in coded_cols) and any(
                            aln_seqs[rid_u][col_u] != "-" for rid_u in aln_seqs
                        )
                        if is_unc_nongap:
                            if g_start_u is None:
                                g_start_u = col_u
                        elif g_start_u is not None:
                            uncoded_gaps.append((g_start_u, col_u))
                            g_start_u = None
                    if g_start_u is not None:
                        uncoded_gaps.append((g_start_u, win_c1))
                    internal_gaps = [
                        (gs_u, ge_u)
                        for gs_u, ge_u in uncoded_gaps
                        if any(c < gs_u for c in coded_cols) and any(c >= ge_u for c in coded_cols)
                    ]
                    if internal_gaps:
                        for _rid_w, cds_list_w in cds_maps_by_id.items():
                            for feat_w, _fm_w, per_seg_w in cds_list_w:
                                for s_w, e_w, _sm_w in per_seg_w:
                                    if min(e_w, win_c1) - max(s_w, win_c0) >= 3:
                                        all_win_segs.append((max(win_c0, s_w), min(win_c1, e_w), feat_w))

                cur_sep_floor = win_c0
                if leading_nc_rows and any(r[3].startswith("OVERLAP_") for r in leading_nc_rows):
                    lead_adj_nz = (
                        prev_unit_zw[1]
                        if (
                            prev_unit_zw is not None
                            and prev_unit_zw[0] == "NZ"
                            and prev_unit_zw[1][8]
                            and not prev_unit_zw[1][7]
                        )
                        else None
                    )
                    ov_lead = _find_zw_nc_overlap_span(
                        None,
                        coding_runs[0],
                        leading_nc_rows,
                        cur_sep_floor,
                        win_c1,
                        adj_nz_row=lead_adj_nz,
                    )
                    if ov_lead is not None:
                        run_start_floor[0] = max(run_start_floor[0], ov_lead[1])
                        cur_sep_floor = max(cur_sep_floor, ov_lead[1])

                min_g_idx = 0
                for r_sep_i, sep_rows in enumerate(sep_nc_rows_after_run):
                    if not sep_rows:
                        continue
                    left_r = coding_runs[r_sep_i]
                    right_r = coding_runs[r_sep_i + 1]
                    has_ov_here = any(r[3].startswith("OVERLAP_") for r in sep_rows)
                    if has_ov_here:
                        ov_span = _find_zw_nc_overlap_span(
                            left_r, right_r, sep_rows, cur_sep_floor, win_c1
                        )
                        if ov_span is not None:
                            gs_sel, ge_sel = ov_span
                            run_end_cap[r_sep_i] = min(run_end_cap[r_sep_i], gs_sel)
                            run_start_floor[r_sep_i + 1] = max(
                                run_start_floor[r_sep_i + 1], ge_sel
                            )
                            run_gap_end[r_sep_i] = ge_sel
                            cur_sep_floor = max(cur_sep_floor, ge_sel)
                            while (
                                min_g_idx < len(internal_gaps)
                                and internal_gaps[min_g_idx][0] < cur_sep_floor
                            ):
                                min_g_idx += 1
                            continue

                    while (
                        min_g_idx < len(internal_gaps)
                        and internal_gaps[min_g_idx][0] < cur_sep_floor
                    ):
                        min_g_idx += 1
                    if min_g_idx >= len(internal_gaps):
                        continue
                    l_all = [seg for seg in all_win_segs if _run_matches_feat(left_r, seg[2])]
                    r_all = [seg for seg in all_win_segs if _run_matches_feat(right_r, seg[2])]
                    l_only = [
                        seg
                        for seg in all_win_segs
                        if _run_matches_feat(left_r, seg[2]) and not _run_matches_feat(right_r, seg[2])
                    ]
                    r_only = [
                        seg
                        for seg in all_win_segs
                        if _run_matches_feat(right_r, seg[2]) and not _run_matches_feat(left_r, seg[2])
                    ]
                    best_g_idx: Optional[int] = None
                    best_g_sc: Tuple[int, int, int, int] = (-1, -1, -1, -1)
                    for g_i in range(min_g_idx, len(internal_gaps)):
                        gs_u, ge_u = internal_gaps[g_i]
                        no_cross = (
                            not any(e_w > ge_u for _s_w, e_w, _f_w in l_only)
                            and not any(s_w < gs_u for s_w, _e_w, _f_w in r_only)
                        )
                        exact_only = sum(1 for _s_w, e_w, _f_w in l_only if e_w == gs_u) + sum(
                            1 for s_w, _e_w, _f_w in r_only if s_w == ge_u
                        )
                        exact_all = sum(1 for _s_w, e_w, _f_w in l_all if e_w == gs_u) + sum(
                            1 for s_w, _e_w, _f_w in r_all if s_w == ge_u
                        )
                        g_sc = (1 if no_cross else 0, exact_only, exact_all, ge_u - gs_u)
                        if g_sc > best_g_sc:
                            best_g_sc = g_sc
                            best_g_idx = g_i
                    if best_g_idx is not None and (best_g_sc[0] > 0 or best_g_sc[2] > 0):
                        gs_sel, ge_sel = internal_gaps[best_g_idx]
                        run_end_cap[r_sep_i] = min(run_end_cap[r_sep_i], gs_sel)
                        run_start_floor[r_sep_i + 1] = max(
                            run_start_floor[r_sep_i + 1], ge_sel
                        )
                        run_gap_end[r_sep_i] = ge_sel
                        cur_sep_floor = max(cur_sep_floor, ge_sel)
                        min_g_idx = best_g_idx + 1

                if trailing_nc_rows and any(r[3].startswith("OVERLAP_") for r in trailing_nc_rows):
                    trail_adj_nz = (
                        nxt_unit_zw[1]
                        if (
                            nxt_unit_zw is not None
                            and nxt_unit_zw[0] == "NZ"
                            and nxt_unit_zw[1][8]
                            and not nxt_unit_zw[1][7]
                        )
                        else None
                    )
                    ov_trail = _find_zw_nc_overlap_span(
                        coding_runs[-1],
                        None,
                        trailing_nc_rows,
                        cur_sep_floor,
                        win_c1,
                        adj_nz_row=trail_adj_nz,
                    )
                    if ov_trail is not None:
                        run_end_cap[-1] = min(run_end_cap[-1], ov_trail[0])

            has_lead_igr = any(not r[3].startswith("OVERLAP_") for r in leading_nc_rows) or (
                prev_unit_zw is not None
                and prev_unit_zw[0] == "NZ"
                and (not prev_unit_zw[1][8] or bool(prev_unit_zw[1][7]))
            )
            has_trail_igr = any(not r[3].startswith("OVERLAP_") for r in trailing_nc_rows) or (
                nxt_unit_zw is not None
                and nxt_unit_zw[0] == "NZ"
                and (not nxt_unit_zw[1][8] or bool(nxt_unit_zw[1][7]))
            )
            cur_left = win_c0
            for r_idx_run, run in enumerate(coding_runs):
                run_w0 = max(cur_left, run_start_floor[r_idx_run])
                run_w1 = min(win_c1, run_end_cap[r_idx_run])
                if len(run) == 1:
                    item = run[0]
                    _brid_i, _rs_i, _re_i, bname_i, b_strand_i, _btype_i, b_pri_i, _fb_i, _ic_i = item
                    c0, c1 = run_w0, run_w1
                    best_span: Optional[Tuple[int, int]] = None
                    best_rid_s = ""
                    best_sm_s: Dict[int, int] = {}
                    if run_w1 > run_w0:
                        adj_nz_rows_s: List[Tuple[str, int, int, str, int, str, str, str, bool]] = []
                        if prev_unit_zw is not None and prev_unit_zw[0] == "NZ" and prev_unit_zw[1][8]:
                            adj_nz_rows_s.append(prev_unit_zw[1])
                        if nxt_unit_zw is not None and nxt_unit_zw[0] == "NZ" and nxt_unit_zw[1][8]:
                            adj_nz_rows_s.append(nxt_unit_zw[1])
                        best_span_key: Tuple[int, int, int, int, int] = (-1, -1, -1, -1, 0)
                        for rid_c, cds_list_c in cds_maps_by_id.items():
                            if not cds_list_c or not aln_seqs.get(rid_c):
                                continue
                            is_clean_rec = 0 if any(
                                q_st in _EXCLUDE_QC_STATUSES
                                and (
                                    (q_rs < _re_i and q_re > _rs_i)
                                    if _re_i > _rs_i
                                    else (q_rs < _rs_i < q_re)
                                )
                                for q_rs, q_re, q_st in qc_by_ref_span.get(rid_c, ())
                            ) else 1
                            if is_clean_rec and qc_by_bname and (
                                qc_by_bname.get((rid_c, bname_i)) in _EXCLUDE_QC_STATUSES
                            ):
                                is_clean_rec = 0
                            seq_len_c = seq_len_by_id.get(rid_c, aln_len)
                            for feat_c, _fm_c, per_seg_c in cds_list_c:
                                if feat_c.strand != b_strand_i:
                                    continue
                                g_hit = 1 if (
                                    (b_pri_i and _feature_matches_name(feat_c, b_pri_i))
                                    or (feat_c.gene_name and _bname_has_gene_token(bname_i, feat_c.gene_name))
                                ) else 0
                                if not g_hit and adj_nz_rows_s and any(
                                    _row_matches_feat(ar, feat_c) for ar in adj_nz_rows_s
                                ):
                                    continue
                                is_intact_f = (
                                    1
                                    if _feature_per_seg_is_intact(
                                        feat_c, per_seg_c, seq_len_c, circular=eff_circular
                                    )
                                    else 0
                                )
                                for s_c, e_c, sm_c in per_seg_c:
                                    ov_win = min(e_c, run_w1) - max(s_c, run_w0)
                                    if ov_win >= 3:
                                        cs = max(run_w0, s_c)
                                        ce = min(run_w1, e_c)
                                        ug_slice = aln_seqs[rid_c][cs:ce].replace("-", "")
                                        span_clean = (
                                            is_clean_rec
                                            if (
                                                ug_slice
                                                and (100.0 * ug_slice.count("N") / len(ug_slice)) < 50.0
                                            )
                                            else 0
                                        )
                                        cand_k = (span_clean, is_intact_f, g_hit, -cs, ce - cs)
                                        if cand_k > best_span_key:
                                            best_span_key = cand_k
                                            best_span = (cs, ce)
                                            best_rid_s = rid_c
                                            best_sm_s = sm_c
                        if best_span is not None:
                            cs, ce = best_span
                            best_aln_s = aln_seqs.get(best_rid_s, "")

                            def _has_non_excl_uncoded_overhang(
                                w_lo_o: int,
                                w_hi_o: int,
                                _best_rid_s: str = best_rid_s,
                                _best_aln_s: str = best_aln_s,
                                _best_sm_s: Dict[int, int] = best_sm_s,
                                _cs: int = cs,
                                _ce: int = ce,
                                _bname_i: str = bname_i,
                                _b_strand_i: int = b_strand_i,
                                _rs_v: int = _rs_i,
                                _re_v: int = _re_i,
                                _btype_v: str = _btype_i,
                                _b_pri_v: str = b_pri_i,
                            ) -> bool:
                                if w_hi_o <= w_lo_o:
                                    return False
                                if any(
                                    ci < len(_best_aln_s) and _best_aln_s[ci] != "-" and ci not in _best_sm_s
                                    for ci in range(w_lo_o, w_hi_o)
                                ):
                                    return True
                                for rid_chk, aln_chk in aln_seqs.items():
                                    if rid_chk == _best_rid_s:
                                        continue
                                    cds_chk = cds_maps_by_id.get(rid_chk, [])
                                    if (
                                        _check_record_exclusion_for_block(
                                            rid_chk,
                                            aln_chk,
                                            _cs,
                                            _ce,
                                            _bname_i,
                                            _b_strand_i,
                                            _rs_v,
                                            _re_v,
                                            cds_chk,
                                            qc_by_bname,
                                            qc_by_ref_span,
                                            b_type=_btype_v,
                                            pri_gene=_b_pri_v,
                                            qc_by_aln_span=qc_by_aln_span,
                                        )
                                        is not None
                                    ):
                                        continue
                                    if cds_chk:
                                        coded_chk: Set[int] = set()
                                        for _f_chk, fm_chk, _ps_chk in cds_chk:
                                            coded_chk.update(fm_chk.keys())
                                        if any(
                                            ci < len(aln_chk) and aln_chk[ci] != "-" and ci not in coded_chk
                                            for ci in range(w_lo_o, w_hi_o)
                                        ):
                                            return True
                                    elif w_lo_o > 0 and w_hi_o < aln_len:
                                        if any(
                                            ci < len(aln_chk) and aln_chk[ci] != "-"
                                            for ci in range(w_lo_o, w_hi_o)
                                        ):
                                            return True
                                return False

                            if (
                                r_idx_run == 0
                                and not has_lead_igr
                                and 0 < (cs - run_w0) <= 2
                                and not _has_non_excl_uncoded_overhang(run_w0, cs)
                            ):
                                cs = run_w0
                            if (
                                r_idx_run == (n_runs - 1)
                                and not has_trail_igr
                                and 0 < (run_w1 - ce) <= 2
                                and not _has_non_excl_uncoded_overhang(ce, run_w1)
                            ):
                                ce = run_w1
                            c0, c1 = cs, ce
                            cur_left = max(run_w0, c1)
                            prev_aln_end = max(prev_aln_end, cur_left)
                    if r_idx_run in run_gap_end:
                        cur_left = max(cur_left, run_gap_end[r_idx_run])
                        prev_aln_end = max(prev_aln_end, cur_left)
                    resolved_bed_items.append((item, c0, c1))
                    continue

                # Multi-row contiguous coding sub-run (overlapping or zero-spacer 0-width sub-blocks)
                if run_w1 <= run_w0:
                    for item in run:
                        resolved_bed_items.append((item, run_w0, run_w1))
                    if r_idx_run in run_gap_end:
                        cur_left = max(cur_left, run_gap_end[r_idx_run])
                        prev_aln_end = max(prev_aln_end, cur_left)
                    continue

                run_bnames = [it[3] for it in run]
                run_pris = [it[6].strip() for it in run if it[6].strip()]
                run_strands = {it[4] for it in run}
                adj_nz_rows_run: List[Tuple[str, int, int, str, int, str, str, str, bool]] = []
                if prev_unit_zw is not None and prev_unit_zw[0] == "NZ" and prev_unit_zw[1][8]:
                    adj_nz_rows_run.append(prev_unit_zw[1])
                if nxt_unit_zw is not None and nxt_unit_zw[0] == "NZ" and nxt_unit_zw[1][8]:
                    adj_nz_rows_run.append(nxt_unit_zw[1])

                def _collect_run_gene_spans(
                    _run: List[Tuple[str, int, int, str, int, str, str, str, bool]] = run,
                    _run_pris: List[str] = run_pris,
                    _run_bnames: List[str] = run_bnames,
                    _run_strands: Set[int] = run_strands,
                    _cur_left: int = run_w0,
                    _win_c1: int = run_w1,
                    _adj_nz: List[Tuple[str, int, int, str, int, str, str, str, bool]] = adj_nz_rows_run,
                ) -> List[Tuple[str, int, int, int, FeatureSpan]]:
                    # Group by gene key across eligible/clean records. Include bridging genes on
                    # run_strands even when omitted from run_bnames/run_pris (e.g. OrfB), while
                    # excluding flanking NZ core genes unless explicitly named in the run.
                    run_rs_lo = min(it[1] for it in _run)
                    run_re_hi = max(it[2] for it in _run)
                    per_gene_recs: Dict[
                        str, List[Tuple[int, int, int, int, int, FeatureSpan]]
                    ] = defaultdict(list)
                    for rid_c, cds_list_c in cds_maps_by_id.items():
                        if not cds_list_c or not aln_seqs.get(rid_c):
                            continue
                        is_clean_rec = 0 if any(
                            q_st in _EXCLUDE_QC_STATUSES
                            and (
                                (q_rs < run_re_hi and q_re > run_rs_lo)
                                if run_re_hi > run_rs_lo
                                else (q_rs < run_rs_lo < q_re)
                            )
                            for q_rs, q_re, q_st in qc_by_ref_span.get(rid_c, ())
                        ) else 1
                        seq_len_c = seq_len_by_id.get(rid_c, aln_len)
                        for feat_c, _fm_c, per_seg_c in cds_list_c:
                            if feat_c.strand not in _run_strands:
                                continue
                            name_in_run = any(
                                _feature_matches_name(feat_c, pg_r)
                                or feat_c.gene_name.lower() == pg_r.lower()
                                for pg_r in _run_pris
                            ) or bool(
                                feat_c.gene_name
                                and any(_bname_has_gene_token(bn, feat_c.gene_name) for bn in _run_bnames)
                            )
                            is_adj_core = bool(
                                _adj_nz and any(_row_matches_feat(ar, feat_c) for ar in _adj_nz)
                            )
                            if is_adj_core and not name_in_run:
                                continue
                            feat_clean_rec = is_clean_rec
                            if feat_clean_rec and qc_by_bname:
                                matching_bn = [
                                    it_r[3] for it_r in _run if _row_matches_feat(it_r, feat_c)
                                ]
                                if matching_bn and all(
                                    qc_by_bname.get((rid_c, bn_m)) in _EXCLUDE_QC_STATUSES
                                    for bn_m in matching_bn
                                ):
                                    feat_clean_rec = 0
                            is_intact_f = (
                                1
                                if _feature_per_seg_is_intact(
                                    feat_c, per_seg_c, seq_len_c, circular=eff_circular
                                )
                                else 0
                            )
                            for s_c, e_c, _sm_c in per_seg_c:
                                ov_win = min(e_c, _win_c1) - max(s_c, _cur_left)
                                if ov_win >= 3:
                                    cs = max(_cur_left, s_c)
                                    ce = min(_win_c1, e_c)
                                    g_key = (
                                        feat_c.gene_name.strip().lower()
                                        if feat_c.gene_name
                                        else f"cds_{feat_c.strand}_{cs}_{ce}"
                                    )
                                    per_gene_recs[g_key].append(
                                        (cs, ce, feat_c.strand, feat_clean_rec, is_intact_f, feat_c)
                                    )
                    chosen: List[Tuple[str, int, int, int, FeatureSpan]] = []
                    for g_key, items_g in per_gene_recs.items():
                        extent_pool = [it for it in items_g if it[3] == 1] or items_g
                        cs_u = min(it[0] for it in extent_pool)
                        ce_u = max(it[1] for it in extent_pool)
                        rep_pool = [it for it in extent_pool if it[4] == 1] or extent_pool
                        rep_it = max(
                            rep_pool,
                            key=lambda it: (it[3], it[4], it[5].length, it[1] - it[0], -it[0]),
                        )
                        chosen.append((g_key, cs_u, ce_u, rep_it[2], rep_it[5]))
                    chosen.sort(key=lambda x: (x[1], x[2], x[0]))
                    return chosen

                gene_spans = _collect_run_gene_spans()

                if not gene_spans:
                    for item in run:
                        resolved_bed_items.append((item, run_w0, run_w1))
                    if r_idx_run in run_gap_end:
                        cur_left = max(cur_left, run_gap_end[r_idx_run])
                        prev_aln_end = max(prev_aln_end, cur_left)
                    continue

                bps = sorted({cs_g for _, cs_g, _, _, _ in gene_spans} | {ce_g for _, _, ce_g, _, _ in gene_spans})
                raw_subs: List[Tuple[int, int, List[Tuple[str, int, int, int, FeatureSpan]]]] = []
                for bp_i in range(len(bps) - 1):
                    sb, eb = bps[bp_i], bps[bp_i + 1]
                    if eb <= sb:
                        continue
                    cov_g = [g for g in gene_spans if g[1] <= sb and g[2] >= eb]
                    if cov_g:
                        raw_subs.append((sb, eb, cov_g))

                if not raw_subs:
                    for item in run:
                        resolved_bed_items.append((item, run_w0, run_w1))
                    if r_idx_run in run_gap_end:
                        cur_left = max(cur_left, run_gap_end[r_idx_run])
                        prev_aln_end = max(prev_aln_end, cur_left)
                    continue

                # Resolve each multi-gene sub-interval's active priority gene & frame/strand
                beat_edges: Dict[str, Set[str]] = defaultdict(set)
                ov_pri_set: Set[str] = set()
                for it_ov in run:
                    is_ov_it = it_ov[5] == "CDS_OVERLAP" or (
                        not it_ov[5] and it_ov[3].startswith("OVERLAP_")
                    )
                    pri_it = it_ov[6].strip()
                    if is_ov_it and pri_it:
                        ov_pri_set.add(pri_it.lower())
                        for g_sp in gene_spans:
                            if not _feature_matches_name(g_sp[4], pri_it) and g_sp[0] != pri_it.lower():
                                g_nm_orig = g_sp[4].gene_name or ""
                                if (g_nm_orig and _bname_has_gene_token(it_ov[3], g_nm_orig)) or _bname_has_gene_token(it_ov[3], g_sp[0]):
                                    beat_edges[pri_it.lower()].add(g_sp[0])

                def _resolve_cov_priority(
                    cov_list: List[Tuple[str, int, int, int, FeatureSpan]],
                    _beat: Dict[str, Set[str]] = beat_edges,
                    _ov_pris: Set[str] = ov_pri_set,
                ) -> Tuple[str, int]:
                    for pg_e in eff_priority_genes:
                        for g_e in cov_list:
                            if _feature_matches_name(g_e[4], pg_e) or g_e[0] == pg_e.lower():
                                return (g_e[0], g_e[3])
                    unbeaten = [
                        g_e
                        for g_e in cov_list
                        if not any(
                            oth[0] != g_e[0]
                            and (
                                g_e[0] in _beat.get(oth[0], ())
                                or (
                                    oth[4].gene_name
                                    and g_e[0] in _beat.get(oth[4].gene_name.lower(), ())
                                )
                            )
                            for oth in cov_list
                        )
                    ]
                    pool_u = unbeaten if unbeaten else list(cov_list)
                    best_u = max(
                        pool_u,
                        key=lambda g_e: (
                            1
                            if (
                                g_e[0] in _ov_pris
                                or any(_feature_matches_name(g_e[4], p_u) for p_u in _ov_pris)
                            )
                            else 0,
                            g_e[4].length,
                            g_e[2] - g_e[1],
                            -g_e[1],
                            g_e[0],
                        ),
                    )
                    return (best_u[0], best_u[3])

                def _is_multi_frame_cov(
                    sb_i: int,
                    eb_i: int,
                    cov_list: List[Tuple[str, int, int, int, FeatureSpan]],
                ) -> bool:
                    if len(cov_list) < 2:
                        return False
                    if len({g_e[3] for g_e in cov_list}) > 1:
                        return True
                    gene_col_maps: List[List[Dict[int, int]]] = []
                    for g_e in cov_list:
                        g_k_e = g_e[0]
                        fg = g_e[4]
                        maps_for_gene: List[Dict[int, int]] = []
                        for rid_m, cds_l_m in cds_maps_by_id.items():
                            if not aln_seqs.get(rid_m):
                                continue
                            seq_l_m = seq_len_by_id.get(rid_m, aln_len)
                            for fc_m, fmc_m, psc_m in cds_l_m:
                                if fc_m.strand != g_e[3]:
                                    continue
                                is_same_g = (
                                    fc_m is fg
                                    or (fc_m.gene_name and fc_m.gene_name.strip().lower() == g_k_e)
                                    or (fg.gene_name and _feature_matches_name(fc_m, fg.gene_name))
                                )
                                if not is_same_g:
                                    continue
                                if not _feature_per_seg_is_intact(
                                    fc_m, psc_m, seq_l_m, circular=eff_circular
                                ):
                                    continue
                                sm_m = _select_matching_seg_map(psc_m, fmc_m, sb_i, eb_i)
                                if any(sb_i <= ci < eb_i for ci in sm_m):
                                    maps_for_gene.append(sm_m)
                        if not maps_for_gene:
                            for _rid_m, cds_l_m in cds_maps_by_id.items():
                                for fc_m, fmc_m, psc_m in cds_l_m:
                                    if fc_m is fg:
                                        maps_for_gene.append(
                                            _select_matching_seg_map(psc_m, fmc_m, sb_i, eb_i)
                                        )
                                        break
                                if maps_for_gene:
                                    break
                        gene_col_maps.append(maps_for_gene)
                    for i_a in range(len(gene_col_maps)):
                        for i_b in range(i_a + 1, len(gene_col_maps)):
                            for ma in gene_col_maps[i_a]:
                                for mb in gene_col_maps[i_b]:
                                    shared_c = [ci for ci in ma if sb_i <= ci < eb_i and ci in mb]
                                    if shared_c and any(ma[ci] != mb[ci] for ci in shared_c):
                                        return True
                    return False

                # Exact DP segmentation of raw_subs[0..K) across run[0..M), cleanly allowing
                # 0-length collapsed rows (a == b) without truncating preceding CDS_OVERLAP rows.
                n_sub = len(raw_subs)
                n_row = len(run)
                sub_is_mf = [
                    _is_multi_frame_cov(sb_k, eb_k, cov_k)
                    for sb_k, eb_k, cov_k in raw_subs
                ]
                sub_pri_k = [_resolve_cov_priority(cov_k)[0] for _sb_k, _eb_k, cov_k in raw_subs]
                sub_genes = [{g[0] for g in cov_k} for _sb_k, _eb_k, cov_k in raw_subs]

                row_is_ov = [
                    (it[5] == "CDS_OVERLAP") or (not it[5] and it[3].startswith("OVERLAP_"))
                    for it in run
                ]
                row_pri = [it[6].strip().lower() for it in run]
                row_genes: List[Set[str]] = []
                for r_i, it in enumerate(run):
                    rg_set = {
                        g[0]
                        for g in gene_spans
                        if _row_matches_feat(it, g[4]) or g[0] == row_pri[r_i]
                    }
                    row_genes.append(rg_set)
                cds_claimed_genes = {
                    g_nm for r_i in range(n_row) if not row_is_ov[r_i] for g_nm in row_genes[r_i]
                }
                later_ov_only_genes_after: List[Set[str]] = []
                for r_i in range(n_row):
                    later_g: Set[str] = set()
                    for r_j in range(r_i + 1, n_row):
                        later_g.update(row_genes[r_j])
                    later_ov_only_genes_after.append(later_g - row_genes[r_i])

                def _slice_trim_fitness(
                    r_i: int,
                    seg_s: int,
                    seg_e: int,
                    run: List[Tuple[str, int, int, str, int, str, str, str, bool]] = run,
                ) -> Tuple[bool, int, bool]:
                    it_x = run[r_i]
                    brid_x, rs_x, re_x, bname_x, b_st_x, btype_x, pri_x, _fb_x, _ic_x = it_x
                    is_cds_x = (btype_x == "CDS") or (not btype_x and bname_x.startswith("CDS_"))
                    targets_x = (
                        ([pri_x] if pri_x else [])
                        + ([] if is_cds_x else list(eff_priority_genes))
                    )
                    t_rid_x, t_cds_x = _select_intact_cds_source_for_span(
                        brid_x,
                        seg_s,
                        seg_e,
                        bname_x,
                        b_st_x,
                        rs_x,
                        re_x,
                        aln_seqs,
                        cds_maps_by_id,
                        qc_by_bname,
                        qc_by_ref_span,
                        target_genes=targets_x,
                        b_type="CDS" if is_cds_x else "CDS_OVERLAP",
                        pri_gene=pri_x or (eff_priority_genes[0] if len(eff_priority_genes) == 1 else ""),
                        seq_len_by_id=seq_len_by_id,
                        qc_by_aln_span=qc_by_aln_span,
                        circular=eff_circular,
                    )
                    if not t_cds_x:
                        return False, 0, False
                    t_len_x = seq_len_by_id.get(t_rid_x, aln_len)
                    pool_x = [it for it in t_cds_x if it[0].strand == b_st_x] or t_cds_x
                    best_x = None
                    best_sc_x = (-1, -1, -1)
                    for ft_x, fm_x, ps_x in pool_x:
                        sm_x = _select_matching_seg_map(ps_x, fm_x, seg_s, seg_e)
                        ov_x = sum(1 for ci in sm_x if seg_s <= ci < seg_e)
                        if ov_x > 0:
                            int_x = (
                                1
                                if _feature_per_seg_is_intact(
                                    ft_x, ps_x, t_len_x, circular=eff_circular
                                )
                                else 0
                            )
                            gm_x = 1 if (ft_x.gene_name and _bname_has_gene_token(bname_x, ft_x.gene_name)) else 0
                            sc_x = (int_x, ov_x, gm_x)
                            if sc_x > best_sc_x:
                                best_sc_x = sc_x
                                best_x = (ft_x, fm_x, sm_x, ps_x)
                    if best_x is None:
                        return False, 0, False
                    f_x, fm_x, sm_x, ps_x = best_x
                    c4_gap_cols_x = _collect_c4_only_gap_cols(
                        aln_seqs,
                        seg_s,
                        seg_e,
                        bname_x,
                        b_st_x,
                        rs_x,
                        re_x,
                        cds_maps_by_id,
                        qc_by_bname,
                        qc_by_ref_span,
                        b_type="CDS" if is_cds_x else "CDS_OVERLAP",
                        pri_gene=pri_x or f_x.gene_name,
                        qc_by_aln_span=qc_by_aln_span,
                    )
                    p_x, s_x, int_ok_x = _safe_boundary_trim_from_source(
                        f_x,
                        fm_x,
                        sm_x,
                        ps_x,
                        t_len_x,
                        seg_s,
                        seg_e,
                        c4_gap_cols=c4_gap_cols_x,
                        circular=eff_circular,
                    )
                    if not int_ok_x:
                        return False, 0, False
                    p_x, s_x = _refine_edge_trims_from_cohort(
                        p_x,
                        s_x,
                        f_x,
                        sm_x,
                        seg_s,
                        seg_e,
                        bname_x,
                        b_st_x,
                        rs_x,
                        re_x,
                        "CDS" if is_cds_x else "CDS_OVERLAP",
                        pri_x or f_x.gene_name,
                        aln_seqs,
                        cds_maps_by_id,
                        qc_by_bname,
                        qc_by_ref_span,
                        seq_len_by_id,
                        aln_len,
                        qc_by_aln_span=qc_by_aln_span,
                        circular=eff_circular,
                    )
                    w_x = (seg_e - seg_s) - p_x - s_x
                    mod3_ok = w_x > 0 and (w_x % 3 == 0)
                    clean_edges = (1 if p_x == 0 else 0) + (1 if s_x == 0 else 0)
                    aud_x = _audit_coding_block(
                        {
                            "block_name": bname_x,
                            "block_type": "CDS" if is_cds_x else "CDS_OVERLAP",
                            "strand": f_x.strand if not is_cds_x else b_st_x,
                            "ref_start": rs_x,
                            "ref_end": re_x,
                            "aln_start": seg_s,
                            "aln_end": seg_e,
                            "prefix_cols": p_x,
                            "suffix_cols": s_x,
                            "priority_gene": pri_x or f_x.gene_name,
                            "codon_fallback": "",
                            "_ref_seg_cols": set(sm_x.keys()),
                            "_ref_seg_map": dict(sm_x),
                        },
                        aln_seqs=aln_seqs,
                        cds_maps_by_id=cds_maps_by_id,
                        qc_by_bname=qc_by_bname,
                        qc_by_ref_span=qc_by_ref_span,
                        aln_len=aln_len,
                        manifest_ref_id=manifest_ref_id,
                        get_ungapped_r2a=_get_ungapped_r2a,
                        qc_by_aln_span=qc_by_aln_span,
                        seq_len_by_id=seq_len_by_id,
                        circular=eff_circular,
                    )
                    if aud_x is not None:
                        mod3_ok = bool(aud_x["coding_width_ok"])
                    audit_ok = bool(
                        aud_x is not None
                        and aud_x["coding_width_ok"]
                        and aud_x["consistency_pct"] >= min_codon_consistency
                    )
                    return mod3_ok, clean_edges, audit_ok

                def _score_slice(
                    r_i: int,
                    a: int,
                    b: int,
                    row_is_ov: List[bool] = row_is_ov,
                    row_pri: List[str] = row_pri,
                    row_genes: List[Set[str]] = row_genes,
                    later_ov_only_genes_after: List[Set[str]] = later_ov_only_genes_after,
                    sub_is_mf: List[bool] = sub_is_mf,
                    sub_genes: List[Set[str]] = sub_genes,
                    sub_pri_k: List[str] = sub_pri_k,
                    n_row: int = n_row,
                    cds_claimed_genes: Set[str] = cds_claimed_genes,
                    raw_subs: List[Tuple[int, int]] = raw_subs,
                    _slice_trim_fitness=_slice_trim_fitness,
                ) -> int:
                    if a == b:
                        return -500 if row_is_ov[r_i] else 0
                    is_ov = row_is_ov[r_i]
                    pri_i = row_pri[r_i]
                    rg_i = row_genes[r_i]
                    later_excl = later_ov_only_genes_after[r_i]
                    sc = 400
                    for k_sub in range(a, b):
                        mf_k = sub_is_mf[k_sub]
                        gk = sub_genes[k_sub]
                        pk = sub_pri_k[k_sub]
                        if not is_ov:
                            if mf_k:
                                sc -= 2000
                            else:
                                sc += 1000
                                if rg_i & gk:
                                    sc += 500
                                elif later_excl & gk:
                                    sc -= 300
                        else:
                            if mf_k:
                                sc += 1000
                                if pri_i:
                                    if pk == pri_i:
                                        sc += 600
                                    elif (gk & rg_i) and not any(
                                        row_is_ov[r_j] and row_pri[r_j] == pk
                                        for r_j in range(n_row)
                                        if r_j != r_i
                                    ):
                                        sc += 250
                                    elif pri_i in gk:
                                        sc -= 500
                                    else:
                                        sc -= 800
                                if rg_i:
                                    if gk & rg_i:
                                        sc += 200
                                    if any(g_k not in rg_i for g_k in gk) and any(
                                        row_genes[r_p] and (gk & row_genes[r_p]) == (gk - rg_i)
                                        for r_p in range(n_row)
                                        if r_p != r_i
                                    ):
                                        sc -= 100
                                    if later_excl and (gk & later_excl) and not (gk & rg_i):
                                        sc -= 150
                            else:
                                if (a < k_sub < b - 1) or (
                                    rg_i and (gk <= rg_i) and not (gk & cds_claimed_genes)
                                ):
                                    sc += 250
                                else:
                                    sc -= 2000
                    if sc > 0:
                        seg_s = raw_subs[a][0]
                        seg_e = raw_subs[b - 1][1]
                        mod3_ok, clean_edges, audit_ok = _slice_trim_fitness(r_i, seg_s, seg_e)
                        if mod3_ok:
                            sc += 200
                        if audit_ok:
                            sc += 500
                        sc += 40 * clean_edges
                    return sc

                neg_inf = -10**12
                dp: List[List[int]] = [[neg_inf] * (n_sub + 1) for _ in range(n_row + 1)]
                back: List[List[int]] = [[0] * (n_sub + 1) for _ in range(n_row + 1)]
                dp[0][0] = 0
                for r_i in range(n_row):
                    for a in range(n_sub + 1):
                        if dp[r_i][a] <= neg_inf // 2:
                            continue
                        for b in range(a, n_sub + 1):
                            cand_sc = dp[r_i][a] + _score_slice(r_i, a, b)
                            if cand_sc > dp[r_i + 1][b]:
                                dp[r_i + 1][b] = cand_sc
                                back[r_i + 1][b] = a

                assigned_slices: List[Tuple[int, int]] = [(0, 0)] * n_row
                cur_b = n_sub
                for r_i in range(n_row - 1, -1, -1):
                    prev_a = back[r_i + 1][cur_b]
                    assigned_slices[r_i] = (prev_a, cur_b)
                    cur_b = prev_a

                max_assigned_end = run_w0
                for r_i, item in enumerate(run):
                    a_s, b_s = assigned_slices[r_i]
                    if b_s <= a_s:
                        resolved_bed_items.append((item, max_assigned_end, max_assigned_end))
                    else:
                        seg_s = raw_subs[a_s][0]
                        seg_e = raw_subs[b_s - 1][1]
                        resolved_bed_items.append((item, seg_s, seg_e))
                        max_assigned_end = max(max_assigned_end, seg_e)

                max_ce_run = max(ce_g for _, _, ce_g, _, _ in gene_spans)
                cur_left = max(cur_left, max_ce_run, max_assigned_end)
                if r_idx_run in run_gap_end:
                    cur_left = max(cur_left, run_gap_end[r_idx_run])
                prev_aln_end = max(prev_aln_end, cur_left)

        for (
            (bed_rid, r_s, r_e, bname, b_strand, bed_btype, bed_pri_gene, bed_fallback, is_coding_row),
            c0,
            c1,
        ) in resolved_bed_items:
            ref_r2a = _get_ungapped_r2a(bed_rid)

            if not is_coding_row or bed_fallback:
                continue
            if c1 <= c0:
                continue

            is_cds_entry = (bed_btype == "CDS") or (not bed_btype and bname.startswith("CDS_"))
            bed_targets = (
                ([bed_pri_gene] if bed_pri_gene else []) + list(eff_priority_genes)
                if not is_cds_entry
                else ([bed_pri_gene] if bed_pri_gene else [])
            )
            trim_rid, ref_cds_list = _select_intact_cds_source_for_span(
                bed_rid,
                c0,
                c1,
                bname,
                b_strand,
                r_s,
                r_e,
                aln_seqs,
                cds_maps_by_id,
                qc_by_bname,
                qc_by_ref_span,
                target_genes=bed_targets,
                b_type="CDS" if is_cds_entry else "CDS_OVERLAP",
                pri_gene=bed_pri_gene or (eff_priority_genes[0] if len(eff_priority_genes) == 1 else ""),
                seq_len_by_id=seq_len_by_id,
                qc_by_aln_span=qc_by_aln_span,
                circular=eff_circular,
            )
            if not ref_cds_list and default_ref_cand:
                trim_rid = default_ref_cand.id
                ref_cds_list = cds_maps_by_id.get(trim_rid, [])
            ref_aln_str = aln_seqs.get(trim_rid, "")
            trim_seq_len = seq_len_by_id.get(trim_rid, aln_len)

            if is_cds_entry:
                pref, suff = 0, 0
                f0_intact = True
                pri_gene = bed_pri_gene
                ref_seg_cols: Optional[Set[int]] = None
                ref_seg_map: Optional[Dict[int, int]] = None
                if ref_cds_list:
                    pool_ref = [it for it in ref_cds_list if it[0].strand == b_strand] or ref_cds_list
                    best_cand = None
                    best_score = (-1, -1, -1)
                    for feat, full_m, per_seg in pool_ref:
                        seg_map = _select_matching_seg_map(per_seg, full_m, c0, c1)
                        ov_cnt = sum(1 for ci in seg_map if c0 <= ci < c1)
                        if ov_cnt > 0:
                            intact_f = (
                                1
                                if _feature_per_seg_is_intact(
                                    feat, per_seg, trim_seq_len, circular=eff_circular
                                )
                                else 0
                            )
                            g_match = 1 if (feat.gene_name and _bname_has_gene_token(bname, feat.gene_name)) else 0
                            sc = (intact_f, ov_cnt, g_match)
                            if sc > best_score:
                                best_score = sc
                                best_cand = (feat, full_m, seg_map, per_seg)
                    if best_cand is not None:
                        f0, fm0, sm0, ps0 = best_cand
                        c4_gap_cols_c = _collect_c4_only_gap_cols(
                            aln_seqs,
                            c0,
                            c1,
                            bname,
                            b_strand,
                            r_s,
                            r_e,
                            cds_maps_by_id,
                            qc_by_bname,
                            qc_by_ref_span,
                            b_type="CDS",
                            pri_gene=pri_gene or f0.gene_name,
                            qc_by_aln_span=qc_by_aln_span,
                        )
                        pref, suff, f0_intact = _safe_boundary_trim_from_source(
                            f0,
                            fm0,
                            sm0,
                            ps0,
                            trim_seq_len,
                            c0,
                            c1,
                            c4_gap_cols=c4_gap_cols_c,
                            circular=eff_circular,
                        )
                        if f0_intact:
                            pref, suff = _refine_edge_trims_from_cohort(
                                pref,
                                suff,
                                f0,
                                sm0,
                                c0,
                                c1,
                                bname,
                                b_strand,
                                r_s,
                                r_e,
                                "CDS",
                                pri_gene or f0.gene_name,
                                aln_seqs,
                                cds_maps_by_id,
                                qc_by_bname,
                                qc_by_ref_span,
                                seq_len_by_id,
                                aln_len,
                                qc_by_aln_span=qc_by_aln_span,
                                circular=eff_circular,
                            )
                        if not pri_gene:
                            pri_gene = f0.gene_name
                        ref_seg_cols = set(sm0.keys())
                        ref_seg_map = dict(sm0)
                cds_blk: Dict[str, Any] = {
                    "block_name": bname,
                    "block_type": "CDS",
                    "strand": b_strand,
                    "ref_start": r_s,
                    "ref_end": r_e,
                    "aln_start": c0,
                    "aln_end": c1,
                    "prefix_cols": pref,
                    "suffix_cols": suff,
                    "priority_gene": pri_gene,
                    "codon_fallback": "",
                }
                if not f0_intact and trim_rid:
                    cds_blk["_frameshifted_trim_source"] = trim_rid
                if ref_seg_cols:
                    cds_blk["_ref_seg_cols"] = ref_seg_cols
                if ref_seg_map:
                    cds_blk["_ref_seg_map"] = ref_seg_map
                coding_blocks.append(cds_blk)
            else:
                # OVERLAP_* or explicit BED6+3 CDS_OVERLAP entry
                ref_bases = sum(1 for ch in ref_aln_str[c0:c1] if ch != "-") if ref_aln_str else 0
                min_ov = max(1, int(0.5 * ref_bases)) if ref_bases > 0 else 1
                cov_cands: List[Tuple[FeatureSpan, Dict[int, int], Dict[int, int]]] = []
                seg_by_feat_id: Dict[int, List[Tuple[int, int, Dict[int, int]]]] = {}
                for feat, full_m, per_seg in ref_cds_list:
                    seg_map = _select_matching_seg_map(per_seg, full_m, c0, c1)
                    ov_cnt = sum(1 for ci in seg_map if c0 <= ci < c1)
                    if ov_cnt >= min_ov:
                        cov_cands.append((feat, full_m, seg_map))
                        seg_by_feat_id[id(feat)] = per_seg

                if bed_btype == "CDS_OVERLAP":
                    if not cov_cands:
                        coding_blocks.append(
                            {
                                "block_name": bname,
                                "block_type": "CDS_OVERLAP",
                                "strand": b_strand,
                                "ref_start": r_s,
                                "ref_end": r_e,
                                "aln_start": c0,
                                "aln_end": c1,
                                "prefix_cols": 0,
                                "suffix_cols": 0,
                                "priority_gene": bed_pri_gene,
                                "codon_fallback": "",
                            }
                        )
                        continue
                    chosen_cand: Optional[Tuple[FeatureSpan, Dict[int, int], Dict[int, int]]] = None
                    targets = ([bed_pri_gene] if bed_pri_gene else []) + list(eff_priority_genes)
                    for tgt in targets:
                        for feat, full_m, sm in cov_cands:
                            if _feature_matches_name(feat, tgt) or feat.gene_name.lower() == tgt.lower():
                                chosen_cand = (feat, full_m, sm)
                                break
                        if chosen_cand is not None:
                            break
                    if chosen_cand is None:
                        same_strand_cands = [
                            it for it in cov_cands if it[0].strand == b_strand
                        ] or cov_cands
                        chosen_cand = max(
                            same_strand_cands,
                            key=lambda it: (
                                1
                                if _feature_per_seg_is_intact(
                                    it[0],
                                    seg_by_feat_id.get(id(it[0]), []),
                                    trim_seq_len,
                                    circular=eff_circular,
                                )
                                else 0,
                                sum(1 for ci in it[2] if c0 <= ci < c1),
                                it[0].length,
                                -it[0].start,
                            ),
                        )
                    f0, fm0, sm0 = chosen_cand
                    ps0 = seg_by_feat_id.get(id(f0), [])
                    c4_gap_cols_ov = _collect_c4_only_gap_cols(
                        aln_seqs,
                        c0,
                        c1,
                        bname,
                        f0.strand,
                        r_s,
                        r_e,
                        cds_maps_by_id,
                        qc_by_bname,
                        qc_by_ref_span,
                        b_type="CDS_OVERLAP",
                        pri_gene=bed_pri_gene or f0.gene_name,
                        qc_by_aln_span=qc_by_aln_span,
                    )
                    pref, suff, f0_intact = _safe_boundary_trim_from_source(
                        f0,
                        fm0,
                        sm0,
                        ps0,
                        trim_seq_len,
                        c0,
                        c1,
                        c4_gap_cols=c4_gap_cols_ov,
                        circular=eff_circular,
                    )
                    if f0_intact:
                        pref, suff = _refine_edge_trims_from_cohort(
                            pref,
                            suff,
                            f0,
                            sm0,
                            c0,
                            c1,
                            bname,
                            f0.strand,
                            r_s,
                            r_e,
                            "CDS_OVERLAP",
                            bed_pri_gene or f0.gene_name,
                            aln_seqs,
                            cds_maps_by_id,
                            qc_by_bname,
                            qc_by_ref_span,
                            seq_len_by_id,
                            aln_len,
                            qc_by_aln_span=qc_by_aln_span,
                            circular=eff_circular,
                        )
                    ov_out_blk: Dict[str, Any] = {
                        "block_name": bname,
                        "block_type": "CDS_OVERLAP",
                        "strand": f0.strand,
                        "ref_start": r_s,
                        "ref_end": r_e,
                        "aln_start": c0,
                        "aln_end": c1,
                        "prefix_cols": pref,
                        "suffix_cols": suff,
                        "priority_gene": bed_pri_gene or f0.gene_name,
                        "codon_fallback": "",
                        "_ref_seg_cols": set(sm0.keys()),
                        "_ref_seg_map": dict(sm0),
                    }
                    if not f0_intact and trim_rid:
                        ov_out_blk["_frameshifted_trim_source"] = trim_rid
                    coding_blocks.append(ov_out_blk)
                    continue

                if not cov_cands:
                    continue
                frames_bed: Set[Tuple[int, int]] = set()
                for feat, _fm, sm in cov_cands:
                    cols_in = sorted(ci for ci in sm if c0 <= ci < c1)
                    anchor_ci = (cols_in[-1] if feat.strand == -1 else cols_in[0]) if cols_in else None
                    frames_bed.add((feat.strand, sm[anchor_ci] if anchor_ci is not None else 0))
                if len(cov_cands) == 1 or len(frames_bed) == 1:
                    f0, fm0, sm0 = cov_cands[0]
                    ps0 = seg_by_feat_id.get(id(f0), [])
                    c4_gap_cols_leg = _collect_c4_only_gap_cols(
                        aln_seqs,
                        c0,
                        c1,
                        bname,
                        f0.strand,
                        r_s,
                        r_e,
                        cds_maps_by_id,
                        qc_by_bname,
                        qc_by_ref_span,
                        b_type="CDS_OVERLAP",
                        pri_gene=f0.gene_name,
                        qc_by_aln_span=qc_by_aln_span,
                    )
                    pref, suff, f0_intact = _safe_boundary_trim_from_source(
                        f0,
                        fm0,
                        sm0,
                        ps0,
                        trim_seq_len,
                        c0,
                        c1,
                        c4_gap_cols=c4_gap_cols_leg,
                        circular=eff_circular,
                    )
                    if f0_intact:
                        pref, suff = _refine_edge_trims_from_cohort(
                            pref,
                            suff,
                            f0,
                            sm0,
                            c0,
                            c1,
                            bname,
                            f0.strand,
                            r_s,
                            r_e,
                            "CDS_OVERLAP",
                            f0.gene_name,
                            aln_seqs,
                            cds_maps_by_id,
                            qc_by_bname,
                            qc_by_ref_span,
                            seq_len_by_id,
                            aln_len,
                            qc_by_aln_span=qc_by_aln_span,
                            circular=eff_circular,
                        )
                    ov_leg_blk: Dict[str, Any] = {
                        "block_name": bname,
                        "block_type": "CDS_OVERLAP",
                        "strand": f0.strand,
                        "ref_start": r_s,
                        "ref_end": r_e,
                        "aln_start": c0,
                        "aln_end": c1,
                        "prefix_cols": pref,
                        "suffix_cols": suff,
                        "priority_gene": f0.gene_name,
                        "codon_fallback": "",
                        "_ref_seg_cols": set(sm0.keys()),
                        "_ref_seg_map": dict(sm0),
                    }
                    if not f0_intact and trim_rid:
                        ov_leg_blk["_frameshifted_trim_source"] = trim_rid
                    coding_blocks.append(ov_leg_blk)
                else:
                    ov_blk = _resolve_overlap_candidate(
                        cov_cands,
                        c0=c0,
                        c1=c1,
                        bname=bname,
                        ref_start=r_s,
                        ref_end=r_e,
                        aln_seqs=aln_seqs,
                        cds_maps_by_id=cds_maps_by_id,
                        qc_by_bname=qc_by_bname,
                        qc_by_ref_span=qc_by_ref_span,
                        aln_len=aln_len,
                        overlap_mode=eff_overlap_mode,
                        priority_genes=eff_priority_genes,
                        min_codon_consistency=min_codon_consistency,
                        manifest_ref_id=manifest_ref_id,
                        get_ungapped_r2a=_get_ungapped_r2a,
                        qc_by_aln_span=qc_by_aln_span,
                        seq_len_by_id=seq_len_by_id,
                        circular=eff_circular,
                    )
                    if ov_blk is not None:
                        coding_blocks.append(ov_blk)
    else:
        annotated_recs = [r for r in work_records.values() if r.get_cds_features()]
        if annotated_recs:
            intact_annotated = [
                r
                for r in annotated_recs
                if (
                    (ug := aln_seqs.get(r.id, "").replace("-", ""))
                    and (100.0 * ug.count("N") / len(ug)) < 50.0
                )
            ] or annotated_recs
            if manifest_ref_id and manifest_ref_id in work_records and work_records[manifest_ref_id].get_cds_features():
                ref_cand = work_records[manifest_ref_id]
            else:
                bad_qc_statuses = _EXCLUDE_QC_STATUSES - {"ABSENT"}
                qc_statuses_by_rid: Dict[str, Set[str]] = defaultdict(set)
                for (q_rid, _q_bn), q_st in qc_by_bname.items():
                    qc_statuses_by_rid[q_rid].add(q_st)
                for q_rid, q_spans in qc_by_ref_span.items():
                    for _rs_q, _re_q, q_st in q_spans:
                        qc_statuses_by_rid[q_rid].add(q_st)
                for q_rid, _bn_q, _gn_q, _rs_q, _re_q, _ss_q, _se_q, q_st in qc_rows_meta:
                    if q_st:
                        qc_statuses_by_rid[q_rid].add(q_st)

                def _rec_has_bad_qc(rid_c: str) -> bool:
                    return any(st_c in bad_qc_statuses for st_c in qc_statuses_by_rid.get(rid_c, ()))

                def _rec_all_cds_intact(rid_c: str) -> bool:
                    c_list = cds_maps_by_id.get(rid_c, [])
                    if not c_list:
                        return False
                    s_len_c = seq_len_by_id.get(rid_c, aln_len)
                    return all(
                        _feature_per_seg_is_intact(ft_c, ps_c, s_len_c, circular=eff_circular)
                        for ft_c, _fm_c, ps_c in c_list
                    )

                ref_pool = (
                    [r for r in intact_annotated if not _rec_has_bad_qc(r.id) and _rec_all_cds_intact(r.id)]
                    or [r for r in intact_annotated if not _rec_has_bad_qc(r.id)]
                    or [r for r in intact_annotated if _rec_all_cds_intact(r.id)]
                    or intact_annotated
                )
                ref_cand = GenomePartitioner._select_best_reference(ref_pool)
            coding_blocks = _infer_blocks_from_cds(
                ref_cand,
                r2a_by_id.get(ref_cand.id),
                aln_len,
                ref_cds_maps=cds_maps_by_id.get(ref_cand.id, []),
                aln_seqs=aln_seqs,
                cds_maps_by_id=cds_maps_by_id,
                qc_by_bname=qc_by_bname,
                qc_by_ref_span=qc_by_ref_span,
                overlap_mode=eff_overlap_mode,
                priority_genes=eff_priority_genes,
                min_codon_consistency=min_codon_consistency,
                manifest_ref_id=manifest_ref_id,
                get_ungapped_r2a=_get_ungapped_r2a,
                seq_len_by_id=seq_len_by_id,
                qc_by_aln_span=qc_by_aln_span,
                circular=eff_circular,
            )
            if qc_rows_meta and (not manifest_ref_id or ref_cand.id != manifest_ref_id):
                for blk_fb in coding_blocks:
                    bname_fb = str(blk_fb.get("block_name") or "")
                    c0_fb = int(blk_fb["aln_start"])
                    c1_fb = int(blk_fb["aln_end"])
                    span_fb = max(1, c1_fb - c0_fb)
                    btype_fb = str(blk_fb.get("block_type") or "")
                    g_fb = str(blk_fb.get("priority_gene") or "")
                    for rid_q, _bn_q, gene_q, _rs_q, _re_q, ss_q, se_q, st_q in qc_rows_meta:
                        if st_q not in _EXCLUDE_QC_STATUSES or (rid_q, bname_fb) in qc_by_bname:
                            continue
                        if ss_q is None or se_q is None or se_q <= ss_q:
                            continue
                        if btype_fb == "CDS_OVERLAP" and g_fb and gene_q and g_fb.lower() != gene_q.lower():
                            continue
                        r2a_q = _get_ungapped_r2a(rid_q)
                        if r2a_q and 0 <= ss_q < len(r2a_q) - 1 and se_q <= len(r2a_q) - 1:
                            qc_c0 = r2a_q[ss_q]
                            qc_c1 = r2a_q[se_q - 1] + 1
                            ov_q = max(0, min(c1_fb, qc_c1) - max(c0_fb, qc_c0))
                            if ov_q >= 0.5 * span_fb and ov_q >= 0.5 * max(1, qc_c1 - qc_c0):
                                qc_by_bname[(rid_q, bname_fb)] = st_q
            if eff_block_mode == "union":
                # Discover union accessory CDS blocks absent from ref_cand across all annotated records
                union_extra: List[Dict[str, Any]] = []
                ref_cds_spans: List[Tuple[int, int, int]] = [
                    (s_r, e_r, feat_r.strand)
                    for feat_r, _fm_r, per_seg_r in cds_maps_by_id.get(ref_cand.id, [])
                    for s_r, e_r, _sm_r in per_seg_r
                    if e_r > s_r
                ]
                ref_r2a_u = _get_ungapped_r2a(ref_cand.id)

                def _subtract_spans(
                    sc_in: int, ec_in: int, spans: Sequence[Tuple[int, int, int]]
                ) -> List[Tuple[int, int]]:
                    segs: List[Tuple[int, int]] = [(sc_in, ec_in)] if ec_in > sc_in else []
                    for sb, eb, _st in spans:
                        if not segs or eb <= sb:
                            continue
                        next_segs: List[Tuple[int, int]] = []
                        for s0, e0 in segs:
                            if eb <= s0 or sb >= e0:
                                next_segs.append((s0, e0))
                            else:
                                if s0 < sb:
                                    next_segs.append((s0, sb))
                                if eb < e0:
                                    next_segs.append((eb, e0))
                        segs = next_segs
                    return segs

                seen_spans: List[Tuple[int, int, int]] = [
                    (b["aln_start"], b["aln_end"], b["strand"]) for b in coding_blocks
                ]

                def _match_qc_meta(
                    sc_in: int, ec_in: int, feat_in: FeatureSpan, g_in: str
                ) -> Tuple[Optional[str], Optional[int], Optional[int]]:
                    if not qc_rows_meta or ec_in <= sc_in:
                        return None, None, None
                    best_sc_q: Tuple[int, int, int, int] = (-1, -1, -1, -1)
                    best_res_q: Tuple[Optional[str], Optional[int], Optional[int]] = (None, None, None)
                    span_l = ec_in - sc_in
                    for rid_q, bname_q, gene_q, rs_q, re_q, ss_q, se_q, _st_q in qc_rows_meta:
                        gene_hit = 1 if (
                            (gene_q and (gene_q.lower() == g_in.lower() or _feature_matches_name(feat_in, gene_q)))
                            or _bname_has_gene_token(bname_q, g_in)
                        ) else 0
                        coord_tier = 0
                        ov_q = 0
                        if ss_q is not None and se_q is not None and se_q > ss_q:
                            r2a_q = _get_ungapped_r2a(rid_q)
                            if r2a_q and 0 <= ss_q < len(r2a_q) - 1 and se_q <= len(r2a_q) - 1:
                                qc_c0 = r2a_q[ss_q]
                                qc_c1 = r2a_q[se_q - 1] + 1
                                ov_q = max(0, min(ec_in, qc_c1) - max(sc_in, qc_c0))
                                if ov_q >= 0.5 * span_l and ov_q >= 0.5 * max(1, qc_c1 - qc_c0):
                                    coord_tier = 3
                        if coord_tier == 0 and rs_q is not None and re_q is not None:
                            if rs_q == re_q:
                                if ref_r2a_u:
                                    left_ok = (rs_q == 0) or (
                                        0 < rs_q <= len(ref_r2a_u) and ref_r2a_u[rs_q - 1] < ec_in
                                    )
                                    right_ok = (rs_q >= len(ref_r2a_u) - 1) or (
                                        0 <= rs_q < len(ref_r2a_u) and ref_r2a_u[rs_q] >= sc_in
                                    )
                                    if left_ok and right_ok and gene_hit:
                                        coord_tier = 2
                                elif gene_hit:
                                    coord_tier = 1
                            elif re_q > rs_q and ref_r2a_u and re_q <= len(ref_r2a_u) - 1:
                                rc0 = ref_r2a_u[max(0, rs_q)]
                                rc1 = ref_r2a_u[max(0, re_q - 1)] + 1
                                ov_r = max(0, min(ec_in, rc1) - max(sc_in, rc0))
                                if ov_r >= 0.5 * span_l and gene_hit:
                                    coord_tier = 2
                                    ov_q = ov_r
                        if coord_tier > 0:
                            sc_q = (coord_tier, gene_hit, ov_q, 1 if rs_q is not None else 0)
                            if sc_q > best_sc_q:
                                best_sc_q = sc_q
                                best_res_q = (bname_q, rs_q, re_q)
                    return best_res_q

                union_cands: List[
                    Tuple[
                        Tuple[int, int, int, int],
                        str,
                        int,
                        FeatureSpan,
                        Dict[int, int],
                        Dict[int, int],
                        List[Tuple[int, int, Dict[int, int]]],
                        int,
                        int,
                        Optional[str],
                        Optional[int],
                        Optional[int],
                    ]
                ] = []
                for rid_u, cds_list_u in cds_maps_by_id.items():
                    if rid_u == ref_cand.id or not aln_seqs.get(rid_u):
                        continue
                    rid_u_len = seq_len_by_id.get(rid_u, aln_len)
                    for feat_u, fm_u, per_seg_u in cds_list_u:
                        u_intact = (
                            1
                            if _feature_per_seg_is_intact(
                                feat_u, per_seg_u, rid_u_len, circular=eff_circular
                            )
                            else 0
                        )
                        for s_c, e_c, sm_u in per_seg_u:
                            if e_c <= s_c:
                                continue
                            cov_ref_cds = sum(
                                max(0, min(e_c, eb) - max(s_c, sb))
                                for sb, eb, _st in ref_cds_spans
                            )
                            is_case4a_diff_frame = False
                            if cov_ref_cds >= 0.5 * (e_c - s_c):
                                same_frame_ref_ov = False
                                for feat_r, _fm_r, per_seg_r in cds_maps_by_id.get(ref_cand.id, []):
                                    if feat_u.strand != feat_r.strand:
                                        continue
                                    for sr_r, er_r, sm_r in per_seg_r:
                                        if not any(
                                            sm_u[ci] == sm_r[ci]
                                            for ci in sm_u
                                            if ci in sm_r and s_c <= ci < e_c
                                        ):
                                            continue
                                        eff_sm_r = sm_r
                                        for blk_match in coding_blocks:
                                            bm_s = int(blk_match["aln_start"])
                                            bm_e = int(blk_match["aln_end"])
                                            if (
                                                blk_match.get("block_type") == "CDS"
                                                and blk_match.get("strand") == feat_r.strand
                                                and min(er_r, bm_e) > max(sr_r, bm_s)
                                            ):
                                                c4_u = _collect_blk_source_c4_cols(
                                                    blk_match,
                                                    sm_r,
                                                    bm_s,
                                                    bm_e,
                                                    aln_seqs,
                                                    cds_maps_by_id,
                                                    seq_len_by_id,
                                                    aln_len,
                                                    eff_circular,
                                                    ref_cand.id,
                                                    qc_by_bname,
                                                    qc_by_ref_span,
                                                    qc_by_aln_span=qc_by_aln_span,
                                                    genetic_code=genetic_code,
                                                    feat_ov=feat_u,
                                                    priority_genes=eff_priority_genes,
                                                    overlap_mode=eff_overlap_mode,
                                                )
                                                if c4_u:
                                                    eff_sm_r = _unshifted_blk_sm(
                                                        sm_r, c4_u, feat_r.strand
                                                    )
                                                break
                                        if any(
                                            sm_u[ci] == eff_sm_r[ci]
                                            for ci in sm_u
                                            if ci in eff_sm_r and s_c <= ci < e_c
                                        ):
                                            same_frame_ref_ov = True
                                            break
                                    if same_frame_ref_ov:
                                        break
                                if same_frame_ref_ov:
                                    continue
                                is_case4a_diff_frame = True
                            cov_existing = sum(
                                max(0, min(e_c, eb) - max(s_c, sb))
                                for sb, eb, _st in seen_spans
                            )
                            if cov_existing >= 0.5 * (e_c - s_c) and not is_case4a_diff_frame:
                                continue
                            sub_segs_u = _subtract_spans(s_c, e_c, seen_spans)
                            split_segs_u: List[Tuple[int, int]] = []
                            for seg_s_u, seg_e_u in sub_segs_u:
                                split_segs_u.extend(_subtract_spans(seg_s_u, seg_e_u, ref_cds_spans))
                            for cs_u, ce_u in split_segs_u:
                                if ce_u <= cs_u or (is_case4a_diff_frame and (ce_u - cs_u) < 3):
                                    continue
                                g_u = feat_u.gene_name or f"CDS_{cs_u}"
                                matched_bn, rs_m, re_m = _match_qc_meta(cs_u, ce_u, feat_u, g_u)
                                bname_cand = matched_bn or f"CDS_{g_u}_{cs_u}_{ce_u}"
                                is_clean_u = 1
                                if (
                                    _check_record_exclusion_for_block(
                                        rid_u,
                                        aln_seqs[rid_u],
                                        cs_u,
                                        ce_u,
                                        bname_cand,
                                        feat_u.strand,
                                        rs_m,
                                        re_m,
                                        cds_list_u,
                                        qc_by_bname,
                                        qc_by_ref_span,
                                        b_type="CDS",
                                        pri_gene=g_u,
                                        qc_by_aln_span=qc_by_aln_span,
                                    )
                                    is not None
                                ):
                                    is_clean_u = 0
                                union_cands.append(
                                    (
                                        (is_clean_u, u_intact, ce_u - cs_u, -cs_u),
                                        rid_u,
                                        rid_u_len,
                                        feat_u,
                                        fm_u,
                                        sm_u,
                                        per_seg_u,
                                        cs_u,
                                        ce_u,
                                        matched_bn,
                                        rs_m,
                                        re_m,
                                    )
                                )

                union_cands.sort(key=lambda item: item[0], reverse=True)
                for (
                    _cand_sc,
                    rid_u,
                    rid_u_len,
                    feat_u,
                    fm_u,
                    sm_u,
                    per_seg_u,
                    s_c_orig,
                    e_c_orig,
                    matched_bn,
                    rs_m,
                    re_m,
                ) in union_cands:
                    cov_existing = sum(
                        max(0, min(e_c_orig, eb) - max(s_c_orig, sb))
                        for sb, eb, _st in seen_spans
                    )
                    if cov_existing >= 0.5 * (e_c_orig - s_c_orig):
                        continue
                    for s_c, e_c in _subtract_spans(s_c_orig, e_c_orig, seen_spans):
                        if e_c <= s_c:
                            continue
                        g_u = feat_u.gene_name or f"CDS_{s_c}"
                        bname_u = matched_bn or f"CDS_{g_u}_{s_c}_{e_c}"
                        trim_rid_u, trim_cds_u = _select_intact_cds_source_for_span(
                            rid_u,
                            s_c,
                            e_c,
                            bname_u,
                            feat_u.strand,
                            rs_m,
                            re_m,
                            aln_seqs,
                            cds_maps_by_id,
                            qc_by_bname,
                            qc_by_ref_span,
                            target_genes=[g_u] if feat_u.gene_name else (),
                            b_type="CDS",
                            pri_gene=g_u if feat_u.gene_name else "",
                            seq_len_by_id=seq_len_by_id,
                            qc_by_aln_span=qc_by_aln_span,
                            circular=eff_circular,
                        )
                        f_t, fm_t, sm_t, ps_t = feat_u, fm_u, sm_u, per_seg_u
                        trim_seq_len_u = rid_u_len
                        if trim_rid_u != rid_u and trim_cds_u:
                            pool_t = [it for it in trim_cds_u if it[0].strand == feat_u.strand] or trim_cds_u
                            best_t = None
                            best_sc_t = (-1, -1, -1)
                            trim_len_cand = seq_len_by_id.get(trim_rid_u, aln_len)
                            for ft, fmt, per_segt in pool_t:
                                smt = _select_matching_seg_map(per_segt, fmt, s_c, e_c)
                                ov_t = sum(1 for ci in smt if s_c <= ci < e_c)
                                if ov_t > 0:
                                    intact_t = (
                                        1
                                        if _feature_per_seg_is_intact(
                                            ft, per_segt, trim_len_cand, circular=eff_circular
                                        )
                                        else 0
                                    )
                                    gm = 1 if (
                                        feat_u.gene_name
                                        and (_feature_matches_name(ft, g_u) or ft.gene_name.lower() == g_u.lower())
                                    ) else 0
                                    if (intact_t, gm, ov_t) > best_sc_t:
                                        best_sc_t = (intact_t, gm, ov_t)
                                        best_t = (ft, fmt, smt, per_segt)
                            if best_t is not None:
                                f_t, fm_t, sm_t, ps_t = best_t
                                trim_seq_len_u = trim_len_cand
                        c4_gap_cols_u = _collect_c4_only_gap_cols(
                            aln_seqs,
                            s_c,
                            e_c,
                            bname_u,
                            f_t.strand,
                            rs_m,
                            re_m,
                            cds_maps_by_id,
                            qc_by_bname,
                            qc_by_ref_span,
                            b_type="CDS",
                            pri_gene=g_u,
                            qc_by_aln_span=qc_by_aln_span,
                        )
                        pref_u, suff_u, fu_intact = _safe_boundary_trim_from_source(
                            f_t,
                            fm_t,
                            sm_t,
                            ps_t,
                            trim_seq_len_u,
                            s_c,
                            e_c,
                            c4_gap_cols=c4_gap_cols_u,
                            circular=eff_circular,
                        )
                        if fu_intact:
                            pref_u, suff_u = _refine_edge_trims_from_cohort(
                                pref_u,
                                suff_u,
                                f_t,
                                sm_t,
                                s_c,
                                e_c,
                                bname_u,
                                f_t.strand,
                                rs_m,
                                re_m,
                                "CDS",
                                g_u,
                                aln_seqs,
                                cds_maps_by_id,
                                qc_by_bname,
                                qc_by_ref_span,
                                seq_len_by_id,
                                aln_len,
                                qc_by_aln_span=qc_by_aln_span,
                                circular=eff_circular,
                            )
                        u_blk: Dict[str, Any] = {
                            "block_name": bname_u,
                            "block_type": "CDS",
                            "strand": f_t.strand,
                            "aln_start": s_c,
                            "aln_end": e_c,
                            "prefix_cols": pref_u,
                            "suffix_cols": suff_u,
                            "priority_gene": g_u,
                            "codon_fallback": "",
                            "_ref_seg_cols": set(sm_t.keys()),
                            "_ref_seg_map": dict(sm_t),
                            "_source_cds": (f_t, fm_t, ps_t, trim_seq_len_u),
                        }
                        if rs_m is not None and re_m is not None:
                            u_blk["ref_start"] = rs_m
                            u_blk["ref_end"] = re_m
                        if not fu_intact:
                            u_blk["_frameshifted_trim_source"] = trim_rid_u
                        any_non_qc_excl_carrier = any(
                            any(aln_s_chk[ci] != "-" for ci in range(s_c, e_c))
                            and qc_by_bname.get((rid_chk, bname_u)) not in _EXCLUDE_QC_STATUSES
                            and not (
                                rs_m is not None
                                and re_m is not None
                                and re_m > rs_m
                                and any(
                                    q_st in _EXCLUDE_QC_STATUSES
                                    and max(0, min(q_re, re_m) - max(q_rs, rs_m)) >= 0.5 * (re_m - rs_m)
                                    for q_rs, q_re, q_st in qc_by_ref_span.get(rid_chk, ())
                                )
                            )
                            for rid_chk, aln_s_chk in aln_seqs.items()
                        )
                        if not any_non_qc_excl_carrier:
                            seen_spans.append((s_c, e_c, f_t.strand))
                            continue
                        union_extra.append(u_blk)
                        seen_spans.append((s_c, e_c, f_t.strand))
                if union_extra:
                    coding_blocks.extend(union_extra)
                    coding_blocks.sort(key=lambda b: (b["aln_start"], b["aln_end"]))

                # In union + nucleotide overlap mode (and auto+qc when split is QC-proven),
                # intact accessory union CDSs overlapping a ref_cand or union_extra CDS in a
                # different (strand, frame) convert that overlap span to NON_CODING.
                if eff_overlap_mode in ("nucleotide", "auto") and coding_blocks:
                    acc_ov_spans: List[Tuple[int, int, int]] = []
                    for rid_ov, cds_list_ov in cds_maps_by_id.items():
                        if rid_ov == ref_cand.id or not aln_seqs.get(rid_ov):
                            continue
                        rid_ov_len = seq_len_by_id.get(rid_ov, aln_len)
                        for feat_ov, _fm_ov, per_seg_ov in cds_list_ov:
                            if not (
                                _feature_per_seg_is_intact(
                                    feat_ov, per_seg_ov, rid_ov_len, circular=eff_circular
                                )
                                and _feature_mod3_intact_strict(
                                    feat_ov, per_seg_ov, rid_ov_len, circular=eff_circular
                                )
                            ):
                                continue
                            for s_ov, e_ov, sm_ov in per_seg_ov:
                                if e_ov <= s_ov:
                                    continue
                                cov_ref_ov = sum(
                                    max(0, min(e_ov, eb) - max(s_ov, sb))
                                    for sb, eb, _st in ref_cds_spans
                                )
                                has_acc_qc = False
                                if eff_overlap_mode == "auto":
                                    if not qc_rows_meta:
                                        continue
                                    g_ov_n = feat_ov.gene_name
                                    has_acc_qc = any(
                                        (g_q and g_ov_n and g_q.lower() == g_ov_n.lower())
                                        or (g_ov_n and _bname_has_gene_token(bn_q, g_ov_n))
                                        for _rq, bn_q, g_q, _rsq, _req, _ssq, _seq, _stq in qc_rows_meta
                                    )
                                for blk_c in coding_blocks:
                                    if blk_c.get("block_type") != "CDS":
                                        continue
                                    c0_b, c1_b = int(blk_c["aln_start"]), int(blk_c["aln_end"])
                                    ov_s_b = max(s_ov, c0_b)
                                    ov_e_b = min(e_ov, c1_b)
                                    ov_l = ov_e_b - ov_s_b
                                    if ov_l <= 0:
                                        continue
                                    blk_sm = blk_c.get("_ref_seg_map") or {}
                                    blk_c4_cols_b = _collect_blk_source_c4_cols(
                                        blk_c,
                                        blk_sm,
                                        c0_b,
                                        c1_b,
                                        aln_seqs,
                                        cds_maps_by_id,
                                        seq_len_by_id,
                                        aln_len,
                                        eff_circular,
                                        ref_cand.id,
                                        qc_by_bname,
                                        qc_by_ref_span,
                                        qc_by_aln_span=qc_by_aln_span,
                                        genetic_code=genetic_code,
                                        overlap_mode=eff_overlap_mode,
                                    )
                                    eff_blk_sm_b = _unshifted_blk_sm(
                                        blk_sm, blk_c4_cols_b, blk_c["strand"]
                                    )
                                    shared_cols = [
                                        ci for ci in sm_ov if ci in eff_blk_sm_b and c0_b <= ci < c1_b
                                    ]
                                    diff_frame = (feat_ov.strand != blk_c["strand"]) or any(
                                        sm_ov[ci] != eff_blk_sm_b[ci] for ci in shared_cols
                                    )
                                    if diff_frame and feat_ov.strand == blk_c["strand"]:
                                        same_frame_cols = sum(
                                            1 for ci in shared_cols if sm_ov[ci] == eff_blk_sm_b[ci]
                                        )
                                        blk_g = str(blk_c.get("priority_gene") or "")
                                        same_gene = bool(
                                            blk_g
                                            and feat_ov.gene_name
                                            and (
                                                _feature_matches_name(feat_ov, blk_g)
                                                or feat_ov.gene_name.lower() == blk_g.lower()
                                            )
                                        )
                                        if same_gene or (
                                            (
                                                cov_ref_ov >= 0.5 * (e_ov - s_ov)
                                                or ov_l >= 0.5 * (e_ov - s_ov)
                                            )
                                            and shared_cols
                                            and same_frame_cols >= 0.25 * len(shared_cols)
                                        ):
                                            diff_frame = False
                                    if diff_frame:
                                        if feat_ov.strand == blk_c["strand"] and any(
                                            sm_ov[ci] == eff_blk_sm_b[ci] for ci in shared_cols
                                        ):
                                            continue
                                        is_opp_strand = feat_ov.strand != blk_c["strand"]
                                        outside_cols = sum(
                                            1 for ci in sm_ov if ci < c0_b or ci >= c1_b
                                        )
                                        extends_outside = (
                                            (s_ov < c0_b - 2) or (e_ov > c1_b + 2)
                                        ) and (
                                            outside_cols >= 9
                                            or outside_cols >= 0.15 * max(1, len(sm_ov))
                                        )
                                        cols_ov_b = {
                                            ci: p
                                            for ci, p in sm_ov.items()
                                            if ov_s_b <= ci < ov_e_b
                                        }
                                        extra_fs_cols_b = _collect_non_c4_frameshift_cols(
                                            blk_c,
                                            eff_blk_sm_b,
                                            c0_b,
                                            c1_b,
                                            blk_c4_cols_b,
                                            aln_seqs,
                                            cds_maps_by_id,
                                            seq_len_by_id,
                                            aln_len,
                                            eff_circular,
                                            qc_by_bname,
                                            qc_by_ref_span,
                                            qc_by_aln_span=qc_by_aln_span,
                                            genetic_code=genetic_code,
                                        )
                                        coexisting_runs = _has_coexisting_dual_coding(
                                            cds_maps_by_id,
                                            aln_seqs,
                                            ref_cand.id,
                                            blk_c["strand"],
                                            eff_blk_sm_b,
                                            ov_s_b,
                                            ov_e_b,
                                            seq_len_by_id,
                                            aln_len,
                                            eff_circular,
                                            feat_ov_strand=feat_ov.strand,
                                            cols_ov=cols_ov_b,
                                            rid_ov=rid_ov,
                                            c0_b=c0_b,
                                            c1_b=c1_b,
                                            extra_fs_cols=extra_fs_cols_b,
                                            blk_c=blk_c,
                                            qc_by_bname=qc_by_bname,
                                            qc_by_ref_span=qc_by_ref_span,
                                            qc_by_aln_span=qc_by_aln_span,
                                            genetic_code=genetic_code,
                                            c4_cols=blk_c4_cols_b,
                                        )
                                        has_blk_qc = False
                                        has_qc_split = False
                                        if qc_rows_meta:
                                            bn_b = str(blk_c.get("block_name") or "")
                                            g_b = str(blk_c.get("priority_gene") or "")
                                            for (
                                                rid_q,
                                                bn_q,
                                                g_q,
                                                _rsq,
                                                _req,
                                                ss_q,
                                                se_q,
                                                st_q,
                                            ) in qc_rows_meta:
                                                if st_q in ("ABSENT", "NON_CODING"):
                                                    continue
                                                r2a_q = (
                                                    _get_ungapped_r2a(rid_q)
                                                    if (
                                                        ss_q is not None
                                                        and se_q is not None
                                                        and se_q > ss_q
                                                    )
                                                    else None
                                                )
                                                if (
                                                    r2a_q
                                                    and 0 <= ss_q < len(r2a_q) - 1
                                                    and se_q <= len(r2a_q) - 1
                                                ):
                                                    qc_c0 = r2a_q[ss_q]
                                                    qc_c1 = r2a_q[se_q - 1] + 1
                                                    ov_q_ov = max(
                                                        0,
                                                        min(ov_e_b, qc_c1) - max(ov_s_b, qc_c0),
                                                    )
                                                    if ov_q_ov >= 0.5 * max(1, ov_e_b - ov_s_b):
                                                        if (
                                                            eff_overlap_mode == "auto"
                                                            and bn_q.startswith("OVERLAP_")
                                                        ) or (
                                                            not bn_q.startswith("OVERLAP_")
                                                            and (
                                                                rid_q == ref_cand.id
                                                                or bn_q == bn_b
                                                                or (
                                                                    g_b
                                                                    and g_q
                                                                    and g_q.lower() == g_b.lower()
                                                                )
                                                                or cov_ref_ov < 0.5 * (e_ov - s_ov)
                                                            )
                                                        ):
                                                            has_blk_qc = True
                                                            break
                                                elif bn_q == bn_b or (
                                                    g_b and g_q and g_q.lower() == g_b.lower()
                                                ):
                                                    has_blk_qc = True
                                                    break
                                            if not has_blk_qc and (ov_s_b > c0_b or ov_e_b < c1_b):
                                                need_left = (ov_s_b - c0_b) >= 3
                                                need_right = (c1_b - ov_e_b) >= 3
                                                has_left_qc = not need_left
                                                has_right_qc = not need_right
                                                if need_left or need_right:
                                                    for (
                                                        rid_q,
                                                        bn_q,
                                                        g_q,
                                                        _rsq,
                                                        _req,
                                                        ss_q,
                                                        se_q,
                                                        st_q,
                                                    ) in qc_rows_meta:
                                                        if (
                                                            st_q in ("ABSENT", "NON_CODING")
                                                            or bn_q.startswith("OVERLAP_")
                                                        ):
                                                            continue
                                                        if not (
                                                            rid_q == ref_cand.id
                                                            or bn_q == bn_b
                                                            or (
                                                                g_b
                                                                and g_q
                                                                and g_q.lower() == g_b.lower()
                                                            )
                                                            or (
                                                                g_b
                                                                and _bname_has_gene_token(bn_q, g_b)
                                                            )
                                                        ):
                                                            continue
                                                        if (
                                                            ss_q is None
                                                            or se_q is None
                                                            or se_q <= ss_q
                                                        ):
                                                            continue
                                                        r2a_q = _get_ungapped_r2a(rid_q)
                                                        if not (
                                                            r2a_q
                                                            and 0 <= ss_q < len(r2a_q) - 1
                                                            and se_q <= len(r2a_q) - 1
                                                        ):
                                                            continue
                                                        qc_c0 = r2a_q[ss_q]
                                                        qc_c1 = r2a_q[se_q - 1] + 1
                                                        if need_left and qc_c1 <= ov_s_b + 2:
                                                            ov_l_flank = max(
                                                                0,
                                                                min(ov_s_b, qc_c1)
                                                                - max(c0_b, qc_c0),
                                                            )
                                                            if ov_l_flank >= 0.5 * (ov_s_b - c0_b):
                                                                has_left_qc = True
                                                        if need_right and qc_c0 >= ov_e_b - 2:
                                                            ov_r_flank = max(
                                                                0,
                                                                min(c1_b, qc_c1)
                                                                - max(ov_e_b, qc_c0),
                                                            )
                                                            if ov_r_flank >= 0.5 * (c1_b - ov_e_b):
                                                                has_right_qc = True
                                                        if has_left_qc and has_right_qc:
                                                            has_qc_split = True
                                                            break
                                        if has_blk_qc:
                                            continue
                                        if eff_overlap_mode == "auto" and not (
                                            has_acc_qc or has_qc_split
                                        ):
                                            continue
                                        if not (
                                            is_opp_strand
                                            or coexisting_runs
                                            or extends_outside
                                            or has_qc_split
                                        ):
                                            continue
                                        if coexisting_runs and not (
                                            is_opp_strand
                                            or extends_outside
                                            or has_qc_split
                                        ):
                                            emit_runs = coexisting_runs
                                        else:
                                            carrier_bad_gaps_b = _collect_non_excl_blk_gap_cols(
                                                blk_c,
                                                eff_blk_sm_b,
                                                c0_b,
                                                c1_b,
                                                aln_seqs,
                                                cds_maps_by_id,
                                                qc_by_bname,
                                                qc_by_ref_span,
                                                qc_by_aln_span=qc_by_aln_span,
                                                seq_len_by_id=seq_len_by_id,
                                                aln_len=aln_len,
                                                circular=eff_circular,
                                                genetic_code=genetic_code,
                                                c4_cols=blk_c4_cols_b,
                                            )
                                            bad_cols_b = carrier_bad_gaps_b | extra_fs_cols_b
                                            emit_runs = _split_covered_runs(
                                                cols_ov_b.keys(),
                                                (blk_sm.keys() | extra_fs_cols_b) - blk_c4_cols_b,
                                                gap_thresh=1,
                                            )
                                            if bad_cols_b and emit_runs:
                                                emit_runs = [
                                                    (span_s, span_e)
                                                    for span_s, span_e in emit_runs
                                                    if not any(
                                                        span_s <= ci < span_e for ci in bad_cols_b
                                                    )
                                                ]
                                            if emit_runs:
                                                emit_runs = _drop_flank_masked_runs(
                                                    blk_c,
                                                    eff_blk_sm_b,
                                                    c0_b,
                                                    c1_b,
                                                    emit_runs,
                                                    aln_seqs,
                                                    cds_maps_by_id,
                                                    qc_by_bname,
                                                    qc_by_ref_span,
                                                    qc_by_aln_span=qc_by_aln_span,
                                                    seq_len_by_id=seq_len_by_id,
                                                    aln_len=aln_len,
                                                    circular=eff_circular,
                                                    genetic_code=genetic_code,
                                                    c4_cols=blk_c4_cols_b,
                                                    rid_ov=rid_ov,
                                                )
                                        for span_s, span_e in emit_runs:
                                            acc_ov_spans.append(
                                                (span_s, span_e, feat_ov.strand)
                                            )
                    if acc_ov_spans:
                        clipped_coding: List[Dict[str, Any]] = []
                        ref_len_fb = seq_len_by_id.get(ref_cand.id, aln_len)
                        ref_cds_list_fb = cds_maps_by_id.get(ref_cand.id, [])
                        for blk_c in coding_blocks:
                            c0_b, c1_b = int(blk_c["aln_start"]), int(blk_c["aln_end"])
                            rem_segs = _subtract_spans(c0_b, c1_b, acc_ov_spans)
                            if rem_segs == [(c0_b, c1_b)]:
                                clipped_coding.append(blk_c)
                                continue
                            blk_g_c = str(blk_c.get("priority_gene") or "")
                            src_cds_c = blk_c.get("_source_cds")
                            for rs_seg, re_seg in rem_segs:
                                if re_seg <= rs_seg:
                                    continue
                                new_blk_c = dict(blk_c)
                                new_blk_c["block_name"] = f"CDS_{blk_g_c or rs_seg}_{rs_seg}_{re_seg}"
                                new_blk_c["aln_start"] = rs_seg
                                new_blk_c["aln_end"] = re_seg
                                new_blk_c.pop("ref_start", None)
                                new_blk_c.pop("ref_end", None)
                                sm_c_b = blk_c.get("_ref_seg_map") or {}
                                matched_fc = None
                                src_len_fb = ref_len_fb
                                if src_cds_c is not None:
                                    f_rc, fm_rc, ps_rc, src_len_fb = src_cds_c
                                    if any(
                                        rs_seg <= ci < re_seg
                                        for _s, _e, sm_rc in ps_rc
                                        for ci in sm_rc
                                    ):
                                        matched_fc = (f_rc, fm_rc, ps_rc)
                                if matched_fc is None:
                                    for f_rc, fm_rc, ps_rc in ref_cds_list_fb:
                                        if f_rc.strand == blk_c["strand"] and any(
                                            rs_seg <= ci < re_seg
                                            for _s, _e, sm_rc in ps_rc
                                            for ci in sm_rc
                                        ):
                                            if blk_g_c and _feature_matches_name(f_rc, blk_g_c):
                                                matched_fc = (f_rc, fm_rc, ps_rc)
                                                src_len_fb = ref_len_fb
                                                break
                                            if matched_fc is None:
                                                matched_fc = (f_rc, fm_rc, ps_rc)
                                                src_len_fb = ref_len_fb
                                if matched_fc is not None:
                                    f_rc, fm_rc, ps_rc = matched_fc
                                    sm_use = _select_matching_seg_map(ps_rc, fm_rc, rs_seg, re_seg)
                                    c4_gaps_c = _collect_c4_only_gap_cols(
                                        aln_seqs,
                                        rs_seg,
                                        re_seg,
                                        new_blk_c["block_name"],
                                        blk_c["strand"],
                                        None,
                                        None,
                                        cds_maps_by_id,
                                        qc_by_bname,
                                        qc_by_ref_span,
                                        b_type="CDS",
                                        pri_gene=blk_g_c,
                                        qc_by_aln_span=qc_by_aln_span,
                                    )
                                    pref_c, suff_c, ok_c = _safe_boundary_trim_from_source(
                                        f_rc,
                                        fm_rc,
                                        sm_use,
                                        ps_rc,
                                        src_len_fb,
                                        rs_seg,
                                        re_seg,
                                        c4_gap_cols=c4_gaps_c,
                                        circular=eff_circular,
                                    )
                                    if ok_c:
                                        pref_c, suff_c = _refine_edge_trims_from_cohort(
                                            pref_c,
                                            suff_c,
                                            f_rc,
                                            sm_use,
                                            rs_seg,
                                            re_seg,
                                            new_blk_c["block_name"],
                                            blk_c["strand"],
                                            None,
                                            None,
                                            "CDS",
                                            blk_g_c,
                                            aln_seqs,
                                            cds_maps_by_id,
                                            qc_by_bname,
                                            qc_by_ref_span,
                                            seq_len_by_id,
                                            aln_len,
                                            qc_by_aln_span=qc_by_aln_span,
                                            circular=eff_circular,
                                        )
                                        new_blk_c.pop("_frameshifted_trim_source", None)
                                    sm_clipped_c = {
                                        ci: p for ci, p in sm_use.items() if rs_seg <= ci < re_seg
                                    }
                                    new_blk_c["prefix_cols"] = pref_c
                                    new_blk_c["suffix_cols"] = suff_c
                                    new_blk_c["_ref_seg_cols"] = set(sm_clipped_c.keys())
                                    new_blk_c["_ref_seg_map"] = sm_clipped_c
                                elif sm_c_b:
                                    sm_clipped_c = {
                                        ci: p for ci, p in sm_c_b.items() if rs_seg <= ci < re_seg
                                    }
                                    new_blk_c["prefix_cols"] = 0
                                    new_blk_c["suffix_cols"] = 0
                                    new_blk_c["_ref_seg_cols"] = set(sm_clipped_c.keys())
                                    new_blk_c["_ref_seg_map"] = sm_clipped_c
                                clipped_coding.append(new_blk_c)
                        coding_blocks = clipped_coding

            if eff_block_mode == "union" and coding_blocks and eff_overlap_mode != "nucleotide":
                # Promote ref_cand CDS sub-spans overlapped by intact alternative-frame /
                # opposite-strand accessory ORFs to CDS_OVERLAP (Case 4A) so carriers lacking
                # the core CDS annotation are not false-rejected in fallback or .gbk validation.
                promoted_coding: List[Dict[str, Any]] = []
                ref_len_fb = seq_len_by_id.get(ref_cand.id, aln_len)
                ref_cds_list_fb = cds_maps_by_id.get(ref_cand.id, [])
                for blk_c in coding_blocks:
                    if blk_c.get("block_type") != "CDS":
                        promoted_coding.append(blk_c)
                        continue
                    c0_b, c1_b = int(blk_c["aln_start"]), int(blk_c["aln_end"])
                    blk_sm = blk_c.get("_ref_seg_map") or {}
                    blk_g = str(blk_c.get("priority_gene") or "")
                    ov_hits: List[
                        Tuple[
                            int,
                            int,
                            FeatureSpan,
                            Dict[int, int],
                            List[Tuple[int, int, Dict[int, int]]],
                            int,
                        ]
                    ] = []
                    for rid_ov, cds_list_ov in cds_maps_by_id.items():
                        if rid_ov == ref_cand.id or not aln_seqs.get(rid_ov):
                            continue
                        rid_ov_len = seq_len_by_id.get(rid_ov, aln_len)
                        for feat_ov, fm_ov, per_seg_ov in cds_list_ov:
                            if not (
                                _feature_per_seg_is_intact(
                                    feat_ov, per_seg_ov, rid_ov_len, circular=eff_circular
                                )
                                and _feature_mod3_intact_strict(
                                    feat_ov, per_seg_ov, rid_ov_len, circular=eff_circular
                                )
                            ):
                                continue
                            if blk_g and feat_ov.gene_name and (
                                _feature_matches_name(feat_ov, blk_g)
                                or feat_ov.gene_name.lower() == blk_g.lower()
                            ):
                                continue
                            for s_ov, e_ov, sm_ov in per_seg_ov:
                                ov_s = max(s_ov, c0_b)
                                ov_e = min(e_ov, c1_b)
                                if ov_e - ov_s < 3:
                                    continue
                                blk_c4_cols_p = _collect_blk_source_c4_cols(
                                    blk_c,
                                    blk_sm,
                                    c0_b,
                                    c1_b,
                                    aln_seqs,
                                    cds_maps_by_id,
                                    seq_len_by_id,
                                    aln_len,
                                    eff_circular,
                                    ref_cand.id,
                                    qc_by_bname,
                                    qc_by_ref_span,
                                    qc_by_aln_span=qc_by_aln_span,
                                    genetic_code=genetic_code,
                                    feat_ov=feat_ov,
                                    priority_genes=eff_priority_genes,
                                    overlap_mode=eff_overlap_mode,
                                )
                                eff_blk_sm_p = _unshifted_blk_sm(
                                    blk_sm, blk_c4_cols_p, blk_c["strand"]
                                )
                                shared_cols = [
                                    ci for ci in sm_ov if ov_s <= ci < ov_e and ci in eff_blk_sm_p
                                ]
                                diff_frame = (feat_ov.strand != blk_c["strand"]) or (
                                    bool(shared_cols)
                                    and any(sm_ov[ci] != eff_blk_sm_p[ci] for ci in shared_cols)
                                )
                                if not diff_frame:
                                    continue
                                if feat_ov.strand == blk_c["strand"] and any(
                                    sm_ov[ci] == eff_blk_sm_p[ci] for ci in shared_cols
                                ):
                                    continue
                                is_opp_strand = feat_ov.strand != blk_c["strand"]
                                outside_cols = sum(
                                    1 for ci in sm_ov if ci < c0_b or ci >= c1_b
                                )
                                extends_outside = (
                                    (s_ov < c0_b - 2) or (e_ov > c1_b + 2)
                                ) and (
                                    outside_cols >= 9
                                    or outside_cols >= 0.15 * max(1, len(sm_ov))
                                )
                                cols_ov_p = {
                                    ci: p for ci, p in sm_ov.items() if ov_s <= ci < ov_e
                                }
                                extra_fs_cols_p = _collect_non_c4_frameshift_cols(
                                    blk_c,
                                    eff_blk_sm_p,
                                    c0_b,
                                    c1_b,
                                    blk_c4_cols_p,
                                    aln_seqs,
                                    cds_maps_by_id,
                                    seq_len_by_id,
                                    aln_len,
                                    eff_circular,
                                    qc_by_bname,
                                    qc_by_ref_span,
                                    qc_by_aln_span=qc_by_aln_span,
                                    genetic_code=genetic_code,
                                )
                                coexisting_runs = _has_coexisting_dual_coding(
                                    cds_maps_by_id,
                                    aln_seqs,
                                    ref_cand.id,
                                    blk_c["strand"],
                                    eff_blk_sm_p,
                                    ov_s,
                                    ov_e,
                                    seq_len_by_id,
                                    aln_len,
                                    eff_circular,
                                    feat_ov_strand=feat_ov.strand,
                                    cols_ov=cols_ov_p,
                                    rid_ov=rid_ov,
                                    c0_b=c0_b,
                                    c1_b=c1_b,
                                    extra_fs_cols=extra_fs_cols_p,
                                    blk_c=blk_c,
                                    qc_by_bname=qc_by_bname,
                                    qc_by_ref_span=qc_by_ref_span,
                                    qc_by_aln_span=qc_by_aln_span,
                                    genetic_code=genetic_code,
                                    c4_cols=blk_c4_cols_p,
                                )
                                has_qc_ov = False
                                if qc_rows_meta:
                                    ov_g_name = feat_ov.gene_name
                                    for rid_q, bn_q, g_q, rs_q, re_q, ss_q, se_q, _stq in qc_rows_meta:
                                        if not bn_q.startswith("OVERLAP_"):
                                            continue
                                        ov_g_hit = bool(
                                            ov_g_name
                                            and (
                                                (g_q and g_q.lower() == ov_g_name.lower())
                                                or _bname_has_gene_token(bn_q, ov_g_name)
                                            )
                                        )
                                        blk_g_hit = bool(
                                            blk_g
                                            and (
                                                (g_q and g_q.lower() == blk_g.lower())
                                                or _bname_has_gene_token(bn_q, blk_g)
                                            )
                                        )
                                        coord_checked = False
                                        coord_ok = False
                                        if ss_q is not None and se_q is not None and se_q > ss_q:
                                            r2a_q = _get_ungapped_r2a(rid_q)
                                            if (
                                                r2a_q
                                                and 0 <= ss_q < len(r2a_q) - 1
                                                and se_q <= len(r2a_q) - 1
                                            ):
                                                coord_checked = True
                                                qc_c0 = r2a_q[ss_q]
                                                qc_c1 = r2a_q[se_q - 1] + 1
                                                ov_qc_len = min(ov_e, qc_c1) - max(ov_s, qc_c0)
                                                if ov_qc_len >= 3 and (
                                                    ov_g_hit
                                                    or (
                                                        ov_qc_len >= 0.5 * (qc_c1 - qc_c0)
                                                        and ov_qc_len >= 0.25 * (ov_e - ov_s)
                                                    )
                                                ):
                                                    coord_ok = True
                                        elif (
                                            rs_q is not None
                                            and re_q is not None
                                            and re_q > rs_q
                                            and ref_r2a_u
                                            and re_q <= len(ref_r2a_u) - 1
                                        ):
                                            coord_checked = True
                                            rc0 = ref_r2a_u[max(0, rs_q)]
                                            rc1 = ref_r2a_u[max(0, re_q - 1)] + 1
                                            ov_rc_len = min(ov_e, rc1) - max(ov_s, rc0)
                                            if ov_rc_len >= 3 and (
                                                ov_g_hit
                                                or (
                                                    ov_rc_len >= 0.5 * (rc1 - rc0)
                                                    and ov_rc_len >= 0.25 * (ov_e - ov_s)
                                                )
                                            ):
                                                coord_ok = True
                                        if coord_checked:
                                            if coord_ok and (
                                                ov_g_hit
                                                or blk_g_hit
                                                or (not ov_g_name and not blk_g)
                                            ):
                                                has_qc_ov = True
                                                break
                                        elif (ov_g_hit or not ov_g_name) and (
                                            blk_g_hit or not blk_g
                                        ):
                                            has_qc_ov = True
                                            break
                                if not (
                                    is_opp_strand
                                    or coexisting_runs
                                    or extends_outside
                                    or has_qc_ov
                                ):
                                    continue
                                if coexisting_runs and not (
                                    is_opp_strand
                                    or extends_outside
                                    or has_qc_ov
                                ):
                                    emit_runs = coexisting_runs
                                else:
                                    ov_pg_rank = None
                                    blk_pg_rank = None
                                    if eff_priority_genes:
                                        blk_src_f = (
                                            blk_c["_source_cds"][0]
                                            if blk_c.get("_source_cds") is not None
                                            else None
                                        )
                                        for idx_pg, pg_nm in enumerate(eff_priority_genes):
                                            if ov_pg_rank is None and (
                                                _feature_matches_name(feat_ov, pg_nm)
                                                or (
                                                    feat_ov.gene_name
                                                    and feat_ov.gene_name.lower() == pg_nm.lower()
                                                )
                                            ):
                                                ov_pg_rank = idx_pg
                                            if blk_pg_rank is None and (
                                                (blk_g and blk_g.lower() == pg_nm.lower())
                                                or (
                                                    blk_src_f is not None
                                                    and (
                                                        _feature_matches_name(blk_src_f, pg_nm)
                                                        or (
                                                            blk_src_f.gene_name
                                                            and blk_src_f.gene_name.lower()
                                                            == pg_nm.lower()
                                                        )
                                                    )
                                                )
                                            ):
                                                blk_pg_rank = idx_pg
                                    ov_explicitly_prioritized = (
                                        ov_pg_rank is not None
                                    ) and (blk_pg_rank is None or ov_pg_rank < blk_pg_rank)
                                    emit_runs = _split_covered_runs(
                                        cols_ov_p.keys(),
                                        (blk_sm.keys() | extra_fs_cols_p) - blk_c4_cols_p,
                                        gap_thresh=1,
                                    )
                                    if not ov_explicitly_prioritized:
                                        carrier_bad_gaps_p = _collect_non_excl_blk_gap_cols(
                                            blk_c,
                                            eff_blk_sm_p,
                                            c0_b,
                                            c1_b,
                                            aln_seqs,
                                            cds_maps_by_id,
                                            qc_by_bname,
                                            qc_by_ref_span,
                                            qc_by_aln_span=qc_by_aln_span,
                                            seq_len_by_id=seq_len_by_id,
                                            aln_len=aln_len,
                                            circular=eff_circular,
                                            genetic_code=genetic_code,
                                            c4_cols=blk_c4_cols_p,
                                        )
                                        bad_cols_p = carrier_bad_gaps_p | extra_fs_cols_p
                                        if bad_cols_p and emit_runs:
                                            emit_runs = [
                                                (hit_s, hit_e)
                                                for hit_s, hit_e in emit_runs
                                                if not any(
                                                    hit_s <= ci < hit_e for ci in bad_cols_p
                                                )
                                            ]
                                        if emit_runs:
                                            emit_runs = _drop_flank_masked_runs(
                                                blk_c,
                                                eff_blk_sm_p,
                                                c0_b,
                                                c1_b,
                                                emit_runs,
                                                aln_seqs,
                                                cds_maps_by_id,
                                                qc_by_bname,
                                                qc_by_ref_span,
                                                qc_by_aln_span=qc_by_aln_span,
                                                seq_len_by_id=seq_len_by_id,
                                                aln_len=aln_len,
                                                circular=eff_circular,
                                                genetic_code=genetic_code,
                                                c4_cols=blk_c4_cols_p,
                                                rid_ov=rid_ov,
                                            )
                                for hit_s, hit_e in emit_runs:
                                    ov_hits.append(
                                        (hit_s, hit_e, feat_ov, fm_ov, per_seg_ov, rid_ov_len)
                                    )

                    if not ov_hits:
                        promoted_coding.append(blk_c)
                        continue

                    matched_rc: Optional[
                        Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]
                    ] = None
                    src_len_p = ref_len_fb
                    if blk_c.get("_source_cds") is not None:
                        f_rc, fm_rc, ps_rc, src_len_p = blk_c["_source_cds"]
                        if any(c0_b <= ci < c1_b for _s, _e, sm_rc in ps_rc for ci in sm_rc):
                            matched_rc = (f_rc, fm_rc, ps_rc)
                    if matched_rc is None:
                        for f_rc, fm_rc, ps_rc in ref_cds_list_fb:
                            if f_rc.strand == blk_c["strand"] and any(
                                c0_b <= ci < c1_b for _s, _e, sm_rc in ps_rc for ci in sm_rc
                            ):
                                if blk_g and _feature_matches_name(f_rc, blk_g):
                                    matched_rc = (f_rc, fm_rc, ps_rc)
                                    src_len_p = ref_len_fb
                                    break
                                if matched_rc is None:
                                    matched_rc = (f_rc, fm_rc, ps_rc)
                                    src_len_p = ref_len_fb

                    bps_p = sorted(
                        {c0_b, c1_b}
                        | {h[0] for h in ov_hits}
                        | {h[1] for h in ov_hits}
                    )
                    for bp_i in range(len(bps_p) - 1):
                        sb_p, eb_p = bps_p[bp_i], bps_p[bp_i + 1]
                        if eb_p <= sb_p:
                            continue
                        sub_hits = [h for h in ov_hits if h[0] <= sb_p and h[1] >= eb_p]
                        is_full_span = sb_p == c0_b and eb_p == c1_b
                        if not sub_hits:
                            new_blk_p = dict(blk_c)
                            if not is_full_span:
                                new_blk_p["block_name"] = f"CDS_{blk_g or sb_p}_{sb_p}_{eb_p}"
                                new_blk_p["aln_start"] = sb_p
                                new_blk_p["aln_end"] = eb_p
                                new_blk_p.pop("ref_start", None)
                                new_blk_p.pop("ref_end", None)
                                if matched_rc is not None:
                                    f_rc, fm_rc, ps_rc = matched_rc
                                    sm_use = _select_matching_seg_map(ps_rc, fm_rc, sb_p, eb_p)
                                    c4_gaps_p = _collect_c4_only_gap_cols(
                                        aln_seqs,
                                        sb_p,
                                        eb_p,
                                        new_blk_p["block_name"],
                                        blk_c["strand"],
                                        None,
                                        None,
                                        cds_maps_by_id,
                                        qc_by_bname,
                                        qc_by_ref_span,
                                        b_type="CDS",
                                        pri_gene=blk_g,
                                        qc_by_aln_span=qc_by_aln_span,
                                    )
                                    pref_p, suff_p, ok_p = _safe_boundary_trim_from_source(
                                        f_rc,
                                        fm_rc,
                                        sm_use,
                                        ps_rc,
                                        src_len_p,
                                        sb_p,
                                        eb_p,
                                        c4_gap_cols=c4_gaps_p,
                                        circular=eff_circular,
                                    )
                                    if ok_p:
                                        pref_p, suff_p = _refine_edge_trims_from_cohort(
                                            pref_p,
                                            suff_p,
                                            f_rc,
                                            sm_use,
                                            sb_p,
                                            eb_p,
                                            new_blk_p["block_name"],
                                            blk_c["strand"],
                                            None,
                                            None,
                                            "CDS",
                                            blk_g,
                                            aln_seqs,
                                            cds_maps_by_id,
                                            qc_by_bname,
                                            qc_by_ref_span,
                                            seq_len_by_id,
                                            aln_len,
                                            qc_by_aln_span=qc_by_aln_span,
                                            circular=eff_circular,
                                        )
                                    sm_clipped = {
                                        ci: p for ci, p in sm_use.items() if sb_p <= ci < eb_p
                                    }
                                    new_blk_p["prefix_cols"] = pref_p
                                    new_blk_p["suffix_cols"] = suff_p
                                    new_blk_p["_ref_seg_cols"] = set(sm_clipped.keys())
                                    new_blk_p["_ref_seg_map"] = sm_clipped
                            promoted_coding.append(new_blk_p)
                            continue

                        # Resolve priority gene for this CDS_OVERLAP sub-span
                        pri_choice: Optional[
                            Tuple[FeatureSpan, Dict[int, int], List[Tuple[int, int, Dict[int, int]]], int, bool]
                        ] = None
                        if eff_priority_genes:
                            for pg_p in eff_priority_genes:
                                if matched_rc is not None and (
                                    _feature_matches_name(matched_rc[0], pg_p)
                                    or matched_rc[0].gene_name.lower() == pg_p.lower()
                                ):
                                    pri_choice = (
                                        matched_rc[0],
                                        matched_rc[1],
                                        matched_rc[2],
                                        src_len_p,
                                        True,
                                    )
                                    break
                                for _hs, _he, h_f, h_fm, h_ps, h_len in sub_hits:
                                    if _feature_matches_name(h_f, pg_p) or h_f.gene_name.lower() == pg_p.lower():
                                        pri_choice = (h_f, h_fm, h_ps, h_len, False)
                                        break
                                if pri_choice is not None:
                                    break
                        if pri_choice is None and matched_rc is not None:
                            pri_choice = (
                                matched_rc[0],
                                matched_rc[1],
                                matched_rc[2],
                                src_len_p,
                                True,
                            )

                        new_blk_p = dict(blk_c)
                        new_blk_p["block_type"] = "CDS_OVERLAP"
                        new_blk_p["aln_start"] = sb_p
                        new_blk_p["aln_end"] = eb_p
                        if not is_full_span:
                            ov_g_names = list(
                                dict.fromkeys(
                                    ([blk_g] if blk_g else [])
                                    + [h[2].gene_name for h in sub_hits if h[2].gene_name]
                                )
                            )
                            new_blk_p["block_name"] = f"OVERLAP_{'_'.join(ov_g_names or ['CDS'])}_{sb_p}_{eb_p}"
                            new_blk_p.pop("ref_start", None)
                            new_blk_p.pop("ref_end", None)
                        if pri_choice is not None:
                            pri_f, pri_fm, pri_ps, pri_len, pri_is_rc = pri_choice
                            pri_g = pri_f.gene_name or blk_g
                            new_blk_p["priority_gene"] = pri_g
                            new_blk_p["strand"] = pri_f.strand
                            if not is_full_span or not pri_is_rc:
                                sm_use = _select_matching_seg_map(pri_ps, pri_fm, sb_p, eb_p)
                                c4_gaps_p = _collect_c4_only_gap_cols(
                                    aln_seqs,
                                    sb_p,
                                    eb_p,
                                    new_blk_p["block_name"],
                                    pri_f.strand,
                                    new_blk_p.get("ref_start"),
                                    new_blk_p.get("ref_end"),
                                    cds_maps_by_id,
                                    qc_by_bname,
                                    qc_by_ref_span,
                                    b_type="CDS_OVERLAP",
                                    pri_gene=pri_g,
                                    qc_by_aln_span=qc_by_aln_span,
                                )
                                pref_p, suff_p, ok_p = _safe_boundary_trim_from_source(
                                    pri_f,
                                    pri_fm,
                                    sm_use,
                                    pri_ps,
                                    pri_len,
                                    sb_p,
                                    eb_p,
                                    c4_gap_cols=c4_gaps_p,
                                    circular=eff_circular,
                                )
                                if ok_p:
                                    pref_p, suff_p = _refine_edge_trims_from_cohort(
                                        pref_p,
                                        suff_p,
                                        pri_f,
                                        sm_use,
                                        sb_p,
                                        eb_p,
                                        new_blk_p["block_name"],
                                        pri_f.strand,
                                        new_blk_p.get("ref_start"),
                                        new_blk_p.get("ref_end"),
                                        "CDS_OVERLAP",
                                        pri_g,
                                        aln_seqs,
                                        cds_maps_by_id,
                                        qc_by_bname,
                                        qc_by_ref_span,
                                        seq_len_by_id,
                                        aln_len,
                                        qc_by_aln_span=qc_by_aln_span,
                                        circular=eff_circular,
                                    )
                                sm_clipped = {
                                    ci: p for ci, p in sm_use.items() if sb_p <= ci < eb_p
                                }
                                new_blk_p["prefix_cols"] = pref_p
                                new_blk_p["suffix_cols"] = suff_p
                                new_blk_p["_ref_seg_cols"] = set(sm_clipped.keys())
                                new_blk_p["_ref_seg_map"] = sm_clipped
                            elif new_blk_p.get("_ref_seg_map"):
                                sm_clipped = {
                                    ci: p
                                    for ci, p in new_blk_p["_ref_seg_map"].items()
                                    if sb_p <= ci < eb_p
                                }
                                new_blk_p["_ref_seg_cols"] = set(sm_clipped.keys())
                                new_blk_p["_ref_seg_map"] = sm_clipped
                        promoted_coding.append(new_blk_p)
                coding_blocks = promoted_coding

    # 6. Audit codon-column consistency per coding block
    per_block: List[Dict[str, Any]] = []
    total_audited_cols = 0
    total_consistent_cols = 0

    for blk in coding_blocks:
        audit = _audit_coding_block(
            blk,
            aln_seqs=aln_seqs,
            cds_maps_by_id=cds_maps_by_id,
            qc_by_bname=qc_by_bname,
            qc_by_ref_span=qc_by_ref_span,
            aln_len=aln_len,
            manifest_ref_id=manifest_ref_id,
            get_ungapped_r2a=_get_ungapped_r2a,
            qc_by_aln_span=qc_by_aln_span,
            seq_len_by_id=seq_len_by_id,
            circular=eff_circular,
            qc_bsrc_by_bname=qc_bsrc_by_bname,
            qc_bsrc_by_ref_span=qc_bsrc_by_ref_span,
            genetic_code=genetic_code,
        )
        if audit is None:
            continue

        b_name = audit["block_name"]
        b_type = audit["block_type"]
        b_strand = audit["strand"]
        c0 = audit["aln_start"]
        c1 = audit["aln_end"]
        pref = audit["prefix_cols"]
        suff = audit["suffix_cols"]
        c4_cnt = audit["case4_ins_count"]
        coding_width = audit["coding_width"]
        coding_width_ok = audit["coding_width_ok"]
        fs_src_unexcl = bool(audit.get("frameshift_source_unexcluded"))
        fs_src_rid = str(audit.get("frameshifted_trim_source") or "")
        audited_cols = audit["audited_cols"]
        consistent_cols = audit["consistent_cols"]
        consistency_pct = audit["consistency_pct"]
        discordant = audit["discordant"]
        excluded_records = audit["excluded_records"]

        block_passed = coding_width_ok and (
            audited_cols == 0 or consistency_pct >= min_codon_consistency
        )
        if not coding_width_ok:
            if (coding_width >= 0 and (coding_width % 3 == 0)) and fs_src_unexcl:
                errors.append(
                    f"Block '{b_name}' sole CDS source '{fs_src_rid}' has frameshifted CDS length not divisible by 3."
                )
            else:
                errors.append(
                    f"Block '{b_name}' coding width {coding_width} "
                    f"(span {c0}..{c1}, prefix={pref}, suffix={suff}, case4_ins={c4_cnt}) is not divisible by 3."
                )
        if audited_cols > 0 and consistency_pct < min_codon_consistency:
            errors.append(
                f"Block '{b_name}' codon consistency {consistency_pct:.2f}% < {min_codon_consistency:.2f}% "
                f"(discordant={dict(discordant)})."
            )

        total_audited_cols += audited_cols
        total_consistent_cols += consistent_cols

        if raw_path is not None and len(aln_seqs) >= 2:
            ref_blk_ungapped = ""
            ref_rid_blk = ""
            best_ref_key = (-1, -1, -1)
            cand_refs = ([manifest_ref_id] if manifest_ref_id in aln_seqs else []) + [
                rid_c for rid_c in aln_seqs if rid_c != manifest_ref_id
            ]
            for allow_disc in (False, True):
                for rid_c in cand_refs:
                    if (
                        rid_c in excluded_records
                        or rid_c in non_collinear_rids
                        or (not allow_disc and rid_c in discordant)
                    ):
                        continue
                    u_s = aln_seqs[rid_c][c0:c1].replace("-", "")
                    if not u_s:
                        continue
                    cand_key = (
                        1 if rid_c == manifest_ref_id else 0,
                        1 if cds_maps_by_id.get(rid_c) else 0,
                        len(u_s),
                    )
                    if cand_key > best_ref_key:
                        best_ref_key = cand_key
                        ref_blk_ungapped = u_s
                        ref_rid_blk = rid_c
                if ref_blk_ungapped:
                    break
            if len(ref_blk_ungapped) >= 24:
                is_ge60 = len(ref_blk_ungapped) >= 60
                km_ref_fwd = _extract_acgt_11mers(ref_blk_ungapped) if is_ge60 else set()
                km_ref_rc = _extract_acgt_11mers(reverse_complement(ref_blk_ungapped)) if is_ge60 else set()
                mafft_exe_all = resolve_executable("mafft")
                mafft_exe = mafft_exe_all if len(ref_blk_ungapped) <= 5000 else None
                ref_aln_full = aln_seqs[ref_rid_blk]
                ra_blk = ref_aln_full[c0:c1]
                min_q_inv = 15 if not is_ge60 else 30
                for rid_chk, aln_s_chk in aln_seqs.items():
                    if rid_chk == ref_rid_blk or rid_chk in non_collinear_rids:
                        continue
                    qa_blk = aln_s_chk[c0:c1]
                    blk_u = qa_blk.replace("-", "")
                    if (
                        rid_chk in excluded_records
                        or rid_chk in discordant
                        or len(blk_u) == 0
                        or len(blk_u) < 0.20 * len(ref_blk_ungapped)
                    ):
                        blk_pri = str(blk.get("priority_gene") or "")
                        for qf_c, _fm_c, _ps_c in cds_maps_by_id.get(rid_chk, ()):
                            if qf_c.strand == -b_strand and qf_c.gene_name:
                                if b_type == "CDS_OVERLAP":
                                    name_hit = bool(blk_pri and qf_c.gene_name.lower() == blk_pri.lower())
                                else:
                                    name_hit = bool(
                                        (blk_pri and qf_c.gene_name.lower() == blk_pri.lower())
                                        or _bname_has_gene_token(b_name, qf_c.gene_name)
                                    )
                                if name_hit:
                                    from .partitioner import _has_rc_homology

                                    q_feat_seq_c = "".join(
                                        aln_s_chk[ci_c]
                                        for ci_c in sorted(_fm_c)
                                        if 0 <= ci_c < len(aln_s_chk) and aln_s_chk[ci_c] != "-"
                                    )
                                    if _has_rc_homology(
                                        ref_blk_ungapped,
                                        q_feat_seq_c,
                                        mafft_bin=mafft_exe_all or "mafft",
                                    ):
                                        non_collinear_rids.add(rid_chk)
                                        break
                        if rid_chk in non_collinear_rids:
                            continue
                    inv_hit_v = False
                    if len(blk_u) >= min_q_inv:
                        blk_cols = sum(1 for a, b in zip(ra_blk, qa_blk) if a != "-" or b != "-")
                        blk_mat = sum(1 for a, b in zip(ra_blk, qa_blk) if (a != "-" or b != "-") and a == b)
                        fwd_id_blk = (100.0 * blk_mat / blk_cols) if blk_cols > 0 else 0.0
                        inv_hit_v, _ = _detect_partial_or_short_inversion(
                            ref_blk_ungapped,
                            blk_u,
                            mafft_bin=mafft_exe_all or "mafft",
                            fwd_ident=fwd_id_blk,
                            aligned_pair=(ra_blk, qa_blk),
                        )
                    if not inv_hit_v:
                        max_ext = max(24, len(ref_blk_ungapped) + 12)
                        c0_exp = c0
                        while c0_exp > 0 and (c0 - c0_exp) < max_ext and ref_aln_full[c0_exp - 1] == "-":
                            c0_exp -= 1
                        c1_exp = c1
                        while c1_exp < aln_len and (c1_exp - c1) < max_ext and ref_aln_full[c1_exp] == "-":
                            c1_exp += 1
                        blk_u_exp = blk_u
                        if c0_exp < c0 or c1_exp > c1:
                            qa_exp = aln_s_chk[c0_exp:c1_exp]
                            blk_u_exp = qa_exp.replace("-", "")
                            added_nt = len(blk_u_exp) - len(blk_u)
                            if (
                                len(blk_u_exp) >= min_q_inv
                                and added_nt > 0
                                and (not is_ge60 or len(blk_u) < min_q_inv or added_nt >= 24)
                            ):
                                if (
                                    is_ge60
                                    and len(blk_u) >= int(0.70 * len(ref_blk_ungapped))
                                    and len(ref_blk_ungapped) > 500
                                ):
                                    add5 = (
                                        len(aln_s_chk[c0_exp:c0].replace("-", ""))
                                        if c0_exp < c0
                                        else 0
                                    )
                                    add3 = (
                                        len(aln_s_chk[c1:c1_exp].replace("-", ""))
                                        if c1_exp > c1
                                        else 0
                                    )
                                    len_diff = abs(len(ref_blk_ungapped) - len(blk_u))
                                    if add5 > 0:
                                        tq5 = min(len(blk_u_exp), max(360, add5 + 240))
                                        tr5 = min(
                                            len(ref_blk_ungapped),
                                            max(360, add5 + 240 + len_diff),
                                        )
                                        inv_hit_v, _ = _detect_partial_or_short_inversion(
                                            ref_blk_ungapped[:tr5],
                                            blk_u_exp[:tq5],
                                            mafft_bin=mafft_exe_all or "mafft",
                                            fwd_ident=None,
                                            aligned_pair=None,
                                        )
                                    if not inv_hit_v and add3 > 0:
                                        tq3 = min(len(blk_u_exp), max(360, add3 + 240))
                                        tr3 = min(
                                            len(ref_blk_ungapped),
                                            max(360, add3 + 240 + len_diff),
                                        )
                                        inv_hit_v, _ = _detect_partial_or_short_inversion(
                                            ref_blk_ungapped[-tr3:],
                                            blk_u_exp[-tq3:],
                                            mafft_bin=mafft_exe_all or "mafft",
                                            fwd_ident=None,
                                            aligned_pair=None,
                                        )
                                else:
                                    inv_hit_v, _ = _detect_partial_or_short_inversion(
                                        ref_blk_ungapped,
                                        blk_u_exp,
                                        mafft_bin=mafft_exe_all or "mafft",
                                        fwd_ident=None,
                                        aligned_pair=None,
                                    )
                        if not inv_hit_v and not is_ge60 and len(blk_u_exp) <= 2 * len(ref_blk_ungapped):
                            left_u_exp = aln_s_chk[:c0_exp].replace("-", "")
                            right_u_exp = aln_s_chk[c1_exp:].replace("-", "")
                            pad_q = min(24, max(12, len(ref_blk_ungapped) - len(blk_u_exp) + 6))
                            q_pad_seq = left_u_exp[-pad_q:] + blk_u_exp + right_u_exp[:pad_q]
                            if len(q_pad_seq) >= 15:
                                inv_hit_v, _ = _detect_partial_or_short_inversion(
                                    ref_blk_ungapped,
                                    q_pad_seq,
                                    mafft_bin=mafft_exe_all or "mafft",
                                )
                    if inv_hit_v:
                        non_collinear_rids.add(rid_chk)
                        continue
                    if not is_ge60:
                        continue
                    if len(blk_u) >= int(0.40 * len(ref_blk_ungapped)) and (
                        rid_chk in excluded_records
                        or rid_chk in discordant
                        or not cds_maps_by_id.get(rid_chk)
                    ):
                        km_b = _extract_acgt_11mers(blk_u)
                        fwd_k = (len(km_ref_fwd & km_b) / len(km_ref_fwd)) if km_ref_fwd else 0.0
                        rc_k = (len(km_ref_rc & km_b) / len(km_ref_rc)) if km_ref_rc else 0.0
                        if rc_k >= 0.25 and fwd_k < 0.20:
                            non_collinear_rids.add(rid_chk)
                            continue
                        if mafft_exe and len(blk_u) <= 5000 and fwd_k < 0.25:
                            id_fwd = PairwiseLiftover(ref_blk_ungapped, blk_u, mafft_bin=mafft_exe).compute_span_identity(0, len(ref_blk_ungapped))
                            if id_fwd < 50.0:
                                id_rc = PairwiseLiftover(ref_blk_ungapped, reverse_complement(blk_u), mafft_bin=mafft_exe).compute_span_identity(0, len(ref_blk_ungapped))
                                if id_rc >= 70.0:
                                    non_collinear_rids.add(rid_chk)
                                    continue
                    need_outside_chk = False
                    if len(km_ref_fwd) >= 20:
                        if len(blk_u) == 0 or len(blk_u) < 0.20 * len(ref_blk_ungapped):
                            need_outside_chk = True
                        elif (rid_chk in excluded_records or rid_chk in discordant) and b_type != "CDS_OVERLAP":
                            km_b_chk = _extract_acgt_11mers(blk_u)
                            fwd_k_chk = (len(km_ref_fwd & km_b_chk) / len(km_ref_fwd)) if km_ref_fwd else 0.0
                            if fwd_k_chk < 0.20:
                                need_outside_chk = True
                    if need_outside_chk:
                        from .partitioner import _outside_far_fwd_kmers

                        left_u = aln_s_chk[:c0].replace("-", "")
                        right_u = aln_s_chk[c1:].replace("-", "")
                        qs_u = len(left_u)
                        qe_u = qs_u + len(blk_u)
                        full_u = left_u + blk_u + right_u
                        flank_buf = len(ref_blk_ungapped) + 150
                        left_cut = max(0, qs_u - flank_buf)
                        right_cut = min(len(full_u), qe_u + flank_buf)
                        left_adj = False
                        right_adj = False
                        for b_o in coding_blocks:
                            o0 = max(0, int(b_o["aln_start"]))
                            o1 = min(aln_len, int(b_o["aln_end"]))
                            if o1 - o0 < 30:
                                continue
                            if o1 <= c0:
                                n_u = aln_s_chk[o0:o1].replace("-", "")
                                if len(n_u) >= 30 and len(n_u) >= int(0.70 * (o1 - o0)):
                                    n_s = len(aln_s_chk[:o0].replace("-", ""))
                                    if left_cut < n_s < qs_u:
                                        span_km = _extract_acgt_11mers(n_u)
                                        if len(km_ref_fwd & span_km) / len(km_ref_fwd) < 0.25:
                                            if n_s > left_cut:
                                                left_cut = n_s
                                                left_adj = True
                            elif o0 >= c1:
                                n_u = aln_s_chk[o0:o1].replace("-", "")
                                if len(n_u) >= 30 and len(n_u) >= int(0.70 * (o1 - o0)):
                                    n_s = len(aln_s_chk[:o0].replace("-", ""))
                                    n_e = n_s + len(n_u)
                                    if qe_u < n_e < right_cut:
                                        span_km = _extract_acgt_11mers(n_u)
                                        if len(km_ref_fwd & span_km) / len(km_ref_fwd) < 0.25:
                                            if n_e < right_cut:
                                                right_cut = n_e
                                                right_adj = True
                        left_far_rc = full_u[:left_cut]
                        right_far_rc = full_u[right_cut:]
                        if left_adj or right_adj:
                            km_out_fwd = set()
                            if left_adj:
                                km_out_fwd |= _extract_acgt_11mers(left_far_rc)
                            else:
                                km_out_fwd |= _outside_far_fwd_kmers(
                                    km_ref_fwd, left_far_rc, "", len(ref_blk_ungapped)
                                )
                            if right_adj:
                                km_out_fwd |= _extract_acgt_11mers(right_far_rc)
                            else:
                                km_out_fwd |= _outside_far_fwd_kmers(
                                    km_ref_fwd, "", right_far_rc, len(ref_blk_ungapped)
                                )
                        else:
                            km_out_fwd = _outside_far_fwd_kmers(
                                km_ref_fwd, left_far_rc, right_far_rc, len(ref_blk_ungapped)
                            )
                        km_out_rc = _extract_acgt_11mers(left_far_rc) | _extract_acgt_11mers(right_far_rc)
                        c_fwd = (len(km_ref_fwd & km_out_fwd) / len(km_ref_fwd)) if km_out_fwd else 0.0
                        c_rc = (len(km_ref_rc & km_out_rc) / max(1, len(km_ref_rc))) if (km_ref_rc and km_out_rc) else 0.0
                        if max(c_fwd, c_rc) >= 0.25:
                            non_collinear_rids.add(rid_chk)

        per_block.append(
            {
                "block_name": b_name,
                "block_type": b_type,
                "strand": b_strand,
                "aln_start": c0,
                "aln_end": c1,
                "coding_width_ok": coding_width_ok,
                "audited_cols": audited_cols,
                "consistent_cols": consistent_cols,
                "consistency_pct": round(consistency_pct, 4),
                "discordant_records": dict(discordant),
                "excluded_records": excluded_records,
                "passed": block_passed,
            }
        )

    if non_collinear_rids:
        errors.append(
            f"Non-collinear / genome rearrangement detected (NON_COLLINEAR) in record(s): {', '.join(sorted(non_collinear_rids))}."
        )

    overall_pct = (
        100.0 * total_consistent_cols / total_audited_cols
        if total_audited_cols > 0
        else 100.0
    )
    passed = (
        uniform_length_ok
        and lossless_ok
        and (not non_collinear_rids)
        and all(b["passed"] for b in per_block)
    )

    return {
        "passed": passed,
        "uniform_length_ok": uniform_length_ok,
        "lossless_ok": lossless_ok,
        "alignment_length": aln_len,
        "num_sequences": len(aln_seqs),
        "min_codon_consistency": float(min_codon_consistency),
        "overall_consistency_pct": round(overall_pct, 4),
        "segmented": bool(segmented),
        "rearranged_records": sorted(non_collinear_rids),
        "per_block": per_block,
        "lossless_errors": lossless_errors,
        "errors": errors + lossless_errors,
    }


def _build_validate_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="smart-align validate",
        description="Validate Smart-Align outputs for lossless reconstruction and codon-column phase consistency.",
    )
    parser.add_argument("alignment", help="Alignment file (.fasta, .fa, .gb, .gbk, .geneious)")
    parser.add_argument("--raw", help="Optional raw unaligned FASTA or GenBank file for lossless verification")
    parser.add_argument("--gff", help="Optional GFF3 annotation file")
    parser.add_argument("--blocks-tsv", help="Optional Smart-Align blocks TSV file")
    parser.add_argument("--blocks-bed", help="Optional Smart-Align blocks BED file")
    parser.add_argument("--manifest", help="Optional Smart-Align manifest JSON file")
    parser.add_argument("--qc-tsv", help="Optional Smart-Align per-sequence QC TSV file")
    parser.add_argument(
        "--min-codon-consistency",
        type=float,
        default=100.0,
        help="Minimum required codon-column consistency percentage in [0, 100] (default: 100.0)",
    )
    parser.add_argument("-g", "--genetic-code", type=int, default=1, help="NCBI genetic code table (default: 1)")
    parser.add_argument(
        "--overlap-mode",
        choices=["auto", "nucleotide", "primary"],
        default="auto",
        help="Overlap block handling when inferring blocks from raw/GFF/GBK/legacy BED (default: auto)",
    )
    parser.add_argument(
        "--priority-genes",
        help="Comma-separated priority gene names for CDS_OVERLAP validation",
    )
    parser.add_argument(
        "--block-mode",
        choices=["auto", "reference", "union"],
        default="auto",
        help="Block inference mode when validating without --blocks-tsv/--manifest (default: auto)",
    )
    parser.add_argument("--segmented", action="store_true", help="Segmented alignment context")
    parser.add_argument("--circular", action="store_true", help="Circular genome alignment context")
    parser.add_argument("--json", action="store_true", help="Emit validation report as JSON")
    return parser


def validate_cli(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_validate_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)

    try:
        report = validate_alignment(
            alignment_path=args.alignment,
            raw_path=args.raw,
            gff_path=args.gff,
            blocks_tsv_path=args.blocks_tsv,
            blocks_bed_path=args.blocks_bed,
            manifest_path=args.manifest,
            qc_tsv_path=args.qc_tsv,
            min_codon_consistency=args.min_codon_consistency,
            genetic_code=args.genetic_code,
            segmented=args.segmented,
            circular=args.circular,
            overlap_mode=args.overlap_mode,
            priority_genes=args.priority_genes,
            block_mode=args.block_mode,
        )
    except (ValueError, KeyError, FileNotFoundError, zipfile.BadZipFile, ET.ParseError) as exc:
        print(f"Validation error: {exc}", file=sys.stderr)
        return 1

    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print("=== Smart-Align Validation Report ===")
        print(f"Alignment:       {args.alignment}")
        print(f"Sequences:       {report['num_sequences']}")
        print(f"Aligned length:  {report['alignment_length']} bp")
        print(f"Uniform length:  {'PASS' if report['uniform_length_ok'] else 'FAIL'}")
        print(f"Lossless check:  {'PASS' if report['lossless_ok'] else 'FAIL'}")
        print(f"Threshold:       {report['min_codon_consistency']:.2f}%")
        print(f"Overall codon %: {report['overall_consistency_pct']:.2f}%")
        if report["per_block"]:
            print(f"\n{'Block Name':<38} {'Cols':>6} {'Consistent%':>12}  {'Status':<6}  {'Discordant'}")
            print("-" * 92)
            for b in report["per_block"]:
                st = "PASS" if b["passed"] else "FAIL"
                disc = ", ".join(f"{k}({v})" for k, v in b["discordant_records"].items())
                print(
                    f"{b['block_name'][:38]:<38} {b['audited_cols']:>6d} "
                    f"{b['consistency_pct']:>11.2f}%  {st:<6}  {disc}"
                )
        for err in report["errors"]:
            print(f"FAIL: {err}", file=sys.stderr)
        print(f"\nOverall validation: {'PASS' if report['passed'] else 'FAIL'}")

    return 0 if report["passed"] else 1
