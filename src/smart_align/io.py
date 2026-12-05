"""
I/O module for Smart-Align.
Supports GenBank (.gb, .gbk), FASTA (.fa, .fasta), and GFF3 (.gff, .gff3).
Pure Python standard library implementation for zero-dependency portability and high speed.
"""
from __future__ import annotations

import hashlib
import importlib.metadata
import json
import os
import re
import shutil
import subprocess
import sys
import time
import warnings
import zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple, Union
from urllib.parse import unquote
from xml.sax.saxutils import escape

from smart_align.codon import (
    GENETIC_CODE_TABLES,
    is_stop_codon,
    reverse_complement,
    translate_dna,
)
from smart_align.models import (
    AlignedBlock,
    FeatureSpan,
    TransformRecord,
    ViralRecord,
    bio_order_indices,
    is_origin_wrapped_feature,
    plus_wrap_order,
    resolve_executable,
    resolve_feature_bio_5p_phase,
    validate_records,
)

_GENBANK_MONTHS = ("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC")
_XML_ILLEGAL_RE = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f\ufffe\uffff]")
_RNA_EDIT_SLIPPERY_RE = re.compile(r"A{4,6}G{2,5}")
_TRANSL_EXCEPT_POS_RE = re.compile(r"pos:\s*(?:<|>)?(\d+)(?:\.\.(?:<|>)?(\d+))?")
_TRANSL_EXCEPT_AA_RE = re.compile(r"aa:\s*([A-Za-z0-9_*]+)")
_UNQUOTED_GB_QUALIFIERS = frozenset({"codon_start", "transl_table", "number", "estimated_length"})
_VALUELESS_GB_QUALIFIERS = frozenset(
    {
        "ribosomal_slippage",
        "pseudo",
        "pseudogene",
        "trans_splicing",
        "focus",
        "proviral",
        "macronuclear",
        "rearranged",
        "germline",
        "partial",
        "environmental_sample",
        "transgenic",
    }
)
_GENEIOUS_APP_VERSION = "2024.0.7"
_GENEIOUS_MIN_VERSION = "7.1"


def _xml_escape(text: str) -> str:
    return escape(_XML_ILLEGAL_RE.sub("", str(text)))


def _gff3_escape_attr(val: str) -> str:
    return (
        str(val)
        .replace("%", "%25")
        .replace(";", "%3B")
        .replace("=", "%3D")
        .replace("&", "%26")
        .replace(",", "%2C")
        .replace("\t", "%09")
        .replace("\n", "%0A")
        .replace("\r", "%0D")
    )


def _gff3_escape_seqid(val: str) -> str:
    return (
        str(val)
        .replace("%", "%25")
        .replace(";", "%3B")
        .replace("=", "%3D")
        .replace("&", "%26")
        .replace(",", "%2C")
        .replace(" ", "%20")
        .replace("\t", "%09")
        .replace("\n", "%0A")
        .replace("\r", "%0D")
    )


def _split_top_level_args(expr: str) -> List[str]:
    parts: List[str] = []
    depth = 0
    start = 0
    for idx, ch in enumerate(expr):
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth = max(0, depth - 1)
        elif ch == "," and depth == 0:
            part = expr[start:idx].strip()
            if part:
                parts.append(part)
            start = idx + 1
    tail = expr[start:].strip()
    if tail:
        parts.append(tail)
    return parts


def _strip_matching_wrapper(expr: str, prefix: str) -> Optional[str]:
    full_prefix = prefix + "("
    if not (expr.startswith(full_prefix) and expr.endswith(")")):
        return None
    depth = 0
    for idx in range(len(prefix), len(expr)):
        ch = expr[idx]
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth == 0:
                if idx == len(expr) - 1:
                    return expr[len(full_prefix):-1].strip()
                return None
    return None


def _parse_loc_node(
    expr: str,
) -> Tuple[List[Tuple[int, int]], List[int], bool, bool, List[str]]:
    expr = expr.strip()
    if not expr:
        return [], [], False, False, []

    inner = _strip_matching_wrapper(expr, "complement")
    if inner is not None:
        subs, strands, ps, pe, rems = _parse_loc_node(inner)
        return subs, [-st for st in strands], ps, pe, rems

    for kw in ("join", "order", "bond"):
        inner = _strip_matching_wrapper(expr, kw)
        if inner is not None:
            all_subs: List[Tuple[int, int]] = []
            all_strands: List[int] = []
            all_rems: List[str] = []
            ps_any = False
            pe_any = False
            for part in _split_top_level_args(inner):
                subs, strands, ps, pe, rems = _parse_loc_node(part)
                all_subs.extend(subs)
                all_strands.extend(strands)
                all_rems.extend(rems)
                ps_any = ps_any or ps
                pe_any = pe_any or pe
            return all_subs, all_strands, ps_any, pe_any, all_rems

    top_parts = _split_top_level_args(expr)
    if len(top_parts) > 1:
        all_subs = []
        all_strands = []
        all_rems = []
        ps_any = False
        pe_any = False
        for part in top_parts:
            subs, strands, ps, pe, rems = _parse_loc_node(part)
            all_subs.extend(subs)
            all_strands.extend(strands)
            all_rems.extend(rems)
            ps_any = ps_any or ps
            pe_any = pe_any or pe
        return all_subs, all_strands, ps_any, pe_any, all_rems

    # Remote accession prefix e.g. AB1.1:1..50
    remote_match = re.match(r"^([A-Za-z0-9_.-]+):(.+)$", expr)
    if remote_match:
        rem_acc = remote_match.group(1)
        subs, strands, ps, pe, rems = _parse_loc_node(remote_match.group(2))
        return subs, strands, ps, pe, [rem_acc] + rems

    # Leaf interval or site
    p_start = "<" in expr
    p_end = ">" in expr
    clean = expr.replace("<", "").replace(">", "").strip()

    if ".." in clean:
        s_str, e_str = clean.split("..", 1)
        try:
            s = int(s_str.strip()) - 1
            e = int(e_str.strip())
            return [(s, e)], [1], p_start, p_end, []
        except ValueError:
            return [], [], p_start, p_end, []

    if "^" in clean:
        l_str, r_str = clean.split("^", 1)
        try:
            l_pos = int(l_str.strip())
            r_pos = int(r_str.strip())
            if r_pos == l_pos + 1:
                s, e = l_pos, l_pos
            elif r_pos > l_pos:
                s, e = l_pos - 1, r_pos
            else:
                s, e = l_pos, l_pos
            return [(s, e)], [1], p_start, p_end, []
        except ValueError:
            return [], [], p_start, p_end, []

    try:
        pos = int(clean)
        return [(pos - 1, pos)], [1], p_start, p_end, []
    except ValueError:
        return [], [], p_start, p_end, []


def _parse_location_detailed(
    loc_str: str,
) -> Tuple[int, int, int, bool, bool, List[Tuple[int, int]], List[str]]:
    stripped_loc = loc_str.strip()
    sub_locs, strands, is_part_start, is_part_end, remotes = _parse_loc_node(stripped_loc)
    if not sub_locs:
        return 0, 0, 1, is_part_start, is_part_end, [], remotes

    overall_start = min(s for s, _ in sub_locs)
    overall_end = max(e for _, e in sub_locs)
    neg_count = sum(1 for st in strands if st == -1)
    if strands and (neg_count == len(strands) or neg_count > len(strands) / 2):
        strand = -1
    else:
        strand = 1

    if strand == -1 and len(sub_locs) > 1:
        if _strip_matching_wrapper(stripped_loc, "complement") is not None:
            drops = [
                idx for idx in range(len(sub_locs) - 1)
                if sub_locs[idx][0] > sub_locs[idx + 1][0]
            ]
            if len(drops) == 1:
                sub_locs = list(reversed(sub_locs))
            else:
                sub_locs.sort(key=lambda x: (x[0], x[1]))
        else:
            rises = [
                idx for idx in range(len(sub_locs) - 1)
                if sub_locs[idx][0] < sub_locs[idx + 1][0]
            ]
            has_drop = any(
                sub_locs[idx][0] > sub_locs[idx + 1][0]
                for idx in range(len(sub_locs) - 1)
            )
            if not (len(rises) == 1 and has_drop):
                sub_locs.sort(key=lambda x: (x[0], x[1]))

    return overall_start, overall_end, strand, is_part_start, is_part_end, sub_locs, remotes


def parse_location_string(loc_str: str) -> Tuple[int, int, int, bool, bool, List[Tuple[int, int]]]:
    """
    Parses a GenBank location string into:
    (start_0based, end_0based_exclusive, strand, is_partial_start, is_partial_end, sub_locations)
    """
    s, e, strand, ps, pe, sub_locs, _ = _parse_location_detailed(loc_str)
    return s, e, strand, ps, pe, sub_locs


def _has_rna_editing_evidence(feat: FeatureSpan) -> bool:
    if "pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers:
        return False
    exc_text = " ".join(str(v) for v in feat.qualifiers.get("exception", [])).lower()
    if "rna editing" in exc_text:
        return True
    note_text = " ".join(str(v) for v in feat.qualifiers.get("note", [])).lower()
    if any(
        kw in note_text
        for kw in (
            "rna editing",
            "non-templated",
            "cotranscriptional",
            "co-transcriptional",
            "stuttering",
        )
    ):
        return True
    for raw_tex in feat.qualifiers.get("transl_except", []):
        tex = str(raw_tex).strip()
        if not tex:
            continue
        pos_m = _TRANSL_EXCEPT_POS_RE.search(tex)
        if pos_m is None:
            return True
        p_s0 = int(pos_m.group(1)) - 1
        p_e0 = int(pos_m.group(2)) if pos_m.group(2) else (p_s0 + 1)
        if not (feat.start <= p_s0 < feat.end and p_s0 < p_e0 <= feat.end):
            continue
        aa_m = _TRANSL_EXCEPT_AA_RE.search(tex)
        aa_val = aa_m.group(1).lower() if aa_m else ""
        if feat.strand == -1:
            is_5p_start = p_e0 >= feat.end - 3
            is_3p_end = p_s0 <= feat.start + 3
        else:
            is_5p_start = p_s0 <= feat.start + 3
            is_3p_end = p_e0 >= feat.end - 3
        if aa_val == "met" and is_5p_start:
            continue
        if aa_val == "term" and is_3p_end:
            continue
        return True
    return False


def _synthesize_rna_editing_sublocations(feat: FeatureSpan, full_seq: str) -> None:
    if feat.feature_type != "CDS" or len(feat.sub_locations) > 1:
        return
    seq_len = len(full_seq)
    s, e = feat.start, feat.end
    if not (0 <= s < e <= seq_len):
        return
    feat_len = e - s
    if feat_len < 60 or feat_len % 3 == 0:
        return
    if not _has_rna_editing_evidence(feat):
        return

    dna_raw = reverse_complement(full_seq[s:e]) if feat.strand == -1 else full_seq[s:e]
    dna_upper = dna_raw.upper().replace("U", "T")
    overlap = 1 if (feat_len % 3 == 2) else 2

    table = 1
    if "transl_table" in feat.qualifiers and feat.qualifiers["transl_table"]:
        try:
            cand_tbl = int(feat.qualifiers["transl_table"][0])
            if cand_tbl in GENETIC_CODE_TABLES:
                table = cand_tbl
        except (ValueError, TypeError):
            table = 1

    trans_vals = feat.qualifiers.get("translation", [])
    trans_clean = trans_vals[0].strip().rstrip("*").upper() if trans_vals and trans_vals[0] else ""
    unedited_aa: Optional[str] = None
    if trans_clean:
        unedited_cod = dna_upper[: (len(dna_upper) // 3) * 3]
        if len(unedited_cod) >= 3:
            unedited_aa = translate_dna(unedited_cod, table=table, allow_partial=False).rstrip("*")

    # Candidate: (tier_rank, not_has_term, split_c) where tier_rank 0 = exact/prefix trans or no trans, 1 = unedited-trans submitter artifact
    best_cand: Optional[Tuple[int, int, int]] = None
    for m in _RNA_EDIT_SLIPPERY_RE.finditer(dna_upper):
        split_c = m.end()
        if split_c < overlap + 3 or (feat_len - (split_c - overlap)) < 3:
            continue
        cat_dna = dna_upper[:split_c] + dna_upper[split_c - overlap :]
        if len(cat_dna) % 3 != 0 or len(cat_dna) < 6:
            continue
        aa_full = translate_dna(cat_dna, table=table, allow_partial=False)
        has_term = is_stop_codon(cat_dna[-3:], table=table, allow_ambiguous=True)
        aa_body = aa_full[:-1] if (has_term and aa_full.endswith("*")) else aa_full
        if "*" in aa_body:
            continue

        if trans_clean:
            min_cmp = min(len(aa_body), len(trans_clean))
            if min_cmp >= 20 and (
                aa_body == trans_clean
                or aa_body.startswith(trans_clean)
                or trans_clean.startswith(aa_body)
            ):
                cand = (0, 0 if has_term else 1, split_c)
            else:
                pre_codons = m.start() // 3
                if (
                    pre_codons >= 10
                    and has_term
                    and unedited_aa is not None
                    and (unedited_aa == trans_clean or unedited_aa.startswith(trans_clean))
                    and aa_body[:pre_codons] == trans_clean[:pre_codons]
                ):
                    cand = (1, 0, split_c)
                else:
                    continue
        else:
            cand = (0, 0 if has_term else 1, split_c)

        if best_cand is None or cand < best_cand:
            best_cand = cand

    if best_cand is None:
        return

    split_c = best_cand[2]
    if feat.strand == -1:
        split_g = e - split_c
        feat.sub_locations = [(s, split_g + overlap), (split_g, e)]
    else:
        split_g = s + split_c
        feat.sub_locations = [(s, split_g), (split_g - overlap, e)]
    feat.phase = 0
    feat.qualifiers.setdefault("smart_align_synthesized_rna_edit", ["true"])


def _parse_genbank_entry(entry: str, circular: bool = False) -> ViralRecord:
    lines = entry.splitlines()
    rec_id = ""
    rec_name = ""
    rec_version = ""
    rec_desc = ""
    features: List[FeatureSpan] = []
    seq_parts: List[str] = []
    metadata: Dict[str, str] = {}

    state = "HEADER"  # HEADER, FEATURES, POST_FEATURES, ORIGIN
    current_header_key: Optional[str] = None
    current_feat_type: Optional[str] = None
    current_loc_parts: List[str] = []
    current_feat: Optional[FeatureSpan] = None
    current_qual_key: Optional[str] = None
    current_qual_val: List[Tuple[str, str]] = []
    raw_wrap_drops: Set[int] = set()

    def ensure_feat_parsed() -> None:
        nonlocal current_feat
        if current_feat is None and current_feat_type is not None:
            raw_loc = "".join(p.strip() for p in current_loc_parts).strip()
            s, e, strand, p_start, p_end, sub_locs, remotes = _parse_location_detailed(raw_loc)
            had_wrap_drop = False
            if len(sub_locs) > 1:
                if strand == 1:
                    drops = [
                        idx for idx in range(len(sub_locs) - 1)
                        if sub_locs[idx][0] > sub_locs[idx + 1][0]
                    ]
                    had_wrap_drop = len(drops) == 1
                else:
                    if _strip_matching_wrapper(raw_loc, "complement") is not None:
                        raw_subs, _, _, _, _ = _parse_loc_node(raw_loc)
                        drops = [
                            idx for idx in range(len(raw_subs) - 1)
                            if raw_subs[idx][0] > raw_subs[idx + 1][0]
                        ]
                        had_wrap_drop = len(drops) == 1
                    else:
                        rises = [
                            idx for idx in range(len(sub_locs) - 1)
                            if sub_locs[idx][0] < sub_locs[idx + 1][0]
                        ]
                        has_drop = any(
                            sub_locs[idx][0] > sub_locs[idx + 1][0]
                            for idx in range(len(sub_locs) - 1)
                        )
                        had_wrap_drop = len(rises) == 1 and has_drop
            local_ids = {rec_id, rec_name, rec_version}
            if rec_version and "." in rec_version:
                local_ids.add(rec_version.split(".", 1)[0])
            local_ids.discard("")
            for rem in remotes:
                rem_base = rem.split(".", 1)[0]
                if local_ids and rem not in local_ids and rem_base not in local_ids:
                    warnings.warn(
                        f"Feature '{current_feat_type}' in record '{rec_id or rec_name}' "
                        f"references remote accession '{rem}' in location '{raw_loc}'.",
                        UserWarning,
                        stacklevel=3,
                    )
            current_feat = FeatureSpan(
                feature_type=current_feat_type,
                start=s,
                end=e,
                strand=strand,
                is_partial_start=p_start,
                is_partial_end=p_end,
                sub_locations=sub_locs,
            )
            if had_wrap_drop:
                raw_wrap_drops.add(id(current_feat))

    def flush_qualifier() -> None:
        nonlocal current_qual_key, current_qual_val
        if current_feat is not None and current_qual_key is not None:
            if current_qual_key == "translation":
                val = "".join(part for part, _ in current_qual_val).strip()
            else:
                pieces: List[str] = []
                for idx, (part, _raw_line) in enumerate(current_qual_val):
                    if idx == 0:
                        pieces.append(part)
                    else:
                        prev_raw = current_qual_val[idx - 1][1].rstrip("\r\n")
                        prev_content = prev_raw[21:] if len(prev_raw) >= 21 else prev_raw
                        if len(prev_raw) == 80 and " " not in prev_content:
                            pieces.append(part)
                        else:
                            pieces.append(" " + part)
                val = "".join(pieces).strip()
            if val.startswith('"') and val.endswith('"') and len(val) >= 2:
                val = val[1:-1]
            val = val.replace('""', '"')
            if current_qual_key not in current_feat.qualifiers:
                current_feat.qualifiers[current_qual_key] = []
            current_feat.qualifiers[current_qual_key].append(val)
            current_qual_key = None
            current_qual_val = []

    def flush_feature() -> None:
        nonlocal current_feat, current_feat_type, current_loc_parts
        ensure_feat_parsed()
        flush_qualifier()
        if current_feat is not None:
            if "codon_start" in current_feat.qualifiers:
                try:
                    cs = int(current_feat.qualifiers["codon_start"][0])
                    current_feat.phase = max(0, cs - 1)
                except ValueError:
                    pass
            features.append(current_feat)
        current_feat = None
        current_feat_type = None
        current_loc_parts = []

    for line in lines:
        line_stripped = line.rstrip()
        if not line_stripped:
            continue

        if line.startswith("LOCUS"):
            parts = line.split()
            if len(parts) > 1:
                rec_name = parts[1]
                rec_id = parts[1]
            metadata["LOCUS"] = line
            state = "HEADER"
            current_header_key = "LOCUS"
            continue
        elif line.startswith("ACCESSION"):
            parts = line.split()
            if len(parts) > 1:
                rec_id = parts[1]
            current_header_key = "ACCESSION"
            continue
        elif line.startswith("VERSION"):
            parts = line.split()
            if len(parts) > 1:
                rec_version = parts[1]
            current_header_key = "VERSION"
            continue
        elif line.startswith("DEFINITION"):
            rec_desc = line[12:].strip()
            current_header_key = "DEFINITION"
            continue
        elif line.startswith("FEATURES"):
            state = "FEATURES"
            current_header_key = "FEATURES"
            continue
        elif line.startswith("ORIGIN"):
            flush_feature()
            state = "ORIGIN"
            current_header_key = "ORIGIN"
            continue

        if state == "HEADER":
            if not line.startswith(" "):
                current_header_key = line.split()[0]
                if current_header_key == "COMMENT":
                    parts_c = line.split(None, 1)
                    comment_val = parts_c[1].strip() if len(parts_c) > 1 else ""
                    if comment_val:
                        metadata["comment"] = (
                            f"{metadata['comment']}\n{comment_val}"
                            if metadata.get("comment")
                            else comment_val
                        )
                        metadata.setdefault("comment_entries", []).append(comment_val)
            elif line.startswith("  ") and not line.startswith("   "):
                sub_tokens = line.strip().split()
                current_header_key = sub_tokens[0] if sub_tokens else current_header_key
                if current_header_key == "ORGANISM" and "organism" not in metadata:
                    org_val = line[12:].strip()
                    if org_val:
                        metadata["organism"] = org_val
            elif line.startswith("            ") and current_header_key == "DEFINITION" and rec_desc:
                rec_desc += " " + line.strip()
            elif line.startswith("            ") and current_header_key == "COMMENT":
                cont = line.strip()
                if cont:
                    metadata["comment"] = (
                        f"{metadata['comment']}\n{cont}"
                        if metadata.get("comment")
                        else cont
                    )
                    if metadata.get("comment_entries"):
                        metadata["comment_entries"][-1] = (
                            f"{metadata['comment_entries'][-1]}\n{cont}"
                        )
                    else:
                        metadata["comment_entries"] = [cont]
            continue

        if state == "FEATURES":
            if not line[0].isspace():
                flush_feature()
                state = "POST_FEATURES"
                continue
            if line.startswith("     ") and not line.startswith("      "):
                flush_feature()
                parts = line.strip().split(None, 1)
                current_feat_type = parts[0]
                loc_str = parts[1].strip() if len(parts) > 1 else ""
                current_loc_parts = [loc_str] if loc_str else []
            elif current_feat_type is not None:
                stripped = line.strip()
                in_open_quote = (
                    current_qual_key is not None
                    and bool(current_qual_val)
                    and current_qual_val[0][0].startswith('"')
                    and (sum(p.count('"') for p, _ in current_qual_val) % 2) == 1
                )
                if stripped.startswith("/") and not in_open_quote:
                    ensure_feat_parsed()
                    flush_qualifier()
                    if "=" in stripped:
                        k, v = stripped[1:].split("=", 1)
                        current_qual_key = k.strip()
                        current_qual_val = [(v.strip(), line)]
                    else:
                        k = stripped[1:].strip()
                        current_qual_key = k
                        current_qual_val = [("true", line)]
                elif current_qual_key is not None:
                    current_qual_val.append((stripped, line))
                elif line.startswith("      ") and current_feat is None:
                    current_loc_parts.append(stripped)

        elif state == "POST_FEATURES":
            continue

        elif state == "ORIGIN":
            tokens = line.split()
            seq_tokens = [t.upper() for t in tokens[1:] if not t.isdigit()]
            seq_parts.extend(seq_tokens)

    flush_feature()
    full_seq = "".join(seq_parts)
    seq_len = len(full_seq)
    if seq_len > 0:
        for feat in features:
            _synthesize_rna_editing_sublocations(feat, full_seq)
        is_circular_locus = circular or ("circular" in metadata.get("LOCUS", "").lower().split())
        for feat in features:
            if len(feat.sub_locations) >= 2:
                asc = sorted(feat.sub_locations, key=lambda x: (x[0], x[1]))
                has_gap = any(asc[i][1] < asc[i + 1][0] for i in range(len(asc) - 1))
                if id(feat) in raw_wrap_drops and has_gap:
                    feat.origin_wrapped = True
                else:
                    feat.origin_wrapped = is_origin_wrapped_feature(
                        feat, seq_len=seq_len, circular=is_circular_locus
                    )
    if not rec_id:
        rec_id = rec_name or "unknown_virus"

    return ViralRecord(
        id=rec_id,
        name=rec_name or rec_id,
        description=rec_desc,
        seq=full_seq,
        features=features,
        metadata=metadata,
    )


def parse_genbank(filepath_or_text: Union[str, Path], circular: bool = False) -> List[ViralRecord]:
    """
    Parses a multi-record or single-record GenBank file into a list of ViralRecord objects.
    """
    if isinstance(filepath_or_text, Path) or (isinstance(filepath_or_text, str) and "\n" not in filepath_or_text and Path(filepath_or_text).exists()):
        with open(filepath_or_text, "r", encoding="utf-8", errors="replace") as f:
            content = f.read()
    else:
        content = str(filepath_or_text)

    content = content.replace("\r\n", "\n").replace("\r", "\n")
    entries = re.split(r"(?m)^\s*//\s*$", content)
    records: List[ViralRecord] = []

    for entry in entries:
        entry = entry.strip()
        if not entry:
            continue
        records.append(_parse_genbank_entry(entry, circular=circular))

    validate_records(records)
    return records


def parse_fasta(filepath_or_text: Union[str, Path]) -> List[ViralRecord]:
    """
    Parses a FASTA file or string into a list of ViralRecord objects.
    """
    if isinstance(filepath_or_text, Path) or (isinstance(filepath_or_text, str) and "\n" not in filepath_or_text and Path(filepath_or_text).exists()):
        with open(filepath_or_text, "r", encoding="utf-8", errors="replace") as f:
            content = f.read()
    else:
        content = str(filepath_or_text)

    records: List[ViralRecord] = []
    current_id = ""
    current_desc = ""
    seq_parts: List[str] = []
    in_record = False

    def flush_record():
        nonlocal current_id, current_desc, seq_parts, in_record
        if in_record:
            records.append(
                ViralRecord(
                    id=current_id,
                    name=current_id,
                    description=current_desc,
                    seq="".join(seq_parts),
                )
            )
            current_id = ""
            current_desc = ""
            seq_parts = []
            in_record = False

    for line in content.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush_record()
            header = line[1:].strip()
            parts = header.split(None, 1)
            if not parts or not parts[0]:
                raise ValueError("Encountered FASTA header '>' with an empty record ID.")
            current_id = parts[0]
            current_desc = parts[1] if len(parts) > 1 else ""
            in_record = True
        else:
            seq_parts.append(line.upper().replace(" ", ""))

    flush_record()
    validate_records(records)
    return records


def _cds_names_compatible(a: FeatureSpan, b: FeatureSpan) -> bool:
    id_a = [v for v in a.qualifiers.get("ID", []) if v]
    id_b = [v for v in b.qualifiers.get("ID", []) if v]
    if id_a and id_b and id_a != id_b:
        return False
    for key in ("Name", "gene", "gene_name", "product", "locus_tag"):
        va = [v for v in a.qualifiers.get(key, []) if v]
        vb = [v for v in b.qualifiers.get(key, []) if v]
        if va and vb and va != vb:
            return False
    return True


def parse_gff3(
    filepath_or_text: Union[str, Path],
    seq_lengths: Optional[Mapping[str, int]] = None,
    circular: bool = False,
) -> Dict[str, List[FeatureSpan]]:
    """
    Parses a GFF3 file and maps seqid -> list of FeatureSpan objects.
    """
    if isinstance(filepath_or_text, Path) or (isinstance(filepath_or_text, str) and "\n" not in filepath_or_text and Path(filepath_or_text).exists()):
        with open(filepath_or_text, "r", encoding="utf-8", errors="replace") as f:
            content = f.read()
    else:
        content = str(filepath_or_text)

    raw_by_seq: Dict[str, List[Tuple[FeatureSpan, List[Tuple[int, int, int]]]]] = {}
    region_lengths: Dict[str, int] = {}

    for line in content.splitlines():
        line = line.strip()
        if line == "##FASTA":
            break
        if line.startswith("##sequence-region"):
            sr_parts = line.split()
            if len(sr_parts) >= 4:
                try:
                    sr_id = unquote(sr_parts[1])
                    sr_s = int(sr_parts[2])
                    sr_e = int(sr_parts[3])
                    if sr_s == 1 and sr_e > 0:
                        region_lengths[sr_id] = sr_e
                except ValueError:
                    pass
            continue
        if not line or line.startswith("#"):
            continue

        parts = line.split("\t")
        if len(parts) < 8:
            continue

        seq_id, source, feat_type, s_str, e_str, score, strand_str, phase_str = parts[:8]
        seq_id = unquote(seq_id)
        attrs_str = parts[8] if len(parts) > 8 else ""

        try:
            start = int(s_str) - 1  # 0-based
            end = int(e_str)        # 0-based exclusive
        except ValueError:
            continue

        strand = -1 if strand_str == "-" else 1
        phase = 0
        if phase_str in ("1", "2"):
            phase = int(phase_str)

        # Parse attributes (key=val1,val2;key=val) and percent-decode after splitting
        qualifiers: Dict[str, List[str]] = {}
        for attr in attrs_str.split(";"):
            attr = attr.strip()
            if not attr or "=" not in attr:
                continue
            k, v = attr.split("=", 1)
            key = unquote(k.strip())
            if v == "":
                decoded_vals = [""]
            else:
                decoded_vals = [unquote(part.strip()) for part in v.split(",")]
            qualifiers.setdefault(key, []).extend(decoded_vals)

        is_p_start = any(
            v.lower() in ("true", "1", "yes")
            for v in qualifiers.pop("partial_start", [])
        )
        is_p_end = any(
            v.lower() in ("true", "1", "yes")
            for v in qualifiers.pop("partial_end", [])
        )
        is_orig_wrap = any(
            v.lower() in ("true", "1", "yes")
            for v in qualifiers.pop("origin_wrapped", [])
        )
        for p_val in qualifiers.pop("partial", []):
            p_low = p_val.lower()
            if "start" in p_low or ("5'" in p_low and strand != -1) or ("3'" in p_low and strand == -1):
                is_p_start = True
            if "end" in p_low or ("3'" in p_low and strand != -1) or ("5'" in p_low and strand == -1):
                is_p_end = True

        span = FeatureSpan(
            feature_type=feat_type,
            start=start,
            end=end,
            strand=strand,
            qualifiers=qualifiers,
            is_partial_start=is_p_start,
            is_partial_end=is_p_end,
            phase=phase,
            origin_wrapped=is_orig_wrap,
        )

        feat_id = qualifiers.get("ID", [None])[0]
        parents = qualifiers.get("Parent", [])
        if seq_id not in raw_by_seq:
            raw_by_seq[seq_id] = []

        # Multi-segment feature matching by ID or shared transcript Parent for CDS
        merged = False
        if feat_id:
            for existing, segs in raw_by_seq[seq_id]:
                if existing.feature_type == feat_type and existing.qualifiers.get("ID", [None])[0] == feat_id:
                    segs.append((start, end, phase))
                    existing.is_partial_start = existing.is_partial_start or is_p_start
                    existing.is_partial_end = existing.is_partial_end or is_p_end
                    existing.origin_wrapped = existing.origin_wrapped or is_orig_wrap
                    merged = True
                    break

        if not merged and feat_type == "CDS" and parents:
            for existing, segs in raw_by_seq[seq_id]:
                if (
                    existing.feature_type == "CDS"
                    and existing.strand == strand
                    and existing.qualifiers.get("Parent", []) == parents
                    and _cds_names_compatible(existing, span)
                ):
                    segs.append((start, end, phase))
                    existing.is_partial_start = existing.is_partial_start or is_p_start
                    existing.is_partial_end = existing.is_partial_end or is_p_end
                    existing.origin_wrapped = existing.origin_wrapped or is_orig_wrap
                    merged = True
                    break

        if not merged:
            raw_by_seq[seq_id].append((span, [(start, end, phase)]))

    features_by_seq: Dict[str, List[FeatureSpan]] = {}
    for seq_id, entries in raw_by_seq.items():
        seq_feats: List[FeatureSpan] = []
        id_map: Dict[str, FeatureSpan] = {}
        for feat, segs in entries:
            if len(segs) > 1:
                asc_segs = sorted(segs, key=lambda x: (x[0], x[1]))
                has_gap = any(asc_segs[i][1] < asc_segs[i + 1][0] for i in range(len(asc_segs) - 1))
                seq_len = (seq_lengths or {}).get(seq_id) or region_lengths.get(seq_id)
                touches_both_ends = bool(
                    has_gap
                    and seq_len
                    and seq_len > 0
                    and asc_segs[0][0] == 0
                    and asc_segs[-1][1] == seq_len
                    and not (feat.is_partial_start and feat.is_partial_end)
                )

                is_p_5p_f = feat.is_partial_end if feat.strand == -1 else feat.is_partial_start

                def _gff_segs_ok(
                    ordered_segs: List[Tuple[int, int, int]],
                    is_p_5p: bool = is_p_5p_f,
                ) -> bool:
                    cp = ordered_segs[0][2] % 3
                    if not is_p_5p and cp != 0:
                        return False
                    for idx_o in range(len(ordered_segs) - 1):
                        ps, pe, _ = ordered_segs[idx_o]
                        cp = (3 - ((max(0, pe - ps) - cp) % 3)) % 3
                        if (ordered_segs[idx_o + 1][2] % 3) != cp:
                            return False
                    return True

                had_wrap_order = False
                if has_gap:
                    if feat.strand == 1:
                        drops = [i for i in range(len(segs) - 1) if segs[i][0] > segs[i + 1][0]]
                        if len(drops) == 1:
                            if feat.origin_wrapped or circular or touches_both_ends:
                                had_wrap_order = True
                            elif not (feat.is_partial_start and feat.is_partial_end):
                                if feat.feature_type == "CDS" and _gff_segs_ok(asc_segs) and not _gff_segs_ok(segs):
                                    had_wrap_order = False
                                else:
                                    had_wrap_order = True
                    else:
                        rises = [i for i in range(len(segs) - 1) if segs[i][0] < segs[i + 1][0]]
                        if len(rises) == 1 and any(
                            segs[i][0] > segs[i + 1][0] for i in range(len(segs) - 1)
                        ):
                            if feat.origin_wrapped or circular or touches_both_ends:
                                had_wrap_order = True
                            elif not (feat.is_partial_start and feat.is_partial_end):
                                if (
                                    feat.feature_type == "CDS"
                                    and _gff_segs_ok(list(reversed(asc_segs)))
                                    and not _gff_segs_ok(segs)
                                ):
                                    had_wrap_order = False
                                else:
                                    had_wrap_order = True
                        elif touches_both_ends and len(segs) == 2 and segs == asc_segs:
                            lin_ok = feat.feature_type == "CDS" and _gff_segs_ok(list(reversed(asc_segs)))
                            if not lin_ok:
                                had_wrap_order = True
                if not had_wrap_order:
                    segs = asc_segs
                feat.sub_locations = [(s, e) for s, e, _ in segs]
                feat.sub_phases = [ph for _, _, ph in segs]
                feat.start = asc_segs[0][0]
                feat.end = max(e for _, e, _ in asc_segs)
                is_wrapped = bool(
                    feat.origin_wrapped
                    or had_wrap_order
                    or (
                        seq_len
                        and seq_len > 0
                        and is_origin_wrapped_feature(feat, seq_len=seq_len, circular=circular)
                    )
                )
                if (
                    not is_wrapped
                    and feat.feature_type == "CDS"
                    and has_gap
                    and not (feat.is_partial_start and feat.is_partial_end)
                    and (circular or touches_both_ends or (not feat.is_partial_start and not feat.is_partial_end))
                ):
                    lin_segs = list(reversed(asc_segs)) if feat.strand == -1 else asc_segs
                    if not _gff_segs_ok(lin_segs):
                        for k_rot in range(1, len(asc_segs)):
                            rot_p = asc_segs[k_rot:] + asc_segs[:k_rot]
                            rot_o = list(reversed(rot_p)) if feat.strand == -1 else rot_p
                            if _gff_segs_ok(rot_o):
                                is_wrapped = True
                                break
                if is_wrapped:
                    feat.origin_wrapped = True
                    feat.phase = resolve_feature_bio_5p_phase(
                        feat, seq_len=seq_len, circular=True
                    )
                else:
                    feat.phase = segs[-1][2] if feat.strand == -1 else segs[0][2]
            else:
                feat.start, feat.end, feat.phase = segs[0]
                feat.sub_phases = []
            for fid in feat.qualifiers.get("ID", []):
                if fid and fid not in id_map:
                    id_map[fid] = feat
            seq_feats.append(feat)

        # Resolve Parent hierarchy to inherit missing gene/Name/locus_tag from ancestors
        for feat in seq_feats:
            queue = list(feat.qualifiers.get("Parent", []))
            visited: Set[str] = set()
            while queue:
                pid = queue.pop(0)
                if not pid or pid in visited:
                    continue
                visited.add(pid)
                parent_feat = id_map.get(pid)
                if parent_feat is None:
                    continue
                for inherit_key in ("gene", "Name", "locus_tag"):
                    if inherit_key not in feat.qualifiers and inherit_key in parent_feat.qualifiers:
                        feat.qualifiers[inherit_key] = list(parent_feat.qualifiers[inherit_key])
                queue.extend(parent_feat.qualifiers.get("Parent", []))

        features_by_seq[seq_id] = seq_feats

    return features_by_seq


def write_fasta(
    records: List[ViralRecord],
    filepath: Union[str, Path],
    line_width: int = 80,
    include_description: bool = False,
) -> None:
    """
    Writes a list of ViralRecord objects to a FASTA file.
    By default omits description text from the FASTA header so sequence IDs
    match Column 1 (seqid) of paired GFF3 files in Geneious and other viewers.
    """
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for r in records:
            desc_part = f" {r.description}" if (include_description and r.description) else ""
            f.write(f">{r.id}{desc_part}\n")
            seq = r.seq
            for i in range(0, len(seq), line_width):
                f.write(seq[i:i + line_width] + "\n")


def _format_gb_interval(s: int, e: int, p_start: bool, p_end: bool) -> str:
    ps = "<" if p_start else ""
    pe = ">" if p_end else ""
    if s == e:
        pos = max(1, s)
        return f"{ps}{pos}^{pe}{pos + 1}"
    return f"{ps}{s + 1}..{pe}{e}"


def _format_gb_location_lines(feat_type: str, loc_body: str) -> str:
    prefix = f"     {feat_type:<15} "
    if len(loc_body) <= 59:
        return f"{prefix}{loc_body}\n"

    lines_out: List[str] = []
    curr = ""
    parts = loc_body.split(",")
    for idx, part in enumerate(parts):
        token = part + ("," if idx < len(parts) - 1 else "")
        if not curr:
            curr = token
        elif len(curr) + len(token) <= 59:
            curr += token
        else:
            lines_out.append(curr)
            curr = token
    if curr:
        lines_out.append(curr)

    result = [f"{prefix}{lines_out[0]}\n"]
    for cont in lines_out[1:]:
        result.append(f"{' ' * 21}{cont}\n")
    return "".join(result)


def _format_gb_qualifier(qk: str, qv: str) -> str:
    indent = " " * 21
    val_str = str(qv).replace("\r\n", " ").replace("\r", " ").replace("\n", " ")
    if qk in _VALUELESS_GB_QUALIFIERS and val_str == "true":
        return f"{indent}/{qk}\n"
    if qk in _UNQUOTED_GB_QUALIFIERS and val_str.strip().isdigit():
        return f"{indent}/{qk}={val_str.strip()}\n"

    escaped = val_str.replace('"', '""')
    text = f'/{qk}="{escaped}"'
    if len(text) <= 59:
        return f"{indent}{text}\n"

    if qk == "translation":
        return "".join(f"{indent}{text[i:i + 59]}\n" for i in range(0, len(text), 59))

    lines_out: List[str] = []
    curr = ""
    for token in text.split(" "):
        if not curr:
            if len(token) <= 59:
                curr = token
            else:
                while len(token) > 59:
                    lines_out.append(f"{indent}{token[:59]}\n")
                    token = token[59:]
                curr = token
        elif len(curr) + 1 + len(token) <= 59:
            curr += " " + token
        else:
            lines_out.append(f"{indent}{curr}\n")
            if len(token) <= 59:
                curr = token
            else:
                while len(token) > 59:
                    lines_out.append(f"{indent}{token[:59]}\n")
                    token = token[59:]
                curr = token
    if curr:
        lines_out.append(f"{indent}{curr}\n")
    return "".join(lines_out)


def write_genbank(
    records: List[ViralRecord],
    filepath: Union[str, Path],
    ungapped: bool = False,
    overlap_mode: Optional[str] = None,
    priority_genes: Optional[Sequence[str]] = None,
    circular: bool = False,
    block_mode: Optional[str] = None,
) -> None:
    """
    Writes ViralRecord objects to a GenBank multi-record file.
    Preserves and outputs features formatted precisely for Geneious compatibility.
    """
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    now = datetime.now()
    date_str = f"{now.day:02d}-{_GENBANK_MONTHS[now.month - 1]}-{now.year:04d}"

    with open(path, "w", encoding="utf-8") as f:
        for r in records:
            aln_to_raw: Optional[List[int]] = None
            if ungapped and "-" in r.seq:
                aln_to_raw = [0] * (len(r.seq) + 1)
                raw_cnt = 0
                for idx, ch in enumerate(r.seq):
                    aln_to_raw[idx] = raw_cnt
                    if ch != "-":
                        raw_cnt += 1
                aln_to_raw[len(r.seq)] = raw_cnt
                seq_out = r.seq.replace("-", "")
            else:
                seq_out = r.seq

            seq_len = len(seq_out)
            locus_name = (r.name or r.id)[:16].ljust(16)
            is_circular_locus = (
                bool(circular)
                or ("circular" in r.metadata.get("LOCUS", "").lower().split())
                or any(feat.origin_wrapped for feat in r.features)
            )
            topology_str = "circular" if is_circular_locus else "linear  "
            f.write(f"LOCUS       {locus_name} {str(seq_len).rjust(11)} bp    RNA     {topology_str} VRL {date_str}\n")
            f.write(f"DEFINITION  {r.description or r.name or r.id}\n")
            f.write(f"ACCESSION   {r.id}\n")
            f.write(f"VERSION     {r.id}.1\n")
            f.write("KEYWORDS    .\n")
            f.write(f"SOURCE      {r.metadata.get('organism', 'Viral isolate')}\n")
            f.write(f"  ORGANISM  {r.metadata.get('organism', 'Viruses')}\n")
            if overlap_mode or block_mode:
                meta_parts: List[str] = []
                if overlap_mode:
                    meta_parts.append(f"overlap_mode={overlap_mode}")
                if block_mode:
                    meta_parts.append(f"block_mode={block_mode}")
                pg_clean = [str(g).strip() for g in (priority_genes or []) if str(g).strip()]
                if pg_clean:
                    meta_parts.append(f"priority_genes={','.join(pg_clean)}")
                comment_body = f"Smart-Align: {'; '.join(meta_parts)};"
                prefix = "COMMENT     "
                while comment_body:
                    chunk = comment_body[:68]
                    if len(comment_body) > 68:
                        split_at = max(chunk.rfind(" "), chunk.rfind(","))
                        if split_at > 20:
                            chunk = comment_body[: split_at + 1].rstrip()
                            comment_body = comment_body[split_at + 1 :].lstrip()
                        else:
                            comment_body = comment_body[68:]
                    else:
                        comment_body = ""
                    f.write(f"{prefix}{chunk}\n")
                    prefix = "            "
            f.write("FEATURES             Location/Qualifiers\n")

            # Source feature
            f.write(f"     source          1..{seq_len}\n")
            f.write(_format_gb_qualifier("organism", r.metadata.get("organism", "Viral isolate")))
            f.write(_format_gb_qualifier("mol_type", "genomic RNA"))

            # User/annotated features
            for feat in r.features:
                if feat.feature_type == "source":
                    continue

                orig_subs = list(feat.sub_locations) if feat.sub_locations else [(feat.start, feat.end)]
                mapped_subs: List[Tuple[int, int]] = []
                for orig_s, orig_e in orig_subs:
                    if aln_to_raw is not None:
                        ms = aln_to_raw[max(0, min(orig_s, len(r.seq)))]
                        me = aln_to_raw[max(0, min(orig_e, len(r.seq)))]
                    else:
                        ms, me = orig_s, orig_e

                    if orig_s < orig_e:
                        if ms >= me:
                            continue
                        mapped_subs.append((ms, me))
                    else:
                        if 1 <= ms <= seq_len - 1:
                            mapped_subs.append((ms, ms))

                if not mapped_subs:
                    continue

                # Build location string (1-based)
                if len(mapped_subs) > 1:
                    is_wrapped = is_origin_wrapped_feature(
                        feat, seq_len=len(r.seq), circular=is_circular_locus
                    )
                    if is_wrapped:
                        if len(mapped_subs) == len(orig_subs):
                            bio_ord = bio_order_indices(
                                feat, seq_len=len(r.seq), circular=is_circular_locus
                            )
                            idx_seq = reversed(bio_ord) if feat.strand == -1 else bio_ord
                            mapped_subs = [mapped_subs[idx_b] for idx_b in idx_seq]
                        else:
                            mapped_subs = plus_wrap_order(mapped_subs, strand=feat.strand)
                    elif feat.strand == -1:
                        mapped_subs = sorted(mapped_subs, key=lambda x: (x[0], x[1]))
                    loc_parts = []
                    n_subs = len(mapped_subs)
                    for sub_i, (s, e) in enumerate(mapped_subs):
                        ps = feat.is_partial_start if sub_i == 0 else False
                        pe = feat.is_partial_end if sub_i == n_subs - 1 else False
                        loc_parts.append(_format_gb_interval(s, e, ps, pe))
                    loc_body = f"join({','.join(loc_parts)})"
                else:
                    s, e = mapped_subs[0]
                    loc_body = _format_gb_interval(s, e, feat.is_partial_start, feat.is_partial_end)

                if feat.strand == -1:
                    loc_body = f"complement({loc_body})"

                gb_feat_type = re.sub(r"\s+", "_", feat.feature_type.strip())[:15] or "misc_feature"
                f.write(_format_gb_location_lines(gb_feat_type, loc_body))

                eff_phase = resolve_feature_bio_5p_phase(
                    feat, seq_len=len(r.seq), circular=is_circular_locus
                )
                if feat.feature_type == "CDS" and eff_phase in (1, 2) and "codon_start" not in feat.qualifiers:
                    f.write(_format_gb_qualifier("codon_start", str(eff_phase + 1)))

                for qk, qvals in feat.qualifiers.items():
                    for qv in qvals:
                        f.write(_format_gb_qualifier(qk, qv))

            # ORIGIN section
            f.write("ORIGIN\n")
            seq = seq_out.lower()
            for i in range(0, len(seq), 60):
                line_seq = seq[i:i + 60]
                blocks = [line_seq[j:j + 10] for j in range(0, len(line_seq), 10)]
                pos_str = str(i + 1).rjust(9)
                f.write(f"{pos_str} {' '.join(blocks)}\n")

            f.write("//\n")


def write_gff3(records: List[ViralRecord], filepath: Union[str, Path], circular: bool = False) -> None:
    """
    Writes ViralRecord features to a standard GFF3 file.
    Supports discontinuous join(...) features (such as ribosomal slippage) via shared ID attributes
    and cumulative phase propagation across multi-segment CDS features.
    """
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write("##gff-version 3\n")
        for r in records:
            seq_len = len(r.seq)
            is_circular_r = (
                bool(circular)
                or ("circular" in r.metadata.get("LOCUS", "").lower().split())
                or any(feat.origin_wrapped for feat in r.features)
            )
            escaped_seqid = _gff3_escape_seqid(r.id)
            f.write(f"##sequence-region {escaped_seqid} 1 {seq_len}\n")

            non_source_feats = []
            for feat in r.features:
                if feat.feature_type == "source" or seq_len <= 0:
                    continue
                if feat.sub_locations and len(feat.sub_locations) > 1:
                    if not any(0 <= s < seq_len and e > s for s, e in feat.sub_locations):
                        continue
                elif feat.end <= feat.start or feat.start < 0 or feat.start >= seq_len:
                    continue
                non_source_feats.append(feat)

            id_remap: Dict[str, str] = {}
            assigned_ids: List[str] = []
            for feat_idx, feat in enumerate(non_source_feats):
                new_id = f"{r.id}_{feat.feature_type}_{feat_idx + 1}"
                assigned_ids.append(new_id)
                for old_id in feat.qualifiers.get("ID", []):
                    if old_id and old_id not in id_remap:
                        id_remap[old_id] = new_id

            for feat, feat_id in zip(non_source_feats, assigned_ids):
                strand_char = "-" if feat.strand == -1 else "+"
                phase_char = str(feat.phase) if feat.feature_type == "CDS" else "."
                is_wrapped_f = is_origin_wrapped_feature(
                    feat, seq_len=seq_len, circular=is_circular_r
                )
                attrs = [f"ID={_gff3_escape_attr(feat_id)}"]
                if feat.gene_name:
                    attrs.append(f"Name={_gff3_escape_attr(feat.gene_name)}")
                if feat.is_partial_start and "partial_start" not in feat.qualifiers:
                    attrs.append("partial_start=true")
                if feat.is_partial_end and "partial_end" not in feat.qualifiers:
                    attrs.append("partial_end=true")
                if is_wrapped_f and "origin_wrapped" not in feat.qualifiers:
                    attrs.append("origin_wrapped=true")
                for k, vals in feat.qualifiers.items():
                    if k in ("ID", "Name"):
                        continue
                    if k == "Parent":
                        remapped_vals = [id_remap.get(v, v) for v in vals]
                        encoded_vals = [_gff3_escape_attr(v) for v in remapped_vals]
                    else:
                        encoded_vals = [_gff3_escape_attr(v) for v in vals]
                    if encoded_vals:
                        attrs.append(f"{_gff3_escape_attr(k)}={','.join(encoded_vals)}")
                attr_str = ";".join(attrs)

                if feat.sub_locations and len(feat.sub_locations) > 1:
                    subs = list(feat.sub_locations)
                    n_subs = len(subs)
                    ordered_indices = bio_order_indices(
                        feat, seq_len=seq_len, circular=is_circular_r or is_wrapped_f
                    )
                    seg_phases = ["."] * n_subs
                    curr_phase = resolve_feature_bio_5p_phase(
                        feat, seq_len=seq_len, circular=is_circular_r or is_wrapped_f
                    )
                    for idx in ordered_indices:
                        sub_s, sub_e = subs[idx]
                        if feat.feature_type == "CDS":
                            seg_phases[idx] = str(curr_phase)
                            if r.seq and 0 <= sub_s <= sub_e <= len(r.seq):
                                seg_slice = r.seq[sub_s:sub_e]
                                seg_len = len(seg_slice) - seg_slice.count("-")
                            else:
                                seg_len = max(0, sub_e - sub_s)
                            curr_phase = (3 - ((seg_len - curr_phase) % 3)) % 3
                        else:
                            seg_phases[idx] = "."

                    for sub_i, (sub_s, sub_e) in enumerate(subs):
                        if sub_s < 0 or sub_s >= seq_len or sub_e <= sub_s:
                            continue
                        s1 = sub_s + 1
                        e1 = min(seq_len, max(s1, sub_e))
                        f.write(
                            f"{escaped_seqid}\tsmart-align\t{feat.feature_type}\t{s1}\t{e1}\t.\t{strand_char}\t{seg_phases[sub_i]}\t{attr_str}\n"
                        )
                else:
                    start_1 = feat.start + 1
                    end_1 = min(seq_len, max(start_1, feat.end))
                    f.write(
                        f"{escaped_seqid}\tsmart-align\t{feat.feature_type}\t{start_1}\t{end_1}\t.\t{strand_char}\t{phase_char}\t{attr_str}\n"
                    )


def _clean_block_label(block_name: str) -> str:
    """Strips trailing coordinate numbers from a block name for cleaner display."""
    parts = block_name.rsplit("_", 2)
    if len(parts) == 3 and parts[1].isdigit() and parts[2].isdigit():
        return parts[0]
    return block_name


def _format_geneious_annotation_xml(
    description: str,
    ann_type: str,
    intervals: List[Tuple[int, int, str, bool, bool]],
    qualifiers: List[Tuple[str, str]],
) -> str:
    """
    Formats a single Geneious <annotation> XML element.
    Each interval is (min_1based, max_1based, direction, begins_before, ends_after).
    """
    iv_xml_parts: List[str] = []
    for min_idx, max_idx, direction, begins_before, ends_after in intervals:
        attrs = []
        if begins_before:
            attrs.append('beginsBeforeMinimumIndex="true"')
        if ends_after:
            attrs.append('endsAfterMaximumIndex="true"')
        attr_str = (" " + " ".join(attrs)) if attrs else ""
        iv_xml_parts.append(
            f"<interval{attr_str}>"
            f"<minimumIndex>{min_idx}</minimumIndex>"
            f"<maximumIndex>{max(min_idx, max_idx)}</maximumIndex>"
            f"<direction>{_xml_escape(direction)}</direction>"
            f"</interval>"
        )
    intervals_xml = "<intervals>" + "".join(iv_xml_parts) + "</intervals>"

    if qualifiers:
        q_parts = [
            f"<qualifier><name>{_xml_escape(k)}</name><value>{_xml_escape(v)}</value></qualifier>"
            for k, v in qualifiers
        ]
        qualifiers_xml = "<qualifiers>" + "".join(q_parts) + "</qualifiers>"
    else:
        qualifiers_xml = "<qualifiers />"

    return (
        f"<annotation>"
        f"<description>{_xml_escape(description)}</description>"
        f"<type>{_xml_escape(ann_type)}</type>"
        f"{intervals_xml}"
        f"{qualifiers_xml}"
        f"</annotation>"
    )


def write_geneious(
    records: List[ViralRecord],
    filepath: Union[str, Path],
    aligned_blocks: Optional[List[AlignedBlock]] = None,
    alignment_name: Optional[str] = None,
    per_seq_annotations: bool = False,
    circular: bool = False,
) -> None:
    """
    Writes aligned ViralRecord objects and Smart-Align block annotations to a native
    Geneious Prime (.geneious) archive containing a DefaultAlignmentDocument.

    Importing this single file into Geneious Prime creates a full Multiple Sequence
    Alignment with:
      1. All aligned sequences and their '-' gaps intact,
      2. All per-sequence CDS / gene / UTR / ribosomal_slippage (join) annotations
         attached directly to the sequences, and
      3. Consensus Smart-Align Block annotations ('Smart-Align: Codon MSA' and
         'Smart-Align: Nucleotide MSA'), plus optional per-sequence block annotations
         when per_seq_annotations=True.
    """
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    doc_name = alignment_name or path.stem
    now_ms = int(time.time() * 1000)
    is_circular_doc = circular or any(
        ("circular" in r.metadata.get("LOCUS", "").lower().split())
        or any(feat.origin_wrapped for feat in r.features)
        for r in records
    )

    num_seqs = len(records)
    aln_len = len(records[0].seq) if records else 0
    ungapped_lengths = [len(r.seq.replace("-", "")) for r in records]
    total_nt = sum(ungapped_lengths)
    min_seq_len = min(ungapped_lengths) if ungapped_lengths else 0
    total_gc = 0
    seq_upper_list: List[str] = []
    for r in records:
        su = r.seq.upper()
        seq_upper_list.append(su)
        total_gc += su.count("G") + su.count("C")
    gc_percent = (100.0 * total_gc / total_nt) if total_nt > 0 else 0.0
    mean_coverage = (total_nt / aln_len) if aln_len > 0 else 0.0

    seq_xml_parts: List[str] = []
    for r, seq_upper in zip(records, seq_upper_list):
        gc_count = seq_upper.count("G") + seq_upper.count("C")
        at_count = seq_upper.count("A") + seq_upper.count("T") + seq_upper.count("U")
        gap_count = seq_upper.count("-")

        ann_xml_list: List[str] = []

        # 1. Native / lifted-over biological features on this sequence
        for feat in r.features:
            if feat.feature_type == "source":
                continue

            direction = "rightToLeft" if feat.strand == -1 else "leftToRight"
            is_wrapped_f = is_origin_wrapped_feature(
                feat, seq_len=len(r.seq), circular=is_circular_doc
            )
            if feat.sub_locations and len(feat.sub_locations) > 1:
                iv_tuples: List[Tuple[int, int, str, bool, bool]] = []
                bio_ord = bio_order_indices(
                    feat, seq_len=len(r.seq), circular=is_circular_doc or is_wrapped_f
                )
                idx_seq = list(reversed(bio_ord)) if feat.strand == -1 else list(bio_ord)
                ordered_subs = [feat.sub_locations[i] for i in idx_seq]
                n_subs = len(ordered_subs)
                for idx, (sub_s, sub_e) in enumerate(ordered_subs):
                    iv_tuples.append(
                        (
                            sub_s + 1,
                            max(sub_s + 1, sub_e),
                            direction,
                            feat.is_partial_start if idx == 0 else False,
                            feat.is_partial_end if idx == n_subs - 1 else False,
                        )
                    )
            else:
                iv_tuples = [
                    (
                        feat.start + 1,
                        max(feat.start + 1, feat.end),
                        direction,
                        feat.is_partial_start,
                        feat.is_partial_end,
                    )
                ]

            quals: List[Tuple[str, str]] = []
            has_codon_start = False
            for qk, qvals in feat.qualifiers.items():
                if qk == "codon_start":
                    has_codon_start = True
                for qv in qvals:
                    quals.append((qk, qv))
            if feat.feature_type == "CDS" and not has_codon_start:
                eff_phase = resolve_feature_bio_5p_phase(
                    feat, seq_len=len(r.seq), circular=is_circular_doc or is_wrapped_f
                )
                quals.insert(0, ("codon_start", str(eff_phase + 1)))

            label = feat.gene_name or feat.feature_type
            ann_xml_list.append(
                _format_geneious_annotation_xml(
                    description=label,
                    ann_type=feat.feature_type,
                    intervals=iv_tuples,
                    qualifiers=quals,
                )
            )

        # 2. Per-sequence Smart-Align Partition Block annotations (opt-in)
        if aligned_blocks and per_seq_annotations:
            col_offset = 0
            for b in aligned_blocks:
                b_start = col_offset
                b_end = col_offset + b.aligned_length
                col_offset = b_end

                seq_slice = b.aligned_seqs.get(r.id, "")
                nt_bases = seq_slice.replace("-", "")
                if not nt_bases:
                    continue

                lead_gaps = len(seq_slice) - len(seq_slice.lstrip("-"))
                trail_pos = len(seq_slice.rstrip("-"))
                seq_s1 = b_start + lead_gaps + 1
                seq_e1 = b_start + trail_pos
                if seq_e1 < seq_s1:
                    continue

                b_short = _clean_block_label(b.name)
                metrics = b.metrics or {}
                fs_list = metrics.get("frameshifted_sequences", [])
                is_codon_block = b.block_type == "CDS" or (
                    b.block_type == "CDS_OVERLAP" and not metrics.get("codon_fallback")
                )
                if is_codon_block:
                    ann_type = "Smart-Align: Codon MSA"
                    if r.id in fs_list:
                        desc = f"{b_short} [Frameshift Rescue -> Codon Profile]"
                        method = "Frameshift-repaired codon alignment (Case 3 frameshift)"
                    elif b.block_type == "CDS_OVERLAP":
                        desc = f"{b_short} [Overlap Codon MSA]"
                        method = "AA Translation (Priority Frame) -> MAFFT -> Exact Codon Triplet Back-Translation"
                    else:
                        desc = f"{b_short} [Codon MSA]"
                        method = "AA Translation -> MAFFT -> Exact Codon Triplet Back-Translation"
                    dir_str = "rightToLeft" if b.strand == -1 else "leftToRight"
                else:
                    ann_type = "Smart-Align: Nucleotide MSA"
                    desc = f"{b_short} [Nuc MSA]"
                    method = "Nucleotide Iterative Refinement MSA (MAFFT)"
                    dir_str = "none"

                block_quals = [
                    ("alignment_method", method),
                    ("block_name", b.name),
                    ("alignment_columns", f"{b_start + 1}..{b_end}"),
                    ("sequence_nt_length", f"{len(nt_bases)} bp"),
                ]
                if b.block_type == "CDS_OVERLAP":
                    if metrics.get("priority_gene"):
                        block_quals.append(("priority_gene", str(metrics["priority_gene"])))
                    if metrics.get("overlapping_genes"):
                        block_quals.append(("overlapping_genes", ", ".join(metrics["overlapping_genes"])))
                ann_xml_list.append(
                    _format_geneious_annotation_xml(
                        description=desc,
                        ann_type=ann_type,
                        intervals=[(seq_s1, seq_e1, dir_str, False, False)],
                        qualifiers=block_quals,
                    )
                )

        seq_attrs = [
            f'cachedCountGC="{gc_count}"',
            f'cachedCountAT="{at_count}"',
        ]
        if ann_xml_list:
            seq_attrs.append('annotationsRevision="1"')
        seq_attrs.append('charSequenceValidated="true"')
        if gap_count > 0:
            seq_attrs.append(f'validatedCharSequenceGapCount="{gap_count}"')
        seq_attrs.append('type="DefaultNucleotideSequence"')

        anns_block = (
            "<sequenceAnnotations>" + "".join(ann_xml_list) + "</sequenceAnnotations>"
            if ann_xml_list
            else ""
        )
        seq_xml_parts.append(
            f"<seq {' '.join(seq_attrs)}>"
            f'<created type="date">{now_ms}</created>'
            f"<name>{_xml_escape(r.id)}</name>"
            f"<description>{_xml_escape(r.description or r.name or r.id)}</description>"
            f"{anns_block}"
            f"<charSequence>{_xml_escape(r.seq)}</charSequence>"
            f"</seq>"
        )

    # 3. Consensus-level Smart-Align Partition Block annotations
    consensus_ann_list: List[str] = []
    if aligned_blocks:
        col_offset = 0
        for b in aligned_blocks:
            b_start = col_offset
            b_end = col_offset + b.aligned_length
            col_offset = b_end
            if b.aligned_length <= 0:
                continue

            b_short = _clean_block_label(b.name)
            metrics = b.metrics or {}
            fs_list = metrics.get("frameshifted_sequences", [])
            is_codon_block = b.block_type == "CDS" or (
                b.block_type == "CDS_OVERLAP" and not metrics.get("codon_fallback")
            )
            if is_codon_block:
                ann_type = "Smart-Align: Codon MSA"
                if b.block_type == "CDS_OVERLAP":
                    desc = f"{b_short} [Overlap Codon MSA]"
                    method = "AA Translation (Priority Frame) -> MAFFT -> Exact Codon Triplet Back-Translation"
                else:
                    desc = f"{b_short} [Codon MSA]"
                    method = "AA Translation -> MAFFT -> Exact Codon Triplet Back-Translation"
                dir_str = "rightToLeft" if b.strand == -1 else "leftToRight"
            else:
                ann_type = "Smart-Align: Nucleotide MSA"
                desc = f"{b_short} [Nuc MSA]"
                method = "Nucleotide Iterative Refinement MSA (MAFFT)"
                dir_str = "none"

            c_quals = [
                ("alignment_method", method),
                ("block_name", b.name),
                ("aligned_length", f"{b.aligned_length} bp"),
                ("block_type", b.block_type),
                ("prefix_cols", str(int(metrics.get("prefix_cols", 0)))),
                ("suffix_cols", str(int(metrics.get("suffix_cols", 0)))),
            ]
            c4_cols = metrics.get("case4_insertion_cols") or []
            if c4_cols:
                c_quals.append(("case4_insertion_cols", ",".join(str(int(c)) for c in c4_cols)))
            if metrics.get("codon_fallback"):
                c_quals.append(("codon_fallback", str(metrics["codon_fallback"])))
            if b.block_type == "CDS_OVERLAP" or metrics.get("priority_gene"):
                if metrics.get("priority_gene"):
                    c_quals.append(("priority_gene", str(metrics["priority_gene"])))
                if metrics.get("overlapping_genes"):
                    c_quals.append(("overlapping_genes", ", ".join(metrics["overlapping_genes"])))
            if fs_list:
                c_quals.append(("frameshift_rescue_sequences", ", ".join(fs_list)))

            consensus_ann_list.append(
                _format_geneious_annotation_xml(
                    description=desc,
                    ann_type=ann_type,
                    intervals=[(b_start + 1, b_end, dir_str, False, False)],
                    qualifiers=c_quals,
                )
            )

    consensus_block = (
        "<annotationsOnConsensus>" + "".join(consensus_ann_list) + "</annotationsOnConsensus>"
        if consensus_ann_list
        else ""
    )

    seq_names_preview = ", ".join(r.id for r in records[:5])
    if len(records) > 5:
        seq_names_preview += ", ..."
    doc_desc = f"Smart-Align codon-aware alignment of {num_seqs} sequences ({aln_len} bp): {seq_names_preview}"

    xml_content = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<geneious version="{_GENEIOUS_APP_VERSION}">\n'
        f'<versions version="{_GENEIOUS_APP_VERSION}" minimumVersion="{_GENEIOUS_MIN_VERSION}"/>\n'
        '<geneiousDocument class="com.biomatters.geneious.publicapi.implementations.DefaultAlignmentDocument" '
        f'version="1.3-11" revisionNumber="0" geneiousVersion="{_GENEIOUS_APP_VERSION}" geneiousVersionMinimum="{_GENEIOUS_MIN_VERSION}" '
        f'PluginDocument_FormatLastChanged="{_GENEIOUS_MIN_VERSION}" PluginDocument_FormatLastExtended="8.1" '
        'PluginDocument_OldestVersionSerializableTo="6.0" isReferenceOnly="false">'
        "<hiddenFields>"
        f'<nucleotidesCount type="long">{total_nt}</nucleotidesCount>'
        '<proteinSequenceWithMatesCount type="int">0</proteinSequenceWithMatesCount>'
        '<nucleotideSequenceWithMatesCount type="int">0</nucleotideSequenceWithMatesCount>'
        '<nucleotideSequenceWithQualityCount type="int">0</nucleotideSequenceWithQualityCount>'
        f'<cache_urn type="urn">urn:local:smartalign:{now_ms}</cache_urn>'
        f"<description>{_xml_escape(doc_desc)}</description>"
        f'<maximumSequenceLength type="int">{aln_len}</maximumSequenceLength>'
        '<hasAnyReadsMappedToMultipleLocations type="boolean">false</hasAnyReadsMappedToMultipleLocations>'
        "<cache_plugin_document_urn></cache_plugin_document_urn>"
        '<proteinSequenceCount type="int">0</proteinSequenceCount>'
        f"<cache_name>{_xml_escape(doc_name)}</cache_name>"
        f'<cache_created type="date">{now_ms}</cache_created>'
        f'<nucleotideSequenceCount type="int">{num_seqs}</nucleotideSequenceCount>'
        f'<minimumSequenceLength type="int">{min_seq_len}</minimumSequenceLength>'
        '<trimmedSequencesCount type="int">0</trimmedSequencesCount>'
        "</hiddenFields>"
        "<fields>"
        f'<number_of_sequences type="int">{num_seqs}</number_of_sequences>'
        f'<meanCoverage type="double">{mean_coverage:.4f}</meanCoverage>'
        '<referenceSequenceIndex type="int">-1</referenceSequenceIndex>'
        "<referenceSequenceName></referenceSequenceName>"
        '<freeEndGaps type="boolean">true</freeEndGaps>'
        f'<sequence_length type="int">{aln_len}</sequence_length>'
        f"<topology>{'circular' if is_circular_doc else 'linear'}</topology>"
        f'<gcPercent decimalPlacesDisplayed="1" type="percent">{gc_percent}</gcPercent>'
        '<referenceSequenceLength type="int">0</referenceSequenceLength>'
        f'<modified_date type="date">{now_ms}</modified_date>'
        "</fields>"
        "<originalElement>"
        "<DefaultAlignmentDocument>"
        f"<date>{now_ms}</date>"
        "<alphabet>NUCLEOTIDE</alphabet>"
        f"<name>{_xml_escape(doc_name)}</name>"
        "<sequences>"
        + "".join(seq_xml_parts)
        + "</sequences>"
        f'<pairedReads numberOfSequences="{num_seqs}" numberOfSequencesWithMates="0" />'
        + consensus_block
        + "</DefaultAlignmentDocument>"
        "</originalElement>"
        '<additionalXml perUser="true" />'
        '<additionalXml perUser="false" />'
        "</geneiousDocument>\n"
        "</geneious>\n"
    )

    entry_name = f"{path.stem}.geneious"
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(entry_name, xml_content.encode("utf-8"))


QC_TSV_COLUMNS: Tuple[str, ...] = (
    "record_id",
    "block_name",
    "block_type",
    "gene_name",
    "ref_start",
    "ref_end",
    "seq_start",
    "seq_end",
    "seq_nt_len",
    "completeness",
    "internal_stops",
    "frameshift_count",
    "pct_n",
    "liftover_identity",
    "boundary_source",
    "boundary_delta_5p",
    "boundary_delta_3p",
    "liftover_delta_5p",
    "liftover_delta_3p",
    "overrun_trimmed_nt",
    "classification",
    "outlier_flags",
    "flipped",
    "rotation_offset",
    "segment_id",
)


def write_qc_tsv(qc_records: List[Dict[str, Any]], filepath: Union[str, Path]) -> None:
    """Writes the 25-column rectangular per-(record, coding_block) QC TSV."""
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(QC_TSV_COLUMNS) + "\n")
        for row in qc_records:
            vals: List[str] = []
            for col in QC_TSV_COLUMNS:
                v = row.get(col)
                if col in ("completeness", "pct_n", "liftover_identity"):
                    vals.append(f"{float(v if v is not None else 0.0):.2f}")
                elif col == "flipped":
                    if isinstance(v, bool):
                        vals.append("true" if v else "false")
                    elif v is None:
                        vals.append("false")
                    else:
                        vals.append(str(v).strip().lower())
                elif col == "rotation_offset":
                    vals.append(str(int(v) if v is not None else 0))
                elif v is None:
                    vals.append("NA")
                else:
                    vals.append(str(v).replace("\t", " ").replace("\n", " "))
            fh.write("\t".join(vals) + "\n")


BLOCKS_TSV_COLUMNS: Tuple[str, ...] = (
    "block_name",
    "block_type",
    "strand",
    "reading_frame",
    "ref_start",
    "ref_end",
    "aln_start",
    "aln_end",
    "aln_length",
    "prefix_cols",
    "suffix_cols",
    "stop_cols",
    "nt_identity",
    "priority_gene",
    "codon_fallback",
    "case4_insertion_cols",
)


def _compute_block_nt_identity(aligned_seqs: Dict[str, str]) -> float:
    seqs = [s for s in aligned_seqs.values() if s.replace("-", "")]
    if len(seqs) < 2 or not seqs[0]:
        return 100.0
    matches = 0
    comparisons = 0
    for col in zip(*seqs):
        counts = Counter(col)
        m = len(col) - counts.pop("-", 0)
        if m >= 2:
            comparisons += m * (m - 1) // 2
            for cnt in counts.values():
                if cnt >= 2:
                    matches += cnt * (cnt - 1) // 2
    return (100.0 * matches / comparisons) if comparisons > 0 else 100.0


def _get_block_nt_identity(block: AlignedBlock) -> float:
    metrics = block.metrics
    if isinstance(metrics, dict) and "_cached_nt_identity" in metrics:
        return float(metrics["_cached_nt_identity"])
    val = _compute_block_nt_identity(block.aligned_seqs)
    if isinstance(metrics, dict):
        metrics["_cached_nt_identity"] = val
    return val


_MANIFEST_EXCLUDE_STATUSES = frozenset(
    {
        "ABSENT",
        "DEGRADED",
        "FRAMESHIFT",
        "FRAMESHIFT_REPAIRED",
        "SKIPPED",
        "LIFTOVER_FAILED",
    }
)


def blocks_to_table(
    blocks: Sequence[AlignedBlock],
    *,
    include_excluded: bool = False,
) -> List[Dict[str, Any]]:
    """Converts AlignedBlocks into a contiguous coordinate table."""
    rows: List[Dict[str, Any]] = []
    aln_cursor = 0
    for b in blocks:
        metrics = b.metrics or {}
        aln_start = aln_cursor
        aln_end = aln_start + b.aligned_length
        aln_cursor = aln_end
        stop_cols = metrics.get("stop_cols") or []
        c4_cols = metrics.get("case4_insertion_cols") or []
        row: Dict[str, Any] = {
            "block_name": b.name,
            "block_type": b.block_type,
            "strand": int(b.strand),
            "reading_frame": int(b.reading_frame),
            "ref_start": int(b.ref_start),
            "ref_end": int(b.ref_end),
            "aln_start": aln_start,
            "aln_end": aln_end,
            "aln_length": int(b.aligned_length),
            "prefix_cols": int(metrics.get("prefix_cols", 0)),
            "suffix_cols": int(metrics.get("suffix_cols", 0)),
            "stop_cols": ",".join(str(c) for c in stop_cols),
            "nt_identity": round(_get_block_nt_identity(b), 2),
            "priority_gene": str(metrics.get("priority_gene", "") or ""),
            "codon_fallback": str(metrics.get("codon_fallback", "") or ""),
            "case4_insertion_cols": ",".join(str(int(c)) for c in c4_cols),
        }
        if include_excluded:
            qc_per_seq = metrics.get("qc_per_seq") or {}
            excl_map = {
                rid: str(q_info.get("classification", "")).strip().upper()
                for rid, q_info in qc_per_seq.items()
                if str(q_info.get("classification", "")).strip().upper() in _MANIFEST_EXCLUDE_STATUSES
            }
            if excl_map:
                row["excluded_records"] = excl_map
        rows.append(row)
    return rows


def write_blocks_tsv(blocks: Sequence[AlignedBlock], filepath: Union[str, Path]) -> List[Dict[str, Any]]:
    """Writes block coordinate and frame metadata to a TSV file."""
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = blocks_to_table(blocks)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(BLOCKS_TSV_COLUMNS) + "\n")
        for row in rows:
            vals = []
            for col in BLOCKS_TSV_COLUMNS:
                v = row.get(col, "")
                if col == "nt_identity":
                    vals.append(f"{float(v):.2f}")
                else:
                    vals.append(str(v).replace("\t", " ").replace("\n", " "))
            fh.write("\t".join(vals) + "\n")
    return rows


def write_blocks_bed(
    blocks: Sequence[AlignedBlock],
    filepath: Union[str, Path],
    chrom: str = "reference",
) -> None:
    """Writes 0-based reference block intervals to a BED6+3 file."""
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    safe_chrom = re.sub(r"\s+", "_", chrom or "reference")
    with open(path, "w", encoding="utf-8") as fh:
        for b in blocks:
            ident = _get_block_nt_identity(b)
            score = max(0, min(1000, int(round(ident * 10))))
            strand_ch = "-" if int(b.strand) == -1 else "+"
            pri_gene = (
                str((b.metrics or {}).get("priority_gene") or "")
                .replace("\t", " ")
                .replace("\n", " ")
                .strip()
                or "."
            )
            fallback = (
                str((b.metrics or {}).get("codon_fallback") or "")
                .replace("\t", " ")
                .replace("\n", " ")
                .strip()
                or "."
            )
            fh.write(
                f"{safe_chrom}\t{int(b.ref_start)}\t{int(b.ref_end)}\t{b.name}\t{score}\t{strand_ch}"
                f"\t{b.block_type}\t{pri_gene}\t{fallback}\n"
            )


def write_nexus_partitions(
    blocks: Sequence[AlignedBlock],
    filepath: Union[str, Path],
) -> Path:
    """
    Writes IQ-TREE / RAxML-compatible NEXUS SETS partition definitions with
    complete, disjoint 1-based coverage over 1..L and codon position 1/2/3 charsets.
    """
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = blocks_to_table(blocks)

    used_names: Set[str] = set()
    charset_lines: List[str] = []

    def _unique_charset_name(raw_name: str, forbid_pos_tags: bool = False) -> str:
        clean = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw_name).strip("_") or "block"
        if forbid_pos_tags:
            clean = re.sub(r"(?i)pos([123])", r"p\1", clean)
        cand = clean
        idx = 2
        while cand in used_names:
            cand = f"{clean}_{idx}"
            idx += 1
        used_names.add(cand)
        return cand

    def _fmt_range(s: int, e: int, stride: int = 1) -> str:
        if s == e:
            return str(s)
        if stride > 1:
            return f"{s}-{e}\\{stride}"
        return f"{s}-{e}"

    def _fmt_col_list(cols: Sequence[int]) -> str:
        if not cols:
            return ""
        sorted_c = sorted(cols)
        runs: List[str] = []
        r_start = sorted_c[0]
        r_prev = sorted_c[0]
        for c in sorted_c[1:]:
            if c == r_prev + 1:
                r_prev = c
            else:
                runs.append(_fmt_range(r_start, r_prev))
                r_start = c
                r_prev = c
        runs.append(_fmt_range(r_start, r_prev))
        return " ".join(runs)

    for b, row in zip(blocks, rows):
        aln_len = int(row["aln_length"])
        if aln_len <= 0:
            continue
        c_start = int(row["aln_start"]) + 1
        c_end = int(row["aln_end"])
        btype = str(row["block_type"])
        fallback = bool(row["codon_fallback"])
        raw_base = str(row["block_name"])

        if btype not in ("CDS", "CDS_OVERLAP") or fallback:
            cname = _unique_charset_name(raw_base, forbid_pos_tags=True)
            charset_lines.append(f"    charset {cname} = {_fmt_range(c_start, c_end)};")
            continue

        pref = int(row["prefix_cols"])
        suff = int(row["suffix_cols"])
        strand = int(row["strand"])
        cod_start = c_start + pref
        cod_end = c_end - suff
        cod_base = re.sub(r"(?i)pos([123])", r"p\1", re.sub(r"[^A-Za-z0-9_.-]+", "_", raw_base).strip("_") or "cds")

        case4_rel = sorted(int(c) for c in ((b.metrics or {}).get("case4_insertion_cols") or []))
        case4_in_cod = sorted(
            c_start + c for c in case4_rel if cod_start <= (c_start + c) <= cod_end
        )

        if pref > 0:
            p_end = min(c_end, cod_start - 1)
            if c_start <= p_end:
                pname = _unique_charset_name(f"{cod_base}_prefix", forbid_pos_tags=True)
                charset_lines.append(f"    charset {pname} = {_fmt_range(c_start, p_end)};")

        if cod_start <= cod_end:
            if not case4_in_cod and (cod_end - cod_start + 1) % 3 == 0:
                for pos in (1, 2, 3):
                    off = (pos - 1) if strand == 1 else (3 - pos)
                    s_pos = cod_start + off
                    if s_pos <= cod_end:
                        cname = _unique_charset_name(f"{cod_base}_pos{pos}", forbid_pos_tags=False)
                        charset_lines.append(f"    charset {cname} = {_fmt_range(s_pos, cod_end, 3)};")
            elif case4_in_cod:
                case4_set = set(case4_in_cod)
                cod_cols = [c for c in range(cod_start, cod_end + 1) if c not in case4_set]
                if cod_cols and len(cod_cols) % 3 == 0:
                    pos_buckets: Dict[int, List[int]] = {1: [], 2: [], 3: []}
                    for idx_c, col_1b in enumerate(cod_cols):
                        mod = idx_c % 3
                        pos_num = (mod + 1) if strand == 1 else (3 - mod)
                        pos_buckets[pos_num].append(col_1b)
                    for pos in (1, 2, 3):
                        if pos_buckets[pos]:
                            cname = _unique_charset_name(f"{cod_base}_pos{pos}", forbid_pos_tags=False)
                            charset_lines.append(f"    charset {cname} = {_fmt_col_list(pos_buckets[pos])};")
                    ins_name = _unique_charset_name(f"{cod_base}_ins", forbid_pos_tags=True)
                    charset_lines.append(f"    charset {ins_name} = {_fmt_col_list(case4_in_cod)};")
                else:
                    cname = _unique_charset_name(cod_base, forbid_pos_tags=True)
                    charset_lines.append(f"    charset {cname} = {_fmt_range(cod_start, cod_end)};")
            else:
                cname = _unique_charset_name(cod_base, forbid_pos_tags=True)
                charset_lines.append(f"    charset {cname} = {_fmt_range(cod_start, cod_end)};")

        if suff > 0:
            s_start = max(c_start, cod_end + 1)
            if s_start <= c_end:
                sname = _unique_charset_name(f"{cod_base}_suffix", forbid_pos_tags=True)
                charset_lines.append(f"    charset {sname} = {_fmt_range(s_start, c_end)};")

    body = "\n".join(charset_lines)
    content = "#NEXUS\nbegin sets;\n" + (body + "\n" if body else "") + "end;\n"
    path.write_text(content, encoding="utf-8")
    return path


def _detect_tool_version(cmd: List[str]) -> str:
    env: Optional[Dict[str, str]] = None
    if cmd and Path(cmd[0]).name == "mafft" and shutil.which("dirname") is None:
        env = dict(os.environ)
        cur_path = env.get("PATH", "")
        env["PATH"] = f"{cur_path}:/usr/bin:/bin" if cur_path else "/usr/bin:/bin"
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=10, env=env)
    except (FileNotFoundError, PermissionError, OSError, subprocess.TimeoutExpired, ValueError):
        return "unavailable"
    if proc.returncode != 0:
        return "unavailable"
    text = ((proc.stdout or "") + "\n" + (proc.stderr or "")).strip()
    for line in text.splitlines():
        line_s = line.strip()
        if line_s:
            return line_s
    return "unavailable"


def _detect_optional_tool_version(bin_name: str, version_args: Sequence[str] = ("--version",)) -> str:
    resolved = resolve_executable(bin_name)
    if not resolved:
        return "unavailable"
    for arg in version_args:
        ver = _detect_tool_version([resolved, arg])
        if ver != "unavailable":
            return ver
    return "installed"


def _get_smart_align_version(default: str = "0.2.0") -> str:
    pkg = sys.modules.get("smart_align")
    pkg_ver = getattr(pkg, "__version__", None) if pkg is not None else None
    if isinstance(pkg_ver, str) and pkg_ver.strip():
        return pkg_ver.strip()
    try:
        return importlib.metadata.version("smart-align")
    except Exception:
        return default


def _sha256_file(path: Union[str, Path]) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_manifest_json(
    filepath: Union[str, Path],
    *,
    smart_align_version: Optional[str] = None,
    mafft_bin: str = "mafft",
    cli_args: Optional[Dict[str, Any]] = None,
    reference_id: Union[str, Dict[str, str]] = "",
    block_mode: str = "reference",
    blocks_data: Union[List[Dict[str, Any]], Dict[str, List[Dict[str, Any]]]] = (),  # type: ignore[assignment]
    transforms: Optional[Dict[str, TransformRecord]] = None,
    qc_records: Optional[List[Dict[str, Any]]] = None,
    skipped_records: Optional[Sequence[Mapping[str, Any]]] = None,
    extra_tool_bins: Optional[Mapping[str, Optional[str]]] = None,
    input_paths: Optional[Sequence[Union[str, Path]]] = None,
    output_paths: Optional[Sequence[Union[str, Path]]] = None,
    timings_sec: Optional[Mapping[str, float]] = None,
    timings_sub_sec: Optional[Mapping[str, Any]] = None,
    peak_rss_mb: Optional[Mapping[str, float]] = None,
) -> Dict[str, Any]:
    """Writes a structured reproducibility manifest JSON with tool versions, transforms, and SHA-256 digests."""
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    version_str = smart_align_version or _get_smart_align_version()

    tf_map: Dict[str, Dict[str, Any]] = {}
    for rid, tf in (transforms or {}).items():
        tf_entry: Dict[str, Any] = {
            "flipped": bool(tf.flipped),
            "rotation_offset": int(tf.rotation_offset),
            "segment_id": tf.segment_id,
        }
        if tf.uses_uracil:
            tf_entry["uses_uracil"] = True
        if tf.u_positions:
            tf_entry["u_positions"] = list(tf.u_positions)
        tf_map[rid] = tf_entry

    cls_counts: Counter = Counter()
    rearranged_set: Set[str] = set()
    for row in qc_records or ():
        cls = str(row.get("classification", "INTACT"))
        cls_counts[cls] += 1
        if "NON_COLLINEAR" in str(row.get("outlier_flags", "")).split(",") and row.get("record_id"):
            rearranged_set.add(str(row["record_id"]))
    rearranged_list = sorted(rearranged_set)

    skipped_list = [dict(item) for item in (skipped_records or ())]

    extra_bins = extra_tool_bins or {}
    tool_versions = {
        "mafft": _detect_tool_version([mafft_bin, "--version"]),
        "miniprot": _detect_optional_tool_version(extra_bins.get("miniprot") or "miniprot", ("--version",)),
        "macse": _detect_optional_tool_version(extra_bins.get("macse") or "macse", ("-version", "--version")),
        "famsa": _detect_optional_tool_version(extra_bins.get("famsa") or "famsa", ("-version", "--version")),
        "mash": _detect_optional_tool_version(extra_bins.get("mash") or "mash", ("--version",)),
    }

    in_hashes: Dict[str, str] = {}
    for ip in input_paths or ():
        if ip is not None:
            p = Path(ip)
            if p.is_file():
                in_hashes[str(p)] = _sha256_file(p)

    out_hashes: Dict[str, str] = {}
    for op in output_paths or ():
        if op is not None:
            p = Path(op)
            if p.is_file():
                out_hashes[str(p)] = _sha256_file(p)

    payload: Dict[str, Any] = {
        "smart_align_version": version_str,
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "tool_versions": tool_versions,
        "cli_args": cli_args or {},
        "reference_id": reference_id,
        "block_mode": block_mode,
        "blocks": list(blocks_data) if not isinstance(blocks_data, dict) else blocks_data,
        "transforms": tf_map,
        "qc_summary": {
            "total_rows": len(qc_records or ()),
            "classifications": dict(sorted(cls_counts.items())),
            "rearranged_count": len(rearranged_list),
            "rearranged_records": rearranged_list,
            "skipped_count": len(skipped_list),
            "skipped_records": skipped_list,
        },
        "checksums": {
            "inputs": in_hashes,
            "outputs": out_hashes,
        },
    }
    if timings_sec is not None:
        payload["timings_sec"] = {
            str(k): round(max(0.0, float(v)), 6)
            for k, v in timings_sec.items()
        }
    if timings_sub_sec is not None:
        payload["timings_sub_sec"] = dict(timings_sub_sec)
    if peak_rss_mb is not None:
        payload["peak_rss_mb"] = {
            str(k): round(max(0.0, float(v)), 3)
            for k, v in peak_rss_mb.items()
        }
    path.write_text(json.dumps(payload, indent=2, default=str) + "\n", encoding="utf-8")
    return payload

