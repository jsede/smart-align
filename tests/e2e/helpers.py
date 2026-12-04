"""Independent opaque-box verifiers and deterministic synthetic generators for E2E tests.

Strictly stdlib-only: imports nothing from the package under test.
"""
from __future__ import annotations

import csv
import hashlib
import itertools
import json
import random
import re
import urllib.parse
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, FrozenSet, List, Mapping, Optional, Sequence, Set, Tuple, Union

IUPAC_COMPLEMENT = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn-",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn-",
)

IUPAC_EXPANSIONS: Dict[str, Tuple[str, ...]] = {
    "A": ("A",),
    "C": ("C",),
    "G": ("G",),
    "T": ("T",),
    "U": ("T",),
    "R": ("A", "G"),
    "Y": ("C", "T"),
    "S": ("G", "C"),
    "W": ("A", "T"),
    "K": ("G", "T"),
    "M": ("A", "C"),
    "B": ("C", "G", "T"),
    "D": ("A", "G", "T"),
    "H": ("A", "C", "T"),
    "V": ("A", "C", "G"),
    "N": ("A", "C", "G", "T"),
}

_STANDARD_CODE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_CODE_4 = dict(_STANDARD_CODE)
_CODE_4["TGA"] = "W"

GENETIC_CODES: Dict[int, Dict[str, str]] = {
    1: _STANDARD_CODE,
    4: _CODE_4,
    11: dict(_STANDARD_CODE),
}

STOP_CODONS: Dict[int, FrozenSet[str]] = {
    1: frozenset({"TAA", "TAG", "TGA"}),
    4: frozenset({"TAA", "TAG"}),
    11: frozenset({"TAA", "TAG", "TGA"}),
}

_XML_ILLEGAL_RE = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f\ufffe\uffff]")

QC_SEMANTIC_COLUMNS = (
    "record_id",
    "block_name",
    "gene",
    "status",
    "completeness_pct",
    "internal_stops",
    "frameshift_count",
    "pct_n",
    "liftover_identity_pct",
    "boundary_delta_5p",
    "boundary_delta_3p",
    "outlier_flags",
)

QC_TRANSFORM_COLUMNS = (
    "flipped",
    "rotation_offset",
)

QC_REQUIRED_COLUMNS = QC_SEMANTIC_COLUMNS + QC_TRANSFORM_COLUMNS

QC_COLUMN_ALIASES: Dict[str, Tuple[str, ...]] = {
    "gene": ("gene", "gene_name"),
    "status": ("status", "classification"),
    "completeness_pct": ("completeness_pct", "completeness"),
    "liftover_identity_pct": ("liftover_identity_pct", "liftover_identity"),
}

VALID_QC_STATUSES = frozenset({
    "INTACT",
    "OVERRUN_TRIMMED",
    "PREMATURE_STOP",
    "FRAMESHIFT",
    "ABSENT",
    "DEGRADED",
    "NON_CODING",
    "SKIPPED",
    "LIFTOVER_FAILED",
})

QC_STATUS_ALIASES: Dict[str, str] = {
    "BOUNDARY_TRIMMED": "OVERRUN_TRIMMED",
    "FRAMESHIFT_REPAIRED": "FRAMESHIFT",
}

# 37 codons guaranteed 100% stop-free in frames 0, +1, and +2 when concatenated
SAFE_3FRAME_CODONS: Tuple[str, ...] = tuple(
    sorted(
        c
        for c, aa in _STANDARD_CODE.items()
        if aa != "*" and c[1:3] not in ("TA", "TG") and c[2] != "T"
    )
)

# 4-fold degenerate safe codons (all encoding AAs with 3 safe wobble choices ending in C/A/G)
_SAFE_4FOLD_FAMILIES: Tuple[Tuple[str, ...], ...] = (
    ("GCA", "GCC", "GCG"),
    ("CCA", "CCC", "CCG"),
    ("ACA", "ACC", "ACG"),
    ("TCA", "TCC", "TCG"),
    ("CGA", "CGC", "CGG"),
    ("GGA", "GGC", "GGG"),
)
assert all(c in SAFE_3FRAME_CODONS for fam in _SAFE_4FOLD_FAMILIES for c in fam)

_SENSE_BY_AA: Dict[int, Dict[str, Tuple[str, ...]]] = {}
for _gc, _tbl in GENETIC_CODES.items():
    _by_aa: Dict[str, List[str]] = defaultdict(list)
    for _c, _aa in _tbl.items():
        if _aa != "*":
            _by_aa[_aa].append(_c)
    _SENSE_BY_AA[_gc] = {k: tuple(sorted(v)) for k, v in _by_aa.items()}


def revcomp(seq: str) -> str:
    """Return the IUPAC reverse complement of a nucleotide sequence."""
    return seq.translate(IUPAC_COMPLEMENT)[::-1]


def translate_codon_independent(codon: str, genetic_code: int = 1) -> str:
    """Independently translate a 3-nt codon with IUPAC ambiguity expansion."""
    table = GENETIC_CODES.get(genetic_code)
    if table is None:
        raise ValueError(f"Unsupported genetic code: {genetic_code}")
    c = codon.upper().replace("U", "T")
    if len(c) != 3 or "-" in c:
        return "X"
    if c in table:
        return table[c]
    expansions = [IUPAC_EXPANSIONS.get(ch) for ch in c]
    if any(exp is None for exp in expansions):
        return "X"
    aas = {table.get("".join(tup), "X") for tup in itertools.product(*expansions)}  # type: ignore[arg-type]
    return next(iter(aas)) if len(aas) == 1 else "X"


def translate_dna_independent(dna: str, genetic_code: int = 1, allow_partial: bool = True) -> str:
    """Translate a nucleotide sequence in frame 0 without package imports."""
    clean = dna.replace("-", "").upper().replace("U", "T")
    limit = len(clean) - (len(clean) % 3)
    if not allow_partial and len(clean) % 3 != 0:
        raise ValueError(f"DNA length {len(clean)} is not divisible by 3")
    return "".join(translate_codon_independent(clean[i : i + 3], genetic_code=genetic_code) for i in range(0, limit, 3))


@dataclass
class ParsedFeature:
    feature_type: str
    start: int
    end: int
    strand: int = 1
    phase: int = 0
    sub_locations: List[Tuple[int, int]] = field(default_factory=list)
    qualifiers: Dict[str, List[str]] = field(default_factory=dict)
    is_partial_start: bool = False
    is_partial_end: bool = False
    raw_location: str = ""
    origin_wrapped: bool = False

    @property
    def gene_name(self) -> str:
        for k in ("gene", "gene_name", "Name", "name", "product", "standard_name", "note", "ID", "id", "locus_tag"):
            vals = self.qualifiers.get(k)
            if vals and vals[0]:
                return vals[0]
        return ""


@dataclass
class ParsedRecord:
    id: str
    name: str
    description: str
    seq: str
    features: List[ParsedFeature] = field(default_factory=list)
    metadata: Dict[str, Any] = field(default_factory=dict)


def _read_text_or_path(path_or_text: Union[Path, str]) -> str:
    if isinstance(path_or_text, Path):
        return path_or_text.read_text(encoding="utf-8", errors="replace")
    if isinstance(path_or_text, str) and "\n" not in path_or_text:
        p = Path(path_or_text)
        if p.exists() and p.is_file():
            return p.read_text(encoding="utf-8", errors="replace")
    return str(path_or_text)


def parse_fasta_list_independent(path_or_text: Union[Path, str]) -> List[Tuple[str, str, str]]:
    """Parse FASTA preserving order and duplicate IDs as (id, description, seq)."""
    text = _read_text_or_path(path_or_text)
    out: List[Tuple[str, str, str]] = []
    cur_id: Optional[str] = None
    cur_desc = ""
    buf: List[str] = []
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id is not None:
                out.append((cur_id, cur_desc, "".join(buf).upper()))
            header = line[1:].strip()
            parts = header.split(None, 1)
            cur_id = parts[0] if parts else ""
            cur_desc = parts[1] if len(parts) > 1 else ""
            buf = []
        elif cur_id is not None:
            buf.append(line.replace(" ", ""))
    if cur_id is not None:
        out.append((cur_id, cur_desc, "".join(buf).upper()))
    return out


def parse_fasta_independent(path_or_text: Union[Path, str]) -> Dict[str, str]:
    """Parse FASTA into {record_id: uppercase_seq}."""
    return {rid: seq for rid, _desc, seq in parse_fasta_list_independent(path_or_text)}


def _split_top_level_commas(text: str) -> List[str]:
    parts: List[str] = []
    depth = 0
    buf: List[str] = []
    for ch in text:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
    if buf:
        parts.append("".join(buf).strip())
    return parts


def _parse_gb_location(loc_str: str) -> Tuple[int, int, int, bool, bool, List[Tuple[int, int]]]:
    s = re.sub(r"\s+", "", loc_str.strip())

    def _walk(node: str, cur_strand: int) -> Tuple[List[Tuple[int, int]], int, bool, bool]:
        if node.startswith("complement(") and node.endswith(")"):
            return _walk(node[len("complement(") : -1], -cur_strand)
        for wrapper in ("join(", "order(", "bond("):
            if node.startswith(wrapper) and node.endswith(")"):
                inner = node[len(wrapper) : -1]
                segs: List[Tuple[int, int]] = []
                strand_out = cur_strand
                p_start = False
                p_end = False
                items = _split_top_level_commas(inner)
                for idx, item in enumerate(items):
                    c_segs, c_strand, c_ps, c_pe = _walk(item, cur_strand)
                    segs.extend(c_segs)
                    if idx == 0:
                        strand_out = c_strand
                        p_start = c_ps
                    if idx == len(items) - 1:
                        p_end = c_pe
                return segs, strand_out, p_start, p_end

        if ":" in node:
            node = node.split(":", 1)[1]
        if ".." in node:
            left, right = node.split("..", 1)
            ps = left.startswith("<")
            pe = right.startswith(">")
            s0 = max(0, int(left.lstrip("<>")) - 1)
            e0 = int(right.lstrip("<>"))
            return [(s0, e0)], cur_strand, ps, pe
        if "^" in node:
            left, right = node.split("^", 1)
            ps = left.startswith("<")
            pe = right.startswith(">")
            s0 = max(0, int(left.lstrip("<>")) - 1)
            e0 = int(right.lstrip("<>"))
            return [(s0, e0)], cur_strand, ps, pe
        ps = node.startswith("<")
        pe = node.startswith(">")
        val = int(node.lstrip("<>"))
        return [(max(0, val - 1), val)], cur_strand, ps, pe

    segs, strand, ps, pe = _walk(s, 1)
    if not segs:
        return 0, 0, 1, False, False, []
    return min(x[0] for x in segs), max(x[1] for x in segs), strand, ps, pe, segs


def _parse_single_genbank_record(raw_rec: str) -> Optional[ParsedRecord]:
    if not raw_rec.strip():
        return None
    lines = re.split(r"\r?\n", raw_rec)
    rid = ""
    rname = ""
    desc_parts: List[str] = []
    locus_date = ""
    locus_line = ""
    comment_parts: List[str] = []
    organism = ""
    seq_parts: List[str] = []
    features: List[ParsedFeature] = []

    state = "HEADER"
    cur_header_key = ""
    cur_feat_type = ""
    cur_loc_lines: List[str] = []
    cur_quals: Dict[str, List[str]] = defaultdict(list)
    in_qual = False
    cur_qual_key = ""
    cur_qual_val_lines: List[str] = []

    def _flush_qual() -> None:
        nonlocal in_qual, cur_qual_key, cur_qual_val_lines
        if cur_qual_key:
            raw_val = "\n".join(cur_qual_val_lines)
            if cur_qual_key == "translation":
                val = re.sub(r"\s+", "", raw_val)
            else:
                val = re.sub(r"\s*\n\s*", " ", raw_val).strip()
            if val.startswith('"') and val.endswith('"') and len(val) >= 2:
                val = val[1:-1]
            val = val.replace('""', '"')
            cur_quals[cur_qual_key].append(val)
        in_qual = False
        cur_qual_key = ""
        cur_qual_val_lines = []

    def _flush_feat() -> None:
        nonlocal cur_feat_type, cur_loc_lines, cur_quals
        _flush_qual()
        if cur_feat_type and cur_loc_lines:
            loc_str = "".join(cur_loc_lines)
            s0, e0, strand, ps, pe, segs = _parse_gb_location(loc_str)
            phase = 0
            if "codon_start" in cur_quals:
                try:
                    cs = int(cur_quals["codon_start"][0])
                    if cs in (1, 2, 3):
                        phase = cs - 1
                except ValueError:
                    pass
            features.append(
                ParsedFeature(
                    feature_type=cur_feat_type,
                    start=s0,
                    end=e0,
                    strand=strand,
                    phase=phase,
                    sub_locations=segs,
                    qualifiers=dict(cur_quals),
                    is_partial_start=ps,
                    is_partial_end=pe,
                    raw_location=loc_str,
                )
            )
        cur_feat_type = ""
        cur_loc_lines = []
        cur_quals = defaultdict(list)

    for line in lines:
        if state == "ORIGIN":
            seq_parts.append(re.sub(r"[\d\s]", "", line).upper())
            continue
        if line.startswith("ORIGIN"):
            if state == "FEATURES":
                _flush_feat()
            state = "ORIGIN"
            continue
        if line.startswith("FEATURES"):
            state = "FEATURES"
            continue

        if state == "HEADER":
            if line.startswith("LOCUS"):
                locus_line = line.strip()
                toks = locus_line.split()
                if len(toks) >= 2:
                    rname = toks[1]
                    if not rid:
                        rid = rname
                if toks and re.match(r"^\d{2}-[A-Z]{3}-\d{4}$", toks[-1]):
                    locus_date = toks[-1]
                cur_header_key = "LOCUS"
            elif line.startswith("DEFINITION"):
                cur_header_key = "DEFINITION"
                desc_parts.append(line[12:].strip())
            elif line.startswith("ACCESSION"):
                cur_header_key = "ACCESSION"
                toks = line[12:].strip().split()
                if toks:
                    rid = toks[0]
            elif line.startswith("VERSION"):
                cur_header_key = "VERSION"
                toks = line[12:].strip().split()
                if toks and not rid:
                    rid = toks[0]
            elif line.startswith("COMMENT"):
                cur_header_key = "COMMENT"
                comment_parts.append(line[12:].strip())
            elif line.startswith("  ORGANISM"):
                cur_header_key = "ORGANISM"
                organism = line[12:].strip()
            elif line and not line[0].isspace():
                cur_header_key = line.split()[0]
            elif line.startswith(" " * 12):
                if cur_header_key == "DEFINITION":
                    desc_parts.append(line[12:].strip())
                elif cur_header_key == "COMMENT":
                    comment_parts.append(line[12:].strip())
        elif state == "FEATURES":
            if len(line) > 5 and line[:5] == "     " and line[5] != " ":
                _flush_feat()
                body = line[5:].strip()
                parts = body.split(None, 1)
                cur_feat_type = parts[0]
                if len(parts) > 1:
                    cur_loc_lines.append(parts[1].strip())
            elif line.startswith(" " * 21):
                content_part = line[21:]
                stripped = content_part.strip()
                if not cur_quals and not in_qual and not stripped.startswith("/"):
                    cur_loc_lines.append(stripped)
                elif stripped.startswith("/") and not (
                    in_qual
                    and cur_qual_val_lines
                    and cur_qual_val_lines[0].startswith('"')
                    and not _has_closing_gb_quote(cur_qual_val_lines)
                ):
                    _flush_qual()
                    q_body = stripped[1:]
                    if "=" in q_body:
                        qk, qv = q_body.split("=", 1)
                        cur_qual_key = qk.strip()
                        cur_qual_val_lines = [qv]
                        if not qv.startswith('"') or _is_closed_gb_quote(qv):
                            _flush_qual()
                        else:
                            in_qual = True
                    else:
                        cur_quals[q_body.strip()].append("")
                elif in_qual:
                    cur_qual_val_lines.append(content_part.rstrip())
                    if _has_closing_gb_quote(cur_qual_val_lines):
                        _flush_qual()

    if state == "FEATURES":
        _flush_feat()
    seq = "".join(seq_parts)
    if not rid and not seq:
        return None
    seq_len = len(seq)
    for feat in features:
        segs = feat.sub_locations
        if len(segs) > 1:
            has_drop = any(segs[i][0] > segs[i + 1][0] for i in range(len(segs) - 1))
            if has_drop:
                if feat.raw_location.strip().startswith("join(complement("):
                    feat.origin_wrapped = bool(
                        seq_len > 0 and any(s == 0 for s, _ in segs) and any(e == seq_len for _, e in segs)
                    )
                else:
                    feat.origin_wrapped = True
            elif (
                feat.strand == -1
                and seq_len > 0
                and len(segs) >= 2
                and segs[0][0] == 0
                and segs[-1][1] == seq_len
            ):
                feat.origin_wrapped = True
    return ParsedRecord(
        id=rid or rname,
        name=rname or rid,
        description=" ".join(p for p in desc_parts if p),
        seq=seq,
        features=features,
        metadata={
            "locus_line": locus_line,
            "locus_date": locus_date,
            "comment": "\n".join(comment_parts),
            "organism": organism,
        },
    )


def parse_genbank_independent(path_or_text: Union[Path, str]) -> List[ParsedRecord]:
    """Independently parse a GenBank flatfile splitting strictly on standalone // lines."""
    content = _read_text_or_path(path_or_text)
    raw_records = re.split(r"(?m)^\s*//\s*$", content)
    records: List[ParsedRecord] = []
    for raw_rec in raw_records:
        rec = _parse_single_genbank_record(raw_rec)
        if rec is not None:
            records.append(rec)
    return records


def _is_closed_gb_quote(s: str) -> bool:
    s_strip = s.rstrip()
    if len(s_strip) < 2 or not s_strip.startswith('"') or not s_strip.endswith('"'):
        return False
    # Count trailing quotes; an odd count means closing quote is unescaped
    count = 0
    for ch in reversed(s_strip):
        if ch == '"':
            count += 1
        else:
            break
    return count % 2 == 1


def _has_closing_gb_quote(lines: List[str]) -> bool:
    joined = "\n".join(lines).rstrip()
    return _is_closed_gb_quote(joined)


def parse_gff3_independent(
    path_or_text: Union[Path, str],
    return_regions: bool = False,
    circular_seqids: Optional[Set[str]] = None,
) -> Union[Dict[str, List[ParsedFeature]], Tuple[Dict[str, List[ParsedFeature]], Dict[str, Tuple[int, int]]]]:
    """Independently parse GFF3 with percent-decoding, multi-value attrs, Parent hierarchy, and ##FASTA stop."""
    text = _read_text_or_path(path_or_text)
    raw_by_seq: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    regions: Dict[str, Tuple[int, int]] = {}

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("##FASTA"):
            break
        if line.startswith("##sequence-region"):
            toks = line.split()
            if len(toks) >= 4:
                try:
                    regions[toks[1]] = (int(toks[2]), int(toks[3]))
                except ValueError:
                    pass
            continue
        if line.startswith("#"):
            continue
        cols = raw_line.rstrip("\n").split("\t")
        if len(cols) < 9:
            continue
        seqid, _src, ftype, start_s, end_s, _score, strand_s, phase_s, attr_s = cols[:9]
        try:
            s0 = int(start_s) - 1
            e0 = int(end_s)
        except ValueError:
            continue
        strand = -1 if strand_s == "-" else 1
        phase = int(phase_s) if phase_s in ("0", "1", "2") else 0

        quals: Dict[str, List[str]] = defaultdict(list)
        for item in attr_s.split(";"):
            item = item.strip()
            if not item or "=" not in item:
                continue
            k, v = item.split("=", 1)
            k_dec = urllib.parse.unquote(k.strip())
            for part in v.split(","):
                quals[k_dec].append(urllib.parse.unquote(part.strip()))

        raw_by_seq[seqid].append(
            {
                "type": ftype,
                "start": s0,
                "end": e0,
                "strand": strand,
                "phase": phase,
                "quals": dict(quals),
            }
        )

    result: Dict[str, List[ParsedFeature]] = {}
    for seqid, items in raw_by_seq.items():
        by_id: Dict[str, Dict[str, Any]] = {}
        for it in items:
            fid = (it["quals"].get("ID") or [""])[0]
            if fid and fid not in by_id:
                by_id[fid] = it

        def _inherit_quals(
            it: Dict[str, Any],
            id_lookup: Mapping[str, Dict[str, Any]] = by_id,
        ) -> Dict[str, List[str]]:
            merged = {k: list(v) for k, v in it["quals"].items()}
            seen: Set[str] = set()
            parents = list(merged.get("Parent", []))
            while parents:
                pid = parents.pop(0)
                if pid in seen or pid not in id_lookup:
                    continue
                seen.add(pid)
                p_item = id_lookup[pid]
                for k in ("gene", "gene_name", "Name", "name", "product", "locus_tag"):
                    if k not in merged and k in p_item["quals"]:
                        merged[k] = list(p_item["quals"][k])
                for gp in p_item["quals"].get("Parent", []):
                    if gp not in seen:
                        parents.append(gp)
            return merged

        grouped_cds: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
        standalone: List[ParsedFeature] = []
        for idx, it in enumerate(items):
            if it["type"] == "CDS":
                fids = it["quals"].get("ID") or []
                parents = it["quals"].get("Parent") or []
                if fids and fids[0]:
                    gkey = f"ID:{fids[0]}"
                elif parents and parents[0]:
                    gene_hint = (it["quals"].get("gene") or it["quals"].get("Name") or [""])[0]
                    gkey = f"PARENT:{parents[0]}:{gene_hint}:{it['strand']}"
                else:
                    gkey = f"SINGLE:{idx}"
                grouped_cds[gkey].append(it)
            else:
                standalone.append(
                    ParsedFeature(
                        feature_type=it["type"],
                        start=it["start"],
                        end=it["end"],
                        strand=it["strand"],
                        phase=it["phase"],
                        sub_locations=[(it["start"], it["end"])],
                        qualifiers=_inherit_quals(it),
                    )
                )

        merged_cds: List[ParsedFeature] = []
        for grp in grouped_cds.values():
            strand = grp[0]["strand"]
            ordered = sorted(grp, key=lambda x: (x["start"], x["end"]))
            segs = [(x["start"], x["end"]) for x in ordered]
            seq_region_end = regions.get(seqid, (0, 0))[1]
            is_circ = bool(circular_seqids is not None and seqid in circular_seqids)
            is_wrapped = bool(
                is_circ
                and seq_region_end > 0
                and len(segs) >= 2
                and segs[0][0] == 0
                and segs[-1][1] == seq_region_end
            )
            if is_wrapped:
                plus_wrap = _plus_wrap_order(segs)
                first_seg = plus_wrap[-1] if strand == -1 else plus_wrap[0]
                bio_first = next(x for x in ordered if (x["start"], x["end"]) == first_seg)
            else:
                bio_first = ordered[-1] if strand == -1 else ordered[0]
            merged_quals: Dict[str, List[str]] = {}
            for member in ordered:
                for k, vals in _inherit_quals(member).items():
                    if k not in merged_quals:
                        merged_quals[k] = list(vals)
            merged_cds.append(
                ParsedFeature(
                    feature_type="CDS",
                    start=min(x["start"] for x in ordered),
                    end=max(x["end"] for x in ordered),
                    strand=strand,
                    phase=bio_first["phase"],
                    sub_locations=segs,
                    qualifiers=merged_quals,
                    origin_wrapped=is_wrapped,
                )
            )

        all_feats = standalone + merged_cds
        all_feats.sort(key=lambda f: (f.start, f.end))
        result[seqid] = all_feats

    if return_regions:
        return result, regions
    return result


# ==============================================================================
# Independent File Writers (for test fixture generation)
# ==============================================================================

def write_fasta_file(path: Path, seqs: Sequence[Tuple[str, str]]) -> Path:
    lines: List[str] = []
    for rid, seq in seqs:
        lines.append(f">{rid}")
        for i in range(0, len(seq), 80):
            lines.append(seq[i : i + 80])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _gff_escape(val: str) -> str:
    return (
        val.replace("%", "%25")
        .replace(";", "%3B")
        .replace("=", "%3D")
        .replace(",", "%2C")
    )


def _is_origin_wrapped_segs(
    feat: ParsedFeature,
    segs: Sequence[Tuple[int, int]],
    seq_len: Optional[int] = None,
    is_circular: Optional[bool] = None,
) -> bool:
    if feat.origin_wrapped:
        return True
    if len(segs) > 1 and any(segs[i][0] > segs[i + 1][0] for i in range(len(segs) - 1)):
        if feat.raw_location and feat.strand == -1 and not feat.raw_location.strip().startswith("complement("):
            return bool(seq_len and any(s == 0 for s, _ in segs) and any(e == seq_len for _, e in segs))
        return True
    if (
        bool(is_circular)
        and seq_len is not None
        and seq_len > 0
        and len(segs) >= 2
        and min(s for s, _ in segs) == 0
        and max(e for _, e in segs) == seq_len
    ):
        return True
    return False


def _plus_wrap_order(segs: Sequence[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Return segments in '+'-orientation circular wrap order [(ns, L), ..., (0, ne)]."""
    if len(segs) > 1 and any(segs[i][0] > segs[i + 1][0] for i in range(len(segs) - 1)):
        return list(segs)
    asc = sorted(segs, key=lambda x: (x[0], x[1]))
    if len(asc) <= 1:
        return asc
    max_gap_idx = max(range(len(asc) - 1), key=lambda i: asc[i + 1][0] - asc[i][1])
    return asc[max_gap_idx + 1 :] + asc[: max_gap_idx + 1]


def _bio_order_segments(
    feat: ParsedFeature,
    segs: Sequence[Tuple[int, int]],
    seq_len: Optional[int] = None,
    is_circular: Optional[bool] = None,
) -> List[Tuple[int, int]]:
    """Return segments in true 5'->3' coding order for +1/-1 and wrapping/non-wrapping features."""
    if len(segs) <= 1:
        return list(segs)
    if _is_origin_wrapped_segs(feat, segs, seq_len=seq_len, is_circular=is_circular):
        plus_wrap = _plus_wrap_order(segs)
        return list(reversed(plus_wrap)) if feat.strand == -1 else plus_wrap
    return sorted(segs, key=lambda x: (x[0], x[1]), reverse=(feat.strand == -1))


def write_gff3_file(
    path: Path,
    seq_lengths: Mapping[str, int],
    features_by_seq: Mapping[str, Sequence[ParsedFeature]],
    raw_lines: Optional[Sequence[str]] = None,
    circular_seqids: Optional[Set[str]] = None,
) -> Path:
    lines = ["##gff-version 3"]
    for rid, length in seq_lengths.items():
        lines.append(f"##sequence-region {rid} 1 {length}")
    for rid, feats in features_by_seq.items():
        seq_len = seq_lengths.get(rid)
        is_circ = None if circular_seqids is None else (rid in circular_seqids)
        for idx, feat in enumerate(feats):
            segs = list(feat.sub_locations) if feat.sub_locations else [(feat.start, feat.end)]
            strand_ch = "-" if feat.strand == -1 else "+"
            bio_segs = _bio_order_segments(feat, segs, seq_len=seq_len, is_circular=is_circ)
            curr_phase = feat.phase % 3
            seg_phases: Dict[Tuple[int, int], int] = {}
            for s, e in bio_segs:
                seg_phases[(s, e)] = curr_phase
                seg_len = max(0, e - s)
                curr_phase = (3 - ((seg_len - curr_phase) % 3)) % 3

            attr_parts: List[str] = []
            if "ID" not in feat.qualifiers and len(segs) > 1:
                attr_parts.append(f"ID={rid}_feat_{idx}")
            for k, vals in feat.qualifiers.items():
                attr_parts.append(f"{_gff_escape(k)}={','.join(_gff_escape(v) for v in vals)}")
            if not attr_parts and feat.gene_name:
                attr_parts.append(f"Name={_gff_escape(feat.gene_name)}")
            attr_str = ";".join(attr_parts) or f"ID={rid}_feat_{idx}"
            for s, e in segs:
                ph = str(seg_phases.get((s, e), 0)) if feat.feature_type == "CDS" else "."
                lines.append(f"{rid}\tsynthetic\t{feat.feature_type}\t{s + 1}\t{e}\t.\t{strand_ch}\t{ph}\t{attr_str}")
    if raw_lines:
        lines.extend(raw_lines)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _format_gb_loc(
    feat: ParsedFeature,
    seq_len: Optional[int] = None,
    is_circular: Optional[bool] = None,
) -> str:
    if feat.raw_location:
        return feat.raw_location
    segs = list(feat.sub_locations) if feat.sub_locations else [(feat.start, feat.end)]
    if _is_origin_wrapped_segs(feat, segs, seq_len=seq_len, is_circular=is_circular):
        ordered = _plus_wrap_order(segs)
    else:
        ordered = sorted(segs, key=lambda x: (x[0], x[1]))
    parts: List[str] = []
    for idx, (s, e) in enumerate(ordered):
        ls = f"<{s + 1}" if (idx == 0 and feat.is_partial_start) else str(s + 1)
        le = f">{e}" if (idx == len(ordered) - 1 and feat.is_partial_end) else str(e)
        parts.append(f"{ls}..{le}")
    loc = f"join({','.join(parts)})" if len(parts) > 1 else parts[0]
    return f"complement({loc})" if feat.strand == -1 else loc


def write_genbank_file(
    path: Path,
    records: Sequence[ParsedRecord],
    circular_seqids: Optional[Set[str]] = None,
) -> Path:
    chunks: List[str] = []
    for rec in records:
        lines: List[str] = []
        locus_date = rec.metadata.get("locus_date") or "15-JAN-2025"
        lines.append(f"LOCUS       {rec.id:<16} {len(rec.seq)} bp    RNA     linear   VRL {locus_date}")
        lines.append(f"DEFINITION  {rec.description or rec.id}.")
        lines.append(f"ACCESSION   {rec.id}")
        lines.append(f"VERSION     {rec.id}.1")
        if rec.metadata.get("organism"):
            lines.append("SOURCE      Synthetic viral isolate")
            lines.append(f"  ORGANISM  {rec.metadata['organism']}")
            lines.append("            Viruses; Synthetic.")
        if rec.metadata.get("reference_authors"):
            lines.append(f"REFERENCE   1  (bases 1 to {len(rec.seq)})")
            lines.append(f"  AUTHORS   {rec.metadata['reference_authors']}")
            lines.append(f"  TITLE     {rec.metadata.get('reference_title', 'Synthetic Genome Study')}")
            lines.append("  JOURNAL   Submitted (01-JAN-2025)")
        if rec.metadata.get("comment"):
            c_lines = str(rec.metadata["comment"]).splitlines()
            lines.append(f"COMMENT     {c_lines[0]}")
            for cl in c_lines[1:]:
                lines.append(f"            {cl}")
        lines.append("FEATURES             Location/Qualifiers")
        lines.append(f"     source          1..{len(rec.seq)}")
        lines.append('                     /mol_type="genomic RNA"')
        is_circ = None if circular_seqids is None else (rec.id in circular_seqids)
        for feat in rec.features:
            if feat.feature_type == "source":
                continue
            loc_str = _format_gb_loc(feat, seq_len=len(rec.seq), is_circular=is_circ)
            lines.append(f"     {feat.feature_type:<16}{loc_str}")
            has_cs = "codon_start" in feat.qualifiers
            if feat.feature_type == "CDS" and not has_cs and feat.phase in (1, 2):
                lines.append(f"                     /codon_start={feat.phase + 1}")
            for qk, vals in feat.qualifiers.items():
                for v in vals:
                    if qk in ("codon_start", "transl_table"):
                        lines.append(f"                     /{qk}={v}")
                    else:
                        esc = v.replace('"', '""')
                        lines.append(f'                     /{qk}="{esc}"')
        lines.append("ORIGIN")
        seq_low = rec.seq.lower()
        for i in range(0, len(seq_low), 60):
            blocks = [seq_low[j : j + 10] for j in range(i, min(i + 60, len(seq_low)), 10)]
            lines.append(f"{i + 1:>9} {' '.join(blocks)}")
        lines.append("//")
        chunks.append("\n".join(lines))
    path.write_text("\n".join(chunks) + "\n", encoding="utf-8")
    return path


# ==============================================================================
# The 7+ Independent Verifiers
# ==============================================================================

def verify_lossless_fasta(
    raw_seqs: Mapping[str, str],
    aln_seqs: Mapping[str, str],
    transforms: Optional[Mapping[str, Any]] = None,
    allow_missing: Optional[Set[str]] = None,
) -> None:
    """Verify uniform alignment length, record completeness, and exact nucleotide round-trip."""
    assert aln_seqs, "Aligned sequences dictionary is empty"
    lengths = {rid: len(seq) for rid, seq in aln_seqs.items()}
    unique_lens = set(lengths.values())
    assert len(unique_lens) == 1, f"Non-uniform alignment lengths: {lengths}"

    expected_ids = set(raw_seqs.keys()) - (allow_missing or set())
    actual_ids = set(aln_seqs.keys())
    assert actual_ids == expected_ids, (
        f"Record ID mismatch: missing={sorted(expected_ids - actual_ids)}, "
        f"unexpected={sorted(actual_ids - expected_ids)}"
    )

    for rid, aln_seq in aln_seqs.items():
        ungap = aln_seq.replace("-", "").upper()
        raw = raw_seqs[rid].upper()
        assert len(ungap) == len(raw), (
            f"Lossless length mismatch for '{rid}': ungapped={len(ungap)} vs raw={len(raw)}"
        )

        flipped = False
        rotation_offset = 0
        if transforms and rid in transforms:
            t_info = transforms[rid]
            if isinstance(t_info, Mapping):
                flipped = bool(t_info.get("flipped", False))
                rotation_offset = int(t_info.get("rotation_offset", 0))
            elif isinstance(t_info, (tuple, list)) and len(t_info) >= 2:
                flipped = bool(t_info[0])
                rotation_offset = int(t_info[1])

        seq_len = len(ungap)
        off = (rotation_offset % seq_len) if seq_len > 0 else 0
        unrotated = (ungap[seq_len - off :] + ungap[: seq_len - off]) if off != 0 else ungap
        recovered = revcomp(unrotated) if flipped else unrotated
        if recovered != raw:
            diff_idx = next((idx for idx, (a, b) in enumerate(zip(recovered, raw)) if a != b), 0)
            raise AssertionError(
                f"Lossless mismatch for '{rid}' (flipped={flipped}, offset={rotation_offset}) "
                f"at index {diff_idx}: recovered={recovered[diff_idx:diff_idx+15]} vs raw={raw[diff_idx:diff_idx+15]}"
            )


@dataclass
class BlockCodonAudit:
    block_name: str
    block_type: str
    strand: int
    aln_start: int
    aln_end: int
    audited_cols: int
    consistent_cols: int
    consistent_pct: float
    discordant_records: Dict[str, int]
    excluded_records: Dict[str, str]
    stop_column_ok: Optional[bool]
    unannotated_frame_ok: Optional[bool]


def _build_raw_to_aln_independent(raw_seq: str, aln_seq: str) -> List[int]:
    r2a: List[int] = []
    ri = 0
    for ci, ch in enumerate(aln_seq):
        if ch != "-":
            r2a.append(ci)
            ri += 1
    assert ri == len(raw_seq), f"Ungapped length {ri} != raw length {len(raw_seq)}"
    r2a.append(len(aln_seq))
    return r2a


def _transform_record_for_audit(rec: ParsedRecord, flipped: bool, rotation_offset: int) -> ParsedRecord:
    seq = rec.seq.upper()
    feats = list(rec.features)
    seq_len = len(seq)
    if flipped:
        seq = revcomp(seq)
        new_feats: List[ParsedFeature] = []
        for f in feats:
            segs = list(f.sub_locations) if f.sub_locations else [(f.start, f.end)]
            rc_segs = [(seq_len - e, seq_len - s) for s, e in reversed(segs)]
            new_feats.append(
                ParsedFeature(
                    feature_type=f.feature_type,
                    start=seq_len - f.end,
                    end=seq_len - f.start,
                    strand=-f.strand,
                    phase=f.phase,
                    sub_locations=rc_segs,
                    qualifiers=dict(f.qualifiers),
                    is_partial_start=f.is_partial_end,
                    is_partial_end=f.is_partial_start,
                    origin_wrapped=f.origin_wrapped,
                )
            )
        feats = new_feats
    if seq_len > 0 and (rotation_offset % seq_len) != 0:
        off = rotation_offset % seq_len
        seq = seq[off:] + seq[:off]
        rot_feats: List[ParsedFeature] = []
        for f in feats:
            segs = list(f.sub_locations) if f.sub_locations else [(f.start, f.end)]
            new_segs: List[Tuple[int, int]] = []
            wrapped_now = False
            for s, e in segs:
                ns = (s - off) % seq_len
                ne = (e - off) % seq_len
                if e - s >= seq_len:
                    new_segs.append((0, seq_len))
                elif ns < ne:
                    new_segs.append((ns, ne))
                elif ne == 0:
                    new_segs.append((ns, seq_len))
                else:
                    wrapped_now = True
                    if f.strand == -1:
                        new_segs.extend([(0, ne), (ns, seq_len)])
                    else:
                        new_segs.extend([(ns, seq_len), (0, ne)])
            if f.origin_wrapped and len(new_segs) > 1:
                cut = seq_len - off
                left = [seg for seg in new_segs if seg[1] == cut]
                right = [seg for seg in new_segs if seg[0] == cut]
                if len(left) == 1 and len(right) == 1:
                    merged = (left[0][0], right[0][1])
                    new_segs = [seg for seg in new_segs if seg not in (left[0], right[0])]
                    new_segs.append(merged)
                    if wrapped_now:
                        if f.strand == -1:
                            new_segs.sort(key=lambda x: (x[0], x[1]))
                        else:
                            new_segs = _plus_wrap_order(new_segs)
            still_wrapped = (
                wrapped_now
                or (
                    len(new_segs) > 1
                    and any(new_segs[i][0] > new_segs[i + 1][0] for i in range(len(new_segs) - 1))
                )
                or (
                    len(new_segs) >= 2
                    and min(s for s, _ in new_segs) == 0
                    and max(e for _, e in new_segs) == seq_len
                )
            )
            rot_feats.append(
                ParsedFeature(
                    feature_type=f.feature_type,
                    start=min(x[0] for x in new_segs),
                    end=max(x[1] for x in new_segs),
                    strand=f.strand,
                    phase=f.phase,
                    sub_locations=new_segs,
                    qualifiers=dict(f.qualifiers),
                    is_partial_start=f.is_partial_start,
                    is_partial_end=f.is_partial_end,
                    origin_wrapped=still_wrapped,
                )
            )
        feats = rot_feats
    return ParsedRecord(id=rec.id, name=rec.name, description=rec.description, seq=seq, features=feats)


def codon_pos_map_independent(
    feat: ParsedFeature,
    seq_len: Optional[int] = None,
) -> Tuple[Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]:
    """Map raw 0-based nucleotide index -> codon position (0, 1, 2) across +1/-1 strands and joins."""
    segs = list(feat.sub_locations) if feat.sub_locations else [(feat.start, feat.end)]
    ordered_segs = _bio_order_segments(feat, segs, seq_len=seq_len)

    full_map: Dict[int, int] = {}
    per_seg_maps: List[Tuple[int, int, Dict[int, int]]] = []
    t = 0
    for s, e in ordered_segs:
        seg_map: Dict[int, int] = {}
        indices = range(e - 1, s - 1, -1) if feat.strand == -1 else range(s, e)
        for i in indices:
            pos = (t - feat.phase) % 3
            seg_map[i] = pos
            full_map[i] = pos
            t += 1
        per_seg_maps.append((s, e, seg_map))
    return full_map, per_seg_maps


def _load_blocks_from_source(
    blocks_or_geneious: Union[Path, str, Sequence[Mapping[str, Any]]],
    allow_overlap: bool = True,
) -> List[Dict[str, Any]]:
    if isinstance(blocks_or_geneious, (Path, str)):
        p = Path(blocks_or_geneious)
        if p.suffix.lower() == ".geneious":
            with zipfile.ZipFile(p) as zf:
                root = ET.fromstring(zf.read(zf.namelist()[0]).decode("utf-8"))
            out: List[Dict[str, Any]] = []
            for ann in root.findall(".//annotationsOnConsensus/annotation"):
                btype_raw = ann.findtext("type") or ""
                if "Codon" not in btype_raw:
                    continue
                desc = ann.findtext("description") or ""
                iv = ann.find("./intervals/interval")
                if iv is None:
                    continue
                c0 = int(iv.findtext("minimumIndex") or "1") - 1
                c1 = int(iv.findtext("maximumIndex") or "0")
                dir_str = iv.findtext("direction") or "leftToRight"
                quals: Dict[str, str] = {}
                for q in ann.findall("./qualifiers/qualifier"):
                    qn = q.findtext("name") or ""
                    qv = q.findtext("value") or ""
                    quals[qn] = qv
                b_name = quals.get("block_name") or desc
                is_overlap = "Overlap" in desc or "priority_gene" in quals or "overlapping_genes" in quals
                if is_overlap and not allow_overlap:
                    continue
                out.append(
                    {
                        "block_name": b_name,
                        "block_type": "CDS_OVERLAP" if is_overlap else "CDS",
                        "aln_start": c0,
                        "aln_end": c1,
                        "strand": -1 if dir_str == "rightToLeft" else 1,
                        "priority_gene": quals.get("priority_gene", ""),
                        "prefix_cols": 0,
                        "suffix_cols": 0,
                    }
                )
            return out
        if p.suffix.lower() == ".tsv":
            out_tsv: List[Dict[str, Any]] = []
            with p.open("r", encoding="utf-8") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    bt = row.get("block_type", "")
                    if bt == "CDS" or (allow_overlap and bt == "CDS_OVERLAP"):
                        out_tsv.append(
                            {
                                "block_name": row["block_name"],
                                "block_type": bt,
                                "aln_start": int(row["aln_start"]),
                                "aln_end": int(row["aln_end"]),
                                "strand": int(row.get("strand", "1")),
                                "priority_gene": row.get("priority_gene", ""),
                                "prefix_cols": int(row.get("prefix_cols", "0")),
                                "suffix_cols": int(row.get("suffix_cols", "0")),
                            }
                        )
            return out_tsv
    return [dict(b) for b in blocks_or_geneious]  # type: ignore[arg-type]


def audit_codon_consistency(
    raw_records: Union[Mapping[str, ParsedRecord], Sequence[ParsedRecord]],
    aln_seqs: Mapping[str, str],
    blocks_or_geneious: Union[Path, str, Sequence[Mapping[str, Any]]],
    genetic_code: int = 1,
    allow_overlap: bool = True,
    qc_statuses: Optional[Mapping[Tuple[str, str], str]] = None,
    exclude_statuses: FrozenSet[str] = frozenset({"ABSENT", "DEGRADED"}),
    min_consistency_pct: float = 100.0,
    check_stop_column: bool = True,
    transforms: Optional[Mapping[str, Any]] = None,
    check_unannotated: bool = True,
) -> Dict[str, BlockCodonAudit]:
    """Independently audit codon-position consistency and stop columns across coding blocks."""
    raw_map: Dict[str, ParsedRecord] = (
        dict(raw_records) if isinstance(raw_records, Mapping) else {r.id: r for r in raw_records}
    )
    blocks = _load_blocks_from_source(blocks_or_geneious, allow_overlap=allow_overlap)

    r2a_and_feats: Dict[str, Tuple[List[int], List[Tuple[ParsedFeature, Dict[int, int], List[Tuple[int, int, Dict[int, int]]]]]]] = {}
    for rid in aln_seqs:
        if rid not in raw_map:
            continue
        rec = raw_map[rid]
        if transforms and rid in transforms:
            t_info = transforms[rid]
            if isinstance(t_info, Mapping):
                flipped = bool(t_info.get("flipped", False))
                off = int(t_info.get("rotation_offset", 0))
            else:
                flipped = bool(t_info[0])
                off = int(t_info[1])
            rec = _transform_record_for_audit(rec, flipped, off)
        r2a = _build_raw_to_aln_independent(rec.seq, aln_seqs[rid])
        cds_maps = []
        for f in rec.features:
            if f.feature_type == "CDS":
                full_m, per_seg = codon_pos_map_independent(f, seq_len=len(rec.seq))
                cds_maps.append((f, full_m, per_seg))
        r2a_and_feats[rid] = (r2a, cds_maps)

    results: Dict[str, BlockCodonAudit] = {}
    stops = STOP_CODONS.get(genetic_code, STOP_CODONS[1])

    for blk in blocks:
        b_name = str(blk["block_name"])
        b_type = str(blk.get("block_type", "CDS"))
        c0 = int(blk["aln_start"])
        c1 = int(blk["aln_end"])
        b_strand = int(blk.get("strand", 1))
        pri_gene = str(blk.get("priority_gene", "") or "")

        colpos: Dict[int, Dict[str, int]] = defaultdict(dict)
        excluded_records: Dict[str, str] = {}
        unannotated_rids: List[str] = []

        for rid, (r2a, cds_maps) in r2a_and_feats.items():
            if qc_statuses:
                st = qc_statuses.get((rid, b_name))
                if st in exclude_statuses:
                    excluded_records[rid] = st
                    continue
            a2r = {ci: ri for ri, ci in enumerate(r2a[:-1]) if c0 <= ci < c1}
            if not a2r:
                continue
            if not cds_maps:
                unannotated_rids.append(rid)
                continue

            same_strand = [item for item in cds_maps if item[0].strand == b_strand]
            pool = same_strand if same_strand else cds_maps

            scored: List[Tuple[int, int, ParsedFeature, Dict[int, int]]] = []
            for feat, full_m, per_seg in pool:
                best_seg_map = full_m
                best_seg_ov = sum(1 for ri in a2r.values() if ri in full_m)
                # Prefer individual segment map when segments overlap (ribosomal slippage)
                if len(per_seg) > 1:
                    for _s, _e, sm in per_seg:
                        ov = sum(1 for ri in a2r.values() if ri in sm)
                        if ov >= best_seg_ov and ov > 0:
                            best_seg_ov = ov
                            best_seg_map = sm
                if best_seg_ov > 0:
                    pri_bonus = 1 if (pri_gene and feat.gene_name == pri_gene) else 0
                    scored.append((best_seg_ov, pri_bonus, feat, best_seg_map))

            if not scored:
                unannotated_rids.append(rid)
                continue

            _ov, _pb, _best_feat, best_map = max(scored, key=lambda x: (x[1], x[0]))
            for ci, ri in a2r.items():
                if ri in best_map:
                    colpos[ci][rid] = best_map[ri]

        col_consistent: Dict[int, bool] = {}
        discordant: Counter = Counter()
        col_mode: Dict[int, int] = {}
        for ci in sorted(colpos):
            d = colpos[ci]
            mode, cnt = Counter(d.values()).most_common(1)[0]
            col_mode[ci] = mode
            if cnt == len(d):
                col_consistent[ci] = True
            else:
                col_consistent[ci] = False
                for rid, pos in d.items():
                    if pos != mode:
                        discordant[rid] += 1

        triplets: List[Tuple[int, int, int]] = []
        if len(colpos) >= 3 and col_mode:
            sorted_cols = sorted(col_mode)
            idx = 0
            while idx + 2 < len(sorted_cols):
                c_a, c_b, c_c = sorted_cols[idx], sorted_cols[idx + 1], sorted_cols[idx + 2]
                if b_strand == 1 and (col_mode[c_a], col_mode[c_b], col_mode[c_c]) == (0, 1, 2):
                    triplets.append((c_a, c_b, c_c))
                    idx += 3
                elif b_strand == -1 and (col_mode[c_a], col_mode[c_b], col_mode[c_c]) == (2, 1, 0):
                    triplets.append((c_a, c_b, c_c))
                    idx += 3
                else:
                    idx += 1

        # Reject interior split-codon gaps ("-" in cod and cod != "---") across modal triplets for annotated CDSs
        if triplets:
            unann_set = set(unannotated_rids)
            for rid in r2a_and_feats:
                if rid in excluded_records or rid in unann_set:
                    continue
                seq = aln_seqs[rid]
                non_gap_cols = [ci for ci in range(c0, c1) if seq[ci] != "-"]
                if not non_gap_cols:
                    continue
                first_col, last_col = non_gap_cols[0], non_gap_cols[-1]
                for t_cols in triplets:
                    if t_cols[0] < first_col or t_cols[2] > last_col:
                        continue
                    cod = "".join(seq[c] for c in t_cols)
                    if "-" in cod and cod != "---":
                        for c in t_cols:
                            if c in col_consistent:
                                col_consistent[c] = False
                            if colpos[c].get(rid) == col_mode.get(c):
                                discordant[rid] += 1

        audited_cols = len(colpos)
        consistent_cols = sum(1 for ok in col_consistent.values() if ok)
        consistent_pct = 100.0 * consistent_cols / max(1, audited_cols)

        # Check terminal stop column if requested
        stop_ok: Optional[bool] = None
        if check_stop_column and audited_cols >= 3 and triplets:
            ordered_triplets = list(reversed(triplets)) if b_strand == -1 else triplets
            last_triplet = ordered_triplets[-1]
            stop_hits = 0
            non_stop_sense_hits = 0
            drifted_stop_hits = 0
            for rid in r2a_and_feats:
                if rid in excluded_records:
                    continue
                codon_chars = "".join(aln_seqs[rid][c] for c in last_triplet)
                if b_strand == -1:
                    codon_chars = revcomp(codon_chars)
                if codon_chars == "---":
                    for prev_t in reversed(ordered_triplets[:-1]):
                        prev_cod = "".join(aln_seqs[rid][c] for c in prev_t)
                        if prev_cod == "---":
                            continue
                        if b_strand == -1:
                            prev_cod = revcomp(prev_cod)
                        if "-" not in prev_cod and prev_cod.upper() in stops:
                            drifted_stop_hits += 1
                        break
                    continue
                if codon_chars.upper() in stops:
                    stop_hits += 1
                elif "-" not in codon_chars:
                    non_stop_sense_hits += 1
            if stop_hits > 0 or drifted_stop_hits > 0:
                stop_ok = stop_hits > 0 and non_stop_sense_hits == 0 and drifted_stop_hits == 0

        # Check unannotated queries against modal codon frame
        unann_ok: Optional[bool] = None
        if check_unannotated and unannotated_rids and col_mode:
            unann_ok = True
            for rid in unannotated_rids:
                seq = aln_seqs[rid]
                for t_cols in triplets:
                    cod = "".join(seq[c] for c in t_cols)
                    if "-" in cod and cod != "---":
                        unann_ok = False
                        break
                if not unann_ok:
                    break

        audit = BlockCodonAudit(
            block_name=b_name,
            block_type=b_type,
            strand=b_strand,
            aln_start=c0,
            aln_end=c1,
            audited_cols=audited_cols,
            consistent_cols=consistent_cols,
            consistent_pct=consistent_pct,
            discordant_records=dict(discordant),
            excluded_records=excluded_records,
            stop_column_ok=stop_ok,
            unannotated_frame_ok=unann_ok,
        )
        results[b_name] = audit

    for b_name, audit in results.items():
        if audit.audited_cols > 0:
            assert audit.consistent_pct >= min_consistency_pct, (
                f"Block '{b_name}' codon consistency {audit.consistent_pct:.2f}% < {min_consistency_pct:.2f}% "
                f"(discordant={audit.discordant_records})"
            )
    return results


@dataclass
class NexusPartitionResult:
    charsets: Dict[str, Set[int]]
    raw_expressions: Dict[str, str]
    aln_length: int


def parse_nexus_sets_and_verify(
    nexus_path: Union[Path, str],
    expected_aln_len: int,
    expected_blocks: Optional[Sequence[Mapping[str, Any]]] = None,
) -> NexusPartitionResult:
    """Strictly validate NEXUS SETS partition syntax, 1..L disjoint complete coverage, and codon strides."""
    text = Path(nexus_path).read_text(encoding="utf-8")
    non_empty = [ln.strip() for ln in text.splitlines() if ln.strip()]
    assert non_empty and non_empty[0].lower().startswith("#nexus"), "NEXUS file must start with #nexus"

    cleaned = re.sub(r"\[[^\]]*\]", "", text)
    m = re.search(r"(?is)\bbegin\s+sets\s*;(.*?)\bend(?:block)?\s*;", cleaned)
    assert m is not None, "Missing 'begin sets; ... end;' block in NEXUS file"
    sets_body = m.group(1)

    charsets: Dict[str, Set[int]] = {}
    raw_expressions: Dict[str, str] = {}
    for stmt in sets_body.split(";"):
        stmt_s = stmt.strip()
        if not stmt_s:
            continue
        cm = re.match(r"(?is)^charset\s+(['\"]?)([^='\"\s]+)\1\s*=\s*(.+)$", stmt_s)
        if not cm:
            continue
        cname = cm.group(2)
        expr = cm.group(3).strip()
        assert cname not in charsets, f"Duplicate charset name '{cname}'"
        raw_expressions[cname] = expr
        indices: Set[int] = set()
        for tok in expr.split():
            rm = re.match(r"^(\d+)-(\d+)(?:\\(\d+))?$", tok)
            if rm:
                a, b = int(rm.group(1)), int(rm.group(2))
                stride = int(rm.group(3)) if rm.group(3) else 1
                assert a <= b, f"Invalid reversed/empty NEXUS range '{tok}' in charset '{cname}'"
                assert stride > 0, f"Invalid stride '{stride}' in charset '{cname}'"
                vals = list(range(a, b + 1, stride))
            elif re.match(r"^\d+$", tok):
                vals = [int(tok)]
            else:
                raise AssertionError(f"Unrecognized NEXUS charset token '{tok}' in '{cname}'")
            for v in vals:
                assert 1 <= v <= expected_aln_len, f"Index {v} out of range 1..{expected_aln_len} in '{cname}'"
                assert v not in indices, f"Duplicate index {v} inside charset '{cname}'"
                indices.add(v)
        charsets[cname] = indices

    assert charsets, "No charset statements found inside NEXUS sets block"
    owner: Dict[int, str] = {}
    for cname, idxs in charsets.items():
        for v in idxs:
            assert v not in owner, f"Overlapping NEXUS charsets '{owner[v]}' and '{cname}' at column {v}"
            owner[v] = cname

    expected_set = set(range(1, expected_aln_len + 1))
    assert set(owner.keys()) == expected_set, (
        f"NEXUS charsets do not cover 1..{expected_aln_len}: "
        f"missing={sorted(expected_set - set(owner.keys()))[:10]}"
    )

    if expected_blocks:
        for blk in expected_blocks:
            aln_len = int(blk["aln_length"])
            if aln_len <= 0:
                continue
            c_start = int(blk["aln_start"]) + 1
            c_end = int(blk["aln_end"])
            btype = blk["block_type"]
            if btype in ("CDS", "CDS_OVERLAP") and not blk.get("codon_fallback"):
                pref = int(blk.get("prefix_cols", 0))
                suff = int(blk.get("suffix_cols", 0))
                strand = int(blk.get("strand", 1))
                cod_start = c_start + pref
                cod_end = c_end - suff
                assert cod_start <= cod_end, (
                    f"Invalid coding span {cod_start}..{cod_end} in block '{blk['block_name']}'"
                )
                assert (cod_end - cod_start + 1) % 3 == 0, (
                    f"Coding span {cod_start}..{cod_end} length {cod_end - cod_start + 1} "
                    f"not divisible by 3 in block '{blk['block_name']}'"
                )
                for nc_col in list(range(c_start, cod_start)) + list(range(cod_end + 1, c_end + 1)):
                    nc_cname = owner[nc_col].lower()
                    assert not any(tag in nc_cname for tag in ("pos1", "pos2", "pos3")), (
                        f"Prefix/suffix column {nc_col} of block '{blk['block_name']}' "
                        f"must not be in codon position charset '{owner[nc_col]}'"
                    )
                # Verify 3 charsets for pos1/pos2/pos3 covering complete coding span
                pos_sets: Dict[int, Set[int]] = {}
                for pos in (1, 2, 3):
                    matched_names = [
                        cn
                        for cn, idxs in charsets.items()
                        if f"pos{pos}" in cn.lower() and any(cod_start <= x <= cod_end for x in idxs)
                    ]
                    assert matched_names, f"Missing pos{pos} charset for coding block '{blk['block_name']}'"
                    pos_sets[pos] = set().union(*(charsets[cn] for cn in matched_names))
                c = cod_start
                while c + 2 <= cod_end:
                    if strand == 1:
                        assert c in pos_sets[1] and (c + 1) in pos_sets[2] and (c + 2) in pos_sets[3], (
                            f"Codon stride mismatch at {c}..{c+2} in block '{blk['block_name']}'"
                        )
                    else:
                        assert c in pos_sets[3] and (c + 1) in pos_sets[2] and (c + 2) in pos_sets[1], (
                            f"Minus-strand codon stride mismatch at {c}..{c+2} in block '{blk['block_name']}'"
                        )
                    c += 3

    return NexusPartitionResult(charsets=charsets, raw_expressions=raw_expressions, aln_length=expected_aln_len)


@dataclass
class GeneiousAudit:
    num_seqs: int
    aln_length: int
    seq_names: List[str]
    seq_descriptions: Dict[str, str]
    seq_lengths: Dict[str, int]
    consensus_blocks: List[Dict[str, Any]]
    seq_block_tracks: Dict[str, List[Dict[str, Any]]]
    bio_annotations: Dict[str, List[Dict[str, Any]]]


def verify_geneious_zip(
    zip_path: Union[Path, str],
    expect_seq_tracks: bool = False,
    expected_seq_ids: Optional[Sequence[str]] = None,
    expected_aln_len: Optional[int] = None,
    expected_blocks: Optional[Sequence[Mapping[str, Any]]] = None,
    expected_minus_genes: Optional[Set[str]] = None,
) -> GeneiousAudit:
    """Validate .geneious ZIP structure, UTF-8 XML hygiene, consensus blocks, and strand directions."""
    p = Path(zip_path)
    assert p.exists(), f"Missing Geneious archive: {p}"
    with zipfile.ZipFile(p, "r") as zf:
        names = zf.namelist()
        assert len(names) >= 1, "Empty .geneious ZIP archive"
        raw_bytes = zf.read(names[0])

    xml_text = raw_bytes.decode("utf-8")
    assert _XML_ILLEGAL_RE.search(xml_text) is None, "Illegal XML control character found in .geneious XML"
    root = ET.fromstring(xml_text)

    seq_len_field = root.findtext(".//fields/sequence_length")
    num_seqs_field = root.findtext(".//fields/number_of_sequences")
    doc_el = root.find(".//DefaultAlignmentDocument")
    assert doc_el is not None, "Missing <DefaultAlignmentDocument> in .geneious XML"

    seq_names: List[str] = []
    seq_descs: Dict[str, str] = {}
    seq_lens: Dict[str, int] = {}
    seq_block_tracks: Dict[str, List[Dict[str, Any]]] = {}
    bio_annotations: Dict[str, List[Dict[str, Any]]] = {}
    seen_minus_genes: Set[str] = set()

    for seq_el in doc_el.findall("./sequences/seq"):
        sname = seq_el.findtext("name") or ""
        sdesc = seq_el.findtext("description") or ""
        char_seq = seq_el.findtext("charSequence") or ""
        seq_names.append(sname)
        seq_descs[sname] = sdesc
        seq_lens[sname] = len(char_seq)
        seq_block_tracks[sname] = []
        bio_annotations[sname] = []

        for ann in seq_el.findall("./sequenceAnnotations/annotation"):
            atype = ann.findtext("type") or ""
            adesc = ann.findtext("description") or ""
            ivs = [
                {
                    "min": int(iv.findtext("minimumIndex") or "0"),
                    "max": int(iv.findtext("maximumIndex") or "0"),
                    "direction": iv.findtext("direction") or "",
                }
                for iv in ann.findall("./intervals/interval")
            ]
            rec_ann = {"type": atype, "description": adesc, "intervals": ivs}
            if atype.startswith("Smart-Align:"):
                seq_block_tracks[sname].append(rec_ann)
            else:
                bio_annotations[sname].append(rec_ann)
                if expected_minus_genes:
                    for mg in expected_minus_genes:
                        if mg in adesc:
                            seen_minus_genes.add(mg)
                            assert ivs, f"Missing intervals for minus-strand gene '{adesc}' on '{sname}'"
                            for iv in ivs:
                                assert iv["direction"] == "rightToLeft", (
                                    f"Expected rightToLeft for minus-strand gene '{adesc}' on '{sname}', got {iv['direction']}"
                                )

    assert seq_names, "No <seq> elements in .geneious XML"
    if expected_minus_genes:
        missing_minus = set(expected_minus_genes) - seen_minus_genes
        assert not missing_minus, (
            f"Expected minus-strand gene(s) {sorted(missing_minus)} not found in .geneious bio_annotations"
        )
    unique_lens = set(seq_lens.values())
    assert len(unique_lens) == 1, f"Non-uniform sequence lengths in .geneious: {seq_lens}"
    actual_len = next(iter(unique_lens))

    if num_seqs_field is not None:
        assert int(num_seqs_field) == len(seq_names)
    if seq_len_field is not None:
        assert int(seq_len_field) == actual_len
    if expected_seq_ids is not None:
        assert set(seq_names) == set(expected_seq_ids)
    if expected_aln_len is not None:
        assert actual_len == expected_aln_len

    for sname, tracks in seq_block_tracks.items():
        if expect_seq_tracks:
            assert len(tracks) > 0, f"Expected per-sequence Smart-Align tracks for '{sname}'"
        else:
            assert len(tracks) == 0, f"Unexpected per-sequence Smart-Align tracks for '{sname}'"

    consensus_blocks: List[Dict[str, Any]] = []
    for ann in doc_el.findall("./annotationsOnConsensus/annotation"):
        iv = ann.find("./intervals/interval")
        assert iv is not None
        quals = {q.findtext("name") or "": q.findtext("value") or "" for q in ann.findall("./qualifiers/qualifier")}
        consensus_blocks.append(
            {
                "description": ann.findtext("description") or "",
                "type": ann.findtext("type") or "",
                "min": int(iv.findtext("minimumIndex") or "0"),
                "max": int(iv.findtext("maximumIndex") or "0"),
                "direction": iv.findtext("direction") or "",
                "qualifiers": quals,
            }
        )

    if consensus_blocks:
        prev_end = 0
        for cb in consensus_blocks:
            assert cb["type"] in ("Smart-Align: Codon MSA", "Smart-Align: Nucleotide MSA")
            assert cb["min"] == prev_end + 1, f"Non-contiguous consensus block {cb} after {prev_end}"
            assert cb["max"] >= cb["min"]
            prev_end = cb["max"]
        assert prev_end == actual_len, f"Consensus blocks end at {prev_end} != {actual_len}"

    if expected_blocks is not None:
        assert len(consensus_blocks) == len([b for b in expected_blocks if int(b["aln_length"]) > 0])

    return GeneiousAudit(
        num_seqs=len(seq_names),
        aln_length=actual_len,
        seq_names=seq_names,
        seq_descriptions=seq_descs,
        seq_lengths=seq_lens,
        consensus_blocks=consensus_blocks,
        seq_block_tracks=seq_block_tracks,
        bio_annotations=bio_annotations,
    )


def verify_qc_tsv(
    tsv_path: Union[Path, str],
    expected_records: Optional[Set[str]] = None,
    expected_blocks: Optional[Set[str]] = None,
    *,
    require_transforms: bool = False,
) -> Dict[Tuple[str, str], Dict[str, str]]:
    """Validate --qc-tsv schema, statuses, numeric ranges, and return (record_id, block_name) -> row."""
    p = Path(tsv_path)
    assert p.exists(), f"Missing QC TSV: {p}"
    rows: Dict[Tuple[str, str], Dict[str, str]] = {}
    with p.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames is not None, "Empty QC TSV header"
        field_set = set(reader.fieldnames)
        missing_cols = [
            canonical
            for canonical in QC_SEMANTIC_COLUMNS
            if not any(alias in field_set for alias in QC_COLUMN_ALIASES.get(canonical, (canonical,)))
        ]
        assert not missing_cols, f"QC TSV missing required columns: {missing_cols}"

        has_flipped = "flipped" in field_set
        has_rotation_offset = "rotation_offset" in field_set
        if require_transforms:
            missing_tf = [c for c in QC_TRANSFORM_COLUMNS if c not in field_set]
            assert not missing_tf, f"QC TSV missing required transform columns: {missing_tf}"

        for raw_row in reader:
            row = dict(raw_row)
            rid = row["record_id"]
            bname = row["block_name"]

            for canonical, aliases in QC_COLUMN_ALIASES.items():
                present = [col for col in aliases if col in field_set]
                if canonical == "status":
                    norm_vals: List[str] = []
                    for col in present:
                        raw_st = (row.get(col) or "").strip()
                        norm_st = QC_STATUS_ALIASES.get(raw_st, raw_st)
                        assert norm_st in VALID_QC_STATUSES, (
                            f"Invalid QC status '{raw_st}' in column '{col}' for ({rid}, {bname})"
                        )
                        norm_vals.append(norm_st)
                    if len(set(norm_vals)) > 1:
                        raise AssertionError(
                            f"Conflicting QC status values across {present} for ({rid}, {bname}): "
                            f"{[row.get(c) for c in present]}"
                        )
                    row[canonical] = norm_vals[0]
                else:
                    vals = [(row.get(col) or "").strip() for col in present]
                    if len(set(vals)) > 1:
                        raise AssertionError(
                            f"Conflicting QC values for '{canonical}' across {present} for ({rid}, {bname}): {vals}"
                        )
                    row[canonical] = row.get(present[0]) or ""

            status = row["status"]
            comp = float(row["completeness_pct"])
            assert 0.0 <= comp <= 100.0, f"Invalid completeness_pct={comp}"
            istops = int(row["internal_stops"])
            assert istops >= 0
            if status == "PREMATURE_STOP":
                assert istops >= 1, f"Expected internal_stops >= 1 for PREMATURE_STOP, got {istops}"
            elif status == "INTACT":
                assert istops == 0, f"Expected internal_stops == 0 for INTACT, got {istops}"
            fsc = int(row["frameshift_count"])
            assert fsc >= 0
            if status == "FRAMESHIFT":
                assert fsc >= 1, f"Expected frameshift_count >= 1 for FRAMESHIFT, got {fsc}"
            pct_n = float(row["pct_n"])
            assert 0.0 <= pct_n <= 100.0
            lid = row["liftover_identity_pct"].strip()
            if lid and lid.upper() != "NA":
                assert 0.0 <= float(lid) <= 100.0
            for dk in ("boundary_delta_5p", "boundary_delta_3p"):
                dv = (row.get(dk) or "").strip()
                if dv and dv.upper() != "NA":
                    int(dv)
            if require_transforms or has_flipped:
                assert (row.get("flipped") or "").strip().lower() in ("true", "false", "0", "1"), (
                    f"Invalid flipped value '{row.get('flipped')}' for ({rid}, {bname})"
                )
            if require_transforms or has_rotation_offset:
                assert int(row["rotation_offset"]) >= 0
            key = (rid, bname)
            assert key not in rows, f"Duplicate QC TSV row for ({rid!r}, {bname!r})"
            rows[key] = row

    assert rows, "QC TSV contains 0 data rows"
    if expected_records:
        seen_rids = {r for r, _ in rows}
        assert expected_records.issubset(seen_rids), f"QC TSV missing records: {expected_records - seen_rids}"
    if expected_blocks:
        seen_blks = {b for _, b in rows}
        assert expected_blocks.issubset(seen_blks), f"QC TSV missing blocks: {expected_blocks - seen_blks}"
    return rows


def verify_manifest_json(
    json_path: Union[Path, str],
    input_paths: Optional[Sequence[Union[Path, str]]] = None,
    output_paths: Optional[Sequence[Union[Path, str]]] = None,
    expected_reference: Optional[Union[str, Mapping[str, str]]] = None,
    expected_block_mode: Optional[str] = None,
) -> Dict[str, Any]:
    """Validate --manifest JSON schema, tool versions, transforms, and SHA-256 digests."""
    p = Path(json_path)
    assert p.exists(), f"Missing manifest JSON: {p}"
    data = json.loads(p.read_text(encoding="utf-8"))
    assert isinstance(data, dict)

    required_keys = (
        "smart_align_version",
        "timestamp_utc",
        "tool_versions",
        "cli_args",
        "reference_id",
        "block_mode",
        "blocks",
        "transforms",
        "qc_summary",
        "checksums",
    )
    missing = [k for k in required_keys if k not in data]
    assert not missing, f"Manifest missing required keys: {missing}"
    assert "mafft" in data["tool_versions"], "Manifest tool_versions missing 'mafft'"
    assert data["block_mode"] in ("reference", "union")
    if expected_block_mode is not None:
        assert data["block_mode"] == expected_block_mode
    if expected_reference is not None:
        assert data["reference_id"] == expected_reference

    transforms = data["transforms"]
    assert isinstance(transforms, dict)
    for rid, t_val in transforms.items():
        assert isinstance(t_val, dict), f"Transform for '{rid}' is not a dict"
        assert isinstance(t_val.get("flipped"), bool), f"Transform '{rid}' flipped must be bool"
        rot = t_val.get("rotation_offset")
        assert isinstance(rot, int) and not isinstance(rot, bool) and rot >= 0, (
            f"Transform '{rid}' rotation_offset must be non-negative int (got {rot!r})"
        )

    checksums = data["checksums"]
    assert isinstance(checksums, dict) and "inputs" in checksums and "outputs" in checksums
    hex_re = re.compile(r"^[0-9a-f]{64}$")
    for bucket in ("inputs", "outputs"):
        for k, digest in checksums[bucket].items():
            assert isinstance(digest, str) and hex_re.match(digest), f"Invalid SHA-256 for {k}: {digest}"

    def _match_digest(bucket_map: Mapping[str, str], target_path: Union[Path, str]) -> None:
        tp = Path(target_path)
        actual_sha = hashlib.sha256(tp.read_bytes()).hexdigest()
        candidates = {str(tp), str(tp.resolve()), tp.name}
        matched = [v for k, v in bucket_map.items() if k in candidates or Path(k).name == tp.name]
        assert matched, f"Path '{tp}' not found in manifest checksums keys {list(bucket_map.keys())}"
        assert actual_sha in matched, f"SHA-256 mismatch for '{tp}': actual={actual_sha} vs manifest={matched}"

    for ip in input_paths or ():
        _match_digest(checksums["inputs"], ip)
    for op in output_paths or ():
        _match_digest(checksums["outputs"], op)
    return data


def verify_gff3_and_gbk(
    gff3_path: Union[Path, str],
    ungapped_gff3_path: Union[Path, str],
    gbk_path: Union[Path, str],
    aligned_seqs: Optional[Mapping[str, str]] = None,
    raw_seqs: Optional[Mapping[str, str]] = None,
    ungapped_gbk: bool = False,
    forbid_date: str = "28-OCT-2026",
    circular_seqids: Optional[Set[str]] = None,
) -> Tuple[Dict[str, List[ParsedFeature]], Dict[str, List[ParsedFeature]], List[ParsedRecord]]:
    """Verify gapped/ungapped GFF3 coordinates + cumulative phases and GenBank formatting/content."""
    gff_p = Path(gff3_path)
    ugff_p = Path(ungapped_gff3_path)
    gbk_p = Path(gbk_path)

    gff_lines = gff_p.read_text(encoding="utf-8").splitlines()
    assert gff_lines and gff_lines[0].strip() == "##gff-version 3"
    ugff_lines = ugff_p.read_text(encoding="utf-8").splitlines()
    assert ugff_lines and ugff_lines[0].strip() == "##gff-version 3"

    g_feats, g_regions = parse_gff3_independent(gff_p, return_regions=True, circular_seqids=circular_seqids)
    ug_feats, ug_regions = parse_gff3_independent(ugff_p, return_regions=True, circular_seqids=circular_seqids)

    if aligned_seqs:
        aln_len = len(next(iter(aligned_seqs.values())))
        for rid in aligned_seqs:
            if rid in g_regions:
                assert g_regions[rid] == (1, aln_len), f"GFF region mismatch for {rid}: {g_regions[rid]}"
        for rid, feats in g_feats.items():
            seq = aligned_seqs.get(rid, "")
            for feat in feats:
                assert 0 <= feat.start < feat.end <= len(seq)

    if raw_seqs:
        for rid, rseq in raw_seqs.items():
            if rid in ug_regions:
                assert ug_regions[rid] == (1, len(rseq)), f"Ungapped GFF region mismatch for {rid}: {ug_regions[rid]}"
        for rid, feats in ug_feats.items():
            seq = raw_seqs.get(rid, "")
            for feat in feats:
                assert 0 <= feat.start < feat.end <= len(seq), (
                    f"Ungapped GFF3 feature out of bounds for '{rid}': [{feat.start}, {feat.end}) vs len={len(seq)}"
                )

    # Check raw segment cumulative phases in both GFF3 files
    for check_p, seq_map, region_map in (
        (gff_p, aligned_seqs, g_regions),
        (ugff_p, raw_seqs, ug_regions),
    ):
        seg_groups: Dict[Tuple[str, str], List[Tuple[int, int, int, int]]] = defaultdict(list)
        for line in check_p.read_text(encoding="utf-8").splitlines():
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] != "CDS":
                continue
            rid, s0, e0, strand_s, ph_s, attrs = cols[0], int(cols[3]) - 1, int(cols[4]), cols[6], cols[7], cols[8]
            assert ph_s in ("0", "1", "2"), f"Invalid GFF3 CDS phase '{ph_s}' in {check_p.name}: {line}"
            ph = int(ph_s)
            strand = -1 if strand_s == "-" else 1
            id_m = re.search(r"(?:^|;)ID=([^;]+)", attrs)
            par_m = re.search(r"(?:^|;)Parent=([^;]+)", attrs)
            _group_key = f"ID:{id_m.group(1)}" if id_m else (f"Parent:{par_m.group(1)}" if par_m else "")
            if _group_key:
                seg_groups[(rid, _group_key)].append((s0, e0, strand, ph))
        for (rid, fid), segs in seg_groups.items():
            if len(segs) <= 1:
                continue
            strand = segs[0][2]
            asc = sorted(segs, key=lambda x: (x[0], x[1]))
            seq_len: Optional[int] = None
            if seq_map and rid in seq_map:
                seq_len = len(seq_map[rid])
            elif rid in region_map:
                seq_len = region_map[rid][1]
            is_wrapped = bool(
                circular_seqids is not None
                and rid in circular_seqids
                and seq_len is not None
                and seq_len > 0
                and len(asc) >= 2
                and asc[0][0] == 0
                and asc[-1][1] == seq_len
            )
            if is_wrapped:
                coord_to_seg: Dict[Tuple[int, int], List[Tuple[int, int, int, int]]] = defaultdict(list)
                for item in asc:
                    coord_to_seg[(item[0], item[1])].append(item)
                plus_wrap_coords = _plus_wrap_order([(x[0], x[1]) for x in asc])
                ordered_coords = list(reversed(plus_wrap_coords)) if strand == -1 else plus_wrap_coords
                ordered = [coord_to_seg[c].pop(0) for c in ordered_coords]
            else:
                ordered = list(reversed(asc)) if strand == -1 else asc
            expected_ph = ordered[0][3]
            for idx, (s0, e0, _st, ph) in enumerate(ordered):
                assert ph == expected_ph, (
                    f"GFF3 cumulative phase mismatch in {check_p.name} ({rid} {fid} seg {idx}): "
                    f"got {ph}, expected {expected_ph}"
                )
                if seq_map and rid in seq_map:
                    seg_nt_len = len(seq_map[rid][s0:e0].replace("-", ""))
                else:
                    seg_nt_len = e0 - s0
                expected_ph = (3 - ((seg_nt_len - expected_ph) % 3)) % 3

    gbk_text = gbk_p.read_text(encoding="utf-8")
    for raw_rec in re.split(r"(?m)^\s*//\s*$", gbk_text):
        if not raw_rec.strip():
            continue
        in_features = False
        for line in re.split(r"\r?\n", raw_rec):
            if line.startswith("FEATURES"):
                in_features = True
                continue
            if line.startswith("ORIGIN"):
                in_features = False
                continue
            if in_features:
                assert len(line) <= 80, f"GenBank FEATURES line exceeds 80 chars ({len(line)}): {line}"

    gbk_recs = parse_genbank_independent(gbk_p)
    assert gbk_recs, f"No records parsed from {gbk_p}"
    for rec in gbk_recs:
        ldate = rec.metadata.get("locus_date", "")
        assert re.match(r"^\d{2}-[A-Z]{3}-\d{4}$", ldate), f"Invalid LOCUS date '{ldate}'"
        assert ldate != forbid_date, f"Hardcoded forbidden LOCUS date '{forbid_date}' detected"
        for bad_hdr in ("ORGANISM", "AUTHORS", "TITLE", "JOURNAL"):
            assert bad_hdr not in rec.description, f"Header leak '{bad_hdr}' in DEFINITION: {rec.description}"
        if ungapped_gbk:
            assert "-" not in rec.seq, "Expected ungapped ORIGIN when --ungapped-genbank active"
            if raw_seqs and rec.id in raw_seqs:
                assert rec.seq.upper() == raw_seqs[rec.id].upper()
        elif aligned_seqs and rec.id in aligned_seqs:
            assert rec.seq.upper() == aligned_seqs[rec.id].upper()
        for feat in rec.features:
            assert 0 <= feat.start <= feat.end <= len(rec.seq)

    return g_feats, ug_feats, gbk_recs


def verify_blocks_bed_and_tsv(
    bed_path: Union[Path, str],
    tsv_path: Union[Path, str],
    expected_aln_len: int,
) -> List[Dict[str, str]]:
    """Validate --blocks-tsv and --blocks-bed schema, contiguous alignment span, and parity."""
    tsv_p = Path(tsv_path)
    bed_p = Path(bed_path)
    assert tsv_p.exists(), f"Missing blocks TSV: {tsv_p}"
    assert bed_p.exists(), f"Missing blocks BED: {bed_p}"

    required_tsv = (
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
    )
    with tsv_p.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames is not None
        missing = [c for c in required_tsv if c not in reader.fieldnames]
        assert not missing, f"blocks TSV missing columns: {missing}"
        tsv_rows = list(reader)

    assert tsv_rows, "blocks TSV is empty"
    prev_aln_end = 0
    total_len = 0
    for row in tsv_rows:
        a0 = int(row["aln_start"])
        a1 = int(row["aln_end"])
        alen = int(row["aln_length"])
        assert a1 - a0 == alen
        assert a0 == prev_aln_end, f"Non-contiguous aln_start {a0} != {prev_aln_end}"
        prev_aln_end = a1
        total_len += alen
        assert int(row["strand"]) in (1, -1)
    assert total_len == expected_aln_len, f"sum(aln_length)={total_len} != {expected_aln_len}"

    bed_rows = [
        ln.split("\t")
        for ln in bed_p.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.startswith("#") and not ln.startswith("track")
    ]
    assert len(bed_rows) == len(tsv_rows), f"BED row count {len(bed_rows)} != TSV row count {len(tsv_rows)}"
    for brow, trow in zip(bed_rows, tsv_rows):
        assert len(brow) >= 6, f"BED row has <6 columns: {brow}"
        assert int(brow[1]) == int(trow["ref_start"])
        assert int(brow[2]) == int(trow["ref_end"])
        assert brow[3] == trow["block_name"]
        expected_strand = "-" if int(trow["strand"]) == -1 else "+"
        assert brow[5] == expected_strand

    return tsv_rows


def verify_per_gene_dir(
    per_gene_dir: Union[Path, str],
    expected_genes: Optional[Sequence[str]] = None,
    strip_stops: bool = False,
    genetic_code: int = 1,
) -> Dict[str, Tuple[Dict[str, str], Dict[str, str]]]:
    """Validate per-gene codon NT and AA MSAs including --strip-stops HyPhy/PAML readiness."""
    d = Path(per_gene_dir)
    assert d.is_dir(), f"Missing per-gene directory: {d}"
    aa_files = sorted(d.glob("*.aa.fasta"))
    nt_files = sorted(p for p in d.glob("*.fasta") if not p.name.endswith(".aa.fasta"))
    assert nt_files, f"No per-gene .fasta files found in {d}"
    assert len(aa_files) == len(nt_files), f"Mismatch between NT ({len(nt_files)}) and AA ({len(aa_files)}) files"

    stops = STOP_CODONS.get(genetic_code, STOP_CODONS[1])
    parsed: Dict[str, Tuple[Dict[str, str], Dict[str, str]]] = {}
    for nt_p in nt_files:
        gene_stem = nt_p.stem
        aa_p = d / f"{gene_stem}.aa.fasta"
        assert aa_p.exists(), f"Missing AA FASTA for {nt_p.name}"
        nt_map = parse_fasta_independent(nt_p)
        aa_map = parse_fasta_independent(aa_p)
        assert set(nt_map.keys()) == set(aa_map.keys())
        nt_lens = {len(s) for s in nt_map.values()}
        aa_lens = {len(s) for s in aa_map.values()}
        assert len(nt_lens) == 1 and len(aa_lens) == 1
        nt_l = next(iter(nt_lens))
        aa_l = next(iter(aa_lens))
        assert nt_l % 3 == 0, f"{nt_p.name} aligned length {nt_l} not divisible by 3"
        assert nt_l == 3 * aa_l, f"{nt_p.name} length {nt_l} != 3 * {aa_l}"
        for rid, seq in nt_map.items():
            aa_seq = aa_map[rid]
            for c_idx in range(aa_l):
                codon = seq[c_idx * 3 : (c_idx + 1) * 3]
                aa_ch = aa_seq[c_idx]
                assert not ("-" in codon and codon != "---"), (
                    f"Split-codon gap '{codon}' at codon {c_idx} in {nt_p.name} for '{rid}'"
                )
                if codon == "---":
                    assert aa_ch == "-", (
                        f"Expected '-' in AA for gap codon at {c_idx} in {aa_p.name} for '{rid}', got '{aa_ch}'"
                    )
                else:
                    expected_aa = translate_codon_independent(codon, genetic_code=genetic_code)
                    assert aa_ch == expected_aa, (
                        f"NT-to-AA translation mismatch at codon {c_idx} in {nt_p.name} for '{rid}': "
                        f"codon={codon} translates to '{expected_aa}', got '{aa_ch}'"
                    )
        if strip_stops:
            for rid, seq in nt_map.items():
                ungapped = seq.replace("-", "")
                if len(ungapped) >= 3:
                    assert ungapped[-3:] not in stops, (
                        f"Terminal stop {ungapped[-3:]} still present in {nt_p.name} for {rid}"
                    )
                assert "*" not in aa_map[rid], f"Stop '*' still present in {aa_p.name} for {rid}"
        parsed[gene_stem] = (nt_map, aa_map)

    if expected_genes:
        lower_keys = {k.lower() for k in parsed}
        for eg in expected_genes:
            safe_eg = re.sub(r"[^A-Za-z0-9_.-]+", "_", eg).strip("_").lower()
            assert any(safe_eg in k for k in lower_keys), (
                f"Expected gene '{eg}' not found in per-gene outputs {list(parsed.keys())}"
            )
    return parsed


def compute_pairwise_identity_naive(aligned_seqs: Mapping[str, str]) -> float:
    """Reference O(N^2 * L) pairwise identity calculation matching column-count contract."""
    seqs = [s.upper() for s in aligned_seqs.values() if s.replace("-", "")]
    if len(seqs) < 2 or not seqs[0]:
        return 100.0
    matches = 0
    comparisons = 0
    for i in range(len(seqs)):
        for j in range(i + 1, len(seqs)):
            for c1, c2 in zip(seqs[i], seqs[j]):
                if c1 != "-" and c2 != "-":
                    comparisons += 1
                    if c1 == c2:
                        matches += 1
    return (100.0 * matches / comparisons) if comparisons > 0 else 100.0


# ==============================================================================
# Deterministic Seeded Synthetic Biological Generators
# ==============================================================================

def generate_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def generate_random_orf(
    rng: random.Random,
    n_codons: int,
    genetic_code: int = 1,
    start_codon: str = "ATG",
    stop_codon: Optional[str] = None,
    include_stop: bool = True,
    ensure_tga_internal: bool = False,
) -> str:
    assert n_codons >= (2 if include_stop else 1)
    table = GENETIC_CODES[genetic_code]
    sense = [c for c, aa in table.items() if aa != "*" and (genetic_code != 4 or c != "TGA")]
    body_count = n_codons - (2 if include_stop else 1)
    codons = [start_codon] + [rng.choice(sense) for _ in range(body_count)]
    if ensure_tga_internal and genetic_code == 4 and body_count >= 2:
        codons[1] = "TGA"
        codons[max(1, body_count // 2)] = "TGA"
    if include_stop:
        if stop_codon is None:
            stop_codon = rng.choice(sorted(STOP_CODONS[genetic_code]))
        codons.append(stop_codon)
    orf = "".join(codons)
    aa = translate_dna_independent(orf, genetic_code=genetic_code, allow_partial=False)
    internal = aa[:-1] if include_stop else aa
    assert "*" not in internal, f"Generated ORF has unexpected internal stop: {aa}"
    return orf


def mutate_orf_synonymous(
    rng: random.Random,
    orf: str,
    mut_rate: float = 0.15,
    genetic_code: int = 1,
    preserve_start: bool = True,
    preserve_stop: bool = True,
    avoid_codons: Optional[Set[str]] = None,
) -> str:
    assert len(orf) % 3 == 0
    table = GENETIC_CODES[genetic_code]
    by_aa = _SENSE_BY_AA[genetic_code]
    n_cod = len(orf) // 3
    out: List[str] = []
    for idx in range(n_cod):
        cod = orf[idx * 3 : (idx + 1) * 3].upper()
        if (preserve_start and idx == 0) or (preserve_stop and idx == n_cod - 1 and table.get(cod) == "*"):
            out.append(cod)
            continue
        aa = table.get(cod, "X")
        alts = [c for c in by_aa.get(aa, ()) if c != cod and (not avoid_codons or c not in avoid_codons)]
        if alts and rng.random() < mut_rate:
            out.append(rng.choice(alts))
        else:
            out.append(cod)
    mut = "".join(out)
    assert translate_dna_independent(mut, genetic_code=genetic_code) == translate_dna_independent(
        orf, genetic_code=genetic_code
    )
    return mut


def generate_dual_coding_region(
    rng: random.Random,
    n_overlap_codons: int,
    frames: Tuple[int, ...] = (0, 1),
) -> str:
    """Build a dual- or triple-coding body strictly stop-free across all requested frames."""
    del frames
    # Starts with GAT + GCC so frame +1 begins with ATG at index 1
    body = ["GAT", "GCC"] + [rng.choice(SAFE_3FRAME_CODONS) for _ in range(max(1, n_overlap_codons - 2))]
    seq = "".join(body)
    for fr in (0, 1, 2):
        sub = seq[fr : fr + ((len(seq) - fr) // 3) * 3]
        assert "*" not in translate_dna_independent(sub), f"Stop in frame +{fr}"
    return seq


def generate_overlap_panel(
    rng: random.Random,
    n_seqs: int = 4,
    with_indel: bool = False,
) -> List[ParsedRecord]:
    """Generate genomes with long GeneA (600 bp, frame 0) overlapping short GeneB (183 bp, frame +1)."""
    utr5 = generate_dna(rng, 40)
    utr3 = generate_dna(rng, 40)
    # GeneA: 140 upstream codons (420 bp) + 59 shared codons (177 bp) + TAA (3 bp) = 600 bp
    # GeneB starts at index 1 of codon 140 (GAT GCC -> ATG at offset +1) and ends 18 bp after GeneA
    upstream_a = generate_random_orf(rng, 140, include_stop=False)
    shared_codons = ["GAT", "GCC"] + [rng.choice(SAFE_3FRAME_CODONS) for _ in range(57)]
    gene_a_stop = "TAA"
    # After TAA: 1 base 'C' closes frame+1 codon AA|C, then 5 safe codons + TAA stop for GeneB
    tail_b = "C" + "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(5)) + "TAA"

    fam_lookup = {c: fam for fam in _SAFE_4FOLD_FAMILIES for c in fam}

    records: List[ParsedRecord] = []
    for i in range(n_seqs):
        up = mutate_orf_synonymous(rng, upstream_a, mut_rate=0.18)
        sh = list(shared_codons)
        if i > 0:
            for c_idx in range(2, len(sh)):
                if sh[c_idx] in fam_lookup and rng.random() < 0.25:
                    choices = [c for c in fam_lookup[sh[c_idx]] if c != sh[c_idx]]
                    sh[c_idx] = rng.choice(choices)
            if with_indel and i == n_seqs - 1:
                del sh[20]  # 1-codon (3-nt) deletion inside overlap safe region
        shared_seq = "".join(sh)
        gene_a_start = len(utr5)
        gene_a_end = gene_a_start + len(up) + len(shared_seq) + len(gene_a_stop)
        gene_b_start = gene_a_start + len(up) + 1
        gene_b_end = gene_a_end + len(tail_b)

        full_seq = utr5 + up + shared_seq + gene_a_stop + tail_b + utr3
        fa = ParsedFeature("CDS", gene_a_start, gene_a_end, strand=1, qualifiers={"gene": ["GeneA"]})
        fb = ParsedFeature("CDS", gene_b_start, gene_b_end, strand=1, qualifiers={"gene": ["GeneB"]})
        records.append(ParsedRecord(f"iso{i+1}", f"iso{i+1}", f"Overlap test isolate {i+1}", full_seq, [fa, fb]))
    return records


def generate_spliced_gff3_panel(
    rng: random.Random,
    exon_lengths: Tuple[int, ...] = (10, 11, 12),
    initial_phase: int = 0,
    strand: int = 1,
    use_parent_hierarchy: bool = False,
    encode_special_attrs: bool = False,
    n_seqs: int = 3,
    with_codon_indel: bool = False,
) -> Tuple[Dict[str, int], List[Tuple[str, str]], str]:
    """Generate FASTA records + GFF3 text for spliced or phased CDSs."""
    total_coding = sum(exon_lengths) - initial_phase
    assert total_coding % 3 == 0 and total_coding >= 6
    n_cod = total_coding // 3
    base_orf = generate_random_orf(rng, n_cod, include_stop=True)
    # Prefix nucleotides for non-zero initial_phase (avoid forming stop in wrong frame)
    prefix_nt = "GC"[:initial_phase]
    utr5 = generate_dna(rng, 24)
    utr3 = generate_dna(rng, 24)
    introns = [generate_dna(rng, 60) for _ in range(len(exon_lengths) - 1)]

    fasta_seqs: List[Tuple[str, str]] = []
    seq_lengths: Dict[str, int] = {}
    gff_lines = ["##gff-version 3"]

    for idx in range(n_seqs):
        orf = base_orf if idx == 0 else mutate_orf_synonymous(rng, base_orf, mut_rate=0.25)
        ex_lens = list(exon_lengths)
        if with_codon_indel and idx == n_seqs - 1 and ex_lens[0] >= 9:
            # Remove 1 full codon from middle of first exon after initial phase
            cut = initial_phase + 3
            orf = orf[:cut - initial_phase] + orf[cut - initial_phase + 3 :]
            ex_lens[0] -= 3

        spliced_nt = prefix_nt + orf
        parts: List[str] = [utr5]
        pos = len(utr5)
        exon_coords: List[Tuple[int, int]] = []
        offset = 0
        for e_i, elen in enumerate(ex_lens):
            seg_seq = spliced_nt[offset : offset + elen]
            offset += elen
            parts.append(seg_seq)
            exon_coords.append((pos, pos + elen))
            pos += elen
            if e_i < len(introns):
                parts.append(introns[e_i])
                pos += len(introns[e_i])
        parts.append(utr3)
        full_seq = "".join(parts)
        if strand == -1:
            seq_len = len(full_seq)
            full_seq = revcomp(full_seq)
            exon_coords = [(seq_len - e, seq_len - s) for s, e in reversed(exon_coords)]

        rid = f"seq_{idx+1}"
        fasta_seqs.append((rid, full_seq))
        seq_lengths[rid] = len(full_seq)
        gff_lines.append(f"##sequence-region {rid} 1 {len(full_seq)}")

        strand_ch = "-" if strand == -1 else "+"
        bio_coords = list(reversed(exon_coords)) if strand == -1 else list(exon_coords)
        curr_phase = initial_phase % 3
        phase_map: Dict[Tuple[int, int], int] = {}
        for s0, e0 in bio_coords:
            phase_map[(s0, e0)] = curr_phase
            curr_phase = (3 - (((e0 - s0) - curr_phase) % 3)) % 3

        g_start = min(s for s, _ in exon_coords) + 1
        g_end = max(e for _, e in exon_coords)
        if use_parent_hierarchy:
            gid = f"gene_{rid}"
            mid = f"mRNA_{rid}"
            gff_lines.append(f"{rid}\tsyn\tgene\t{g_start}\t{g_end}\t.\t{strand_ch}\t.\tID={gid};Name=SplicedGene")
            gff_lines.append(f"{rid}\tsyn\tmRNA\t{g_start}\t{g_end}\t.\t{strand_ch}\t.\tID={mid};Parent={gid}")
            for s0, e0 in exon_coords:
                ph = phase_map[(s0, e0)]
                gff_lines.append(f"{rid}\tsyn\tCDS\t{s0 + 1}\t{e0}\t.\t{strand_ch}\t{ph}\tParent={mid}")
        else:
            if encode_special_attrs:
                attrs = f"ID=cds_{rid};Name=ORF1ab%3B%20polyprotein%2C%20100%25%3Dvalid;Dbxref=GO:0001,PF:0002"
            else:
                attrs = f"ID=cds_{rid};gene=SplicedCDS"
            for s0, e0 in exon_coords:
                ph = phase_map[(s0, e0)]
                gff_lines.append(f"{rid}\tsyn\tCDS\t{s0 + 1}\t{e0}\t.\t{strand_ch}\t{ph}\t{attrs}")

    return seq_lengths, fasta_seqs, "\n".join(gff_lines) + "\n"


def generate_complex_genbank(
    rng: random.Random,
    include_url_double_slash: bool = True,
    include_complex_locs: bool = True,
    include_xml_ctrl_chars: bool = False,
    include_embedded_quotes: bool = True,
    long_qual_len: int = 500,
    n_records: int = 2,
) -> List[ParsedRecord]:
    """Generate GenBank records testing URL //, header leaks, complex locations, and XML hygiene."""
    orf1 = generate_random_orf(rng, 40)
    orf2 = generate_random_orf(rng, 25)
    recs: List[ParsedRecord] = []
    for idx in range(n_records):
        seq_orf1 = orf1 if idx == 0 else mutate_orf_synonymous(rng, orf1, mut_rate=0.2)
        seq_orf2 = orf2 if idx == 0 else mutate_orf_synonymous(rng, orf2, mut_rate=0.2)
        pad1 = generate_dna(rng, 30)
        pad2 = generate_dna(rng, 40)
        full_seq = pad1 + seq_orf1 + pad2 + seq_orf2 + generate_dna(rng, 30)
        feats: List[ParsedFeature] = []

        note_parts = []
        if include_url_double_slash:
            note_parts.append("Ref: https://example.org/seq//v1")
        if include_embedded_quotes:
            note_parts.append('alpha "beta" gamma')
        if long_qual_len > 0:
            note_parts.append("X" * long_qual_len)
        if include_xml_ctrl_chars:
            note_parts.append("bad\x00ctrl\x07bytes\x0bhere\x1fend")

        c1_s = len(pad1)
        c1_e = c1_s + len(seq_orf1)
        feats.append(
            ParsedFeature(
                "CDS",
                c1_s,
                c1_e,
                strand=1,
                qualifiers={
                    "gene": ["MainORF"],
                    "note": ["; ".join(note_parts) or "Main ORF"],
                    "translation": [translate_dna_independent(seq_orf1).rstrip("*")],
                },
            )
        )
        if include_complex_locs:
            # join(complement(..),complement(..)) inside pad2..end
            b_s = c1_e + len(pad2)
            feats.append(
                ParsedFeature(
                    "misc_feature",
                    9,
                    70,
                    strand=-1,
                    sub_locations=[(49, 70), (9, 30)],
                    qualifiers={"note": ["join_complement_loc"]},
                    raw_location="join(complement(50..70),complement(10..30))",
                )
            )
            feats.append(
                ParsedFeature(
                    "misc_feature",
                    0,
                    28,
                    strand=1,
                    sub_locations=[(0, 9), (19, 28)],
                    qualifiers={"note": ["order_loc"]},
                    raw_location="order(1..9,20..28)",
                )
            )
            feats.append(
                ParsedFeature(
                    "misc_feature",
                    b_s - 2,
                    b_s,
                    strand=1,
                    qualifiers={"note": ["caret_site"]},
                    raw_location=f"{b_s - 1}^{b_s}",
                )
            )
            feats.append(
                ParsedFeature(
                    "misc_feature",
                    0,
                    30,
                    strand=1,
                    qualifiers={"note": ["remote_loc"]},
                    raw_location="AB1.1:1..30",
                )
            )

        recs.append(
            ParsedRecord(
                id=f"GBREC_{idx+1}",
                name=f"GBREC_{idx+1}",
                description=f"Synthetic viral isolate {idx+1} complete genome",
                seq=full_seq,
                features=feats,
                metadata={
                    "locus_date": "28-OCT-2026",
                    "organism": "Synthetic Coronavirus",
                    "reference_authors": "Doe,J. and Smith,A.",
                    "reference_title": "Header Leak Trap Title",
                    "comment": "URL check: https://example.org/meta//record" if include_url_double_slash else "Synthetic",
                },
            )
        )
    return recs


def generate_shifted_boundary_panel(rng: random.Random) -> Tuple[List[ParsedRecord], Dict[str, Any]]:
    """Generate Tier 1 (divergent names + shifted coords), Tier 3 (snap), and Tier 2 (55% nt / 90% AA) queries."""
    utr5 = generate_dna(rng, 60)
    utr3 = generate_dna(rng, 60)
    core_orf = generate_random_orf(rng, 150)  # 450 bp (150 aa) for reliable miniprot & liftover
    core_start = len(utr5)
    core_end = core_start + len(core_orf)

    ref_rec = ParsedRecord(
        id="ref",
        name="ref",
        description="Reference",
        seq=utr5 + core_orf + utr3,
        features=[ParsedFeature("CDS", core_start, core_end, qualifiers={"gene": ["S"]})],
    )

    # Tier 1 query: 12 nt longer at 5', 6 nt shorter at 3' in its own valid ORF, different gene name
    extra_5p = generate_random_orf(rng, 5, include_stop=False)[3:]  # 12 nt (4 codons) after ATG
    q1_orf = "ATG" + extra_5p + mutate_orf_synonymous(rng, core_orf[3:-9], mut_rate=0.15) + "TAA"
    q1_utr5 = utr5[:-12]
    q1_s = len(q1_utr5)
    q1_e = q1_s + len(q1_orf)
    q1_rec = ParsedRecord(
        id="q_tier1",
        name="q_tier1",
        description="Tier 1 shifted different name",
        seq=q1_utr5 + q1_orf + utr3,
        features=[ParsedFeature("CDS", q1_s, q1_e, qualifiers={"gene": ["spike glycoprotein CDS"]})],
    )

    # Tier 3 unannotated query with 3' jitter (+4 nt extra before UTR so liftover might include +4 nt)
    q3_orf = mutate_orf_synonymous(rng, core_orf, mut_rate=0.1)
    q3_rec = ParsedRecord(
        id="q_tier3_3p",
        name="q_tier3_3p",
        description="Tier 3 unannotated",
        seq=utr5 + q3_orf + "ACTG" + utr3,
        features=[],
    )

    # Divergent ~58% nt / 100% AA synonymous mutant for miniprot Tier 2
    div_orf = mutate_orf_synonymous(rng, core_orf, mut_rate=0.95)
    div_rec = ParsedRecord(
        id="q_divergent",
        name="q_divergent",
        description="Divergent synonymous query",
        seq=generate_dna(rng, 55) + div_orf + generate_dna(rng, 55),
        features=[],
    )

    return [ref_rec, q1_rec, q3_rec, div_rec], {"ref_orf": core_orf}


def generate_terminal_stop_panel(
    rng: random.Random,
    genetic_code: int = 1,
) -> List[ParsedRecord]:
    """Generate variable C-terminal CDSs with TAA/TAG/TGA, optional partial, or Code 4 internal TGA."""
    utr5 = generate_dna(rng, 30)
    utr3 = generate_dna(rng, 30)
    base_body = generate_random_orf(rng, 25, genetic_code=genetic_code, include_stop=False, ensure_tga_internal=(genetic_code == 4))
    recs: List[ParsedRecord] = []
    configs = [
        ("seq1", 0, "TAA", True),
        ("seq2", 5, "TAG", True),
        ("seq3", 2, "TGA" if genetic_code == 1 else "TAG", True),
        ("seq4_partial", 3, "", False),
    ]
    sense_pool = [c for c, aa in GENETIC_CODES[genetic_code].items() if aa != "*" and (genetic_code != 4 or c != "TGA")]
    for rid, extra_c, stop_c, has_stop in configs:
        body = mutate_orf_synonymous(rng, base_body, mut_rate=0.1, genetic_code=genetic_code)
        tail = "".join(rng.choice(sense_pool) for _ in range(extra_c))
        orf = body + tail + (stop_c if has_stop else "")
        c0 = len(utr5)
        c1 = c0 + len(orf)
        recs.append(
            ParsedRecord(
                id=rid,
                name=rid,
                description=rid,
                seq=utr5 + orf + utr3,
                features=[ParsedFeature("CDS", c0, c1, qualifiers={"gene": ["TermTest"]})],
            )
        )
    return recs


def generate_four_case_frameshift_panel(rng: random.Random) -> List[ParsedRecord]:
    """Generate ref + intact + Case 1 (overrun), Case 2 (premature stop), Case 3 (1bp del), Case 4 (absent + high N)."""
    utr5 = generate_dna(rng, 45)
    utr3 = generate_dna(rng, 45)
    orf = generate_random_orf(rng, 80, include_stop=True)
    # Inject an AAAAAA homopolymer (AAA AAA = KK) at codon 30 for realistic ONT indel
    orf = orf[:90] + "AAAAAA" + orf[96:]
    c0 = len(utr5)
    c1 = c0 + len(orf)

    ref_rec = ParsedRecord(
        "ref",
        "ref",
        "ref",
        utr5 + orf + utr3,
        [ParsedFeature("CDS", c0, c1, qualifiers={"gene": ["TestCDS"]})],
    )
    intact_orf = mutate_orf_synonymous(rng, orf, mut_rate=0.12)
    intact_rec = ParsedRecord(
        "intact",
        "intact",
        "intact",
        utr5 + intact_orf + utr3,
        [ParsedFeature("CDS", c0, c1, qualifiers={"gene": ["TestCDS"]})],
    )

    # Case 1: unannotated boundary overrun (stop earlier + 6 nt trailing UTR inside aligned region)
    overrun_orf = orf[:-9] + "TAA" + "GACTGA"
    case1 = ParsedRecord("case1_overrun", "case1_overrun", "case1", utr5 + overrun_orf + utr3, [])

    # Case 2: genuine in-frame premature TAG at codon 25
    prem_orf = orf[:75] + "TAG" + orf[78:]
    case2 = ParsedRecord(
        "case2_premature",
        "case2_premature",
        "case2",
        utr5 + prem_orf + utr3,
        [ParsedFeature("CDS", c0, c1, qualifiers={"gene": ["TestCDS"]})],
    )

    # Case 3: 1-bp deletion inside AAAAAA homopolymer at codon 30
    fs_orf = orf[:90] + "AAAAA" + orf[96:]
    case3 = ParsedRecord("case3_indel", "case3_indel", "case3", utr5 + fs_orf + utr3, [])

    # Case 4: locus replaced by 120 bp unrelated non-coding sequence
    case4_abs = ParsedRecord("case4_absent", "case4_absent", "case4_absent", utr5 + generate_dna(rng, 120) + utr3, [])

    # High-N sequence (~28% N inside CDS)
    n_chars = list(orf)
    for k in range(30, 102):
        n_chars[k] = "N"
    case_n = ParsedRecord(
        "case_high_n",
        "case_high_n",
        "case_high_n",
        utr5 + "".join(n_chars) + utr3,
        [ParsedFeature("CDS", c0, c1, qualifiers={"gene": ["TestCDS"]})],
    )

    return [ref_rec, intact_rec, case1, case2, case3, case4_abs, case_n]


def transform_record_rc(record: ParsedRecord) -> ParsedRecord:
    """Return a deep reverse-complemented copy of ParsedRecord with transformed feature coordinates."""
    seq_len = len(record.seq)
    rc_feats: List[ParsedFeature] = []
    for f in record.features:
        segs = list(f.sub_locations) if f.sub_locations else [(f.start, f.end)]
        rc_segs = [(seq_len - e, seq_len - s) for s, e in reversed(segs)]
        rc_feats.append(
            ParsedFeature(
                feature_type=f.feature_type,
                start=seq_len - f.end,
                end=seq_len - f.start,
                strand=-f.strand,
                phase=f.phase,
                sub_locations=rc_segs,
                qualifiers={k: list(v) for k, v in f.qualifiers.items()},
                is_partial_start=f.is_partial_end,
                is_partial_end=f.is_partial_start,
                origin_wrapped=f.origin_wrapped,
            )
        )
    return ParsedRecord(
        id=record.id,
        name=record.name,
        description=record.description,
        seq=revcomp(record.seq),
        features=rc_feats,
        metadata=dict(record.metadata),
    )


def generate_minus_strand_panel(
    rng: random.Random,
    with_phase: bool = False,
    spliced: bool = False,
    with_codon_indel: bool = False,
    bidirectional: bool = False,
    n_seqs: int = 3,
) -> List[ParsedRecord]:
    """Generate genomes containing minus-strand CDSs (single, phased, spliced, indel, or bidirectional)."""
    if spliced:
        _lens, fasta_list, gff_txt = generate_spliced_gff3_panel(
            rng,
            exon_lengths=(12, 13, 12) if with_phase else (11, 13, 12),
            initial_phase=1 if with_phase else 0,
            strand=-1,
            n_seqs=n_seqs,
        )
        gff_map = parse_gff3_independent(gff_txt)
        return [ParsedRecord(rid, rid, rid, seq, gff_map[rid]) for rid, seq in fasta_list]

    utr5 = generate_dna(rng, 40)
    igr = generate_dna(rng, 40)
    utr3 = generate_dna(rng, 40)
    fwd_orf = generate_random_orf(rng, 40) if bidirectional else ""
    rev_orf = generate_random_orf(rng, 50)
    phase_val = 2 if with_phase else 0
    partial_bases = "GG" if with_phase else ""

    recs: List[ParsedRecord] = []
    for i in range(n_seqs):
        r_orf = rev_orf if i == 0 else mutate_orf_synonymous(rng, rev_orf, mut_rate=0.18)
        if with_codon_indel and i == n_seqs - 1:
            r_orf = r_orf[:45] + r_orf[48:]
        rev_genomic = revcomp(partial_bases + r_orf)
        parts = [utr5]
        feats: List[ParsedFeature] = []
        pos = len(utr5)
        if bidirectional:
            f_orf = fwd_orf if i == 0 else mutate_orf_synonymous(rng, fwd_orf, mut_rate=0.18)
            parts.append(f_orf)
            feats.append(ParsedFeature("CDS", pos, pos + len(f_orf), strand=1, qualifiers={"gene": ["FwdGene"]}))
            pos += len(f_orf)
            parts.append(igr)
            pos += len(igr)
        parts.append(rev_genomic)
        feats.append(
            ParsedFeature(
                "CDS",
                pos,
                pos + len(rev_genomic),
                strand=-1,
                phase=phase_val,
                qualifiers={"gene": ["RevGene"]},
            )
        )
        parts.append(utr3)
        full_seq = "".join(parts)
        recs.append(ParsedRecord(f"m_iso{i+1}", f"m_iso{i+1}", f"Minus strand iso {i+1}", full_seq, feats))
    return recs


def generate_circular_bidirectional_panel(
    rng: random.Random,
    rotation_offsets: Sequence[int] = (0, 400, 950, 1500),
    genome_len: int = 1800,
    with_indels: bool = False,
) -> List[ParsedRecord]:
    """Generate circular DNA genomes (+Rep, -Cap) rotated by specified offsets modulo genome length."""
    rep_orf = generate_random_orf(rng, 140)  # 420 bp
    cap_orf = generate_random_orf(rng, 140)  # 420 bp
    # Place Rep at [100, 520), Cap (-) at [1250, 1670) so offset 1500 splits Cap across origin!
    pad_a = generate_dna(rng, 100)
    pad_b = generate_dna(rng, 730)
    pad_c = generate_dna(rng, genome_len - 1670)

    recs: List[ParsedRecord] = []
    for idx, off in enumerate(rotation_offsets):
        r_orf = rep_orf if idx == 0 else mutate_orf_synonymous(rng, rep_orf, mut_rate=0.12)
        c_orf = cap_orf if idx == 0 else mutate_orf_synonymous(rng, cap_orf, mut_rate=0.12)
        local_pad_b = pad_b if (not with_indels or idx == 0) else pad_b[:-6]
        canonical = pad_a + r_orf + local_pad_b + revcomp(c_orf) + pad_c
        seq_len = len(canonical)
        rep_s = len(pad_a)
        rep_e = rep_s + len(r_orf)
        cap_s = rep_e + len(local_pad_b)
        cap_e = cap_s + len(c_orf)

        base_feats = [
            ParsedFeature("CDS", rep_s, rep_e, strand=1, qualifiers={"gene": ["Rep"]}),
            ParsedFeature("CDS", cap_s, cap_e, strand=-1, qualifiers={"gene": ["Cap"]}),
        ]
        # Canonical seq rotated by `off` so new_pos = (old_pos - off) % seq_len,
        # wait: if rotated = canonical[r_off:] + canonical[:r_off], to align back to canonical,
        # preprocess rotates left by `rotation_offset = seq_len - r_off` (or `r_off` depending on direction).
        # Using _transform_record_for_audit convention: seq_rot = canonical[off:] + canonical[:off].
        eff_off = off % seq_len
        rec_canon = ParsedRecord(f"circ_{idx+1}", f"circ_{idx+1}", f"Circ {idx+1}", canonical, base_feats)
        rot_rec = _transform_record_for_audit(rec_canon, flipped=False, rotation_offset=eff_off)
        recs.append(rot_rec)
    return recs


def generate_ambisense_segmented_panel(
    rng: random.Random,
    n_seg_a: int = 3,
    n_seg_b: int = 3,
    annotate_refs_only: bool = False,
) -> List[ParsedRecord]:
    """Generate 2-segment ambisense viral panel (+ and - ORFs) with arbitrary contig IDs."""
    # Segment S (~1.4 kb): + GPC, IGR, - NP
    gpc_base = generate_random_orf(rng, 100)
    np_base = generate_random_orf(rng, 100)
    s_u5, s_igr, s_u3 = generate_dna(rng, 60), generate_dna(rng, 80), generate_dna(rng, 60)

    # Segment L (~2.2 kb): + Z, IGR, - L
    z_base = generate_random_orf(rng, 60)
    l_base = generate_random_orf(rng, 220)
    l_u5, l_igr, l_u3 = generate_dna(rng, 60), generate_dna(rng, 80), generate_dna(rng, 60)

    recs: List[ParsedRecord] = []
    for i in range(n_seg_a):
        gpc = gpc_base if i == 0 else mutate_orf_synonymous(rng, gpc_base, mut_rate=0.15)
        np_ = np_base if i == 0 else mutate_orf_synonymous(rng, np_base, mut_rate=0.15)
        seq = s_u5 + gpc + s_igr + revcomp(np_) + s_u3
        feats = []
        if not annotate_refs_only or i == 0:
            feats = [
                ParsedFeature("CDS", len(s_u5), len(s_u5) + len(gpc), strand=1, qualifiers={"gene": ["GPC"]}),
                ParsedFeature(
                    "CDS",
                    len(s_u5) + len(gpc) + len(s_igr),
                    len(seq) - len(s_u3),
                    strand=-1,
                    qualifiers={"gene": ["NP"]},
                ),
            ]
        recs.append(ParsedRecord(f"sample{i+1}_ctgA", f"sample{i+1}_ctgA", "SegS", seq, feats))

    for i in range(n_seg_b):
        z_ = z_base if i == 0 else mutate_orf_synonymous(rng, z_base, mut_rate=0.15)
        l_ = l_base if i == 0 else mutate_orf_synonymous(rng, l_base, mut_rate=0.15)
        seq = l_u5 + z_ + l_igr + revcomp(l_) + l_u3
        feats = []
        if not annotate_refs_only or i == 0:
            feats = [
                ParsedFeature("CDS", len(l_u5), len(l_u5) + len(z_), strand=1, qualifiers={"gene": ["Z"]}),
                ParsedFeature(
                    "CDS",
                    len(l_u5) + len(z_) + len(l_igr),
                    len(seq) - len(l_u3),
                    strand=-1,
                    qualifiers={"gene": ["L"]},
                ),
            ]
        recs.append(ParsedRecord(f"sample{i+1}_ctgB", f"sample{i+1}_ctgB", "SegL", seq, feats))
    return recs


def generate_union_accessory_panel(
    rng: random.Random,
    bidirectional: bool = False,
    heterogeneous_names: bool = False,
) -> List[ParsedRecord]:
    """Generate genomes where ref lacks accessory ORFX (and optional -ORF_B) carried by other isolates."""
    u5 = generate_dna(rng, 45)
    igr1 = generate_dna(rng, 40)
    igr2 = generate_dna(rng, 40)
    u3 = generate_dna(rng, 45)
    core1 = generate_random_orf(rng, 60)
    core2 = generate_random_orf(rng, 60)
    orfx = generate_random_orf(rng, 45)
    orfb = generate_random_orf(rng, 40) if bidirectional else ""

    recs: List[ParsedRecord] = []
    # Reference lacks ORFX (and ORF_B)
    ref_seq = u5 + core1 + igr1 + igr2 + core2 + u3
    ref_feats = [
        ParsedFeature("CDS", len(u5), len(u5) + len(core1), strand=1, qualifiers={"gene": ["Core1"]}),
        ParsedFeature("CDS", len(ref_seq) - len(u3) - len(core2), len(ref_seq) - len(u3), strand=1, qualifiers={"gene": ["Core2"]}),
    ]
    recs.append(ParsedRecord("ref_no_orfx", "ref_no_orfx", "Ref lacking ORFX", ref_seq, ref_feats))

    acc_names = ["ORFx", "hypothetical_1", "gpX"] if heterogeneous_names else ["ORFX", "ORFX", "ORFX"]
    for idx in range(3):
        c1 = mutate_orf_synonymous(rng, core1, mut_rate=0.12)
        c2 = mutate_orf_synonymous(rng, core2, mut_rate=0.12)
        ox = orfx if idx == 0 else mutate_orf_synonymous(rng, orfx, mut_rate=0.12)
        pos = len(u5)
        feats = [ParsedFeature("CDS", pos, pos + len(c1), strand=1, qualifiers={"gene": ["Core1"]})]
        pos += len(c1) + len(igr1)
        parts = [u5, c1, igr1]
        if not bidirectional or idx in (0, 2):
            parts.append(ox)
            feats.append(ParsedFeature("CDS", pos, pos + len(ox), strand=1, qualifiers={"gene": [acc_names[idx]]}))
            pos += len(ox)
        parts.append(igr2)
        pos += len(igr2)
        if bidirectional and idx in (1, 2):
            ob = mutate_orf_synonymous(rng, orfb, mut_rate=0.12)
            ob_rc = revcomp(ob)
            parts.append(ob_rc)
            feats.append(ParsedFeature("CDS", pos, pos + len(ob_rc), strand=-1, qualifiers={"gene": ["ORF_B"]}))
            pos += len(ob_rc)
        parts.extend([c2, u3])
        feats.append(ParsedFeature("CDS", pos, pos + len(c2), strand=1, qualifiers={"gene": ["Core2"]}))
        recs.append(ParsedRecord(f"carrier_{idx+1}", f"carrier_{idx+1}", f"Carrier {idx+1}", "".join(parts), feats))

    return recs


def generate_large_scale_panel(
    rng: random.Random,
    n_seqs: int = 500,
    genome_len: int = 15000,
    n_cds: int = 5,
) -> List[ParsedRecord]:
    """Fast template-based generator for large N x genome_len panels (< 0.5s for 500 x 15kb)."""
    cds_codons = max(30, (genome_len // (n_cds + 2)) // 3)
    template_orfs = [generate_random_orf(rng, cds_codons) for _ in range(n_cds)]
    spacer_len = max(20, (genome_len - sum(len(o) for o in template_orfs)) // (n_cds + 1))
    spacers = [generate_dna(rng, spacer_len) for _ in range(n_cds + 1)]

    # Precompute synonymous variants at a small set of positions per ORF for speed
    by_aa = _SENSE_BY_AA[1]
    tbl = GENETIC_CODES[1]
    records: List[ParsedRecord] = []
    for i in range(n_seqs):
        parts: List[str] = []
        feats: List[ParsedFeature] = []
        pos = 0
        for g_idx, orf in enumerate(template_orfs):
            sp = spacers[g_idx]
            if i > 0 and len(sp) > 10:
                sp_list = list(sp)
                mut_p = rng.randrange(len(sp_list))
                sp_list[mut_p] = rng.choice("ACGT")
                sp = "".join(sp_list)
            parts.append(sp)
            pos += len(sp)

            if i == 0:
                g_orf = orf
            else:
                cods = [orf[j : j + 3] for j in range(0, len(orf), 3)]
                for _ in range(max(2, len(cods) // 25)):
                    c_i = rng.randrange(1, len(cods) - 1)
                    alts = by_aa.get(tbl[cods[c_i]], ())
                    if len(alts) > 1:
                        cods[c_i] = rng.choice(alts)
                g_orf = "".join(cods)
            parts.append(g_orf)
            if i == 0:
                feats.append(ParsedFeature("CDS", pos, pos + len(g_orf), strand=1, qualifiers={"gene": [f"Gene{g_idx+1}"]}))
            pos += len(g_orf)
        parts.append(spacers[-1])
        records.append(ParsedRecord(f"scale_{i+1:04d}", f"scale_{i+1:04d}", f"Scale {i+1}", "".join(parts), feats))
    return records
