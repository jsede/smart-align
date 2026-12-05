#!/usr/bin/env python3
"""Reproducible NCBI GenBank virosphere panel curator for Smart-Align benchmarks.

Curates 10 core viral family panels (plus optional poxviridae stretch panel)
from authentic NCBI GenBank records via E-utilities (`esearch`, `esummary`,
`efetch` with `rettype=gbwithparts&retmode=text`), applies strict quality and
non-synthetic filters, performs diversity-aware farthest-first downsampling,
computes orientation/rotation-normalized mean pairwise nucleotide identity via
MAFFT ``--retree 1``, and writes:
  - benchmarks/accessions/<family>.txt
  - benchmarks/accessions/<family>_metadata.tsv
  - benchmarks/workspace/raw/<family>.gb (unmodified GenBank flatfile)

Works under either `.venv/bin/python` (automatic `/usr/bin/curl` fallback when
Python 3.9 LibreSSL fails local proxy TLS) or conda Python (`urllib`).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Set, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from smart_align.io import parse_genbank  # noqa: E402
from smart_align.models import ViralRecord  # noqa: E402
from smart_align.preprocess import (  # noqa: E402
    assign_segments,
    auto_orient_records,
    rotate_circular_records,
)

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
MAFFT_DEFAULT = "/opt/homebrew/bin/mafft"

CORE_FAMILIES = [
    "coronaviridae",
    "flaviviridae",
    "picornaviridae",
    "paramyxoviridae",
    "orthomyxoviridae",
    "arenaviridae",
    "circoviridae",
    "hepadnaviridae",
    "retroviridae",
    "adenoviridae",
]
ALL_FAMILIES = CORE_FAMILIES + ["poxviridae"]

QUERY_EXCLUSIONS = (
    "NOT patent[Title] NOT synthetic[Title] NOT artificial[Title] "
    "NOT vector[Title] NOT chimeric[Title] NOT chimera[Title] "
    "NOT recombinant_vaccine[Title] NOT clone[Title]"
)
COMPLETENESS_CLAUSE = (
    '("complete genome"[Title] OR "complete sequence"[Title] OR "complete cds"[Title])'
)
BAD_TEXT_RE = re.compile(
    r"\b(patent|synthetic|artificial|chimeric|chimera|vector|cloning|plasmid|"
    r"vaccine\s+strain\s+chimera|codon[- ]optimized)\b",
    re.IGNORECASE,
)

_BASE_TO_2BIT = {"A": 0, "C": 1, "G": 2, "T": 3, "U": 3}


@dataclass(frozen=True)
class FamilySpec:
    name: str
    target_n: int
    min_n: int
    max_n: int
    min_len: int
    max_len: int
    min_expected_cds: int
    circular: bool = False
    segmented: bool = False
    subqueries: List[Tuple[str, int]] = field(default_factory=list)
    # Optional explicit RefSeq inclusion query
    refseq_query: str = ""
    description: str = ""


def build_family_specs() -> Dict[str, FamilySpec]:
    return {
        "coronaviridae": FamilySpec(
            name="coronaviridae",
            target_n=70,
            min_n=60,
            max_n=80,
            min_len=26500,
            max_len=31500,
            min_expected_cds=5,
            refseq_query=(
                f'("Porcine epidemic diarrhea virus"[Organism] AND srcdb_refseq[PROP] '
                f"AND 26500:31500[SLEN]) {QUERY_EXCLUSIONS}"
            ),
            subqueries=[
                (
                    f'("Porcine epidemic diarrhea virus"[Organism] AND 26500:31500[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    420,
                ),
            ],
            description="Porcine epidemic diarrhea virus (Alphacoronavirus, -1 PRF ORF1ab + accessory ORFs)",
        ),
        "flaviviridae": FamilySpec(
            name="flaviviridae",
            target_n=90,
            min_n=80,
            max_n=100,
            min_len=10000,
            max_len=11200,
            min_expected_cds=1,
            refseq_query=(
                f'("Dengue virus"[Organism] AND srcdb_refseq[PROP] '
                f"AND 10000:11200[SLEN]) {QUERY_EXCLUSIONS}"
            ),
            subqueries=[
                (
                    f'("Dengue virus 1"[Organism] AND 10000:11200[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    120,
                ),
                (
                    f'("Dengue virus 2"[Organism] AND 10000:11200[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    120,
                ),
                (
                    f'("Dengue virus 3"[Organism] AND 10000:11200[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    120,
                ),
                (
                    f'("Dengue virus 4"[Organism] AND 10000:11200[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    120,
                ),
            ],
            description="Dengue virus DENV-1..4 mix (single polyprotein + UTRs across serotypes)",
        ),
        "picornaviridae": FamilySpec(
            name="picornaviridae",
            target_n=70,
            min_n=60,
            max_n=80,
            min_len=6800,
            max_len=7700,
            min_expected_cds=1,
            refseq_query=(
                f'("Enterovirus A"[Organism] AND srcdb_refseq[PROP] '
                f"AND 6800:7700[SLEN]) {QUERY_EXCLUSIONS}"
            ),
            subqueries=[
                (
                    f'("Enterovirus A71"[All Fields] AND "Enterovirus A"[Organism] '
                    f"AND 6800:7700[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    150,
                ),
                (
                    f'("Coxsackievirus A16"[All Fields] AND "Enterovirus A"[Organism] '
                    f"AND 6800:7700[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    120,
                ),
                (
                    f'("Coxsackievirus A6"[All Fields] AND "Enterovirus A"[Organism] '
                    f"AND 6800:7700[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    100,
                ),
                (
                    f'("Enterovirus A"[Organism] AND 6800:7700[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    120,
                ),
            ],
            description="Enterovirus A (EV-A71 / CVA16 / CVA6 mix)",
        ),
        "paramyxoviridae": FamilySpec(
            name="paramyxoviridae",
            target_n=70,
            min_n=60,
            max_n=80,
            min_len=14500,
            max_len=18500,
            min_expected_cds=5,
            refseq_query=(
                f'("Measles morbillivirus"[Organism] AND srcdb_refseq[PROP] '
                f"AND 14500:18500[SLEN]) {QUERY_EXCLUSIONS}"
            ),
            subqueries=[
                (
                    f'("Measles morbillivirus"[Organism] AND 14500:18500[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    450,
                ),
            ],
            description="Measles morbillivirus (linear multi-gene + co-transcriptional P/V RNA editing)",
        ),
        "orthomyxoviridae": FamilySpec(
            name="orthomyxoviridae",
            target_n=64,  # 64 multi-segment strains -> ~512 segment records
            min_n=60,
            max_n=80,
            min_len=800,
            max_len=2500,
            min_expected_cds=1,
            segmented=True,
            description="Influenza A virus multi-segment (H1N1/H3N2/H5N1/H9N2 incl. spliced M & NS)",
        ),
        "arenaviridae": FamilySpec(
            name="arenaviridae",
            target_n=36,  # 36 paired strains -> 72 segment records (S + L)
            min_n=50,
            max_n=80,
            min_len=3000,
            max_len=7600,
            min_expected_cds=2,
            segmented=True,
            description="Lassa mammarenavirus S & L segments (ambisense +/- CDS)",
        ),
        "circoviridae": FamilySpec(
            name="circoviridae",
            target_n=90,
            min_n=80,
            max_n=100,
            min_len=1700,
            max_len=1850,
            min_expected_cds=2,
            circular=True,
            refseq_query=(
                f'("Porcine circovirus 2"[Organism] AND srcdb_refseq[PROP] '
                f"AND 1700:1850[SLEN]) {QUERY_EXCLUSIONS}"
            ),
            subqueries=[
                (
                    f'("Porcine circovirus 2"[Organism] AND 1700:1850[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    450,
                ),
            ],
            description="Porcine circovirus 2 (circular bidirectional +Rep/-Cap across genotypes)",
        ),
        "hepadnaviridae": FamilySpec(
            name="hepadnaviridae",
            target_n=90,
            min_n=80,
            max_n=100,
            min_len=3000,
            max_len=3400,
            min_expected_cds=4,
            circular=True,
            refseq_query=(
                f'("Hepatitis B virus"[Organism] AND srcdb_refseq[PROP] '
                f"AND 3000:3400[SLEN]) {QUERY_EXCLUSIONS}"
            ),
            subqueries=[
                (
                    f'("Hepatitis B virus"[Organism] AND "genotype A"[All Fields] '
                    f"AND 3000:3400[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    70,
                ),
                (
                    f'("Hepatitis B virus"[Organism] AND "genotype B"[All Fields] '
                    f"AND 3000:3400[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    70,
                ),
                (
                    f'("Hepatitis B virus"[Organism] AND "genotype C"[All Fields] '
                    f"AND 3000:3400[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    70,
                ),
                (
                    f'("Hepatitis B virus"[Organism] AND "genotype D"[All Fields] '
                    f"AND 3000:3400[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    70,
                ),
                (
                    f'("Hepatitis B virus"[Organism] AND ("genotype E"[All Fields] '
                    f'OR "genotype F"[All Fields] OR "genotype G"[All Fields] OR "genotype H"[All Fields]) '
                    f"AND 3000:3400[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    120,
                ),
                (
                    f'("Hepatitis B virus"[Organism] AND 3000:3400[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    80,
                ),
            ],
            description="Hepatitis B virus genotypes A-H (circular overlapping ORFs + origin wrap)",
        ),
        "retroviridae": FamilySpec(
            name="retroviridae",
            target_n=70,
            min_n=60,
            max_n=80,
            min_len=8500,
            max_len=10200,
            min_expected_cds=5,
            refseq_query=(
                f'("Human immunodeficiency virus 1"[Organism] AND srcdb_refseq[PROP] '
                f"AND 8500:10200[SLEN]) {QUERY_EXCLUSIONS}"
            ),
            subqueries=[
                (
                    f'("Human immunodeficiency virus 1"[Organism] AND ("subtype A"[All Fields] OR "subtype A1"[All Fields]) '
                    f"AND 8500:10200[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    80,
                ),
                (
                    f'("Human immunodeficiency virus 1"[Organism] AND "subtype B"[All Fields] '
                    f"AND 8500:10200[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    90,
                ),
                (
                    f'("Human immunodeficiency virus 1"[Organism] AND "subtype C"[All Fields] '
                    f"AND 8500:10200[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    90,
                ),
                (
                    f'("Human immunodeficiency virus 1"[Organism] AND "subtype D"[All Fields] '
                    f"AND 8500:10200[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    70,
                ),
                (
                    f'("Human immunodeficiency virus 1"[Organism] AND ("subtype G"[All Fields] OR "CRF01_AE"[All Fields] OR "CRF02_AG"[All Fields]) '
                    f"AND 8500:10200[SLEN] AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    120,
                ),
            ],
            description="HIV-1 Group M subtypes A, B, C, D, G, CRFs (overlapping + spliced tat/rev)",
        ),
        "adenoviridae": FamilySpec(
            name="adenoviridae",
            target_n=55,
            min_n=50,
            max_n=60,
            min_len=33000,
            max_len=37000,
            min_expected_cds=15,
            refseq_query=(
                f'("Human mastadenovirus C"[Organism] AND srcdb_refseq[PROP] '
                f"AND 33000:37000[SLEN]) {QUERY_EXCLUSIONS}"
            ),
            subqueries=[
                (
                    f'("Human mastadenovirus C"[Organism] AND 33000:37000[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    460,
                ),
            ],
            description="Human mastadenovirus C (~35 kb dsDNA, both strands, multi-exon spliced)",
        ),
        "poxviridae": FamilySpec(
            name="poxviridae",
            target_n=28,
            min_n=25,
            max_n=30,
            min_len=185000,
            max_len=205000,
            min_expected_cds=100,
            refseq_query=(
                f'("Monkeypox virus"[Organism] AND srcdb_refseq[PROP] '
                f"AND 185000:205000[SLEN]) {QUERY_EXCLUSIONS}"
            ),
            subqueries=[
                (
                    f'("Monkeypox virus"[Organism] AND 185000:205000[SLEN] '
                    f"AND {COMPLETENESS_CLAUSE}) {QUERY_EXCLUSIONS}",
                    250,
                ),
            ],
            description="Mpox virus (~197 kb dsDNA optional stretch panel)",
        ),
    }


class NCBIClient:
    """Polite rate-limited NCBI E-utilities client with urllib + curl fallback."""

    def __init__(self, cache_dir: Path, force_refresh: bool = False) -> None:
        self.cache_dir = cache_dir
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.force_refresh = force_refresh
        self.api_key = os.environ.get("NCBI_API_KEY", "").strip()
        self.min_interval = 0.11 if self.api_key else 0.36
        self._last_req = 0.0
        self._prefer_curl = False

    def _throttle(self) -> None:
        elapsed = time.monotonic() - self._last_req
        if elapsed < self.min_interval:
            time.sleep(self.min_interval - elapsed)
        self._last_req = time.monotonic()

    def _http_post_or_get(self, url: str, data_bytes: Optional[bytes] = None) -> str:
        if not self._prefer_curl:
            try:
                req = urllib.request.Request(url, data=data_bytes)
                req.add_header("User-Agent", "SmartAlign-VirosphereBenchmark/0.1.0")
                with urllib.request.urlopen(req, timeout=90) as resp:
                    return resp.read().decode("utf-8", errors="replace")
            except (urllib.error.URLError, OSError) as exc:
                msg = str(exc)
                if "CERTIFICATE_VERIFY_FAILED" in msg or "SSL" in msg:
                    self._prefer_curl = True
                elif isinstance(exc, urllib.error.HTTPError):
                    raise
                else:
                    self._prefer_curl = True

        cmd = ["/usr/bin/curl", "-sSL", "--fail", "--max-time", "120"]
        if data_bytes is not None:
            cmd.extend(["-X", "POST", "--data-binary", "@-"])
            proc = subprocess.run(
                cmd + [url],
                input=data_bytes.decode("utf-8"),
                text=True,
                capture_output=True,
                check=False,
            )
        else:
            proc = subprocess.run(
                cmd + [url],
                text=True,
                capture_output=True,
                check=False,
            )
        if proc.returncode != 0:
            raise RuntimeError(
                f"curl failed (rc={proc.returncode}) for {url[:120]}: {proc.stderr.strip()}"
            )
        return proc.stdout

    def request_eutils(
        self, endpoint: str, params: Dict[str, Any], use_post: bool = False
    ) -> str:
        full_params = dict(params)
        if self.api_key:
            full_params["api_key"] = self.api_key
        full_params.setdefault("tool", "smart_align_benchmark")
        full_params.setdefault("email", "smart-align-benchmark@example.org")
        encoded = urllib.parse.urlencode(full_params)
        url = f"{EUTILS_BASE}/{endpoint}"

        backoffs = [2, 4, 8, 16, 32]
        last_err: Optional[Exception] = None
        for attempt in range(len(backoffs) + 1):
            self._throttle()
            try:
                if use_post:
                    return self._http_post_or_get(url, data_bytes=encoded.encode("utf-8"))
                return self._http_post_or_get(f"{url}?{encoded}")
            except Exception as exc:  # noqa: BLE001
                last_err = exc
                if attempt < len(backoffs):
                    wait_s = backoffs[attempt]
                    print(
                        f"  [retry {attempt + 1}/{len(backoffs)}] {endpoint} error: {exc}; "
                        f"sleeping {wait_s}s",
                        file=sys.stderr,
                    )
                    time.sleep(wait_s)
        raise RuntimeError(f"E-utilities {endpoint} failed after retries: {last_err}")

    def esearch(self, term: str, retmax: int = 500, retstart: int = 0) -> Dict[str, Any]:
        key = hashlib.sha256(
            f"esearch|{term}|{retmax}|{retstart}".encode("utf-8")
        ).hexdigest()[:16]
        cache_path = self.cache_dir / f"esearch_{key}.json"
        if cache_path.is_file() and not self.force_refresh:
            return json.loads(cache_path.read_text(encoding="utf-8"))
        raw = self.request_eutils(
            "esearch.fcgi",
            {
                "db": "nuccore",
                "term": term,
                "retmax": retmax,
                "retstart": retstart,
                "retmode": "json",
            },
            use_post=len(term) > 800,
        )
        data = json.loads(raw)["esearchresult"]
        cache_path.write_text(json.dumps(data, indent=2), encoding="utf-8")
        return data

    def esearch_spread(self, term: str, total_target: int) -> List[str]:
        """Samples UIDs across pages when NCBI count >> total_target to avoid temporal clustering."""
        first = self.esearch(term, retmax=min(total_target, 150), retstart=0)
        count = int(first.get("count", 0))
        uids = list(first.get("idlist", []))
        if len(uids) >= total_target:
            return uids[:total_target]
        if count <= total_target:
            if len(uids) < count:
                full = self.esearch(term, retmax=total_target, retstart=0)
                return list(full.get("idlist", []))[:total_target]
            return uids[:total_target]

        remaining = total_target - len(uids)
        pages = max(1, min(4, (remaining + 99) // 100))
        per_page = max(50, (remaining + pages - 1) // pages)
        usable_span = max(0, min(count, 8000) - 150)
        if usable_span <= per_page:
            extra = self.esearch(term, retmax=total_target, retstart=0).get("idlist", [])
            for u in extra:
                if u not in uids:
                    uids.append(u)
            return uids[:total_target]

        step = usable_span // pages
        seen = set(uids)
        for p in range(pages):
            rstart = 150 + p * step
            res = self.esearch(term, retmax=per_page, retstart=rstart)
            for u in res.get("idlist", []):
                if u not in seen:
                    seen.add(u)
                    uids.append(u)
        return uids[:total_target]

    def esummary(self, uids: Sequence[str], batch_size: int = 200) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for i in range(0, len(uids), batch_size):
            batch = list(uids[i : i + batch_size])
            key = hashlib.sha256(("esummary|" + ",".join(batch)).encode("utf-8")).hexdigest()[:16]
            cache_path = self.cache_dir / f"esummary_{key}.json"
            if cache_path.is_file() and not self.force_refresh:
                part = json.loads(cache_path.read_text(encoding="utf-8"))
            else:
                raw = self.request_eutils(
                    "esummary.fcgi",
                    {"db": "nuccore", "id": ",".join(batch), "retmode": "json"},
                    use_post=True,
                )
                part = json.loads(raw).get("result", {})
                cache_path.write_text(json.dumps(part), encoding="utf-8")
            for uid in batch:
                if uid in part:
                    out[uid] = part[uid]
        return out

    def efetch_gb_entries(
        self, ids: Sequence[str], batch_size: int = 50
    ) -> List[str]:
        """Fetches raw GenBank flatfile entries (`//`-terminated) with batch caching."""
        entries: List[str] = []
        for i in range(0, len(ids), batch_size):
            batch = list(ids[i : i + batch_size])
            key = hashlib.sha256(("efetch|" + ",".join(batch)).encode("utf-8")).hexdigest()[:16]
            cache_path = self.cache_dir / f"efetch_{key}.gb"
            if cache_path.is_file() and not self.force_refresh:
                text = cache_path.read_text(encoding="utf-8", errors="replace")
            else:
                text = self.request_eutils(
                    "efetch.fcgi",
                    {
                        "db": "nuccore",
                        "id": ",".join(batch),
                        "rettype": "gbwithparts",
                        "retmode": "text",
                    },
                    use_post=True,
                )
                if "LOCUS" not in text or "//" not in text:
                    raise RuntimeError(
                        f"Unexpected efetch response for batch {batch[:3]}..."
                    )
                cache_path.write_text(text, encoding="utf-8")
            entries.extend(_split_gb_entries(text))
        return entries


def _split_gb_entries(text: str) -> List[str]:
    norm = text.replace("\r\n", "\n").replace("\r", "\n")
    raw_chunks = re.split(r"(?m)^//\s*$", norm)
    out: List[str] = []
    for chunk in raw_chunks:
        c = chunk.strip()
        if c and "LOCUS" in c and "ORIGIN" in c:
            out.append(c + "\n//\n")
    return out


@dataclass
class CandidateRecord:
    raw_text: str
    viral_rec: ViralRecord
    version_acc: str
    base_acc: str
    length: int
    year: str
    country: str
    host: str
    cds_count: int
    pct_n: float
    seq_sha256: str
    is_refseq: bool
    stratum_tag: str
    strain_name: str
    segment_label: str


def _extract_header_field(raw_text: str, field_name: str) -> str:
    lines = raw_text.splitlines()
    collecting = False
    parts: List[str] = []
    for line in lines:
        if line.startswith(field_name):
            collecting = True
            parts.append(line[len(field_name) :].strip())
            continue
        if collecting:
            if line.startswith("            "):
                parts.append(line.strip())
            else:
                break
    return " ".join(parts).strip()


def _parse_year_from_record(raw_text: str, vr: ViralRecord) -> str:
    source_feats = [f for f in vr.features if f.feature_type == "source"]
    for sf in source_feats:
        for val in sf.qualifiers.get("collection_date", []):
            m = re.search(r"(19\d{2}|20\d{2})", val)
            if m:
                return m.group(1)
    locus_line = vr.metadata.get("LOCUS", "")
    m = re.search(r"\b\d{2}-[A-Z]{3}-(19\d{2}|20\d{2})\b", locus_line)
    if m:
        return m.group(1)
    # Check raw DEFINITION for year in strain e.g. A/.../2019
    m = re.search(r"/((?:19|20)\d{2})(?:\(|/|\s|$)", vr.description)
    if m:
        return m.group(1)
    return "NA"


def _parse_country_host_strain(vr: ViralRecord) -> Tuple[str, str, str, str]:
    country = "NA"
    host = "NA"
    strain = ""
    segment = ""
    for f in vr.features:
        if f.feature_type != "source":
            continue
        for key in ("geo_loc_name", "country"):
            vals = f.qualifiers.get(key, [])
            if vals and vals[0].strip():
                country = vals[0].strip().split(":")[0].strip() or "NA"
                break
        host_vals = f.qualifiers.get("host", [])
        if host_vals and host_vals[0].strip():
            host = host_vals[0].strip()
        for skey in ("strain", "isolate"):
            svals = f.qualifiers.get(skey, [])
            if svals and svals[0].strip():
                strain = svals[0].strip()
                break
        seg_vals = f.qualifiers.get("segment", [])
        if seg_vals and seg_vals[0].strip():
            segment = seg_vals[0].strip()
        break
    return country, host, strain, segment


def _extract_version_and_locus_meta(raw_text: str) -> Tuple[str, str, str]:
    locus_line = ""
    version_acc = ""
    keywords = ""
    for line in raw_text.splitlines():
        if line.startswith("LOCUS") and not locus_line:
            locus_line = line
        elif line.startswith("VERSION") and not version_acc:
            parts = line.split()
            if len(parts) > 1:
                version_acc = parts[1].strip()
        elif line.startswith("KEYWORDS") and not keywords:
            keywords = line[8:].strip()
        elif line.startswith("FEATURES"):
            break
    return locus_line, version_acc, keywords


def _passes_hard_filters(
    raw_text: str,
    spec: FamilySpec,
    min_len_override: Optional[int] = None,
    max_len_override: Optional[int] = None,
) -> Optional[CandidateRecord]:
    locus_line, version_acc, keywords = _extract_version_and_locus_meta(raw_text)
    if not locus_line:
        return None
    locus_tokens = locus_line.split()
    # Standard GenBank LOCUS division is token -2 (e.g. VRL, PAT, SYN)
    if any(tok.upper() in ("PAT", "SYN") for tok in locus_tokens):
        return None
    kw_full = _extract_header_field(raw_text, "KEYWORDS").upper()
    if "PATENT" in kw_full or "SYNTHETIC" in kw_full:
        return None

    try:
        parsed = parse_genbank(raw_text, circular=spec.circular)
    except Exception:  # noqa: BLE001
        return None
    if len(parsed) != 1:
        return None
    vr = parsed[0]
    if not vr.seq:
        return None

    seq_upper = vr.seq.upper()
    length = len(seq_upper)
    lo_len = min_len_override if min_len_override is not None else spec.min_len
    hi_len = max_len_override if max_len_override is not None else spec.max_len
    if length < lo_len or length > hi_len:
        return None

    pct_n = 100.0 * seq_upper.count("N") / length
    if pct_n > 5.0:
        return None

    cds_feats = vr.get_cds_features()
    cds_count = len(cds_feats)
    if cds_count < spec.min_expected_cds:
        return None

    # Check DEFINITION, ORGANISM, and source /note, /isolate, /strain for synthetic/patent/chimera
    text_fields = [vr.description, vr.metadata.get("organism", "")]
    for f in vr.features:
        if f.feature_type == "source":
            for qk in ("note", "isolate", "strain", "mol_type"):
                text_fields.extend(f.qualifiers.get(qk, []))
    joined_meta = " ".join(text_fields)
    if BAD_TEXT_RE.search(joined_meta):
        return None

    base_acc = vr.id.strip()
    if not base_acc:
        return None
    ver_acc = version_acc or base_acc

    norm_seq = seq_upper.replace("U", "T")
    seq_sha256 = hashlib.sha256(norm_seq.encode("ascii", errors="replace")).hexdigest()
    year = _parse_year_from_record(raw_text, vr)
    country, host, strain_name, seg_label = _parse_country_host_strain(vr)

    # Extract optional genotype/serotype/subtype tag for stratification
    stratum_bits: List[str] = []
    for f in vr.features:
        if f.feature_type == "source":
            for qk in ("serotype", "genotype", "subtype", "note"):
                for v in f.qualifiers.get(qk, []):
                    if len(v) < 40:
                        stratum_bits.append(v)
    stratum_tag = "|".join(stratum_bits[:2]) if stratum_bits else vr.description[:60]

    return CandidateRecord(
        raw_text=raw_text,
        viral_rec=vr,
        version_acc=ver_acc,
        base_acc=base_acc,
        length=length,
        year=year,
        country=country,
        host=host,
        cds_count=cds_count,
        pct_n=round(pct_n, 2),
        seq_sha256=seq_sha256,
        is_refseq=base_acc.startswith(("NC_", "AC_")),
        stratum_tag=stratum_tag,
        strain_name=strain_name,
        segment_label=seg_label,
    )


def _deduplicate_candidates(cands: List[CandidateRecord]) -> List[CandidateRecord]:
    """Deduplicate by base_acc and exact sequence SHA-256, keeping RefSeq/richest."""
    # Sort so RefSeq, higher cds_count, non-NA metadata come first
    ordered = sorted(
        cands,
        key=lambda c: (
            0 if c.is_refseq else 1,
            -c.cds_count,
            c.pct_n,
            0 if c.country != "NA" else 1,
            0 if c.year != "NA" else 1,
            c.version_acc,
        ),
    )
    seen_acc: Set[str] = set()
    seen_sha: Set[str] = set()
    kept: List[CandidateRecord] = []
    for c in ordered:
        if c.base_acc in seen_acc or c.seq_sha256 in seen_sha:
            continue
        seen_acc.add(c.base_acc)
        seen_sha.add(c.seq_sha256)
        kept.append(c)
    return kept


def _canonical_kmer_set(seq: str, k: int, circular: bool = False) -> Set[int]:
    norm = seq.upper().replace("U", "T")
    n = len(norm)
    if n < k or k <= 0:
        return set()
    ext = (norm + norm[: k - 1]) if circular else norm
    limit = n if circular else (n - k + 1)
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd = 0
    rev = 0
    run = 0
    # Subsample 1/4 of k-mers when genomes > 25kb to keep pairwise distances instant
    sub_mask = 3 if n > 25000 else 0
    out: Set[int] = set()
    for idx in range(len(ext)):
        if idx >= limit + k - 1:
            break
        code = _BASE_TO_2BIT.get(ext[idx])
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
            if sub_mask == 0 or (canon & sub_mask) == 0:
                out.add(canon)
    if sub_mask != 0 and not out:
        return _canonical_kmer_set_unsub(norm, k, circular)
    return out


def _canonical_kmer_set_unsub(norm: str, k: int, circular: bool) -> Set[int]:
    n = len(norm)
    ext = (norm + norm[: k - 1]) if circular else norm
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd = 0
    rev = 0
    run = 0
    out: Set[int] = set()
    for ch in ext:
        code = _BASE_TO_2BIT.get(ch)
        if code is None:
            fwd = 0
            rev = 0
            run = 0
            continue
        fwd = ((fwd << 2) | code) & mask
        rev = (rev >> 2) | ((3 ^ code) << shift)
        run += 1
        if run >= k:
            out.add(fwd if fwd <= rev else rev)
    return out


def _kmer_jaccard_distance(a: Set[int], b: Set[int]) -> float:
    if not a or not b:
        return 1.0
    shared = len(a & b)
    union = len(a) + len(b) - shared
    return 1.0 - (shared / union) if union > 0 else 1.0


def _pick_seed(cands: List[CandidateRecord]) -> CandidateRecord:
    refseqs = [c for c in cands if c.is_refseq]
    if refseqs:
        cds_counts = Counter(c.cds_count for c in refseqs)
        modal_cds = cds_counts.most_common(1)[0][0]
        return max(
            refseqs,
            key=lambda c: (1 if c.cds_count == modal_cds else 0, c.cds_count, c.length),
        )
    cds_counts = Counter(c.cds_count for c in cands)
    modal_cds = cds_counts.most_common(1)[0][0]
    return max(
        cands,
        key=lambda c: (1 if c.cds_count == modal_cds else 0, c.length, -c.pct_n),
    )


def _diversity_downsample(
    cands: List[CandidateRecord],
    target_n: int,
    circular: bool = False,
    seq_fn: Optional[Callable[[CandidateRecord], str]] = None,
) -> List[CandidateRecord]:
    """Greedy farthest-first k-mer selection seeded on RefSeq/modal-CDS with stratum soft-cap."""
    if len(cands) <= target_n:
        seed = _pick_seed(cands)
        rest = [c for c in cands if c.base_acc != seed.base_acc]
        return [seed] + sorted(rest, key=lambda c: c.version_acc)

    seed = _pick_seed(cands)
    min_len = min(len(seq_fn(c) if seq_fn else c.viral_rec.seq) for c in cands)
    k = 13 if min_len < 2500 else 15
    kmers: Dict[str, Set[int]] = {
        c.base_acc: _canonical_kmer_set(
            seq_fn(c) if seq_fn else c.viral_rec.seq, k=k, circular=circular
        )
        for c in cands
    }

    selected: List[CandidateRecord] = [seed]
    selected_ids: Set[str] = {seed.base_acc}
    stratum_counts: Counter = Counter()
    stratum_counts[(seed.country, seed.year)] += 1
    soft_cap = max(3, target_n // 15)

    min_dist: Dict[str, float] = {c.base_acc: float("inf") for c in cands}
    min_dist[seed.base_acc] = 0.0

    # Also ensure every included RefSeq (e.g., DENV-1..4, EV-A71/CVA16/CVA6, HAdV-C) is kept first
    refseqs = [c for c in cands if c.is_refseq and c.base_acc != seed.base_acc]
    for rc in sorted(refseqs, key=lambda c: c.version_acc):
        if len(selected) >= target_n:
            break
        last_km = kmers[selected[-1].base_acc]
        for c in cands:
            if c.base_acc not in selected_ids:
                d = _kmer_jaccard_distance(last_km, kmers[c.base_acc])
                if d < min_dist[c.base_acc]:
                    min_dist[c.base_acc] = d
        selected.append(rc)
        selected_ids.add(rc.base_acc)
        stratum_counts[(rc.country, rc.year)] += 1
        min_dist[rc.base_acc] = 0.0

    while len(selected) < target_n:
        last_km = kmers[selected[-1].base_acc]
        for c in cands:
            if c.base_acc in selected_ids:
                continue
            d = _kmer_jaccard_distance(last_km, kmers[c.base_acc])
            if d < min_dist[c.base_acc]:
                min_dist[c.base_acc] = d

        pool_under_cap = [
            c
            for c in cands
            if c.base_acc not in selected_ids
            and stratum_counts[(c.country, c.year)] < soft_cap
        ]
        pool = pool_under_cap if pool_under_cap else [c for c in cands if c.base_acc not in selected_ids]
        if not pool:
            break
        nxt = max(pool, key=lambda c: (min_dist[c.base_acc], -c.pct_n, c.cds_count))
        selected.append(nxt)
        selected_ids.add(nxt.base_acc)
        stratum_counts[(nxt.country, nxt.year)] += 1
        min_dist[nxt.base_acc] = 0.0

    return selected


def _curate_single_segment(
    client: NCBIClient, spec: FamilySpec
) -> List[CandidateRecord]:
    uid_pool: List[str] = []
    seen_uids: Set[str] = set()

    if spec.refseq_query:
        res = client.esearch(spec.refseq_query, retmax=20)
        for u in res.get("idlist", []):
            if u not in seen_uids:
                seen_uids.add(u)
                uid_pool.append(u)

    for query, limit in spec.subqueries:
        sampled = client.esearch_spread(query, limit)
        for u in sampled:
            if u not in seen_uids:
                seen_uids.add(u)
                uid_pool.append(u)

    print(f"  [{spec.name}] Fetching {len(uid_pool)} candidate UIDs...")
    raw_entries = client.efetch_gb_entries(uid_pool, batch_size=50)
    passed: List[CandidateRecord] = []
    for raw in raw_entries:
        cand = _passes_hard_filters(raw, spec)
        if cand is not None:
            passed.append(cand)
    deduped = _deduplicate_candidates(passed)
    print(
        f"  [{spec.name}] Fetched {len(raw_entries)} records -> {len(passed)} passed hard filters "
        f"-> {len(deduped)} unique sequences"
    )
    if len(deduped) < spec.min_n:
        print(
            f"  [WARN] {spec.name} yielded {len(deduped)} < target min {spec.min_n}",
            file=sys.stderr,
        )
    selected = _diversity_downsample(deduped, target_n=spec.target_n, circular=spec.circular)
    return selected


def _normalize_strain_name(raw_strain: str) -> str:
    s = raw_strain.strip()
    s = re.sub(r"\(H\d+N\d+\)$", "", s, flags=re.IGNORECASE).strip()
    return re.sub(r"\s+", " ", s).lower()


def _curate_orthomyxoviridae(
    client: NCBIClient, spec: FamilySpec
) -> Tuple[List[CandidateRecord], List[Tuple[str, List[ViralRecord], Optional[ViralRecord]]]]:
    """Curate 60-80 multi-segment Influenza A strains across H1N1, H3N2, H5N1, H9N2."""
    subtypes = ["H1N1", "H3N2", "H5N1", "H9N2"]
    strains_per_subtype = max(16, (spec.target_n + len(subtypes) - 1) // len(subtypes))
    # Oversample candidate strains per subtype so >= 16 diverse complete strains remain
    cand_seg7_uids: Dict[str, List[str]] = {}
    for st in subtypes:
        q = (
            f'"Influenza A virus"[Organism] AND "{st}"[All Fields] AND "segment 7"[Title] '
            f"AND 900:1150[SLEN] AND {COMPLETENESS_CLAUSE} {QUERY_EXCLUSIONS}"
        )
        cand_seg7_uids[st] = client.esearch_spread(q, 180)

    # Collect strain names via esummary (cheap!) stratified across subtypes
    strain_meta: Dict[str, Tuple[str, str]] = {}  # norm_strain -> (display_strain, subtype)
    for st, uids in cand_seg7_uids.items():
        summ = client.esummary(uids, batch_size=100)
        seen_cy: Counter = Counter()
        st_count = 0
        for uid in uids:
            info = summ.get(uid)
            if not info:
                continue
            subname = info.get("subname", "") or ""
            parts = subname.split("|")
            raw_strain = parts[0].strip() if parts else ""
            if not raw_strain or not raw_strain.startswith("A/"):
                m = re.search(r"\((A/[^()]+)\(", info.get("title", ""))
                if m:
                    raw_strain = m.group(1).strip()
            if not raw_strain or BAD_TEXT_RE.search(raw_strain):
                continue
            norm_s = _normalize_strain_name(raw_strain)
            if norm_s in strain_meta:
                continue
            country = parts[5].split(":")[0].strip() if len(parts) > 5 else "NA"
            year = ""
            m_yr = re.search(r"/((?:19|20)\d{2})$", raw_strain)
            if m_yr:
                year = m_yr.group(1)
            if seen_cy[(country, year)] >= 4:
                continue
            seen_cy[(country, year)] += 1
            strain_meta[norm_s] = (raw_strain, st)
            st_count += 1
            if st_count >= 35:
                break

    # Fetch all segment UIDs for candidate strains in batched OR queries
    all_strains = list(strain_meta.items())
    seg_uids: List[str] = []
    seen_seg_uids: Set[str] = set()
    for i in range(0, len(all_strains), 10):
        batch = all_strains[i : i + 10]
        or_clause = " OR ".join(f'"{disp}"[All Fields]' for _, (disp, _) in batch)
        q = (
            f'"Influenza A virus"[Organism] AND ({or_clause}) '
            f"AND 800:2500[SLEN] {QUERY_EXCLUSIONS}"
        )
        res = client.esearch(q, retmax=200)
        for u in res.get("idlist", []):
            if u not in seen_seg_uids:
                seen_seg_uids.add(u)
                seg_uids.append(u)

    print(f"  [orthomyxoviridae] Fetching {len(seg_uids)} candidate segment records across {len(all_strains)} strains...")
    raw_entries = client.efetch_gb_entries(seg_uids, batch_size=50)

    # Filter & group by normalized strain
    by_strain: Dict[str, Dict[str, CandidateRecord]] = defaultdict(dict)
    for raw in raw_entries:
        cand = _passes_hard_filters(raw, spec)
        if cand is None:
            continue
        norm_s = _normalize_strain_name(cand.strain_name)
        if norm_s not in strain_meta:
            continue
        seg_key = cand.segment_label.strip()
        if not seg_key:
            # Infer segment from length/definition
            dl = cand.viral_rec.description.lower()
            for num in ("1", "2", "3", "4", "5", "6", "7", "8"):
                if f"segment {num}" in dl:
                    seg_key = num
                    break
        if seg_key not in {"1", "2", "3", "4", "5", "6", "7", "8"}:
            continue
        if seg_key not in by_strain[norm_s]:
            by_strain[norm_s][seg_key] = cand

    # Keep complete or near-complete strains that MUST include spliced segments 7 (M) and 8 (NS)
    # and HA (4) + NA (6), preferring full 8-segment strains
    complete_strains: List[Tuple[str, str, Dict[str, CandidateRecord]]] = []
    for norm_s, seg_map in by_strain.items():
        if {"4", "6", "7", "8"}.issubset(seg_map.keys()) and len(seg_map) >= 6:
            # Ensure seg 7 or seg 8 has spliced/multi-CDS annotation (>= 2 CDS on at least one)
            if seg_map["7"].cds_count >= 2 or seg_map["8"].cds_count >= 2:
                _, st = strain_meta[norm_s]
                complete_strains.append((norm_s, st, seg_map))

    # Balance across subtypes (ensuring >= 2 strains per HA/NA clade)
    chosen_strains: List[Tuple[str, str, Dict[str, CandidateRecord]]] = []
    by_st: Dict[str, List[Tuple[str, str, Dict[str, CandidateRecord]]]] = defaultdict(list)
    for item in complete_strains:
        by_st[item[1]].append(item)

    for st in subtypes:
        pool = sorted(
            by_st[st],
            key=lambda x: (-len(x[2]), x[2]["7"].year, x[2]["7"].country, x[0]),
        )
        # Diversity pick up to strains_per_subtype using segment 4 (HA)
        if len(pool) > strains_per_subtype:
            rep_cands = [x[2]["4"] for x in pool]
            rep_map = {x[2]["4"].base_acc: x for x in pool}
            picked = _diversity_downsample(rep_cands, target_n=strains_per_subtype, circular=False)
            chosen_strains.extend(rep_map[c.base_acc] for c in picked)
        else:
            chosen_strains.extend(pool)

    # Top up from remaining subtypes if any subtype had < strains_per_subtype
    chosen_norms = {x[0] for x in chosen_strains}
    if len(chosen_strains) < spec.target_n:
        rem = [
            x
            for x in sorted(complete_strains, key=lambda x: (-len(x[2]), x[0]))
            if x[0] not in chosen_norms
        ]
        for x in rem:
            if len(chosen_strains) >= spec.target_n:
                break
            chosen_strains.append(x)
            chosen_norms.add(x[0])

    if len(chosen_strains) > spec.max_n:
        chosen_strains = chosen_strains[: spec.max_n]

    final_records: List[CandidateRecord] = []
    seen_acc: Set[str] = set()
    seen_sha: Set[str] = set()
    for _, _, seg_map in chosen_strains:
        for seg_num in ("1", "2", "3", "4", "5", "6", "7", "8"):
            c = seg_map.get(seg_num)
            if c and c.base_acc not in seen_acc and c.seq_sha256 not in seen_sha:
                seen_acc.add(c.base_acc)
                seen_sha.add(c.seq_sha256)
                final_records.append(c)

    # Verify assign_segments() succeeds without orphan ValueError; if an orphan occurs, drop orphan record
    clusters: List[Tuple[str, List[ViralRecord], Optional[ViralRecord]]] = []
    while final_records:
        try:
            clusters = assign_segments([c.viral_rec for c in final_records], mafft_bin=MAFFT_DEFAULT)
            print(
                f"  [orthomyxoviridae] Selected {len(chosen_strains)} strains ({len(final_records)} segment records); "
                f"assign_segments -> {len(clusters)} clusters: {[len(m) for _, m, _ in clusters]}"
            )
            break
        except ValueError as exc:
            msg = str(exc)
            m = re.search(r"orphan contig\(s\)\s+([A-Za-z0-9_.,\s-]+)\s+to any", msg)
            if not m:
                raise
            orphan_ids = {tok.strip() for tok in m.group(1).split(",") if tok.strip()}
            print(
                f"  [orthomyxoviridae] Dropping orphan contig(s) {sorted(orphan_ids)} so assign_segments clusters cleanly",
                file=sys.stderr,
            )
            final_records = [c for c in final_records if c.base_acc not in orphan_ids]
            if len(final_records) < 60:
                raise

    return final_records, clusters


def _curate_arenaviridae(
    client: NCBIClient, spec: FamilySpec
) -> Tuple[List[CandidateRecord], List[Tuple[str, List[ViralRecord], Optional[ViralRecord]]]]:
    """Curate balanced Lassa mammarenavirus S & L segments (preferring paired S+L strains)."""
    q_ref = f'"Lassa mammarenavirus"[Organism] AND srcdb_refseq[PROP] {QUERY_EXCLUSIONS}'
    q_s = (
        f'"Lassa mammarenavirus"[Organism] AND 3100:3600[SLEN] '
        f"AND {COMPLETENESS_CLAUSE} {QUERY_EXCLUSIONS}"
    )
    q_l = (
        f'"Lassa mammarenavirus"[Organism] AND 6900:7600[SLEN] '
        f"AND {COMPLETENESS_CLAUSE} {QUERY_EXCLUSIONS}"
    )
    uids: List[str] = []
    seen: Set[str] = set()
    for u in (
        client.esearch(q_ref, retmax=10).get("idlist", [])
        + client.esearch_spread(q_s, 220)
        + client.esearch_spread(q_l, 220)
    ):
        if u not in seen:
            seen.add(u)
            uids.append(u)

    print(f"  [arenaviridae] Fetching {len(uids)} candidate S/L UIDs...")
    raw_entries = client.efetch_gb_entries(uids, batch_size=50)
    s_cands: List[CandidateRecord] = []
    l_cands: List[CandidateRecord] = []
    for raw in raw_entries:
        cand = _passes_hard_filters(raw, spec)
        if cand is None:
            continue
        if 3000 <= cand.length <= 3700:
            s_cands.append(cand)
        elif 6800 <= cand.length <= 7600:
            l_cands.append(cand)

    s_cands = _deduplicate_candidates(s_cands)
    l_cands = _deduplicate_candidates(l_cands)
    print(f"  [arenaviridae] Passing unique candidates: S={len(s_cands)}, L={len(l_cands)}")

    def _pair_key(c: CandidateRecord) -> str:
        key = c.strain_name or ""
        if not key:
            m = re.search(r"(?:strain|isolate)\s+([A-Za-z0-9_.-]+)", c.viral_rec.description, re.I)
            if m:
                key = m.group(1)
        return re.sub(r"[^a-z0-9]+", "", key.lower())

    s_by_key: Dict[str, CandidateRecord] = {}
    for c in s_cands:
        pk = _pair_key(c)
        if pk and pk not in s_by_key:
            s_by_key[pk] = c
    l_by_key: Dict[str, CandidateRecord] = {}
    for c in l_cands:
        pk = _pair_key(c)
        if pk and pk not in l_by_key:
            l_by_key[pk] = c

    # Also pair RefSeqs NC_004296 (S) and NC_004297 (L)
    paired_keys = sorted(set(s_by_key.keys()) & set(l_by_key.keys()))
    print(f"  [arenaviridae] Complete S+L paired strains found: {len(paired_keys)}")

    target_pairs = spec.target_n  # 36 pairs = 72 records (within 50-80 records)
    if len(paired_keys) >= 25:
        pair_reps = [s_by_key[k] for k in paired_keys]
        rep_to_key = {s_by_key[k].base_acc: k for k in paired_keys}
        picked_reps = _diversity_downsample(
            pair_reps, target_n=min(target_pairs, len(paired_keys)), circular=False
        )
        chosen: List[CandidateRecord] = []
        for rep in picked_reps:
            pk = rep_to_key[rep.base_acc]
            chosen.append(s_by_key[pk])
            chosen.append(l_by_key[pk])
        # If < 50 records total, supplement balanced unpaired S and L
        if len(chosen) < 50:
            used_acc = {c.base_acc for c in chosen}
            extra_s = _diversity_downsample(
                [c for c in s_cands if c.base_acc not in used_acc],
                target_n=max(1, (56 - len(chosen)) // 2),
            )
            extra_l = _diversity_downsample(
                [c for c in l_cands if c.base_acc not in used_acc],
                target_n=max(1, (56 - len(chosen)) // 2),
            )
            chosen.extend(extra_s)
            chosen.extend(extra_l)
    else:
        chosen_s = _diversity_downsample(s_cands, target_n=min(36, len(s_cands)))
        chosen_l = _diversity_downsample(l_cands, target_n=min(36, len(l_cands)))
        chosen = chosen_s + chosen_l

    clusters = assign_segments([c.viral_rec for c in chosen], mafft_bin=MAFFT_DEFAULT)
    print(
        f"  [arenaviridae] Selected {len(chosen)} segment records; "
        f"assign_segments -> {len(clusters)} clusters: {[len(m) for _, m, _ in clusters]}"
    )
    return chosen, clusters


def _compute_cohort_pairwise_id(
    records: List[ViralRecord],
    circular: bool,
    threads: int = 4,
) -> Dict[str, float]:
    """Computes exact orientation/rotation-normalized mean pairwise nt identity (%) via MAFFT --retree 1."""
    if len(records) <= 1:
        return {r.id: 100.0 for r in records}

    oriented, _ = auto_orient_records(records, circular=circular, mafft_bin=MAFFT_DEFAULT)
    if circular:
        oriented, _ = rotate_circular_records(oriented, mafft_bin=MAFFT_DEFAULT)

    with tempfile.TemporaryDirectory() as tmpdir:
        td = Path(tmpdir)
        in_fa = td / "in.fasta"
        out_fa = td / "out.fasta"
        with open(in_fa, "w", encoding="utf-8") as fh:
            for r in oriented:
                fh.write(f">{r.id}\n{r.seq.upper().replace('U', 'T')}\n")
        proc = subprocess.run(
            [
                MAFFT_DEFAULT,
                "--retree",
                "1",
                "--thread",
                str(max(1, threads)),
                "--quiet",
                str(in_fa),
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        out_fa.write_text(proc.stdout, encoding="utf-8")

        aligned: Dict[str, str] = {}
        cur_id: Optional[str] = None
        buf: List[str] = []
        for line in proc.stdout.splitlines():
            if line.startswith(">"):
                if cur_id is not None:
                    aligned[cur_id] = "".join(buf)
                cur_id = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip().upper())
        if cur_id is not None:
            aligned[cur_id] = "".join(buf)

    ids = [r.id for r in oriented]
    seqs = [aligned[rid] for rid in ids]
    aln_len = len(seqs[0])
    n = len(ids)

    # Exact O(N * L) column-wise pairwise identity via base frequencies per column
    # Identity(i, j) = matches(i, j) / union_nongap_cols(i, j)
    # Wait: union_nongap_cols depends on pair (i, j), so compute exact pairwise
    # over only informative columns or fast byte/int comparison for N <= 100.
    # For N <= 100, N*(N-1)/2 <= 4950 pairs, and L <= 38000 -> fast in C/NumPy!
    import numpy as np

    arr = np.frombuffer(
        "".join(seqs).encode("ascii"), dtype=np.uint8
    ).reshape(n, aln_len)
    gap = ord("-")
    is_base = (arr != gap)
    acgt_codes = np.isin(arr, [ord("A"), ord("C"), ord("G"), ord("T")])

    pair_sums = np.zeros(n, dtype=np.float64)
    for i in range(n):
        ai = arr[i]
        bi = is_base[i]
        vi = acgt_codes[i]
        for j in range(i + 1, n):
            union_cols = int(np.count_nonzero(bi | is_base[j]))
            if union_cols == 0:
                pid = 0.0
            else:
                matches = int(np.count_nonzero((ai == arr[j]) & vi))
                pid = 100.0 * matches / union_cols
            pair_sums[i] += pid
            pair_sums[j] += pid

    return {ids[i]: round(float(pair_sums[i] / (n - 1)), 2) for i in range(n)}


def _compute_mean_pairwise_nt_ids(
    selected: List[CandidateRecord],
    spec: FamilySpec,
    threads: int = 4,
    precomputed_clusters: Optional[
        List[Tuple[str, List[ViralRecord], Optional[ViralRecord]]]
    ] = None,
) -> Dict[str, float]:
    if spec.segmented:
        clusters = (
            precomputed_clusters
            if precomputed_clusters is not None
            else assign_segments([c.viral_rec for c in selected], mafft_bin=MAFFT_DEFAULT)
        )
        id_map: Dict[str, float] = {}
        for _tag, members, _exp in clusters:
            cohort_ids = _compute_cohort_pairwise_id(members, circular=False, threads=threads)
            id_map.update(cohort_ids)
        return id_map
    return _compute_cohort_pairwise_id(
        [c.viral_rec for c in selected], circular=spec.circular, threads=threads
    )


def curate_family(
    spec: FamilySpec, force_refresh: bool = False, threads: int = 4
) -> Dict[str, Any]:
    cache_dir = REPO_ROOT / "benchmarks" / "workspace" / "cache" / spec.name
    raw_dir = REPO_ROOT / "benchmarks" / "workspace" / "raw"
    acc_dir = REPO_ROOT / "benchmarks" / "accessions"
    raw_dir.mkdir(parents=True, exist_ok=True)
    acc_dir.mkdir(parents=True, exist_ok=True)

    client = NCBIClient(cache_dir=cache_dir, force_refresh=force_refresh)
    print(f"\n=== Curating {spec.name}: {spec.description} ===")
    precomputed_clusters = None
    if spec.name == "orthomyxoviridae":
        selected, precomputed_clusters = _curate_orthomyxoviridae(client, spec)
    elif spec.name == "arenaviridae":
        selected, precomputed_clusters = _curate_arenaviridae(client, spec)
    else:
        selected = _curate_single_segment(client, spec)

    nt_ids = _compute_mean_pairwise_nt_ids(
        selected, spec, threads=threads, precomputed_clusters=precomputed_clusters
    )

    acc_txt_path = acc_dir / f"{spec.name}.txt"
    meta_tsv_path = acc_dir / f"{spec.name}_metadata.tsv"
    raw_gb_path = raw_dir / f"{spec.name}.gb"

    acc_txt_path.write_text(
        "\n".join(c.version_acc for c in selected) + "\n", encoding="utf-8"
    )
    raw_gb_path.write_text(
        "".join(c.raw_text for c in selected), encoding="utf-8"
    )

    cols = [
        "accession",
        "length",
        "year",
        "country",
        "host",
        "cds_count",
        "pct_n",
        "mean_pairwise_nt_id",
    ]
    with open(meta_tsv_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)
        for c in selected:
            writer.writerow(
                [
                    c.version_acc,
                    c.length,
                    c.year,
                    c.country,
                    c.host,
                    c.cds_count,
                    f"{c.pct_n:.2f}",
                    f"{nt_ids[c.base_acc]:.2f}",
                ]
            )

    # Final parse verification on the written raw .gb file
    re_parsed = parse_genbank(raw_gb_path, circular=spec.circular)
    assert len(re_parsed) == len(selected), (
        f"{spec.name}: re-parse count mismatch {len(re_parsed)} != {len(selected)}"
    )
    assert len({r.id for r in re_parsed}) == len(selected), (
        f"{spec.name}: duplicate record.id in {raw_gb_path}"
    )

    lengths = [c.length for c in selected]
    cds_vals = [c.cds_count for c in selected]
    pids = [nt_ids[c.base_acc] for c in selected]
    summary = {
        "family": spec.name,
        "records": len(selected),
        "length_min": min(lengths),
        "length_max": max(lengths),
        "cds_min": min(cds_vals),
        "cds_max": max(cds_vals),
        "mean_pairwise_nt_id": round(sum(pids) / len(pids), 2),
        "refseqs": [c.version_acc for c in selected if c.is_refseq],
    }
    print(
        f"  [{spec.name}] DONE: records={summary['records']}, "
        f"len={summary['length_min']}..{summary['length_max']}, "
        f"cds={summary['cds_min']}..{summary['cds_max']}, "
        f"mean_nt_id={summary['mean_pairwise_nt_id']:.2f}%, "
        f"refseqs={summary['refseqs']}"
    )
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--families",
        default=",".join(CORE_FAMILIES),
        help=(
            "Comma-separated viral family keys to curate "
            f"(default: all 10 core families; optional stretch: poxviridae). Choices: {ALL_FAMILIES}"
        ),
    )
    parser.add_argument(
        "--force-refresh",
        action="store_true",
        help="Ignore cached E-utilities responses and re-fetch from NCBI.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="MAFFT thread count for pairwise identity computation (default: 4).",
    )
    args = parser.parse_args()

    specs = build_family_specs()
    requested = [f.strip().lower() for f in args.families.split(",") if f.strip()]
    for f in requested:
        if f not in specs:
            parser.error(f"Unknown family '{f}'. Valid choices: {ALL_FAMILIES}")

    summaries = []
    for f in requested:
        summaries.append(
            curate_family(specs[f], force_refresh=args.force_refresh, threads=args.threads)
        )

    print("\n=== Curation Summary ===")
    for s in summaries:
        print(json.dumps(s))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
