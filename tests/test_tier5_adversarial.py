"""
Tier 5 Adversarial Bug Regression & Cross-Feature Matrix Tests (Smart-Align v2):
  - Consolidated Bug 1: preprocess.select_core_record_ids passes `-i` to `mash sketch`
  - Consolidated Bug 2: validator BED-mode ZW len(run)==1 ignores adjacent NZ NON_CODING units
  - Consolidated Bug 3: validator fallback `union_extra` non-gap ref, c4_gap_cols, QC & intact selection
  - Consolidated Bug 4: validator BED ZW+NZ minus-strand boundary_delta_5p vs boundary_delta_3p
  - Consolidated Bug 5: validator BED ZW len(run)==1 QC-exclusion & intactness filtering
  - Consolidated Bug 6: validator malformed `--blocks-tsv` clean Validation error (exit 1)
  - Tier 5 Cross-Feature Matrix:
    * union + circular + minus-strand accessory ORF
    * union + auto-orient + segmented + per-gene-dir + validate --segmented --json
    * union + scale-mode + core-size 1 & 2 with insertions in non-core records
    * union + refine-boundaries + overlap-mode primary
    * union + unannotated reference + spliced accessory ORF
    * union + skip-failed-liftover + algorithm {localpair, genafpair} + accuracy {fast, high}
    * WPDV.gb union --overlap-mode primary --strip-stops --per-gene-dir --partitions --blocks-bed + 3-mode validate
    * frameshift_backend="macse" on -1 strand (Case 1/3/4) + empty non_empty_cores
    * protein_aligner="famsa" + scale-mode
    * stderr surfacing on non-zero exit (exit=42) for mafft, miniprot, macse, famsa
    * non-standard NCBI genetic codes 2, 4, 6
    * write_per_gene_msas --strip-stops on -1 strand Case 3+4
    * RNA U + IUPAC ambiguity codes in MAFFT liftover & alignment
"""
from __future__ import annotations

import json
import os
import random
import re
import stat
import sys
from pathlib import Path
from typing import Dict, List, Sequence

import pytest

from smart_align import (
    ExternalToolError,
    FeatureSpan,
    ViralRecord,
    align_file,
    align_genomes,
    reverse_complement,
    select_core_record_ids,
    validate_alignment,
    write_alignment_outputs,
)
from smart_align.cli import find_mafft
from smart_align.cli import main as cli_main
from smart_align.codon import translate_dna
from smart_align.io import (
    parse_fasta,
    parse_genbank,
    parse_gff3,
    parse_location_string,
    write_fasta,
    write_genbank,
    write_geneious,
    write_gff3,
)
from smart_align.liftover import _extract_cds_coding_nt
from smart_align.models import bio_order_indices, is_origin_wrapped_feature
from smart_align.partitioner import GenomePartitioner
from smart_align.preprocess import _should_flip_record, find_circular_rotation, rotate_record
from smart_align.validator import validate_cli

_STOP_CODONS = {"TAA", "TAG", "TGA"}


def _read_fasta_dict(path: Path) -> Dict[str, str]:
    out: Dict[str, str] = {}
    cur: str = ""
    buf: List[str] = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur:
                out[cur] = "".join(buf)
            cur = s[1:].split()[0]
            buf = []
        else:
            buf.append(s)
    if cur:
        out[cur] = "".join(buf)
    return out


def _mafft_bin() -> str:
    return find_mafft()


def _dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def _make_orf(
    rng: random.Random,
    n_codons: int,
    include_stop: bool = True,
    table: int = 1,
) -> str:
    stops = {"TAA", "TAG"} if table in (2, 6) else ({"TAA", "TAG"} if table == 4 else _STOP_CODONS)
    if table == 2:
        stops = {"TAA", "TAG", "AGA", "AGG"}
    sense = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if a + b + c not in stops
    ]
    codons = ["ATG"] + [
        rng.choice(sense) for _ in range(max(0, n_codons - (2 if include_stop else 1)))
    ]
    if include_stop:
        codons.append("TAA")
    return "".join(codons)


def _mutate_synonymous(rng: random.Random, dna: str, rate: float = 0.15, table: int = 1) -> str:
    by_aa: Dict[str, List[str]] = {}
    for a in "ACGT":
        for b in "ACGT":
            for c in "ACGT":
                cod = a + b + c
                aa = translate_dna(cod, table=table)
                if aa != "*":
                    by_aa.setdefault(aa, []).append(cod)
    out: List[str] = []
    for i in range(0, len(dna) - (len(dna) % 3), 3):
        cod = dna[i : i + 3]
        aa = translate_dna(cod, table=table)
        if aa == "*":
            out.append(cod)
            continue
        alts = by_aa.get(aa, [cod])
        if rng.random() < rate and len(alts) > 1:
            out.append(rng.choice([c for c in alts if c != cod]))
        else:
            out.append(cod)
    rem = len(dna) % 3
    if rem:
        out.append(dna[-rem:])
    return "".join(out)


def _make_exec(path: Path, body: str) -> Path:
    path.write_text(body, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


def _assert_lossless(records: Sequence[ViralRecord], aln_records: Sequence[ViralRecord]) -> None:
    raw_by_id = {r.id: r.seq for r in records}
    aln_by_id = {r.id: r.seq for r in aln_records}
    assert set(raw_by_id) == set(aln_by_id)
    lengths = {len(s) for s in aln_by_id.values()}
    assert len(lengths) == 1
    for rid, raw_seq in raw_by_id.items():
        assert aln_by_id[rid].replace("-", "") == raw_seq


def _realistic_mash_script(log_path: Path) -> str:
    return f"""#!{sys.executable}
import json, math, sys
from pathlib import Path

log_file = Path({str(log_path)!r})
argv = sys.argv[1:]
with open(log_file, "a", encoding="utf-8") as fh:
    fh.write(json.dumps(argv) + "\\n")

subcmd = argv[0]
rest = argv[1:]
k = 15
out_prefix = None
individual = False
inputs = []
i = 0
while i < len(rest):
    a = rest[i]
    if a == "-k" and i + 1 < len(rest):
        k = int(rest[i + 1])
        i += 2
    elif a in ("-s", "-p", "-d", "-v", "-w", "-m") and i + 1 < len(rest):
        i += 2
    elif a == "-o" and i + 1 < len(rest):
        out_prefix = rest[i + 1]
        i += 2
    elif a == "-i":
        individual = True
        i += 1
    elif a.startswith("-"):
        i += 1
    else:
        inputs.append(a)
        i += 1

def read_fa(p):
    recs, cur, buf = [], None, []
    for ln in Path(p).read_text(encoding="utf-8").splitlines():
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            if cur is not None:
                recs.append((cur, "".join(buf).upper()))
            cur = ln[1:].split()[0]
            buf = []
        else:
            buf.append(ln)
    if cur is not None:
        recs.append((cur, "".join(buf).upper()))
    return recs

def kmers(s, klen):
    return {{s}} if len(s) < klen else {{s[j:j+klen] for j in range(len(s) - klen + 1)}}

def mdist(s1, s2, klen):
    k1, k2 = kmers(s1, klen), kmers(s2, klen)
    inter, union = len(k1 & k2), len(k1 | k2)
    if union == 0 or inter == 0:
        return 1.0, 0, union
    j = inter / union
    return max(0.0, min(1.0, -math.log(2.0 * j / (1.0 + j)) / max(1, klen))), inter, union

if subcmd == "sketch":
    recs = []
    for inp in inputs:
        fa = read_fa(inp)
        if individual:
            recs.extend(fa)
        else:
            recs.append((str(inp), "".join(s for _rid, s in fa)))
    msh = Path((out_prefix or Path(inputs[0]).stem) + ".msh")
    msh.write_text(json.dumps({{"k": k, "records": recs}}), encoding="utf-8")
elif subcmd == "dist":
    def load_any(p):
        t = Path(p).read_text(encoding="utf-8")
        return json.loads(t)["records"] if t.lstrip().startswith("{{") else read_fa(p)
    refs, qrys = load_any(inputs[0]), load_any(inputs[1])
    for rid, rs in refs:
        for qid, qs in qrys:
            d, sh, tot = mdist(rs, qs, k)
            sys.stdout.write(f"{{rid}}\\t{{qid}}\\t{{d:.6f}}\\t0\\t{{sh}}/{{tot}}\\n")
"""


def _macse_stub_script(real_mafft: str) -> str:
    return f"""#!{sys.executable}
import os, subprocess, sys, tempfile
from pathlib import Path

opts = {{}}
argv = sys.argv[1:]
i = 0
while i < len(argv):
    if argv[i].startswith("-") and i + 1 < len(argv) and not argv[i + 1].startswith("-"):
        opts[argv[i]] = argv[i + 1]
        i += 2
    else:
        i += 1

seq_path = Path(opts["-seq"])
out_nt = Path(opts["-out_NT"])
out_aa = Path(opts["-out_AA"])

CODON_TABLE = {{
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}}

def read_fa(p):
    recs, cur, buf = [], None, []
    for ln in Path(p).read_text(encoding="utf-8").splitlines():
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            if cur is not None:
                recs.append((cur, "".join(buf).upper()))
            cur = ln[1:].split()[0]
            buf = []
        else:
            buf.append(ln)
    if cur is not None:
        recs.append((cur, "".join(buf).upper()))
    return recs

def trans(dna):
    return "".join(CODON_TABLE.get(dna[j:j+3], "X") for j in range(0, len(dna) - 2, 3))

recs = read_fa(seq_path)
intact = [(rid, s) for rid, s in recs if len(s) % 3 == 0 and "*" not in trans(s)[:-1]]
frameshifted = [(rid, s) for rid, s in recs if (rid, s) not in intact]

nt_out, aa_out = {{}}, {{}}
if len(intact) >= 2:
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".faa") as tf:
        for rid, s in intact:
            tf.write(f">{{rid}}\\n{{trans(s).rstrip('*')}}\\n")
        tp = tf.name
    try:
        proc = subprocess.run([{real_mafft!r}, "--amino", "--auto", "--quiet", tp], capture_output=True, text=True, check=True)
    finally:
        Path(tp).unlink(missing_ok=True)
    pa = {{}}
    cur = None
    for ln in proc.stdout.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            pa[cur] = []
        elif cur:
            pa[cur].append(ln.strip())
    pa = {{k: "".join(v) for k, v in pa.items()}}
    any_stop = any(trans(ss).endswith("*") for _, ss in intact)
    for rid, s in intact:
        pstr = pa[rid]
        ci, parts = 0, []
        for ch in pstr:
            if ch == "-":
                parts.append("---")
            else:
                parts.append(s[ci*3:(ci+1)*3])
                ci += 1
        if any_stop:
            if trans(s).endswith("*") and (ci + 1) * 3 <= len(s):
                parts.append(s[ci*3:(ci+1)*3])
                pstr += "*"
            else:
                parts.append("---")
                pstr += "-"
        nt_out[rid] = "".join(parts)
        aa_out[rid] = pstr
elif intact:
    rid, s = intact[0]
    nt_out[rid] = s
    aa_out[rid] = trans(s)

ref_nt = next(iter(nt_out.values())) if nt_out else recs[0][1]
ref_ug = ref_nt.replace("-", "")
for rid, s in frameshifted:
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fa") as tf:
        tf.write(f">ref\\n{{ref_ug}}\\n>qry\\n{{s}}\\n")
        tp = tf.name
    try:
        proc = subprocess.run([{real_mafft!r}, "--auto", "--quiet", tp], capture_output=True, text=True, check=True)
    finally:
        Path(tp).unlink(missing_ok=True)
    aln, cur = {{}}, None
    for ln in proc.stdout.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            aln[cur] = []
        elif cur:
            aln[cur].append(ln.strip().upper())
    r_a, q_a = "".join(aln["ref"]), "".join(aln["qry"])
    repaired = []
    for rc, qc in zip(r_a, q_a):
        if rc != "-":
            repaired.append(qc if qc != "-" else "!")
        elif qc != "-":
            repaired.append(qc)
    rep_s = "".join(repaired)
    while len(rep_s) % 3 != 0:
        rep_s += "!"
    nt_out[rid] = rep_s
    aa_out[rid] = "".join("!" if "!" in rep_s[j:j+3] else CODON_TABLE.get(rep_s[j:j+3], "X") for j in range(0, len(rep_s), 3))

max_l = max(len(v) for v in nt_out.values())
while max_l % 3 != 0:
    max_l += 1
for rid in list(nt_out):
    if len(nt_out[rid]) < max_l:
        pad = max_l - len(nt_out[rid])
        nt_out[rid] += "-" * pad
        aa_out[rid] += "-" * (pad // 3)

out_nt.write_text("".join(f">{{rid}}\\n{{nt_out[rid]}}\\n" for rid, _ in recs), encoding="utf-8")
out_aa.write_text("".join(f">{{rid}}\\n{{aa_out[rid]}}\\n" for rid, _ in recs), encoding="utf-8")
"""


def _famsa_stub_script(real_mafft: str) -> str:
    return f"""#!{sys.executable}
import subprocess, sys
from pathlib import Path

pos, i = [], 0
argv = sys.argv[1:]
while i < len(argv):
    a = argv[i]
    if a in ("-t", "-gt", "-dist_export", "-r", "-gd") and i + 1 < len(argv):
        i += 2
    elif a.startswith("-") and a != "-":
        i += 1
    else:
        pos.append(a)
        i += 1

in_p, out_p = pos[0], pos[1]
proc = subprocess.run([{real_mafft!r}, "--amino", "--auto", "--quiet", in_p], capture_output=True, text=True, check=True)
if out_p in ("-", "STDOUT"):
    sys.stdout.write(proc.stdout)
else:
    Path(out_p).write_text(proc.stdout, encoding="utf-8")
"""


# ---------------------------------------------------------------------------
# Consolidated Bug 1: `mash sketch -i` in select_core_record_ids()
# ---------------------------------------------------------------------------


def test_t5_bug1_mash_sketch_requires_individual_flag(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log_path = tmp_path / "mash_calls.jsonl"
    _make_exec(bin_dir / "mash", _realistic_mash_script(log_path))
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    rng = random.Random(5101)
    base_seq = _dna(rng, 240)
    div_seq = _dna(rng, 240)
    records = [
        ViralRecord("r0", seq=base_seq),
        ViralRecord("r1_near", seq=base_seq),
        ViralRecord("r2_div", seq=div_seq),
        ViralRecord("r3_near", seq=base_seq),
    ]

    chosen = select_core_record_ids(records, reference=records[0], core_size=2, k=15, threads=1)
    assert chosen == {"r0", "r2_div"}

    calls = [json.loads(ln) for ln in log_path.read_text(encoding="utf-8").splitlines()]
    sketch_calls = [c for c in calls if c and c[0] == "sketch"]
    assert sketch_calls
    assert "-i" in sketch_calls[0]

    # Negative control: realistic mash sketch WITHOUT -i produces a file-level sketch (not per-record IDs)
    import subprocess
    fa_p = tmp_path / "all.fa"
    msh_prefix = tmp_path / "no_i"
    write_fasta(records, fa_p)
    subprocess.run([str(bin_dir / "mash"), "sketch", "-k", "15", "-o", str(msh_prefix), str(fa_p)], check=True)
    msh_data = json.loads((tmp_path / "no_i.msh").read_text(encoding="utf-8"))
    assert [rid for rid, _s in msh_data["records"]] == [str(fa_p)]


# ---------------------------------------------------------------------------
# Consolidated Bug 2: BED-mode ZW len(run)==1 adjacent NZ NON_CODING guard
# ---------------------------------------------------------------------------


def test_t5_bug2_bed_zw_adjacent_nz_noncoding_no_overhang_snap(tmp_path: Path) -> None:
    rng = random.Random(5201)
    mafft = _mafft_bin()

    # Case (a): upstream 5UTR + 2-nt IGR ("GG") + Acc + Core
    utr5 = _dna(rng, 60)
    core_a = _make_orf(rng, 60)
    acc_a = _make_orf(rng, 30)
    recs_a = [
        ViralRecord("ref", seq=utr5 + core_a, features=[FeatureSpan("CDS", 60, 60 + len(core_a), 1, {"gene": ["Core"]})]),
        ViralRecord(
            "rec1",
            seq=utr5 + "GG" + acc_a + core_a,
            features=[
                FeatureSpan("CDS", 62, 62 + len(acc_a), 1, {"gene": ["Acc"]}),
                FeatureSpan("CDS", 62 + len(acc_a), 62 + len(acc_a) + len(core_a), 1, {"gene": ["Core"]}),
            ],
        ),
    ]
    sub_a = tmp_path / "case_a"
    sub_a.mkdir()
    write_fasta(recs_a, sub_a / "raw.fa")
    write_gff3(recs_a, sub_a / "raw.gff")
    res_a = align_genomes(recs_a, reference=recs_a[0], block_mode="union", mafft_bin=mafft)
    outs_a = write_alignment_outputs(
        res_a, recs_a, sub_a / "aln", blocks_bed=sub_a / "b.bed", blocks_tsv=sub_a / "b.tsv", qc_tsv=sub_a / "qc.tsv", manifest=sub_a / "m.json"
    )
    rep_bed_a = validate_alignment(outs_a["fasta"], raw_path=sub_a / "raw.fa", gff_path=sub_a / "raw.gff", blocks_bed_path=outs_a["blocks_bed"], qc_tsv_path=outs_a["qc_tsv"])
    assert rep_bed_a["passed"] is True
    assert rep_bed_a["overall_consistency_pct"] == 100.0

    # Case (b): Core + Acc + 2-nt IGR ("GG") + trailing 3UTR
    utr3 = _dna(rng, 60)
    recs_b = [
        ViralRecord("ref", seq=core_a + utr3, features=[FeatureSpan("CDS", 0, len(core_a), 1, {"gene": ["Core"]})]),
        ViralRecord(
            "rec1",
            seq=core_a + acc_a + "GG" + utr3,
            features=[
                FeatureSpan("CDS", 0, len(core_a), 1, {"gene": ["Core"]}),
                FeatureSpan("CDS", len(core_a), len(core_a) + len(acc_a), 1, {"gene": ["Acc"]}),
            ],
        ),
    ]
    sub_b = tmp_path / "case_b"
    sub_b.mkdir()
    write_fasta(recs_b, sub_b / "raw.fa")
    write_gff3(recs_b, sub_b / "raw.gff")
    res_b = align_genomes(recs_b, reference=recs_b[0], block_mode="union", mafft_bin=mafft)
    outs_b = write_alignment_outputs(
        res_b, recs_b, sub_b / "aln", blocks_bed=sub_b / "b.bed", blocks_tsv=sub_b / "b.tsv", qc_tsv=sub_b / "qc.tsv", manifest=sub_b / "m.json"
    )
    rep_bed_b = validate_alignment(outs_b["fasta"], raw_path=sub_b / "raw.fa", gff_path=sub_b / "raw.gff", blocks_bed_path=outs_b["blocks_bed"], qc_tsv_path=outs_b["qc_tsv"])
    assert rep_bed_b["passed"] is True
    assert rep_bed_b["overall_consistency_pct"] == 100.0

    # Case (c): UTR-embedded 0-width minus-strand accessory ORF (partitioner hi_ins = R_ref - 1) + scale_mode
    g_plus = _make_orf(rng, 50)
    g_minus_rc = reverse_complement(_make_orf(rng, 50))
    utr3_c = _dna(rng, 30)
    igr_c = _dna(rng, 30)
    acc_minus_rc = reverse_complement(_make_orf(rng, 40))
    ref_c = ViralRecord(
        "ref",
        seq=g_plus + g_minus_rc + utr3_c,
        features=[
            FeatureSpan("CDS", 0, 150, 1, {"gene": ["GenePlus"]}),
            FeatureSpan("CDS", 150, 300, -1, {"gene": ["GeneMinus"]}),
        ],
    )
    rec1_c = ViralRecord(
        "rec1",
        seq=g_plus + g_minus_rc + igr_c + acc_minus_rc + utr3_c,
        features=[
            FeatureSpan("CDS", 0, 150, 1, {"gene": ["GenePlus"]}),
            FeatureSpan("CDS", 150, 300, -1, {"gene": ["GeneMinus"]}),
            FeatureSpan("CDS", 330, 450, -1, {"gene": ["AccMinus"]}),
        ],
    )
    rec2_c = ViralRecord(
        "rec2",
        seq=_mutate_synonymous(rng, g_plus) + g_minus_rc + igr_c + acc_minus_rc + utr3_c,
        features=[
            FeatureSpan("CDS", 0, 150, 1, {"gene": ["GenePlus"]}),
            FeatureSpan("CDS", 150, 300, -1, {"gene": ["GeneMinus"]}),
            FeatureSpan("CDS", 330, 450, -1, {"gene": ["AccMinus"]}),
        ],
    )
    sub_c = tmp_path / "case_c"
    sub_c.mkdir()
    write_fasta([ref_c, rec1_c, rec2_c], sub_c / "raw.fa")
    write_gff3([ref_c, rec1_c, rec2_c], sub_c / "raw.gff")
    res_c = align_genomes(
        [ref_c, rec1_c, rec2_c], reference=ref_c, block_mode="union", scale_mode=True, core_size=2, mafft_bin=mafft
    )
    outs_c = write_alignment_outputs(
        res_c, [ref_c, rec1_c, rec2_c], sub_c / "aln", blocks_bed=sub_c / "b.bed", blocks_tsv=sub_c / "b.tsv", qc_tsv=sub_c / "qc.tsv", manifest=sub_c / "m.json"
    )
    for kw in (
        {"manifest_path": outs_c["manifest"], "qc_tsv_path": outs_c["qc_tsv"]},
        {"blocks_tsv_path": outs_c["blocks_tsv"], "qc_tsv_path": outs_c["qc_tsv"]},
        {"blocks_bed_path": outs_c["blocks_bed"], "qc_tsv_path": outs_c["qc_tsv"]},
    ):
        rep_c = validate_alignment(outs_c["fasta"], raw_path=sub_c / "raw.fa", gff_path=sub_c / "raw.gff", **kw)
        assert rep_c["passed"] is True
        assert rep_c["overall_consistency_pct"] == 100.0


# ---------------------------------------------------------------------------
# Consolidated Bug 3: Fallback `union_extra` non-gap ref, c4_gap_cols, QC & intact selection
# ---------------------------------------------------------------------------


def test_t5_bug3_fallback_union_extra_non_gap_ref_c4_and_qc(tmp_path: Path) -> None:
    rng = random.Random(5301)

    # (a) Probe 1B-true2: ref/ref2 carry unannotated homologous 3UTR (non-gap ref bases at 240..330).
    # Negative control: rec2's Acc is frame-corrupted (1-nt deletion) -> fallback MUST fail!
    c1 = _make_orf(rng, 40)
    c2 = _make_orf(rng, 40)
    acc = _make_orf(rng, 30)
    acc_fs = acc[:30] + "-" + acc[31:]
    raw_1b = [
        ViralRecord("ref", seq=c1 + c2 + acc, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]})]),
        ViralRecord("ref2", seq=c1 + c2 + acc, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]})]),
        ViralRecord("rec1", seq=c1 + c2 + acc, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]}), FeatureSpan("CDS", 240, 330, 1, {"gene": ["Acc"]})]),
        ViralRecord("rec2", seq=c1 + c2 + acc_fs.replace("-", ""), features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]}), FeatureSpan("CDS", 240, 329, 1, {"gene": ["Acc"]})]),
    ]
    aln_1b_bad = [
        ViralRecord("ref", seq=c1 + c2 + acc),
        ViralRecord("ref2", seq=c1 + c2 + acc),
        ViralRecord("rec1", seq=c1 + c2 + acc),
        ViralRecord("rec2", seq=c1 + c2 + acc_fs),
    ]
    sub_1b = tmp_path / "probe_1b"
    sub_1b.mkdir()
    raw_1b_fa, raw_1b_gff, aln_1b_fa = sub_1b / "raw.fa", sub_1b / "raw.gff", sub_1b / "aln.fa"
    write_fasta(raw_1b, raw_1b_fa)
    write_gff3(raw_1b, raw_1b_gff)
    write_fasta(aln_1b_bad, aln_1b_fa)
    rep_1b_neg = validate_alignment(aln_1b_fa, raw_path=raw_1b_fa, gff_path=raw_1b_gff, block_mode="union")
    assert rep_1b_neg["passed"] is False
    assert any("Acc" in b["block_name"] and not b["passed"] for b in rep_1b_neg["per_block"])

    # Positive control: rec2 intact -> fallback MUST pass 100%
    raw_1b[3] = ViralRecord("rec2", seq=c1 + c2 + acc, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]}), FeatureSpan("CDS", 240, 330, 1, {"gene": ["Acc"]})])
    write_fasta(raw_1b, raw_1b_fa)
    write_gff3(raw_1b, raw_1b_gff)
    write_fasta(raw_1b, aln_1b_fa)
    rep_1b_pos = validate_alignment(aln_1b_fa, raw_path=raw_1b_fa, gff_path=raw_1b_gff, block_mode="union")
    assert rep_1b_pos["passed"] is True
    assert rep_1b_pos["overall_consistency_pct"] == 100.0
    assert any("Acc" in b["block_name"] for b in rep_1b_pos["per_block"])

    # (b) Probe 1A: 0-width 5'-partial Acc (phase=2, is_partial_start=True) + Case-4 insertion between 2 partial bases
    # ref & ref2 have 3 Core CDSs (len=1470) while rec1 has 2 CDSs (Acc + Core1, len=1412), so ref is selected as ref_cand -> Acc goes through union_extra
    core_1a_a = _make_orf(rng, 450)
    core_1a_b = _make_orf(rng, 20)
    core_1a_c = _make_orf(rng, 20)
    acc_part = "GG" + _make_orf(rng, 20, include_stop=True)  # 2 + 60 = 62 nt, phase=2 -> 60 coding nt
    sub_1a = tmp_path / "probe_1a"
    sub_1a.mkdir()
    raw_1a = [
        ViralRecord(
            "ref",
            seq=core_1a_a + core_1a_b + core_1a_c,
            features=[
                FeatureSpan("CDS", 0, 1350, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 1350, 1410, 1, {"gene": ["Core2"]}),
                FeatureSpan("CDS", 1410, 1470, 1, {"gene": ["Core3"]}),
            ],
        ),
        ViralRecord(
            "ref2",
            seq=core_1a_a + core_1a_b + core_1a_c,
            features=[
                FeatureSpan("CDS", 0, 1350, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 1350, 1410, 1, {"gene": ["Core2"]}),
                FeatureSpan("CDS", 1410, 1470, 1, {"gene": ["Core3"]}),
            ],
        ),
        ViralRecord(
            "rec1",
            seq=acc_part + core_1a_a,
            features=[
                FeatureSpan("CDS", 0, 62, 1, {"gene": ["Acc"]}, phase=2, is_partial_start=True),
                FeatureSpan("CDS", 62, 1412, 1, {"gene": ["Core1"]}),
            ],
        ),
        ViralRecord("rec2", seq="T" + core_1a_a, features=[FeatureSpan("CDS", 1, 1351, 1, {"gene": ["Core1"]})]),
    ]
    aln_1a = [
        ViralRecord("ref", seq="-" * 63 + core_1a_a + core_1a_b + core_1a_c),
        ViralRecord("ref2", seq="-" * 63 + core_1a_a + core_1a_b + core_1a_c),
        ViralRecord("rec1", seq="G-G" + acc_part[2:] + core_1a_a + "-" * 120),
        ViralRecord("rec2", seq="-T-" + "-" * 60 + core_1a_a + "-" * 120),
    ]
    write_fasta(raw_1a, sub_1a / "raw.fa")
    write_gff3(raw_1a, sub_1a / "raw.gff")
    write_fasta(aln_1a, sub_1a / "aln.fa")
    (sub_1a / "qc.tsv").write_text(
        "record_id\tblock_name\tref_start\tref_end\tclassification\n"
        "ref\tCDS_Acc_0_0\t0\t0\tABSENT\n"
        "ref2\tCDS_Acc_0_0\t0\t0\tABSENT\n"
        "rec2\tCDS_Acc_0_0\t0\t0\tABSENT\n",
        encoding="utf-8",
    )
    rep_1a = validate_alignment(
        sub_1a / "aln.fa", raw_path=sub_1a / "raw.fa", gff_path=sub_1a / "raw.gff", qc_tsv_path=sub_1a / "qc.tsv", block_mode="union"
    )
    assert rep_1a["passed"] is True
    assert rep_1a["overall_consistency_pct"] == 100.0

    # (c) Probe L1: 0-width 3'-partial Acc (11 nt, is_partial_end=True) + Case-4 insertion inside 2-nt partial end
    sub_l1 = tmp_path / "probe_l1"
    sub_l1.mkdir()
    raw_l1 = [
        ViralRecord(
            "ref",
            seq=core_1a_a + core_1a_b + core_1a_c,
            features=[
                FeatureSpan("CDS", 0, 1350, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 1350, 1410, 1, {"gene": ["Core2"]}),
                FeatureSpan("CDS", 1410, 1470, 1, {"gene": ["Core3"]}),
            ],
        ),
        ViralRecord(
            "ref2",
            seq=core_1a_a + core_1a_b + core_1a_c,
            features=[
                FeatureSpan("CDS", 0, 1350, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 1350, 1410, 1, {"gene": ["Core2"]}),
                FeatureSpan("CDS", 1410, 1470, 1, {"gene": ["Core3"]}),
            ],
        ),
        ViralRecord(
            "q1",
            seq=core_1a_a + "ATGGCTGCTAT",
            features=[
                FeatureSpan("CDS", 0, 1350, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 1350, 1361, 1, {"gene": ["Acc"]}, is_partial_end=True),
            ],
        ),
        ViralRecord("q2", seq=core_1a_a + "T", features=[FeatureSpan("CDS", 0, 1350, 1, {"gene": ["Core1"]})]),
    ]
    aln_l1 = [
        ViralRecord("ref", seq=core_1a_a + "-" * 12 + core_1a_b + core_1a_c),
        ViralRecord("ref2", seq=core_1a_a + "-" * 12 + core_1a_b + core_1a_c),
        ViralRecord("q1", seq=core_1a_a + "ATGGCTGCTA-T" + "-" * 120),
        ViralRecord("q2", seq=core_1a_a + "----------T-" + "-" * 120),
    ]
    write_fasta(raw_l1, sub_l1 / "raw.fa")
    write_gff3(raw_l1, sub_l1 / "raw.gff")
    write_fasta(aln_l1, sub_l1 / "aln.fa")
    (sub_l1 / "qc.tsv").write_text(
        "record_id\tblock_name\tref_start\tref_end\tclassification\n"
        "ref\tCDS_Acc_1350_1350\t1350\t1350\tABSENT\n"
        "ref2\tCDS_Acc_1350_1350\t1350\t1350\tABSENT\n"
        "q2\tCDS_Acc_1350_1350\t1350\t1350\tDEGRADED\n",
        encoding="utf-8",
    )
    rep_l1 = validate_alignment(
        sub_l1 / "aln.fa", raw_path=sub_l1 / "raw.fa", gff_path=sub_l1 / "raw.gff", qc_tsv_path=sub_l1 / "qc.tsv", block_mode="union"
    )
    assert rep_l1["passed"] is True
    assert rep_l1["overall_consistency_pct"] == 100.0

    # (d) Probe 9B: rec_fs (FRAMESHIFT_REPAIRED in qc.tsv under CDS_Acc_1200_1200) precedes rec_ok (INTACT)
    sub_9b = tmp_path / "probe_9b"
    sub_9b.mkdir()
    c_left = _make_orf(rng, 400)  # 1200 nt
    c_right = _make_orf(rng, 30)  # 90 nt
    c_tail = _make_orf(rng, 30)   # 90 nt
    acc_90 = _make_orf(rng, 30)
    acc_fs_90 = acc_90[:30] + "-" + acc_90[31:60] + "--" + acc_90[62:]  # 87 raw nt (len%3==0!), frame-shifted
    raw_9b = [
        ViralRecord(
            "ref",
            seq=c_left + c_right + c_tail,
            features=[
                FeatureSpan("CDS", 0, 1200, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 1200, 1290, 1, {"gene": ["Core2"]}),
                FeatureSpan("CDS", 1290, 1380, 1, {"gene": ["Core3"]}),
            ],
        ),
        ViralRecord(
            "ref2",
            seq=c_left + c_right + c_tail,
            features=[
                FeatureSpan("CDS", 0, 1200, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 1200, 1290, 1, {"gene": ["Core2"]}),
                FeatureSpan("CDS", 1290, 1380, 1, {"gene": ["Core3"]}),
            ],
        ),
        ViralRecord(
            "rec_fs",
            seq=c_left + acc_fs_90.replace("-", "") + c_right,
            features=[
                FeatureSpan("CDS", 0, 1200, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 1200, 1287, 1, {"gene": ["Acc"]}),
            ],
        ),
        ViralRecord(
            "rec_ok",
            seq=c_left + acc_90 + c_right,
            features=[
                FeatureSpan("CDS", 0, 1200, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 1200, 1290, 1, {"gene": ["Acc"]}),
            ],
        ),
    ]
    aln_9b = [
        ViralRecord("ref", seq=c_left + "-" * 90 + c_right + c_tail),
        ViralRecord("ref2", seq=c_left + "-" * 90 + c_right + c_tail),
        ViralRecord("rec_fs", seq=c_left + acc_fs_90 + c_right + "-" * 90),
        ViralRecord("rec_ok", seq=c_left + acc_90 + c_right + "-" * 90),
    ]
    write_fasta(raw_9b, sub_9b / "raw.fa")
    write_gff3(raw_9b, sub_9b / "raw.gff")
    write_fasta(aln_9b, sub_9b / "aln.fa")
    (sub_9b / "qc.tsv").write_text(
        "record_id\tblock_name\tgene_name\tref_start\tref_end\tclassification\n"
        "ref\tCDS_Acc_1200_1200\tAcc\t1200\t1200\tABSENT\n"
        "ref2\tCDS_Acc_1200_1200\tAcc\t1200\t1200\tABSENT\n"
        "rec_fs\tCDS_Acc_1200_1200\tAcc\t1200\t1200\tFRAMESHIFT_REPAIRED\n"
        "rec_ok\tCDS_Acc_1200_1200\tAcc\t1200\t1200\tINTACT\n",
        encoding="utf-8",
    )
    rep_9b = validate_alignment(
        sub_9b / "aln.fa", raw_path=sub_9b / "raw.fa", gff_path=sub_9b / "raw.gff", qc_tsv_path=sub_9b / "qc.tsv", block_mode="union"
    )
    assert rep_9b["passed"] is True
    assert rep_9b["overall_consistency_pct"] == 100.0
    acc_blk = next(b for b in rep_9b["per_block"] if "Acc" in b["block_name"])
    assert acc_blk["excluded_records"].get("rec_fs") == "FRAMESHIFT_REPAIRED"


# ---------------------------------------------------------------------------
# Consolidated Bug 4: BED ZW+NZ minus-strand boundary_delta_5p vs boundary_delta_3p
# ---------------------------------------------------------------------------


def test_t5_bug4_bed_zw_abutting_minus_strand_nz_boundary_deltas(tmp_path: Path) -> None:
    rng = random.Random(5401)
    core1 = _make_orf(rng, 33) + "A"  # 100 nt filler-free Core1? Use 33 codons = 99 nt + 1 nt spacer or 33+1=100? Make Core1 33 codons (99nt), Acc 33 codons (99nt)
    core1 = _make_orf(rng, 33)  # 99 nt
    acc = _make_orf(rng, 33)  # 99 nt
    # CoreMinus: 38 codons = 114 nt on -1 strand (in ref starts at 99..213)
    # In q1, CoreMinus starts 9 nt earlier (covering the last 9 nt of Acc? Wait: 9 nt overlap where Acc's last 9 nt = CoreMinus's left 9 nt in same/different frame)
    cm_bio = _make_orf(rng, 41)  # 123 nt (41 codons); last 9 nt of cm_rc overlap Acc's 3' end (say 9 nt)
    cm_rc = reverse_complement(cm_bio)
    # Construct rec1 where Acc is 99 nt (99..198) and CoreMinus (123 nt) starts at 189..312 (9 nt overlap with Acc!)
    # Ref has Core1 (0..99) + CoreMinus_ref (99..213, 114 nt = cm_rc[9:]).
    # At cols 189..198, Acc (end at 198) and CoreMinus (start at 189) overlap by 9 nt.
    # For Probe 2B: Acc owns 99..198 (is_sandwiched False, nz_split_gap False), CoreMinus in rec1 has boundary_delta_3p=9 > 0 -> must extend Acc to 198 and keep CoreMinus 198..312!
    acc_99 = acc[:90] + cm_rc[:9]  # valid 99 nt if no internal stops; replace if stop inside last 3 codons
    while "*" in translate_dna(acc_99)[:-1]:
        cm_bio = _make_orf(rng, 41)
        cm_rc = reverse_complement(cm_bio)
        acc_99 = acc[:90] + cm_rc[:9]
    cm_ref_rc = cm_rc[9:]  # 114 nt (38 codons)
    assert len(cm_ref_rc) == 114

    # Case (a): boundary_delta_3p=9, boundary_delta_5p=0 on -1 strand CoreMinus -> left-edge delta triggers ZW extension (Acc 99..198, CoreMinus 198..312)
    sub_a = tmp_path / "delta_3p"
    sub_a.mkdir()
    raw_a = [
        ViralRecord("ref", seq=core1 + cm_ref_rc, features=[FeatureSpan("CDS", 0, 99, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 99, 213, -1, {"gene": ["CoreMinus"]})]),
        ViralRecord(
            "rec1",
            seq=core1 + acc_99 + cm_ref_rc,
            features=[
                FeatureSpan("CDS", 0, 99, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 99, 198, 1, {"gene": ["Acc"]}),
                FeatureSpan("CDS", 189, 312, -1, {"gene": ["CoreMinus"]}),
            ],
        ),
    ]
    aln_a = [
        ViralRecord("ref", seq=core1 + "-" * 99 + cm_ref_rc),
        ViralRecord("rec1", seq=core1 + acc_99 + cm_ref_rc),
    ]
    write_fasta(raw_a, sub_a / "raw.fa")
    write_gff3(raw_a, sub_a / "raw.gff")
    write_fasta(aln_a, sub_a / "aln.fa")
    (sub_a / "b.bed").write_text(
        "ref\t0\t99\tCDS_Core1_0_99\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t99\t99\tCDS_Acc_99_99\t1000\t+\tCDS\tAcc\t.\n"
        "ref\t99\t213\tCDS_CoreMinus_99_213\t1000\t-\tCDS\tCoreMinus\t.\n",
        encoding="utf-8",
    )
    (sub_a / "qc.tsv").write_text(
        "record_id\tblock_name\tboundary_delta_5p\tboundary_delta_3p\tclassification\n"
        "ref\tCDS_Acc_99_99\t0\t0\tABSENT\n"
        "rec1\tCDS_Acc_99_99\t0\t0\tINTACT\n"
        "ref\tCDS_CoreMinus_99_213\t0\t0\tINTACT\n"
        "rec1\tCDS_CoreMinus_99_213\t0\t9\tINTACT\n",
        encoding="utf-8",
    )
    rep_a = validate_alignment(
        sub_a / "aln.fa", raw_path=sub_a / "raw.fa", gff_path=sub_a / "raw.gff", blocks_bed_path=sub_a / "b.bed", qc_tsv_path=sub_a / "qc.tsv"
    )
    assert rep_a["passed"] is True
    assert rep_a["overall_consistency_pct"] == 100.0
    blk_acc_a = next(b for b in rep_a["per_block"] if "Acc" in b["block_name"])
    assert (blk_acc_a["aln_start"], blk_acc_a["aln_end"]) == (99, 198)

    # Case (b): boundary_delta_5p=3, boundary_delta_3p=0 on -1 strand CoreMinus -> right-edge delta must NOT trigger left-edge ZW extension
    # Here CoreMinus owns cols 195..312 (rec1 has CoreMinus starting at 195..312, i.e., 3 nt left of ref 198, while Acc is 99..195, and CoreMinus in rec1 has right-edge delta 5p=3).
    # Wait: make Acc 99..195 (96 nt = 32 codons) and CoreMinus in ref 198..312 (114 nt), rec1 CoreMinus 195..312 (117 nt = 39 codons, i.e., 3 nt earlier on left, wait: delta_3p=0 if CoreMinus owns 195, and CoreMinus has 3 nt extra on right? Give rec1 CoreMinus with boundary_delta_5p=3, boundary_delta_3p=0).
    sub_b = tmp_path / "delta_5p_only"
    sub_b.mkdir()
    acc_96 = _make_orf(rng, 32)
    cm_117_bio = _make_orf(rng, 39)
    cm_117_rc = reverse_complement(cm_117_bio)
    raw_b = [
        ViralRecord("ref", seq=core1 + cm_117_rc[3:], features=[FeatureSpan("CDS", 0, 99, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 99, 213, -1, {"gene": ["CoreMinus"]})]),
        ViralRecord(
            "rec1",
            seq=core1 + acc_96 + cm_117_rc,
            features=[
                FeatureSpan("CDS", 0, 99, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 99, 195, 1, {"gene": ["Acc"]}),
                FeatureSpan("CDS", 195, 312, -1, {"gene": ["CoreMinus"]}),
            ],
        ),
    ]
    aln_b = [
        ViralRecord("ref", seq=core1 + "-" * 99 + cm_117_rc[3:]),
        ViralRecord("rec1", seq=core1 + acc_96 + cm_117_rc),
    ]
    write_fasta(raw_b, sub_b / "raw.fa")
    write_gff3(raw_b, sub_b / "raw.gff")
    write_fasta(aln_b, sub_b / "aln.fa")
    (sub_b / "b.bed").write_text(
        "ref\t0\t99\tCDS_Core1_0_99\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t99\t99\tCDS_Acc_99_99\t1000\t+\tCDS\tAcc\t.\n"
        "ref\t99\t213\tCDS_CoreMinus_99_213\t1000\t-\tCDS\tCoreMinus\t.\n",
        encoding="utf-8",
    )
    (sub_b / "qc.tsv").write_text(
        "record_id\tblock_name\tboundary_delta_5p\tboundary_delta_3p\tclassification\n"
        "ref\tCDS_Acc_99_99\t0\t0\tABSENT\n"
        "rec1\tCDS_Acc_99_99\t0\t0\tINTACT\n"
        "ref\tCDS_CoreMinus_99_213\t0\t0\tINTACT\n"
        "rec1\tCDS_CoreMinus_99_213\t3\t0\tINTACT\n",
        encoding="utf-8",
    )
    rep_b = validate_alignment(
        sub_b / "aln.fa", raw_path=sub_b / "raw.fa", gff_path=sub_b / "raw.gff", blocks_bed_path=sub_b / "b.bed", qc_tsv_path=sub_b / "qc.tsv"
    )
    assert rep_b["passed"] is True
    assert rep_b["overall_consistency_pct"] == 100.0
    blk_cm_b = next(b for b in rep_b["per_block"] if "CoreMinus" in b["block_name"])
    assert (blk_cm_b["aln_start"], blk_cm_b["aln_end"]) == (195, 312)

    # Case (c): +1 strand symmetry — boundary_delta_5p=9 triggers left-edge extension while boundary_delta_3p=3 alone does NOT
    sub_c = tmp_path / "delta_plus_strand"
    sub_c.mkdir()
    cp_117 = _make_orf(rng, 39)
    raw_c = [
        ViralRecord("ref", seq=core1 + cp_117[3:], features=[FeatureSpan("CDS", 0, 99, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 99, 213, 1, {"gene": ["CorePlus"]})]),
        ViralRecord(
            "rec1",
            seq=core1 + acc_96 + cp_117,
            features=[
                FeatureSpan("CDS", 0, 99, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 99, 195, 1, {"gene": ["Acc"]}),
                FeatureSpan("CDS", 195, 312, 1, {"gene": ["CorePlus"]}),
            ],
        ),
    ]
    aln_c = [
        ViralRecord("ref", seq=core1 + "-" * 99 + cp_117[3:]),
        ViralRecord("rec1", seq=core1 + acc_96 + cp_117),
    ]
    write_fasta(raw_c, sub_c / "raw.fa")
    write_gff3(raw_c, sub_c / "raw.gff")
    write_fasta(aln_c, sub_c / "aln.fa")
    (sub_c / "b.bed").write_text(
        "ref\t0\t99\tCDS_Core1_0_99\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t99\t99\tCDS_Acc_99_99\t1000\t+\tCDS\tAcc\t.\n"
        "ref\t99\t213\tCDS_CorePlus_99_213\t1000\t+\tCDS\tCorePlus\t.\n",
        encoding="utf-8",
    )
    (sub_c / "qc.tsv").write_text(
        "record_id\tblock_name\tboundary_delta_5p\tboundary_delta_3p\tclassification\n"
        "ref\tCDS_Acc_99_99\t0\t0\tABSENT\n"
        "rec1\tCDS_Acc_99_99\t0\t0\tINTACT\n"
        "ref\tCDS_CorePlus_99_213\t0\t0\tINTACT\n"
        "rec1\tCDS_CorePlus_99_213\t0\t3\tINTACT\n",
        encoding="utf-8",
    )
    rep_c = validate_alignment(
        sub_c / "aln.fa", raw_path=sub_c / "raw.fa", gff_path=sub_c / "raw.gff", blocks_bed_path=sub_c / "b.bed", qc_tsv_path=sub_c / "qc.tsv"
    )
    assert rep_c["passed"] is True
    assert rep_c["overall_consistency_pct"] == 100.0
    blk_cp_c = next(b for b in rep_c["per_block"] if "CorePlus" in b["block_name"])
    assert (blk_cp_c["aln_start"], blk_cp_c["aln_end"]) == (195, 312)


# ---------------------------------------------------------------------------
# Consolidated Bug 5: BED ZW len(run)==1 QC-exclusion & intactness filtering
# ---------------------------------------------------------------------------


def test_t5_bug5_bed_zw_single_run_excludes_degraded_and_non_intact(tmp_path: Path) -> None:
    rng = random.Random(5501)
    core1 = _make_orf(rng, 40)
    core2 = _make_orf(rng, 40)
    acc_90 = _make_orf(rng, 30)  # cols 122..212 (rec1 INTACT)
    acc_89 = acc_90[:89]  # cols 120..209 (rec2 DEGRADED)

    # Positive control: rec1 is INTACT (122..212, 90 cols), rec2 is DEGRADED (120..209, 89 cols)
    sub_pos = tmp_path / "pos"
    sub_pos.mkdir()
    raw_pos = [
        ViralRecord("ref", seq=core1 + core2, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]})]),
        ViralRecord("rec2", seq=core1 + acc_89 + core2, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 120, 209, 1, {"gene": ["Acc"]}), FeatureSpan("CDS", 209, 329, 1, {"gene": ["Core2"]})]),
        ViralRecord("rec1", seq=core1 + "AA" + acc_90 + core2, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 122, 212, 1, {"gene": ["Acc"]}), FeatureSpan("CDS", 212, 332, 1, {"gene": ["Core2"]})]),
    ]
    aln_pos = [
        ViralRecord("ref", seq=core1 + "-" * 92 + core2),
        ViralRecord("rec2", seq=core1 + acc_89 + "---" + core2),
        ViralRecord("rec1", seq=core1 + "AA" + acc_90 + core2),
    ]
    write_fasta(raw_pos, sub_pos / "raw.fa")
    write_gff3(raw_pos, sub_pos / "raw.gff")
    write_fasta(aln_pos, sub_pos / "aln.fa")
    (sub_pos / "b.bed").write_text(
        "ref\t0\t120\tCDS_Core1_0_120\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t120\t120\tCDS_Acc_120_120\t1000\t+\tCDS\tAcc\t.\n"
        "ref\t120\t240\tCDS_Core2_120_240\t1000\t+\tCDS\tCore2\t.\n",
        encoding="utf-8",
    )
    (sub_pos / "qc.tsv").write_text(
        "record_id\tblock_name\tref_start\tref_end\tclassification\n"
        "ref\tCDS_Acc_120_120\t120\t120\tABSENT\n"
        "rec2\tCDS_Acc_120_120\t120\t120\tDEGRADED\n"
        "rec1\tCDS_Acc_120_120\t120\t120\tINTACT\n",
        encoding="utf-8",
    )
    rep_pos = validate_alignment(
        sub_pos / "aln.fa", raw_path=sub_pos / "raw.fa", gff_path=sub_pos / "raw.gff", blocks_bed_path=sub_pos / "b.bed", qc_tsv_path=sub_pos / "qc.tsv"
    )
    assert rep_pos["passed"] is True
    assert rep_pos["overall_consistency_pct"] == 100.0
    blk_acc = next(b for b in rep_pos["per_block"] if "Acc" in b["block_name"])
    assert (blk_acc["aln_start"], blk_acc["aln_end"]) == (122, 212)
    assert blk_acc["audited_cols"] == 90

    # Negative control: frame error in rec1 within trailing cols 209..212 (1-nt insertion at 210) MUST be caught!
    sub_neg = tmp_path / "neg"
    sub_neg.mkdir()
    acc_91_fs = acc_90[:88] + "C" + acc_90[88:]
    raw_neg = [
        raw_pos[0],
        raw_pos[1],
        ViralRecord("rec1", seq=core1 + "AA" + acc_91_fs + core2, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}), FeatureSpan("CDS", 122, 213, 1, {"gene": ["Acc"]}), FeatureSpan("CDS", 213, 333, 1, {"gene": ["Core2"]})]),
    ]
    aln_neg = [
        ViralRecord("ref", seq=core1 + "-" * 93 + core2),
        ViralRecord("rec2", seq=core1 + acc_89 + "----" + core2),
        ViralRecord("rec1", seq=core1 + "AA" + acc_91_fs + core2),
    ]
    write_fasta(raw_neg, sub_neg / "raw.fa")
    write_gff3(raw_neg, sub_neg / "raw.gff")
    write_fasta(aln_neg, sub_neg / "aln.fa")
    (sub_neg / "b.bed").write_text((sub_pos / "b.bed").read_text(encoding="utf-8"), encoding="utf-8")
    (sub_neg / "qc.tsv").write_text((sub_pos / "qc.tsv").read_text(encoding="utf-8"), encoding="utf-8")
    rep_neg = validate_alignment(
        sub_neg / "aln.fa", raw_path=sub_neg / "raw.fa", gff_path=sub_neg / "raw.gff", blocks_bed_path=sub_neg / "b.bed", qc_tsv_path=sub_neg / "qc.tsv"
    )
    assert rep_neg["passed"] is False


# ---------------------------------------------------------------------------
# Consolidated Bug 6: Malformed `--blocks-tsv` returns clean exit 1 (no KeyError)
# ---------------------------------------------------------------------------


def test_t5_bug6_validate_cli_malformed_blocks_tsv_returns_exit_1(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    aln_p = tmp_path / "aln.fa"
    write_fasta([ViralRecord("r1", seq="ATGGCTTAA"), ViralRecord("r2", seq="ATGGCTTAA")], aln_p)

    bad_tsv = tmp_path / "bad_blocks.tsv"
    bad_tsv.write_text("block_name\tblock_type\nB1\tCDS\n", encoding="utf-8")

    rc = validate_cli([str(aln_p), "--blocks-tsv", str(bad_tsv)])
    captured = capsys.readouterr()
    assert rc == 1
    assert "Validation error:" in captured.err
    assert "aln_start" in captured.err

    # Also test truncated row (missing aln_end value -> None)
    trunc_tsv = tmp_path / "trunc_blocks.tsv"
    trunc_tsv.write_text("block_name\tblock_type\taln_start\taln_end\nB1\tCDS\t0\n", encoding="utf-8")
    rc2 = validate_cli([str(aln_p), "--blocks-tsv", str(trunc_tsv)])
    captured2 = capsys.readouterr()
    assert rc2 == 1
    assert "Validation error:" in captured2.err


# ---------------------------------------------------------------------------
# Tier 5 Cross-Feature Matrix
# ---------------------------------------------------------------------------


def test_t5_matrix_union_circular_minus_strand_accessory(tmp_path: Path) -> None:
    rng = random.Random(5601)
    mafft = _mafft_bin()
    g1 = _make_orf(rng, 40)
    g2 = _make_orf(rng, 40)
    igr = _dna(rng, 40)
    acc_minus = reverse_complement(_make_orf(rng, 35))

    ref_seq = g1 + igr + g2
    ref = ViralRecord(
        "ref",
        seq=ref_seq,
        features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["G1"]}),
            FeatureSpan("CDS", 160, 280, 1, {"gene": ["G2"]}),
        ],
    )
    # Query is rotated by 90 bp and carries minus-strand accessory ORF inside IGR
    q_linear = g1 + igr[:20] + acc_minus + igr[20:] + g2
    q_feats = [
        FeatureSpan("CDS", 0, 120, 1, {"gene": ["G1"]}),
        FeatureSpan("CDS", 140, 245, -1, {"gene": ["AccMinus"]}),
        FeatureSpan("CDS", 265, 385, 1, {"gene": ["G2"]}),
    ]
    rot = 90
    L = len(q_linear)
    q_rot_seq = q_linear[rot:] + q_linear[:rot]
    q_rot_feats: List[FeatureSpan] = []
    for f in q_feats:
        ns, ne = (f.start - rot) % L, (f.end - rot) % L
        if ns < ne:
            q_rot_feats.append(FeatureSpan("CDS", ns, ne, f.strand, dict(f.qualifiers)))
        else:
            q_rot_feats.append(
                FeatureSpan("CDS", 0, L, f.strand, dict(f.qualifiers), sub_locations=[(ns, L), (0, ne)])
            )
    q1 = ViralRecord("q_rot", seq=q_rot_seq, features=q_rot_feats)
    q2 = ViralRecord("q_unrot", seq=q_linear, features=q_feats)

    write_fasta([ref, q1, q2], tmp_path / "raw.fa")
    write_gff3([ref, q1, q2], tmp_path / "raw.gff")
    res = align_genomes([ref, q1, q2], reference=ref, circular=True, block_mode="union", mafft_bin=mafft)
    outs = write_alignment_outputs(
        res,
        [ref, q1, q2],
        tmp_path / "circ_u",
        blocks_tsv=tmp_path / "b.tsv",
        blocks_bed=tmp_path / "b.bed",
        qc_tsv=tmp_path / "qc.tsv",
        manifest=tmp_path / "m.json",
    )
    for kw in (
        {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
        {"manifest_path": outs["manifest"], "blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
        {"manifest_path": outs["manifest"], "blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
    ):
        # For blocks_bed without manifest, validate against aligned gbk (since raw_fa is rotated)
        use_raw = tmp_path / "raw.fa" if "manifest_path" in kw else None
        use_gff = tmp_path / "raw.gff" if "manifest_path" in kw else None
        use_aln = outs["fasta"] if "manifest_path" in kw else outs["gbk"]
        rep = validate_alignment(use_aln, raw_path=use_raw, gff_path=use_gff, **kw)
        assert rep["passed"] is True
        assert rep["overall_consistency_pct"] == 100.0
    assert any("AccMinus" in b["block_name"] and b["strand"] == -1 for b in rep["per_block"])


def test_t5_matrix_union_auto_orient_segmented_per_gene_validate_cli(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    rng = random.Random(5602)
    s1_g1, s1_g2 = _make_orf(rng, 35), _make_orf(rng, 35)
    s1_acc = _make_orf(rng, 25)
    s2_g1 = _make_orf(rng, 40)

    in_dir = tmp_path / "in"
    in_dir.mkdir()
    seg_recs = [
        ViralRecord("ref_S", seq=s1_g1 + s1_g2, features=[FeatureSpan("CDS", 0, 105, 1, {"gene": ["NP"]}), FeatureSpan("CDS", 105, 210, 1, {"gene": ["GP"]})]),
        ViralRecord("ref_L", seq=s2_g1, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["RdRp"]})]),
        ViralRecord(
            "qry_S_rc",
            seq=reverse_complement(s1_g1 + s1_acc + s1_g2),
            features=[
                FeatureSpan("CDS", 105, 210, -1, {"gene": ["GP"]}),
                FeatureSpan("CDS", 210, 285, -1, {"gene": ["AccS"]}),
                FeatureSpan("CDS", 285, 390, -1, {"gene": ["NP"]}),
            ],
        ),
        # Wait: make qry_S_rc coords genuine RC of (s1_g1 + s1_acc + s1_g2): total len 105+75+105=285
    ]
    # Recompute exact RC coords for qry_S_rc (total 285)
    seg_recs[2] = ViralRecord(
        "qry_S_rc",
        seq=reverse_complement(s1_g1 + s1_acc + s1_g2),
        features=[
            FeatureSpan("CDS", 0, 105, -1, {"gene": ["GP"]}),
            FeatureSpan("CDS", 105, 180, -1, {"gene": ["AccS"]}),
            FeatureSpan("CDS", 180, 285, -1, {"gene": ["NP"]}),
        ],
    )
    seg_recs.append(
        ViralRecord("qry_L", seq=_mutate_synonymous(rng, s2_g1), features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["RdRp"]})])
    )
    raw_fa, raw_gff = in_dir / "seg.fa", in_dir / "seg.gff"
    write_fasta(seg_recs, raw_fa)
    write_gff3(seg_recs, raw_gff)

    out_prefix = tmp_path / "seg_out"
    pg_dir = tmp_path / "per_gene"
    man_p = tmp_path / "seg.manifest.json"
    rc = cli_main([
        str(raw_fa), "--gff", str(raw_gff), "-o", str(out_prefix),
        "--segmented", "--auto-orient", "--block-mode", "union",
        "--per-gene-dir", str(pg_dir), "--manifest", str(man_p),
    ])
    assert rc == 0
    capsys.readouterr()

    # Validate segmented outputs via CLI `validate --segmented --json`
    man = json.loads(man_p.read_text(encoding="utf-8"))
    for seg_id in man["blocks"]:
        seg_fa = tmp_path / f"seg_out_{seg_id}.fasta"
        assert seg_fa.is_file()
        v_rc = validate_cli([str(seg_fa), "--raw", str(raw_fa), "--gff", str(raw_gff), "--manifest", str(man_p), "--segmented", "--json"])
        out_json = json.loads(capsys.readouterr().out)
        assert v_rc == 0
        assert out_json["passed"] is True
        assert out_json["overall_consistency_pct"] == 100.0
    assert any((pg_dir / seg_id / "AccS.fasta").is_file() for seg_id in man["blocks"])


def test_t5_matrix_union_scale_mode_core_size_1_and_2_with_insertions(tmp_path: Path) -> None:
    rng = random.Random(5603)
    mafft = _mafft_bin()
    g1 = _make_orf(rng, 35)
    g2 = _make_orf(rng, 35)
    acc_short = _make_orf(rng, 20)
    # Non-core sequence has a 9-nt (3-codon) insertion inside Acc
    acc_ins = acc_short[:30] + _make_orf(rng, 4, include_stop=False)[3:] + acc_short[30:]
    recs = [
        ViralRecord("ref", seq=g1 + g2, features=[FeatureSpan("CDS", 0, 105, 1, {"gene": ["G1"]}), FeatureSpan("CDS", 105, 210, 1, {"gene": ["G2"]})]),
        ViralRecord("core2", seq=g1 + acc_short + g2, features=[FeatureSpan("CDS", 0, 105, 1, {"gene": ["G1"]}), FeatureSpan("CDS", 105, 165, 1, {"gene": ["Acc"]}), FeatureSpan("CDS", 165, 270, 1, {"gene": ["G2"]})]),
        ViralRecord("noncore_ins", seq=g1 + acc_ins + g2, features=[FeatureSpan("CDS", 0, 105, 1, {"gene": ["G1"]}), FeatureSpan("CDS", 105, 105 + len(acc_ins), 1, {"gene": ["Acc"]}), FeatureSpan("CDS", 105 + len(acc_ins), 210 + len(acc_ins), 1, {"gene": ["G2"]})]),
    ]
    for cs in (1, 2):
        sub = tmp_path / f"cs_{cs}"
        sub.mkdir()
        write_fasta(recs, sub / "raw.fa")
        write_gff3(recs, sub / "raw.gff")
        res = align_genomes(recs, reference=recs[0], block_mode="union", scale_mode=True, core_size=cs, mafft_bin=mafft)
        _assert_lossless(recs, res.records)
        outs = write_alignment_outputs(res, recs, sub / "aln", blocks_tsv=sub / "b.tsv", qc_tsv=sub / "qc.tsv", manifest=sub / "m.json")
        rep = validate_alignment(outs["fasta"], raw_path=sub / "raw.fa", gff_path=sub / "raw.gff", blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"])
        assert rep["passed"] is True
        assert rep["overall_consistency_pct"] == 100.0


def test_t5_matrix_union_refine_boundaries_and_overlap_primary(tmp_path: Path) -> None:
    rng = random.Random(5604)
    mafft = _mafft_bin()
    safe = ("GCT", "GCC", "CCA", "CCT", "ACA", "ACT", "GGA", "GGC")
    c1 = _make_orf(rng, 30, include_stop=False)
    ov_tail = "".join(rng.choice(safe) for _ in range(12)) + "TAA"
    acc_body = _make_orf(rng, 25)
    # ref lacks Acc; q1 & q2 have Core1 overlapping Acc and q2 is unannotated so refine_boundaries runs on liftover
    ref = ViralRecord("ref", seq=c1 + ov_tail, features=[FeatureSpan("CDS", 0, len(c1 + ov_tail), 1, {"gene": ["Core1"]})])
    q1 = ViralRecord(
        "q1",
        seq=c1 + ov_tail + acc_body,
        features=[
            FeatureSpan("CDS", 0, len(c1 + ov_tail), 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", len(c1) + 1, len(c1 + ov_tail + acc_body), 1, {"gene": ["Acc"]}),
        ],
    )
    q2 = ViralRecord("q2", seq=_mutate_synonymous(rng, c1) + ov_tail + acc_body, features=[])
    write_fasta([ref, q1, q2], tmp_path / "raw.fa")
    write_gff3([ref, q1, q2], tmp_path / "raw.gff")
    res = align_genomes(
        [ref, q1, q2], reference=ref, block_mode="union", overlap_mode="primary", priority_genes=["Core1"], refine_boundaries=True, mafft_bin=mafft
    )
    _assert_lossless([ref, q1, q2], res.records)
    outs = write_alignment_outputs(res, [ref, q1, q2], tmp_path / "ref_ov", blocks_tsv=tmp_path / "b.tsv", qc_tsv=tmp_path / "qc.tsv", manifest=tmp_path / "m.json")
    rep = validate_alignment(outs["fasta"], raw_path=tmp_path / "raw.fa", gff_path=tmp_path / "raw.gff", blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"], overlap_mode="primary", priority_genes="Core1")
    assert rep["passed"] is True
    assert rep["overall_consistency_pct"] == 100.0


def test_t5_matrix_union_unannotated_ref_and_spliced_acc(tmp_path: Path) -> None:
    rng = random.Random(5605)
    mafft = _mafft_bin()
    g1 = _make_orf(rng, 30)
    intron = _dna(rng, 45)
    # Spliced accessory ORF: exon1 = 16 nt (ATG + 4 codons + 1 nt), exon2 = 44 nt (2 nt + 13 codons + TAA) -> total 60 nt
    exon1 = _make_orf(rng, 5, include_stop=False) + "G"
    exon2 = "CT" + "".join(rng.choice(["GCT", "GCC", "GGA", "CCA"]) for _ in range(13)) + "TAA"
    g2 = _make_orf(rng, 30)

    # Unannotated reference (also tests auto-selection/unannotated ref) + carrier with spliced Acc
    ref_unann = ViralRecord("ref_unann", seq=g1 + g2, features=[])
    c1 = ViralRecord(
        "c1",
        seq=g1 + exon1 + intron + exon2 + g2,
        features=[
            FeatureSpan("CDS", 0, 90, 1, {"gene": ["G1"]}),
            FeatureSpan("CDS", 90, 90 + len(exon1) + len(intron) + len(exon2), 1, {"gene": ["SpliceAcc"]}, sub_locations=[(90, 90 + len(exon1)), (90 + len(exon1) + len(intron), 90 + len(exon1) + len(intron) + len(exon2))]),
            FeatureSpan("CDS", 90 + len(exon1) + len(intron) + len(exon2), 180 + len(exon1) + len(intron) + len(exon2), 1, {"gene": ["G2"]}),
        ],
    )
    c2 = ViralRecord(
        "c2",
        seq=_mutate_synonymous(rng, g1) + exon1 + intron + exon2 + _mutate_synonymous(rng, g2),
        features=c1.features,
    )
    write_fasta([ref_unann, c1, c2], tmp_path / "raw.fa")
    write_gff3([ref_unann, c1, c2], tmp_path / "raw.gff")
    res = align_genomes([ref_unann, c1, c2], reference=ref_unann, block_mode="union", mafft_bin=mafft)
    _assert_lossless([ref_unann, c1, c2], res.records)
    outs = write_alignment_outputs(res, [ref_unann, c1, c2], tmp_path / "spl", blocks_tsv=tmp_path / "b.tsv", blocks_bed=tmp_path / "b.bed", qc_tsv=tmp_path / "qc.tsv", manifest=tmp_path / "m.json")
    for kw in (
        {"manifest_path": outs["manifest"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_tsv_path": outs["blocks_tsv"], "qc_tsv_path": outs["qc_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"], "qc_tsv_path": outs["qc_tsv"]},
    ):
        rep = validate_alignment(outs["fasta"], raw_path=tmp_path / "raw.fa", gff_path=tmp_path / "raw.gff", **kw)
        assert rep["passed"] is True
        assert rep["overall_consistency_pct"] == 100.0


def test_t5_matrix_union_skip_failed_liftover_algorithms_and_accuracy(tmp_path: Path) -> None:
    rng = random.Random(5606)
    mafft = _mafft_bin()
    g1 = _make_orf(rng, 30)
    acc = _make_orf(rng, 25)
    g2 = _make_orf(rng, 30)
    recs = [
        ViralRecord("ref", seq=g1 + g2, features=[FeatureSpan("CDS", 0, 90, 1, {"gene": ["G1"]}), FeatureSpan("CDS", 90, 180, 1, {"gene": ["G2"]})]),
        ViralRecord("car1", seq=g1 + acc + g2, features=[FeatureSpan("CDS", 0, 90, 1, {"gene": ["G1"]}), FeatureSpan("CDS", 90, 165, 1, {"gene": ["Acc"]}), FeatureSpan("CDS", 165, 255, 1, {"gene": ["G2"]})]),
        ViralRecord("car2", seq=_mutate_synonymous(rng, g1) + acc + _mutate_synonymous(rng, g2), features=[FeatureSpan("CDS", 0, 90, 1, {"gene": ["G1"]}), FeatureSpan("CDS", 90, 165, 1, {"gene": ["Acc"]}), FeatureSpan("CDS", 165, 255, 1, {"gene": ["G2"]})]),
    ]
    for alg, acc_mode in (("localpair", "fast"), ("genafpair", "high")):
        sub = tmp_path / f"{alg}_{acc_mode}"
        sub.mkdir()
        write_fasta(recs, sub / "raw.fa")
        write_gff3(recs, sub / "raw.gff")
        res = align_genomes(
            recs, reference=recs[0], block_mode="union", skip_failed_liftover=True, algorithm=alg, accuracy=acc_mode, mafft_bin=mafft
        )
        _assert_lossless(recs, res.records)
        outs = write_alignment_outputs(res, recs, sub / "aln", blocks_tsv=sub / "b.tsv", qc_tsv=sub / "qc.tsv")
        rep = validate_alignment(outs["fasta"], raw_path=sub / "raw.fa", gff_path=sub / "raw.gff", blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"])
        assert rep["passed"] is True
        assert rep["overall_consistency_pct"] == 100.0


def test_t5_matrix_wpdv_union_primary_strip_stops_per_gene_partitions_3mode_validate(tmp_path: Path) -> None:
    wpdv_gb = Path(__file__).resolve().parent.parent / "examples" / "public" / "WPDV.gb"
    if not wpdv_gb.is_file():
        pytest.skip("examples/public/WPDV.gb not present")
    out_p = tmp_path / "wpdv_u"
    pg_dir = tmp_path / "per_gene"
    part_p = tmp_path / "parts.nex"
    bed_p = tmp_path / "wpdv.bed"
    tsv_p = tmp_path / "wpdv.tsv"
    qc_p = tmp_path / "wpdv.qc.tsv"
    man_p = tmp_path / "wpdv.manifest.json"

    rc = cli_main([
        str(wpdv_gb), "-o", str(out_p),
        "--block-mode", "union", "--overlap-mode", "primary", "--strip-stops",
        "--per-gene-dir", str(pg_dir), "--partitions", str(part_p),
        "--blocks-bed", str(bed_p), "--blocks-tsv", str(tsv_p),
        "--qc-tsv", str(qc_p), "--manifest", str(man_p), "-t", "2",
    ])
    assert rc == 0

    for kw in (
        {"manifest_path": man_p, "qc_tsv_path": qc_p},
        {"blocks_tsv_path": tsv_p, "qc_tsv_path": qc_p},
        {"blocks_bed_path": bed_p, "qc_tsv_path": qc_p},
    ):
        rep = validate_alignment(f"{out_p}.fasta", raw_path=wpdv_gb, overlap_mode="primary", **kw)
        assert rep["passed"] is True
        assert rep["overall_consistency_pct"] == 100.0

    # Verify per-gene nucleotide outputs are stop-free multiples of 3
    for fa_p in pg_dir.glob("*.fasta"):
        if fa_p.name.endswith(("_aa.fasta", ".aa.fasta")):
            continue
        recs_pg = _read_fasta_dict(fa_p)
        assert recs_pg
        assert len({len(s) for s in recs_pg.values()}) == 1
        assert (len(next(iter(recs_pg.values()))) % 3) == 0

    nex_txt = part_p.read_text(encoding="utf-8")
    assert "begin sets;" in nex_txt.lower()
    assert "charset " in nex_txt.lower()


def test_t5_matrix_macse_minus_strand_and_empty_non_empty_cores(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    mafft = _mafft_bin()
    _make_exec(bin_dir / "macse", _macse_stub_script(mafft))
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    rng = random.Random(5607)
    orf_bio = _make_orf(rng, 30)  # 90 nt
    orf_rc = reverse_complement(orf_bio)
    orf_fs_rc = orf_rc[:30] + orf_rc[31:]  # 1-nt deletion in -1 strand CDS (Case 3)
    orf_over_rc = reverse_complement(orf_bio + "CCCCCC")  # 6-nt 3' overrun on -1 strand (Case 1)

    recs = [
        ViralRecord("ref", seq=orf_rc, features=[FeatureSpan("CDS", 0, 90, -1, {"gene": ["GMinus"]})]),
        ViralRecord("fs_rec", seq=orf_fs_rc, features=[FeatureSpan("CDS", 0, 89, -1, {"gene": ["GMinus"]})]),
        ViralRecord("over_rec", seq=orf_over_rc, features=[FeatureSpan("CDS", 0, 96, -1, {"gene": ["GMinus"]})]),
        ViralRecord("abs_rec", seq="AAAAAAAA", features=[]),
    ]
    write_fasta(recs, tmp_path / "raw.fa")
    write_gff3(recs, tmp_path / "raw.gff")
    res = align_genomes(recs, reference=recs[0], frameshift_backend="macse", mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    outs = write_alignment_outputs(res, recs, tmp_path / "macse_m", blocks_tsv=tmp_path / "b.tsv", qc_tsv=tmp_path / "qc.tsv")
    rep = validate_alignment(outs["fasta"], raw_path=tmp_path / "raw.fa", gff_path=tmp_path / "raw.gff", blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"])
    assert rep["passed"] is True
    assert rep["overall_consistency_pct"] == 100.0

    # Empty non_empty_cores with frameshift_backend="macse": all sequences frameshifted
    recs_all_fs = [
        ViralRecord("r1", seq=orf_fs_rc, features=[FeatureSpan("CDS", 0, 89, -1, {"gene": ["GMinus"]})]),
        ViralRecord("r2", seq=orf_rc[:45] + orf_rc[46:], features=[FeatureSpan("CDS", 0, 89, -1, {"gene": ["GMinus"]})]),
    ]
    res_all_fs = align_genomes(recs_all_fs, reference=recs_all_fs[0], frameshift_backend="macse", mafft_bin=mafft)
    _assert_lossless(recs_all_fs, res_all_fs.records)


def test_t5_matrix_famsa_plus_scale_mode(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    mafft = _mafft_bin()
    _make_exec(bin_dir / "famsa", _famsa_stub_script(mafft))
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    rng = random.Random(5608)
    g1 = _make_orf(rng, 35)
    recs = [
        ViralRecord(f"iso_{i}", seq=_mutate_synonymous(rng, g1), features=[FeatureSpan("CDS", 0, len(g1), 1, {"gene": ["G1"]})])
        for i in range(5)
    ]
    write_fasta(recs, tmp_path / "raw.fa")
    write_gff3(recs, tmp_path / "raw.gff")
    res = align_genomes(recs, reference=recs[0], protein_aligner="famsa", scale_mode=True, core_size=2, mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    outs = write_alignment_outputs(res, recs, tmp_path / "famsa_s", blocks_tsv=tmp_path / "b.tsv", qc_tsv=tmp_path / "qc.tsv")
    rep = validate_alignment(outs["fasta"], raw_path=tmp_path / "raw.fa", gff_path=tmp_path / "raw.gff", blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"])
    assert rep["passed"] is True
    assert rep["overall_consistency_pct"] == 100.0


def test_t5_matrix_stderr_surfacing_for_all_external_tools(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    failing_body = f"""#!{sys.executable}
import sys
sys.stderr.write("FATAL_UNIQUE_STDERR_XYZ\\n")
sys.exit(42)
"""
    for tool in ("mafft", "miniprot", "macse", "famsa"):
        _make_exec(bin_dir / tool, failing_body)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    rng = random.Random(5609)
    orf = _make_orf(rng, 25)
    orf_fs = orf[:30] + orf[31:]
    real_mafft = _mafft_bin()

    # 1. mafft failing directly
    recs_m = [ViralRecord("r1", seq=orf, features=[FeatureSpan("CDS", 0, 75, 1, {"gene": ["G1"]})]), ViralRecord("r2", seq=orf, features=[])]
    with pytest.raises(ExternalToolError) as exc_m:
        align_genomes(recs_m, reference=recs_m[0], mafft_bin=str(bin_dir / "mafft"))
    assert "FATAL_UNIQUE_STDERR_XYZ" in str(exc_m.value)
    assert exc_m.value.returncode == 42

    # 2. miniprot failing (with real mafft)
    recs_mp = [
        ViralRecord("r1", seq=orf, features=[FeatureSpan("CDS", 0, 75, 1, {"gene": ["G1"]})]),
        ViralRecord("r2", seq=_mutate_synonymous(rng, orf), features=[]),
    ]
    with pytest.raises(ExternalToolError) as exc_mp:
        align_genomes(recs_mp, reference=recs_mp[0], boundary_engine="miniprot", mafft_bin=real_mafft)
    assert "FATAL_UNIQUE_STDERR_XYZ" in str(exc_mp.value)

    # 3. macse failing (with real mafft)
    recs_mc = [
        ViralRecord("r1", seq=orf, features=[FeatureSpan("CDS", 0, 75, 1, {"gene": ["G1"]})]),
        ViralRecord("r2", seq=orf_fs, features=[FeatureSpan("CDS", 0, 74, 1, {"gene": ["G1"]})]),
    ]
    with pytest.raises(ExternalToolError) as exc_mc:
        align_genomes(recs_mc, reference=recs_mc[0], frameshift_backend="macse", mafft_bin=real_mafft)
    assert "FATAL_UNIQUE_STDERR_XYZ" in str(exc_mc.value)

    # 4. famsa failing (with real mafft and distinct protein seqs)
    orf2 = orf[:15] + "GCC" + orf[18:] if orf[15:18] != "GCC" else orf[:15] + "GGA" + orf[18:]
    recs_fm = [
        ViralRecord("r1", seq=orf, features=[FeatureSpan("CDS", 0, 75, 1, {"gene": ["G1"]})]),
        ViralRecord("r2", seq=orf2, features=[FeatureSpan("CDS", 0, 75, 1, {"gene": ["G1"]})]),
    ]
    with pytest.raises(ExternalToolError) as exc_fm:
        align_genomes(recs_fm, reference=recs_fm[0], protein_aligner="famsa", mafft_bin=real_mafft)
    assert "FATAL_UNIQUE_STDERR_XYZ" in str(exc_fm.value)


def test_t5_matrix_nonstandard_genetic_codes_2_4_6(tmp_path: Path) -> None:
    rng = random.Random(5610)
    mafft = _mafft_bin()
    # Table 2: TGA -> W, AGA/AGG -> stop; Table 4: TGA -> W; Table 6: TAA/TAG -> Q, TGA -> stop
    for code, internal_codon, term_stop in ((2, "TGA", "AGA"), (4, "TGA", "TAA"), (6, "TAA", "TGA")):
        body = _make_orf(rng, 20, include_stop=False, table=code)
        orf = body[:30] + internal_codon + body[33:] + term_stop
        orf_mut = _mutate_synonymous(rng, orf[:-3], table=code) + term_stop
        recs = [
            ViralRecord("r1", seq=orf, features=[FeatureSpan("CDS", 0, len(orf), 1, {"gene": ["G1"]})]),
            ViralRecord("r2", seq=orf_mut, features=[FeatureSpan("CDS", 0, len(orf_mut), 1, {"gene": ["G1"]})]),
        ]
        sub = tmp_path / f"gc_{code}"
        sub.mkdir()
        write_fasta(recs, sub / "raw.fa")
        write_gff3(recs, sub / "raw.gff")
        res = align_genomes(recs, reference=recs[0], genetic_code=code, mafft_bin=mafft)
        _assert_lossless(recs, res.records)
        assert not res.blocks[0].metrics.get("frameshifted_sequences")
        outs = write_alignment_outputs(res, recs, sub / "aln", blocks_tsv=sub / "b.tsv", qc_tsv=sub / "qc.tsv")
        rep = validate_alignment(outs["fasta"], raw_path=sub / "raw.fa", gff_path=sub / "raw.gff", blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"], genetic_code=code)
        assert rep["passed"] is True
        assert rep["overall_consistency_pct"] == 100.0


def test_t5_matrix_per_gene_strip_stops_minus_strand_case3_case4(tmp_path: Path) -> None:
    rng = random.Random(5611)
    mafft = _mafft_bin()
    orf_bio = _make_orf(rng, 30)  # 90 nt ends with TAA
    orf_rc = reverse_complement(orf_bio)
    orf_fs_rc = orf_rc[:30] + orf_rc[31:]  # Case 3 frameshift on -1 strand
    recs = [
        ViralRecord("ref", seq=orf_rc, features=[FeatureSpan("CDS", 0, 90, -1, {"gene": ["GM"]})]),
        ViralRecord("fs", seq=orf_fs_rc, features=[FeatureSpan("CDS", 0, 89, -1, {"gene": ["GM"]})]),
        ViralRecord("abs", seq="CCCCCCCCCC", features=[]),
    ]
    pg_dir = tmp_path / "pg"
    res = align_genomes(recs, reference=recs[0], mafft_bin=mafft)
    write_alignment_outputs(res, recs, tmp_path / "aln", per_gene_dir=pg_dir, strip_stops=True)
    by_id = _read_fasta_dict(pg_dir / "GM.fasta")
    assert len({len(s) for s in by_id.values()}) == 1
    assert (len(by_id["ref"]) % 3) == 0
    # Terminal stop stripped from intact ref
    ref_ug = by_id["ref"].replace("-", "")
    assert ref_ug[-3:] not in _STOP_CODONS
    assert set(by_id["abs"]) == {"-"}


def test_t5_matrix_rna_u_and_iupac_codes_in_mafft_liftover(tmp_path: Path) -> None:
    rng = random.Random(5612)
    mafft = _mafft_bin()
    orf = _make_orf(rng, 30)
    # Introduce 'U' and IUPAC ambiguity codes (R, Y, S, W, K, M, N) at third codon positions
    orf_iupac = list(orf)
    for pos, ch in ((5, "U"), (11, "R"), (17, "Y"), (23, "S"), (29, "W"), (35, "K"), (41, "M"), (47, "N")):
        orf_iupac[pos] = ch
    q_seq = "".join(orf_iupac)
    recs = [
        ViralRecord("ref", seq=orf, features=[FeatureSpan("CDS", 0, len(orf), 1, {"gene": ["G1"]})]),
        ViralRecord("qry_iupac", seq=q_seq, features=[FeatureSpan("CDS", 0, len(q_seq), 1, {"gene": ["G1"]})]),
    ]
    write_fasta(recs, tmp_path / "raw.fa")
    write_gff3(recs, tmp_path / "raw.gff")
    res = align_genomes(recs, reference=recs[0], mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    outs = write_alignment_outputs(res, recs, tmp_path / "iupac", blocks_tsv=tmp_path / "b.tsv", qc_tsv=tmp_path / "qc.tsv")
    rep = validate_alignment(outs["fasta"], raw_path=tmp_path / "raw.fa", gff_path=tmp_path / "raw.gff", blocks_tsv_path=outs["blocks_tsv"], qc_tsv_path=outs["qc_tsv"])
    assert rep["passed"] is True
    assert rep["overall_consistency_pct"] == 100.0
    # Verify exact U and IUPAC characters preserved in stitched alignment
    stitched_q = next(r.seq for r in res.records if r.id == "qry_iupac").replace("-", "")
    assert stitched_q == q_seq
    assert re.search(r"[URYSWKMN]", stitched_q)


def test_t5_iter2_bug1_duplicate_union_block_name_disambiguation_and_qc_collision(tmp_path: Path) -> None:
    """
    Iteration 2 Bug 1:
      - Two divergent union components sharing (pri_gene, comp_ins_pos) get disambiguated
        block names (_u2), while single-component names remain unchanged.
      - Non-partial non-mod-3 sole-carrier CDS (31 nt) is classified DEGRADED (not INTACT
        with suffix_cols=1), yielding 4-mode M==T==B==F parity at 100.0%.
      - _load_qc_statuses does not overwrite an active status with ABSENT or FRAMESHIFT_REPAIRED
        with INTACT when duplicate (rid, block_name) rows exist in an external qc.tsv.
    """
    from smart_align.validator import _load_qc_statuses

    rng = random.Random(5701)
    mafft = _mafft_bin()
    c1 = _make_orf(rng, 40)
    c2 = _make_orf(rng, 40)
    acc = _make_orf(rng, 30)
    rec2_acc = "AA" + acc[:29]  # 31 nt non-partial non-mod-3

    # Single-component control keeps exact CDS_Acc_120_120 name
    single_recs = [
        ViralRecord("ref", seq=c1 + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec1", seq=c1 + acc + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 210, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 210, 330, 1, {"gene": ["Core2"]}),
        ]),
    ]
    res_single = align_genomes(single_recs, reference=single_recs[0], block_mode="union", mafft_bin=mafft)
    assert "CDS_Acc_120_120" in [b.name for b in res_single.blocks]

    # Divergent two-component union insertion at pos 120
    recs = [
        ViralRecord("ref", seq=c1 + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec1", seq=c1 + acc + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 210, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 210, 330, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec3", seq=c1 + _mutate_synonymous(rng, acc[:-3]) + "TAA" + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 210, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 210, 330, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec2", seq=c1 + rec2_acc + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 151, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 151, 271, 1, {"gene": ["Core2"]}),
        ]),
    ]
    sub = tmp_path / "b1"
    sub.mkdir()
    write_fasta(recs, sub / "raw.fa")
    write_gff3(recs, sub / "raw.gff")
    res = align_genomes(recs, reference=recs[0], block_mode="union", mafft_bin=mafft)
    _assert_lossless(recs, res.records)

    bnames = [b.name for b in res.blocks]
    assert len(bnames) == len(set(bnames))
    assert "CDS_Acc_120_120" in bnames
    assert "CDS_Acc_u2_120_120" in bnames
    u2_blk = next(b for b in res.blocks if b.name == "CDS_Acc_u2_120_120")
    assert u2_blk.metrics.get("suffix_cols", 0) == 0
    assert u2_blk.metrics["qc_per_seq"]["rec2"]["classification"] == "DEGRADED"

    outs = write_alignment_outputs(
        res, recs, sub / "aln",
        blocks_tsv=sub / "b.tsv", blocks_bed=sub / "b.bed",
        qc_tsv=sub / "qc.tsv", manifest=sub / "m.json",
    )
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {"block_mode": "union"},
    ):
        rep = validate_alignment(
            outs["fasta"], raw_path=sub / "raw.fa", gff_path=sub / "raw.gff",
            qc_tsv_path=outs["qc_tsv"], **kw,
        )
        assert rep["passed"] is True, f"{kw}: {rep['errors']}"
        assert rep["overall_consistency_pct"] == 100.0

    # _load_qc_statuses collision safety on synthetic duplicate-name rows
    dup_qc = sub / "dup_qc.tsv"
    dup_qc.write_text(
        "record_id\tblock_name\tref_start\tref_end\tclassification\n"
        "rec1\tCDS_Acc_120_120\t120\t120\tINTACT\n"
        "rec1\tCDS_Acc_120_120\t120\t120\tABSENT\n"
        "rec2\tCDS_Acc_120_120\t120\t120\tFRAMESHIFT_REPAIRED\n"
        "rec2\tCDS_Acc_120_120\t120\t120\tINTACT\n",
        encoding="utf-8",
    )
    by_bname, _ = _load_qc_statuses(dup_qc)
    assert by_bname[("rec1", "CDS_Acc_120_120")] == "INTACT"
    assert by_bname[("rec2", "CDS_Acc_120_120")] == "FRAMESHIFT_REPAIRED"


def test_t5_iter2_bug2_own_cds_near3p_and_sfx_and_comp_frameshift(tmp_path: Path) -> None:
    """
    Iteration 2 Bug 2:
      - 1A (+1) & 1B (-1): OWN_CDS 1-nt deletion hitting premature stop <= 30 nt from 3' end
        is repaired as FRAMESHIFT_REPAIRED (not BOUNDARY_TRIMMED) and passes 4-mode validate.
      - 1C (+1): OWN_CDS 1-nt deletion with 0 stops and len%3 != 0 (sfx != "") is repaired as
        FRAMESHIFT_REPAIRED (not INTACT with suffix_cols > 0).
      - Compensatory +1/-1 double frameshift with 0 stops on OWN_CDS is repaired as FRAMESHIFT_REPAIRED.
      - Controls: unannotated Case 1 overrun stays BOUNDARY_TRIMMED; 3'-partial OWN_CDS keeps suffix_cols > 0.
    """
    mafft = _mafft_bin()
    orf40 = None
    fs_1a = None
    for seed in range(5710, 5760):
        cand_orf = _make_orf(random.Random(seed), 40)
        for dp in range(60, 88):
            cand_fs = cand_orf[:dp] + cand_orf[dp + 1:]
            aa = translate_dna(cand_fs[: (len(cand_fs) // 3) * 3])
            idx_s = aa.find("*")
            if idx_s > 0 and 0 < len(cand_fs) - (idx_s + 1) * 3 <= 30:
                orf40 = cand_orf
                fs_1a = cand_fs
                break
        if fs_1a is not None:
            break
    assert orf40 is not None and fs_1a is not None

    fs_1c = None
    for dp in range(85, 108):
        cand_fs = orf40[:dp] + orf40[dp + 1:]
        if "*" not in translate_dna(cand_fs[: (len(cand_fs) // 3) * 3]):
            fs_1c = cand_fs
            break
    if fs_1c is None:
        for seed in range(5760, 5810):
            cand_orf = _make_orf(random.Random(seed), 40)
            for dp in range(85, 108):
                cand_fs = cand_orf[:dp] + cand_orf[dp + 1:]
                if "*" not in translate_dna(cand_fs[: (len(cand_fs) // 3) * 3]):
                    fs_1c = cand_fs
                    orf_1c = cand_orf
                    break
            if fs_1c is not None:
                break
    else:
        orf_1c = orf40
    assert fs_1c is not None

    mut40 = _mutate_synonymous(random.Random(5711), orf40[:-3]) + "TAA"
    # 1A: +1 strand near-3' premature stop frameshift on OWN_CDS
    recs_1a = [
        ViralRecord("ref", seq=orf40, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["GP"]})]),
        ViralRecord("mut", seq=mut40, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["GP"]})]),
        ViralRecord("fs_own", seq=fs_1a, features=[FeatureSpan("CDS", 0, len(fs_1a), 1, {"gene": ["GP"]})]),
    ]
    d1a = tmp_path / "r1a"
    d1a.mkdir()
    write_fasta(recs_1a, d1a / "raw.fa")
    write_gff3(recs_1a, d1a / "raw.gff")
    res_1a = align_genomes(recs_1a, reference=recs_1a[0], mafft_bin=mafft)
    _assert_lossless(recs_1a, res_1a.records)
    qc_1a = {r["record_id"]: r for r in res_1a.qc_records}
    assert qc_1a["fs_own"]["classification"] == "FRAMESHIFT_REPAIRED"
    assert qc_1a["fs_own"]["frameshift_count"] >= 1
    assert qc_1a["mut"]["classification"] == "INTACT"
    outs_1a = write_alignment_outputs(res_1a, recs_1a, d1a / "aln", blocks_bed=d1a / "b.bed", blocks_tsv=d1a / "b.tsv", qc_tsv=d1a / "qc.tsv", manifest=d1a / "m.json")
    for kw in ({"manifest_path": outs_1a["manifest"]}, {"blocks_tsv_path": outs_1a["blocks_tsv"]}, {"blocks_bed_path": outs_1a["blocks_bed"]}, {}):
        rep = validate_alignment(outs_1a["fasta"], raw_path=d1a / "raw.fa", gff_path=d1a / "raw.gff", qc_tsv_path=outs_1a["qc_tsv"], **kw)
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0

    # 1B: -1 strand near-3' premature stop frameshift on OWN_CDS
    recs_1b = [
        ViralRecord("ref", seq=reverse_complement(orf40), features=[FeatureSpan("CDS", 0, 120, -1, {"gene": ["GP"]})]),
        ViralRecord("mut", seq=reverse_complement(mut40), features=[FeatureSpan("CDS", 0, 120, -1, {"gene": ["GP"]})]),
        ViralRecord("fs_minus", seq=reverse_complement(fs_1a), features=[FeatureSpan("CDS", 0, len(fs_1a), -1, {"gene": ["GP"]})]),
    ]
    d1b = tmp_path / "r1b"
    d1b.mkdir()
    write_fasta(recs_1b, d1b / "raw.fa")
    write_gff3(recs_1b, d1b / "raw.gff")
    res_1b = align_genomes(recs_1b, reference=recs_1b[0], mafft_bin=mafft)
    _assert_lossless(recs_1b, res_1b.records)
    qc_1b = {r["record_id"]: r for r in res_1b.qc_records}
    assert qc_1b["fs_minus"]["classification"] == "FRAMESHIFT_REPAIRED"
    assert qc_1b["fs_minus"]["frameshift_count"] >= 1
    outs_1b = write_alignment_outputs(res_1b, recs_1b, d1b / "aln", blocks_bed=d1b / "b.bed", qc_tsv=d1b / "qc.tsv")
    rep_1b = validate_alignment(outs_1b["fasta"], raw_path=d1b / "raw.fa", gff_path=d1b / "raw.gff", blocks_bed_path=outs_1b["blocks_bed"], qc_tsv_path=outs_1b["qc_tsv"])
    assert rep_1b["passed"] is True and rep_1b["overall_consistency_pct"] == 100.0

    # 1C: +1 strand 0-stop sfx != "" frameshift on OWN_CDS
    mut_1c = _mutate_synonymous(random.Random(5712), orf_1c[:-3]) + "TAA"
    recs_1c = [
        ViralRecord("ref", seq=orf_1c, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["GP"]})]),
        ViralRecord("mut", seq=mut_1c, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["GP"]})]),
        ViralRecord("fs_own_sfx", seq=fs_1c, features=[FeatureSpan("CDS", 0, len(fs_1c), 1, {"gene": ["GP"]})]),
    ]
    d1c = tmp_path / "r1c"
    d1c.mkdir()
    write_fasta(recs_1c, d1c / "raw.fa")
    write_gff3(recs_1c, d1c / "raw.gff")
    res_1c = align_genomes(recs_1c, reference=recs_1c[0], mafft_bin=mafft)
    _assert_lossless(recs_1c, res_1c.records)
    qc_1c = {r["record_id"]: r for r in res_1c.qc_records}
    assert qc_1c["fs_own_sfx"]["classification"] == "FRAMESHIFT_REPAIRED"
    assert qc_1c["fs_own_sfx"]["frameshift_count"] >= 1
    outs_1c = write_alignment_outputs(res_1c, recs_1c, d1c / "aln", blocks_bed=d1c / "b.bed", qc_tsv=d1c / "qc.tsv")
    rep_1c = validate_alignment(outs_1c["fasta"], raw_path=d1c / "raw.fa", gff_path=d1c / "raw.gff", blocks_bed_path=outs_1c["blocks_bed"], qc_tsv_path=outs_1c["qc_tsv"])
    assert rep_1c["passed"] is True and rep_1c["overall_consistency_pct"] == 100.0

    # Compensatory +1/-1 double frameshift with 0 internal stops on OWN_CDS
    safe_codons = [
        "GCC", "GCA", "GCG", "GAC", "GAG", "TTC", "GGC", "CAC", "ATC",
        "AAA", "AAG", "CTC", "AAC", "CCC", "CCA", "CAA", "CAG", "CGC",
        "TCC", "ACC", "GTC", "TAC",
    ]
    rng_cp = random.Random(5713)
    cp_codons = ["ATG"] + rng_cp.choices(safe_codons, k=48) + ["TAA"]
    cp_ref = "".join(cp_codons)
    mid_patch = list(cp_codons[12:34])
    for idx_p in range(0, len(mid_patch), 5):
        c_p = mid_patch[idx_p]
        mid_patch[idx_p] = ("A" if c_p[0] != "A" else "G") + c_p[1:]
    cp_fs = "".join(cp_codons[:12]) + "G" + "".join(mid_patch)[:-1] + "".join(cp_codons[34:])
    assert len(cp_fs) == len(cp_ref)
    assert "*" not in translate_dna(cp_fs[:-3])
    recs_cp = [
        ViralRecord("ref", seq=cp_ref, features=[FeatureSpan("CDS", 0, len(cp_ref), 1, {"gene": ["GC"]})]),
        ViralRecord("fs_comp", seq=cp_fs, features=[FeatureSpan("CDS", 0, len(cp_fs), 1, {"gene": ["GC"]})]),
    ]
    res_cp = align_genomes(recs_cp, reference=recs_cp[0], mafft_bin=mafft)
    _assert_lossless(recs_cp, res_cp.records)
    qc_cp = {r["record_id"]: r for r in res_cp.qc_records}
    assert qc_cp["fs_comp"]["classification"] == "FRAMESHIFT_REPAIRED"
    assert qc_cp["fs_comp"]["frameshift_count"] >= 2

    # Negative/positive controls: unannotated Case 1 overrun stays BOUNDARY_TRIMMED,
    # and 3'-partial OWN_CDS keeps suffix_cols > 0
    recs_ctrl = [
        ViralRecord("ref", seq=orf40, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["GP"]})]),
        ViralRecord("ov_ctrl", seq=orf40[:-3] + "TGA" + "ACGTACGTA", features=[]),
    ]
    res_ctrl = align_genomes(recs_ctrl, reference=recs_ctrl[0], mafft_bin=mafft)
    qc_ctrl = {r["record_id"]: r for r in res_ctrl.qc_records}
    assert qc_ctrl["ov_ctrl"]["classification"] == "BOUNDARY_TRIMMED"

    part_seq = orf40[:-3] + "AT"
    recs_part = [
        ViralRecord("r1", seq=part_seq, features=[FeatureSpan("CDS", 0, len(part_seq), 1, {"gene": ["GP"]}, is_partial_end=True)]),
        ViralRecord("r2", seq=_mutate_synonymous(random.Random(5714), orf40[:-3]) + "AT", features=[FeatureSpan("CDS", 0, len(part_seq), 1, {"gene": ["GP"]}, is_partial_end=True)]),
    ]
    res_part = align_genomes(recs_part, reference=recs_part[0], mafft_bin=mafft)
    assert res_part.blocks[0].metrics["suffix_cols"] == 2
    assert all(q["classification"] == "INTACT" for q in res_part.qc_records)


def test_t5_iter2_bug3_fallback_ref_cand_prefers_intact_clean_record(tmp_path: Path) -> None:
    """
    Iteration 2 Bug 3 (Probe A3):
      - Without manifest_ref_id, fallback union validation selects an intact clean record
        (rec1, 3 intact CDSs, 0 frameshift QC flags) over a longer frameshifted record (rec2),
        passing with qc.tsv at 100.0% and rejecting without qc.tsv.
    """
    rng = random.Random(5720)
    mafft = _mafft_bin()
    c1 = _make_orf(rng, 40)
    c2 = _make_orf(rng, 40)
    acc = _make_orf(rng, 30)
    fs_acc = "AA" + acc[:45] + acc[46:]  # 91 nt (> 90 nt)

    recs = [
        ViralRecord("ref", seq=c1 + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec1", seq=c1 + acc + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 210, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 210, 330, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec3", seq=c1 + _mutate_synonymous(rng, acc[:-3]) + "TAA" + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 210, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 210, 330, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec2", seq=c1 + fs_acc + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 211, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 211, 331, 1, {"gene": ["Core2"]}),
        ]),
    ]
    write_fasta(recs, tmp_path / "raw.fa")
    write_gff3(recs, tmp_path / "raw.gff")
    res = align_genomes(recs, reference=recs[0], block_mode="union", mafft_bin=mafft)
    outs = write_alignment_outputs(res, recs, tmp_path / "aln", qc_tsv=tmp_path / "qc.tsv")

    rep_pass = validate_alignment(
        outs["fasta"], raw_path=tmp_path / "raw.fa", gff_path=tmp_path / "raw.gff",
        qc_tsv_path=outs["qc_tsv"], block_mode="union",
    )
    assert rep_pass["passed"] is True, rep_pass["errors"]
    assert rep_pass["overall_consistency_pct"] == 100.0

    # Negative control without qc.tsv MUST fail due to rec2 frameshift
    rep_fail = validate_alignment(
        outs["fasta"], raw_path=tmp_path / "raw.fa", gff_path=tmp_path / "raw.gff",
        block_mode="union",
    )
    assert rep_fail["passed"] is False
    assert rep_fail["overall_consistency_pct"] < 100.0


def test_t5_iter2_bug4_union_extra_splits_strictly_interior_overlap(tmp_path: Path) -> None:
    """
    Iteration 2 Bug 4 (Probe B1):
      - When a union accessory CDS (BigAcc) strictly contains an interior core CDS (SmallCore)
        with < 50% overlap under union + nucleotide overlap mode, fallback validation splits
        BigAcc around SmallCore and excludes the NON_CODING OVERLAP interval, passing 100.0%.
      - Negative control: 1-nt frameshift in BigAcc's left split fails validation.
    """
    rng = random.Random(5730)
    mafft = _mafft_bin()
    g0 = _make_orf(rng, 80)
    gend = _make_orf(rng, 40)
    big_150 = _make_orf(rng, 51)[:-3]
    big_189 = _make_orf(rng, 64)[3:]
    sc_60_fwd = reverse_complement(_make_orf(rng, 20))
    assert "*" not in translate_dna(sc_60_fwd)
    big_full = big_150 + sc_60_fwd + big_189
    assert "*" not in translate_dna(big_full[:-3])

    recs = [
        ViralRecord("ref", seq=g0 + big_150 + sc_60_fwd + big_189 + gend, features=[
            FeatureSpan("CDS", 0, 240, 1, {"gene": ["G0"]}),
            FeatureSpan("CDS", 390, 450, -1, {"gene": ["SmallCore"]}),
            FeatureSpan("CDS", 639, 759, 1, {"gene": ["GEnd"]}),
        ]),
        ViralRecord("rec1", seq=g0 + big_full + gend, features=[
            FeatureSpan("CDS", 0, 240, 1, {"gene": ["G0"]}),
            FeatureSpan("CDS", 240, 639, 1, {"gene": ["BigAcc"]}),
            FeatureSpan("CDS", 639, 759, 1, {"gene": ["GEnd"]}),
        ]),
    ]
    write_fasta(recs, tmp_path / "raw.fa")
    write_gff3(recs, tmp_path / "raw.gff")
    res = align_genomes(recs, reference=recs[0], block_mode="union", overlap_mode="nucleotide", mafft_bin=mafft)
    outs = write_alignment_outputs(res, recs, tmp_path / "aln", qc_tsv=tmp_path / "qc.tsv")

    for om in ("nucleotide", "auto"):
        rep = validate_alignment(
            outs["fasta"], raw_path=tmp_path / "raw.fa", gff_path=tmp_path / "raw.gff",
            qc_tsv_path=outs["qc_tsv"], block_mode="union", overlap_mode=om,
        )
        assert rep["passed"] is True, f"overlap_mode={om}: {rep['errors']}"
        assert rep["overall_consistency_pct"] == 100.0

    # Negative control: inject 1-nt deletion frameshift in BigAcc left piece
    raw_fs = [
        recs[0],
        ViralRecord("rec1", seq=g0 + big_full[:50] + big_full[51:] + gend, features=[
            FeatureSpan("CDS", 0, 240, 1, {"gene": ["G0"]}),
            FeatureSpan("CDS", 240, 638, 1, {"gene": ["BigAcc"]}),
            FeatureSpan("CDS", 638, 758, 1, {"gene": ["GEnd"]}),
        ]),
    ]
    write_fasta(raw_fs, tmp_path / "raw_fs.fa")
    write_gff3(raw_fs, tmp_path / "raw_fs.gff")
    aln_fs = _read_fasta_dict(outs["fasta"])
    # Create matching gapped alignment with 1-nt frameshift at BigAcc pos 50
    fs_seq_aln = aln_fs["rec1"][:290] + "-" + aln_fs["rec1"][291:]
    write_fasta([ViralRecord("ref", seq=aln_fs["ref"]), ViralRecord("rec1", seq=fs_seq_aln)], tmp_path / "aln_fs.fa")
    rep_fs = validate_alignment(
        tmp_path / "aln_fs.fa", raw_path=tmp_path / "raw_fs.fa", gff_path=tmp_path / "raw_fs.gff",
        block_mode="union", overlap_mode="nucleotide",
    )
    assert rep_fs["passed"] is False
    assert rep_fs["overall_consistency_pct"] < 100.0


def test_t5_iter2_bug5_bed_zw_non_excl_overhang_and_codon_fallback_guard(tmp_path: Path) -> None:
    """
    Iteration 2 Bug 5 (Probe A1 & Probe J1):
      - Probe A1: BED ZW len(run)==1 does NOT snap cs=122 to run_w0=120 when best_rid_s
        has '--' at 120..122 while another non-excluded record (rec2) has uncoded 'AA'.
      - Probe J1: Adjacent NZ CDS_OVERLAP row with non-empty codon_fallback sets
        has_lead_igr=True and blocks the 1-2 nt overhang snap.
      - Negative control: 1-nt frameshift inside Acc fails BED validation.
    """
    rng = random.Random(5740)
    c1 = _make_orf(rng, 40)
    c2 = _make_orf(rng, 40)
    acc = _make_orf(rng, 30)

    raw_recs = [
        ViralRecord("ref", seq=c1 + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec1", seq=c1 + acc + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 210, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 210, 330, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec2", seq=c1 + "AA" + acc + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 122, 212, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 212, 332, 1, {"gene": ["Core2"]}),
        ]),
    ]
    aln_recs = [
        ViralRecord("ref", seq=c1 + "--" + "-" * 90 + c2),
        ViralRecord("rec1", seq=c1 + "--" + acc + c2),
        ViralRecord("rec2", seq=c1 + "AA" + acc + c2),
    ]
    raw_fa, raw_gff, aln_fa = tmp_path / "raw.fa", tmp_path / "raw.gff", tmp_path / "aln.fa"
    write_fasta(raw_recs, raw_fa)
    write_gff3(raw_recs, raw_gff)
    write_fasta(aln_recs, aln_fa)

    bed_a1 = tmp_path / "a1.bed"
    bed_a1.write_text(
        "ref\t0\t120\tCDS_Core1_0_120\t1000\t+\tCDS\tCore1\t.\n"
        "ref\t120\t120\tCDS_Acc_120_120\t1000\t+\tCDS\tAcc\t.\n"
        "ref\t120\t240\tCDS_Core2_120_240\t1000\t+\tCDS\tCore2\t.\n",
        encoding="utf-8",
    )
    rep_a1 = validate_alignment(aln_fa, raw_path=raw_fa, gff_path=raw_gff, blocks_bed_path=bed_a1)
    assert rep_a1["passed"] is True, rep_a1["errors"]
    assert rep_a1["overall_consistency_pct"] == 100.0
    acc_blk = next(b for b in rep_a1["per_block"] if b["block_name"] == "CDS_Acc_120_120")
    assert (acc_blk["aln_start"], acc_blk["aln_end"]) == (122, 212)

    bed_j1 = tmp_path / "j1.bed"
    bed_j1.write_text(
        "ref\t0\t120\tOVERLAP_Core1_Core1Alt_0_120\t1000\t+\tCDS_OVERLAP\tCore1\tno_valid_codon_frame\n"
        "ref\t120\t120\tCDS_Acc_120_120\t1000\t+\tCDS\tAcc\t.\n"
        "ref\t120\t240\tCDS_Core2_120_240\t1000\t+\tCDS\tCore2\t.\n",
        encoding="utf-8",
    )
    rep_j1 = validate_alignment(aln_fa, raw_path=raw_fa, gff_path=raw_gff, blocks_bed_path=bed_j1)
    assert rep_j1["passed"] is True, rep_j1["errors"]
    assert rep_j1["overall_consistency_pct"] == 100.0

    # Negative control: 1-nt frameshift in rec2 Acc fails BED validation
    fs_aln = [
        aln_recs[0],
        ViralRecord("rec1", seq=aln_recs[1].seq[:140] + "-" + aln_recs[1].seq[140:]),
        ViralRecord("rec2", seq=aln_recs[2].seq[:140] + "A" + aln_recs[2].seq[140:]),
    ]
    # Keep uniform length on ref too
    fs_aln[0] = ViralRecord("ref", seq=aln_recs[0].seq[:140] + "-" + aln_recs[0].seq[140:])
    raw_fs = [
        raw_recs[0],
        raw_recs[1],
        ViralRecord("rec2", seq=raw_recs[2].seq[:140] + "A" + raw_recs[2].seq[140:], features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 122, 213, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 213, 333, 1, {"gene": ["Core2"]}),
        ]),
    ]
    write_fasta(raw_fs, tmp_path / "raw_fs.fa")
    write_gff3(raw_fs, tmp_path / "raw_fs.gff")
    write_fasta(fs_aln, tmp_path / "aln_fs.fa")
    rep_fs = validate_alignment(tmp_path / "aln_fs.fa", raw_path=tmp_path / "raw_fs.fa", gff_path=tmp_path / "raw_fs.gff", blocks_bed_path=bed_a1)
    assert rep_fs["passed"] is False
    assert rep_fs["overall_consistency_pct"] < 100.0


def test_t5_iter2_bug6_rna_u_auto_orient_circular_segmented_and_mixed_tu(tmp_path: Path) -> None:
    """
    Iteration 2 Bug 6:
      - reverse_complement("AUG") remains "CAT" (backwards-compatible), while preserve_u=True -> "CAU".
      - Pure-U and mixed-T/U RNA inputs succeed with --auto-orient, --circular, --segmented, and
        manifest-backed lossless validation, recovering raw sequences bit-for-bit.
    """
    assert reverse_complement("AUG") == "CAT"
    assert reverse_complement("AUG", preserve_u=True) == "CAU"

    mafft = _mafft_bin()
    rng = random.Random(5750)

    # 2A: --auto-orient on pure-U and mixed-T/U RNA with manifest validation
    orf_u = _make_orf(rng, 40).replace("T", "U")
    q_rc_u = reverse_complement(orf_u).replace("T", "U")
    # Mixed T/U record (RC of orf_u with some T's and some U's)
    q_mix_list = list(q_rc_u)
    for idx_m in range(0, len(q_mix_list), 7):
        if q_mix_list[idx_m] == "U":
            q_mix_list[idx_m] = "T"
    q_mix = "".join(q_mix_list)

    recs_ao = [
        ViralRecord("ref", seq=orf_u, features=[FeatureSpan("CDS", 0, len(orf_u), 1, {"gene": ["G1"]})]),
        ViralRecord("q_rc_u", seq=q_rc_u, features=[]),
        ViralRecord("q_rc_mix", seq=q_mix, features=[]),
    ]
    d_ao = tmp_path / "ao"
    d_ao.mkdir()
    write_fasta(recs_ao, d_ao / "raw.fa")
    res_ao = align_genomes(recs_ao, reference=recs_ao[0], auto_orient=True, mafft_bin=mafft)
    assert set(res_ao.summary_report["flipped_records"]) == {"q_rc_u", "q_rc_mix"}
    outs_ao = write_alignment_outputs(res_ao, recs_ao, d_ao / "aln", manifest=d_ao / "m.json", qc_tsv=d_ao / "qc.tsv")
    rep_ao = validate_alignment(outs_ao["fasta"], raw_path=d_ao / "raw.fa", manifest_path=outs_ao["manifest"], qc_tsv_path=outs_ao["qc_tsv"])
    assert rep_ao["passed"] is True and rep_ao["lossless_ok"] is True
    assert rep_ao["overall_consistency_pct"] == 100.0

    # 2B: --segmented + --circular + --auto-orient on pure-U RNA segments
    s1_u = _make_orf(rng, 45).replace("T", "U")
    s2_u = _make_orf(rng, 50).replace("T", "U")
    s1_rot_rc = reverse_complement(s1_u[30:] + s1_u[:30]).replace("T", "U")
    s2_rot = s2_u[45:] + s2_u[:45]
    recs_seg = [
        ViralRecord("s1_ref", seq=s1_u, features=[FeatureSpan("CDS", 0, len(s1_u), 1, {"gene": ["S1"]})]),
        ViralRecord("s1_q", seq=s1_rot_rc, features=[]),
        ViralRecord("s2_ref", seq=s2_u, features=[FeatureSpan("CDS", 0, len(s2_u), 1, {"gene": ["S2"]})]),
        ViralRecord("s2_q", seq=s2_rot, features=[]),
    ]
    d_seg = tmp_path / "seg_u"
    d_seg.mkdir()
    write_fasta(recs_seg, d_seg / "raw.fa")
    res_seg = align_genomes(
        recs_seg,
        reference=[recs_seg[0], recs_seg[2]],
        segmented=True,
        circular=True,
        auto_orient=True,
        mafft_bin=mafft,
    )
    assert res_seg.summary_report["num_segments"] == 2
    assert "s1_q" in res_seg.summary_report["flipped_records"]
    outs_seg = write_alignment_outputs(
        res_seg, recs_seg, d_seg / "aln",
        manifest=d_seg / "m.json", qc_tsv=d_seg / "qc.tsv",
    )
    for seg_tag, seg_res in res_seg.segment_results.items():  # type: ignore[union-attr]
        seg_raw = d_seg / f"{seg_tag}_raw.fa"
        seg_ids = {r.id for r in seg_res.records}
        write_fasta([r for r in recs_seg if r.id in seg_ids], seg_raw)
        rep_s = validate_alignment(
            outs_seg[f"{seg_tag}:fasta"], raw_path=seg_raw,
            manifest_path=outs_seg["manifest"], qc_tsv_path=outs_seg["qc_tsv"],
        )
        assert rep_s["passed"] is True and rep_s["lossless_ok"] is True
        assert rep_s["overall_consistency_pct"] == 100.0


def test_t5_iter2_bug7_short_degraded_fragment_with_nonhomologous_insertion(tmp_path: Path) -> None:
    """
    Iteration 2 Bug 7 (c4):
      - Short unannotated fragment (< 0.5 * anchor_nt_len) carrying a non-homologous insertion
        (e.g., 12-nt 'GGGGGGGGGGGG') is classified DEGRADED (not INTACT) on both +1 and -1 strands,
        and 4-mode validation passes at 100.0%.
      - Positive control: clean homologous short fragment (45% length, 0 insertions) stays INTACT.
    """
    rng = random.Random(5760)
    mafft = _mafft_bin()
    bio40 = _make_orf(rng, 40)
    mut40 = _mutate_synonymous(rng, bio40[:-3]) + "TAA"
    c4_frag = bio40[:30] + "GGGGGGGGGGGG" + bio40[30:45]  # 57 nt (< 0.5 * 117)
    clean_frag = bio40[:54]  # 54 nt (45% of 120 nt, 0 insertions)

    # -1 strand cohort with c4 degraded fragment
    recs_minus = [
        ViralRecord("ref", seq=reverse_complement(bio40), features=[FeatureSpan("CDS", 0, 120, -1, {"gene": ["G1"]})]),
        ViralRecord("mut", seq=reverse_complement(mut40), features=[FeatureSpan("CDS", 0, 120, -1, {"gene": ["G1"]})]),
        ViralRecord("c4", seq=reverse_complement(c4_frag), features=[]),
    ]
    dm = tmp_path / "minus_c4"
    dm.mkdir()
    write_fasta(recs_minus, dm / "raw.fa")
    write_gff3(recs_minus, dm / "raw.gff")
    res_m = align_genomes(recs_minus, reference=recs_minus[0], mafft_bin=mafft)
    _assert_lossless(recs_minus, res_m.records)
    qc_m = {r["record_id"]: r for r in res_m.qc_records}
    assert qc_m["c4"]["classification"] == "DEGRADED"
    outs_m = write_alignment_outputs(res_m, recs_minus, dm / "aln", blocks_bed=dm / "b.bed", blocks_tsv=dm / "b.tsv", qc_tsv=dm / "qc.tsv", manifest=dm / "m.json")
    for kw in ({"manifest_path": outs_m["manifest"]}, {"blocks_tsv_path": outs_m["blocks_tsv"]}, {"blocks_bed_path": outs_m["blocks_bed"]}, {}):
        rep = validate_alignment(outs_m["fasta"], raw_path=dm / "raw.fa", gff_path=dm / "raw.gff", qc_tsv_path=outs_m["qc_tsv"], **kw)
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0

    # +1 strand cohort with c4 degraded fragment and clean homologous short fragment
    recs_plus = [
        ViralRecord("ref", seq=bio40, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["G1"]})]),
        ViralRecord("mut", seq=mut40, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["G1"]})]),
        ViralRecord("c4_ins", seq=c4_frag, features=[]),
        ViralRecord("clean_short", seq=clean_frag, features=[]),
    ]
    res_p = align_genomes(recs_plus, reference=recs_plus[0], mafft_bin=mafft)
    _assert_lossless(recs_plus, res_p.records)
    qc_p = {r["record_id"]: r for r in res_p.qc_records}
    assert qc_p["c4_ins"]["classification"] == "DEGRADED"
    assert qc_p["clean_short"]["classification"] == "INTACT"


def test_t5_iter2_r2_fallback_infer_blocks_cohort_trim_refinement_4mode_parity(tmp_path: Path) -> None:
    """
    Secondary Reviewer 2 Finding:
      - In a coronavirus-like E/M cohort where `ref` has an 8-nt E/M overlap (so `CDS_M`
        starts at codon pos 2 -> prefix_cols=1) while `rec_longer_m` has a non-overlapping
        longer `M` starting inside the `CDS_M` block (p_5p=0, larger ov than `ref`),
        `_infer_blocks_from_cds` must refine edge trims from the cohort on both the
        ungapped (`r2a`) and gapped (`r2a is None`) paths so all 4 validation modes
        (manifest, blocks_tsv, blocks_bed, and fallback without metadata) pass at 100.0%.
      - Negative control: a 1-nt frameshift in `M` is still rejected in all 4 modes.
    """
    rng = random.Random(5770)
    mafft = _mafft_bin()

    # E: 90 nt (27 codons + GAT GGC TAA), M overlaps last 8 nt of E (82..90 = ATGGCTAA) + G + 108 nt
    e_head = _make_orf(rng, 27, include_stop=False)  # 81 nt
    e_seq = e_head + "GATGGCTAA"  # 90 nt
    m_shared_tail = "G" + _make_orf(rng, 37)[3:]  # 1 + 108 = 109 nt; pos 90 'G' completes AAG
    utr3 = _dna(rng, 60)  # makes ref longer overall than rec_longer_m (mimicking PV683359 vs PV683364)
    ref_seq = e_seq + m_shared_tail + utr3  # 259 nt: E=0..90, M=82..199 (117 nt, 39 codons)
    assert translate_dna(ref_seq[0:90]).endswith("*")
    assert "*" not in translate_dna(ref_seq[0:87])
    assert ref_seq[82:91] == "ATGGCTAAG"
    assert "*" not in translate_dna(ref_seq[82:199][:-3])
    assert translate_dna(ref_seq[82:199]).endswith("*")

    # rec_syn: same 8-nt E/M overlap with synonymous variants
    e_syn_head = _mutate_synonymous(rng, e_head)
    m_syn_tail = "G" + _mutate_synonymous(rng, m_shared_tail[1:-3]) + "TAA"
    syn_seq = e_syn_head + "GATGGCTAA" + m_syn_tail + utr3

    # rec_longer_m: E (0..90) + 6-nt spacer + longer non-overlapping M (96..231 = 135 nt > 109 nt), shorter overall (231 < 259)
    e_long_head = _mutate_synonymous(rng, e_head)
    m_long_prefix = _make_orf(rng, 9, include_stop=False)  # 27 nt (ATG + 8 codons)
    m_long_seq = m_long_prefix + m_shared_tail[1:]  # 27 + 108 = 135 nt (mod 3 == 0, ends TAA)
    assert len(m_long_seq) % 3 == 0
    assert "*" not in translate_dna(m_long_seq[:-3])
    long_seq = e_long_head + "GATGGCTAA" + "CCCGGG" + m_long_seq

    recs = [
        ViralRecord(
            "ref",
            seq=ref_seq,
            features=[
                FeatureSpan("CDS", 0, 90, 1, {"gene": ["E"]}),
                FeatureSpan("CDS", 82, 199, 1, {"gene": ["M"]}),
            ],
        ),
        ViralRecord(
            "rec_syn",
            seq=syn_seq,
            features=[
                FeatureSpan("CDS", 0, 90, 1, {"gene": ["E"]}),
                FeatureSpan("CDS", 82, 199, 1, {"gene": ["M"]}),
            ],
        ),
        ViralRecord(
            "rec_longer_m",
            seq=long_seq,
            features=[
                FeatureSpan("CDS", 0, 90, 1, {"gene": ["E"]}),
                FeatureSpan("CDS", 96, 96 + len(m_long_seq), 1, {"gene": ["M"]}),
            ],
        ),
    ]

    sub = tmp_path / "pass_case"
    sub.mkdir()
    write_fasta(recs, sub / "raw.fa")
    write_gff3(recs, sub / "raw.gff")
    res = align_genomes(recs, reference=recs[0], overlap_mode="nucleotide", mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    outs = write_alignment_outputs(
        res,
        recs,
        sub / "aln",
        blocks_tsv=sub / "b.tsv",
        blocks_bed=sub / "b.bed",
        qc_tsv=sub / "qc.tsv",
        manifest=sub / "m.json",
    )

    reports = []
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep = validate_alignment(
            outs["fasta"],
            raw_path=sub / "raw.fa",
            gff_path=sub / "raw.gff",
            qc_tsv_path=outs["qc_tsv"],
            **kw,
        )
        assert rep["passed"] is True, f"{kw}: {rep['errors']}"
        assert rep["lossless_ok"] is True
        assert rep["overall_consistency_pct"] == 100.0
        reports.append(rep)

    # Confirm all 4 modes agree identically on CDS_M span, coding_width_ok, and audited_cols
    m_res_blk = next(b for b in res.blocks if "M" in b.name and b.block_type == "CDS")
    assert m_res_blk.metrics.get("prefix_cols") == 1
    m_summaries = [
        next(
            (b["block_name"], b["aln_start"], b["aln_end"], b["coding_width_ok"], b["audited_cols"], b["consistent_cols"])
            for b in rep["per_block"]
            if "M" in b["block_name"] and b["block_type"] == "CDS"
        )
        for rep in reports
    ]
    assert len(set(m_summaries)) == 1
    assert (m_summaries[0][2] - m_summaries[0][1]) % 3 == 1  # coding_width_ok requires prefix_cols == 1

    # Also exercise the gapped (r2a is None) fallback path via aligned GenBank without raw/metadata
    rep_gbk = validate_alignment(outs["gbk"], qc_tsv_path=outs["qc_tsv"])
    assert rep_gbk["passed"] is True, rep_gbk["errors"]
    assert rep_gbk["overall_consistency_pct"] == 100.0

    # Negative control: inject a 1-nt deletion frameshift inside rec_syn's M in alignment & raw/GFF
    aln_dict = _read_fasta_dict(outs["fasta"])
    m_blk_info = next(b for b in reports[0]["per_block"] if "M" in b["block_name"] and b["block_type"] == "CDS")
    del_col = m_blk_info["aln_start"] + 30
    # Find a non-gap column in rec_syn inside M body
    while aln_dict["rec_syn"][del_col] == "-":
        del_col += 1
    syn_aln_fs = aln_dict["rec_syn"][:del_col] + "-" + aln_dict["rec_syn"][del_col + 1 :]
    syn_raw_del_idx = len(aln_dict["rec_syn"][:del_col].replace("-", ""))
    syn_fs_seq = syn_seq[:syn_raw_del_idx] + syn_seq[syn_raw_del_idx + 1 :]

    neg = tmp_path / "neg_ctrl"
    neg.mkdir()
    neg_raw_recs = [
        recs[0],
        ViralRecord(
            "rec_syn",
            seq=syn_fs_seq,
            features=[
                FeatureSpan("CDS", 0, 90, 1, {"gene": ["E"]}),
                FeatureSpan("CDS", 82, 198, 1, {"gene": ["M"]}),
            ],
        ),
        recs[2],
    ]
    neg_aln_recs = [
        ViralRecord("ref", seq=aln_dict["ref"]),
        ViralRecord("rec_syn", seq=syn_aln_fs),
        ViralRecord("rec_longer_m", seq=aln_dict["rec_longer_m"]),
    ]
    write_fasta(neg_raw_recs, neg / "raw.fa")
    write_gff3(neg_raw_recs, neg / "raw.gff")
    write_fasta(neg_aln_recs, neg / "aln.fa")

    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep_neg = validate_alignment(
            neg / "aln.fa",
            raw_path=neg / "raw.fa",
            gff_path=neg / "raw.gff",
            **kw,
        )
        assert rep_neg["passed"] is False, f"Negative control unexpectedly passed for {kw}"
        assert rep_neg["overall_consistency_pct"] < 100.0


def test_t5_iter3_gap1_linear_0_to_seqlen_spliced_cds_plus_and_minus(tmp_path: Path) -> None:
    """
    Iteration 3 Gap 1:
      - Linear (circular=False) multi-exon spliced CDS spanning 0..seq_len (no UTRs)
        with ascending sub_locations must NOT be misclassified as origin_wrapped=True.
      - Verified on both +1 and -1 strands across GFF3, GBK, align_genomes,
        write_alignment_outputs(per_gene_dir, strip_stops=True), and 4-mode validate + .gbk.
      - Negative control: 1-nt deletion in exon 1 fails validation across all 4 modes.
    """
    mafft = _mafft_bin()
    rng = random.Random(5801)

    f_plus = FeatureSpan("CDS", 0, 120, 1, sub_locations=[(0, 40), (70, 120)], qualifiers={"gene": ["SpPlus"]})
    assert is_origin_wrapped_feature(f_plus, seq_len=120, circular=False) is False
    assert bio_order_indices(f_plus, seq_len=120, circular=False) == [0, 1]

    f_minus_unit = FeatureSpan("CDS", 0, 120, -1, sub_locations=[(0, 50), (80, 120)], qualifiers={"gene": ["SpMinus"]})
    assert is_origin_wrapped_feature(f_minus_unit, seq_len=120, circular=False) is False
    assert bio_order_indices(f_minus_unit, seq_len=120, circular=False) == [1, 0]

    for strand, subs, tag in (
        (1, [(0, 40), (70, 120)], "plus"),
        (-1, [(0, 50), (80, 120)], "minus"),
    ):
        orf = _make_orf(rng, 30)  # 90 nt
        orf_mut = _mutate_synonymous(rng, orf[:-3]) + "TAA"
        intron = _dna(rng, 30)
        if strand == 1:
            seq_ref = orf[:40] + intron + orf[40:]
            seq_mut = orf_mut[:40] + intron + orf_mut[40:]
        else:
            seq_ref = reverse_complement(orf[40:]) + intron + reverse_complement(orf[:40])
            seq_mut = reverse_complement(orf_mut[40:]) + intron + reverse_complement(orf_mut[:40])

        gname = f"Splice_{tag}"
        recs = [
            ViralRecord("ref", seq=seq_ref, features=[FeatureSpan("CDS", 0, 120, strand, sub_locations=list(subs), qualifiers={"gene": [gname]})]),
            ViralRecord("mut", seq=seq_mut, features=[FeatureSpan("CDS", 0, 120, strand, sub_locations=list(subs), qualifiers={"gene": [gname]})]),
        ]
        sub = tmp_path / tag
        sub.mkdir()
        write_fasta(recs, sub / "raw.fa")
        write_gff3(recs, sub / "raw.gff")
        write_genbank(recs, sub / "raw.gb")

        reparsed_gff = parse_gff3(sub / "raw.gff", seq_lengths={"ref": 120, "mut": 120})
        assert reparsed_gff["ref"][0].origin_wrapped is False
        reparsed_gb = parse_genbank(sub / "raw.gb")
        assert next(f for f in reparsed_gb[0].features if f.feature_type == "CDS").origin_wrapped is False

        res = align_genomes(recs, reference=recs[0], mafft_bin=mafft)
        _assert_lossless(recs, res.records)
        outs = write_alignment_outputs(
            res,
            recs,
            sub / "aln",
            per_gene_dir=sub / "pg",
            strip_stops=True,
            blocks_bed=sub / "b.bed",
            blocks_tsv=sub / "b.tsv",
            manifest=sub / "m.json",
            qc_tsv=sub / "qc.tsv",
        )
        pg_fa = parse_fasta(sub / "pg" / f"{gname}.fasta")
        pg_aa = (sub / "pg" / f"{gname}.aa.fasta").read_text(encoding="utf-8")
        assert pg_fa[0].seq == orf[:-3]
        assert pg_fa[1].seq == orf_mut[:-3]
        assert "*" not in pg_aa

        for kw in (
            {"manifest_path": outs["manifest"]},
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
            {},
        ):
            rep = validate_alignment(
                outs["fasta"], raw_path=sub / "raw.fa", gff_path=sub / "raw.gff", qc_tsv_path=outs["qc_tsv"], **kw
            )
            assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (tag, kw, rep)
        rep_gbk = validate_alignment(outs["gbk"], qc_tsv_path=outs["qc_tsv"])
        assert rep_gbk["passed"] is True and rep_gbk["overall_consistency_pct"] == 100.0

        # Negative control: 1-nt deletion in exon 1 of mut
        aln_d = _read_fasta_dict(outs["fasta"])
        if strand == 1:
            fs_seq = seq_mut[:20] + seq_mut[21:]
            fs_aln = aln_d["mut"][:20] + "-" + aln_d["mut"][21:]
            fs_subs = [(0, 39), (69, 119)]
        else:
            fs_seq = seq_mut[:100] + seq_mut[101:]
            fs_aln = aln_d["mut"][:100] + "-" + aln_d["mut"][101:]
            fs_subs = [(0, 50), (80, 119)]
        neg_d = tmp_path / f"neg_{tag}"
        neg_d.mkdir()
        neg_raw = [
            recs[0],
            ViralRecord("mut", seq=fs_seq, features=[FeatureSpan("CDS", 0, 119, strand, sub_locations=fs_subs, qualifiers={"gene": [gname]})]),
        ]
        neg_aln = [ViralRecord("ref", seq=aln_d["ref"]), ViralRecord("mut", seq=fs_aln)]
        write_fasta(neg_raw, neg_d / "raw.fa")
        write_gff3(neg_raw, neg_d / "raw.gff")
        write_fasta(neg_aln, neg_d / "aln.fa")
        for kw in (
            {"manifest_path": outs["manifest"]},
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
            {},
        ):
            rep_n = validate_alignment(neg_d / "aln.fa", raw_path=neg_d / "raw.fa", gff_path=neg_d / "raw.gff", **kw)
            assert rep_n["passed"] is False and rep_n["overall_consistency_pct"] < 100.0


def test_t5_iter3_gap2_case4b_unannotated_ref_frameshift_homolog(tmp_path: Path) -> None:
    """
    Iteration 3 Gap 2:
      - In Case 4B (--block-mode union), when reference lacks annotation for an accessory
        locus and carries an unannotated 1-nt frameshift homolog (0 internal stops),
        partitioner sets own_cds_matched=False / tier='LIFTOVER' so aligner repairs the
        frameshift (FRAMESHIFT_REPAIRED) without bogus suffix_cols=2, and all 4 validation
        modes pass at 100.0%.
    """
    mafft = _mafft_bin()
    rng = random.Random(3)
    c1 = _make_orf(rng, 30)
    c2 = _make_orf(rng, 30)
    while True:
        acc = _make_orf(rng, 30)
        acc_fs = acc[:45] + acc[46:]  # 89 nt, 0 internal stops in shifted frame
        if "*" not in translate_dna(acc_fs[:-2], allow_partial=False):
            break
    utr = _dna(rng, 15)
    ref_seq = c1 + utr + acc_fs + utr + c2
    rec1_seq = c1 + utr + acc + utr + c2

    recs = [
        ViralRecord("ref", seq=ref_seq, features=[
            FeatureSpan("CDS", 0, 90, 1, {"gene": ["C1"]}),
            FeatureSpan("CDS", len(ref_seq) - 90, len(ref_seq), 1, {"gene": ["C2"]}),
        ]),
        ViralRecord("rec1", seq=rec1_seq, features=[
            FeatureSpan("CDS", 0, 90, 1, {"gene": ["C1"]}),
            FeatureSpan("CDS", 105, 195, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", len(rec1_seq) - 90, len(rec1_seq), 1, {"gene": ["C2"]}),
        ]),
    ]
    d = tmp_path / "case4b"
    d.mkdir()
    write_fasta(recs, d / "raw.fa")
    write_gff3(recs, d / "raw.gff")
    res = align_genomes(recs, reference=recs[0], block_mode="union", mafft_bin=mafft)
    _assert_lossless(recs, res.records)

    acc_blk = next(b for b in res.blocks if "Acc" in b.name and b.block_type == "CDS")
    assert acc_blk.metrics.get("suffix_cols") == 0
    assert "ref" in (acc_blk.metrics.get("frameshifted_sequences") or [])
    acc_qc_ref = next(q for q in res.qc_records if q["record_id"] == "ref" and "Acc" in q["block_name"])
    assert acc_qc_ref["boundary_source"] == "LIFTOVER"
    assert acc_qc_ref["classification"] == "FRAMESHIFT_REPAIRED"

    outs = write_alignment_outputs(
        res,
        recs,
        d / "aln",
        blocks_bed=d / "b.bed",
        blocks_tsv=d / "b.tsv",
        manifest=d / "m.json",
        qc_tsv=d / "qc.tsv",
    )
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep = validate_alignment(
            outs["fasta"],
            raw_path=d / "raw.fa",
            gff_path=d / "raw.gff",
            qc_tsv_path=outs["qc_tsv"],
            block_mode="union",
            **kw,
        )
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, rep)

    # Negative control: frame-broken rec1 fails across all 4 modes
    aln_d = _read_fasta_dict(outs["fasta"])
    neg_raw = [
        recs[0],
        ViralRecord("rec1", seq=rec1_seq[:150] + rec1_seq[151:], features=[
            FeatureSpan("CDS", 0, 90, 1, {"gene": ["C1"]}),
            FeatureSpan("CDS", 105, 194, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", len(rec1_seq) - 91, len(rec1_seq) - 1, 1, {"gene": ["C2"]}),
        ]),
    ]
    neg_aln = [
        ViralRecord("ref", seq=aln_d["ref"]),
        ViralRecord("rec1", seq=aln_d["rec1"][:150] + "-" + aln_d["rec1"][151:]),
    ]
    nd = tmp_path / "neg_4b"
    nd.mkdir()
    write_fasta(neg_raw, nd / "raw.fa")
    write_gff3(neg_raw, nd / "raw.gff")
    write_fasta(neg_aln, nd / "aln.fa")
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep_n = validate_alignment(
            nd / "aln.fa", raw_path=nd / "raw.fa", gff_path=nd / "raw.gff", block_mode="union", **kw
        )
        assert rep_n["passed"] is False and rep_n["overall_consistency_pct"] < 100.0


def test_t5_iter3_gap3_3p_terminal_core_vs_accessory_orf(tmp_path: Path) -> None:
    """
    Iteration 3 Gap 3:
      - In _match_cds_segments_by_overlap(check_ref_coverage=True), a 3'-terminal accessory
        ORF (Acc) must not steal a stretched 3'-terminal core CDS's Tier-1 match even when
        rec2 has a 3-nt indel in Core1 and only 1 non-ref core carrier (rec1) exists.
    """
    mafft = _mafft_bin()
    rng = random.Random(5803)
    core1 = _make_orf(rng, 40)  # 120 nt
    core1_ins = core1[:60] + "GCT" + core1[60:]  # 123 nt
    acc_tail = _dna(rng, 121)  # Acc overlaps 100..120/123 + 121 nt -> 141 / 144 nt

    recs = [
        ViralRecord("ref", seq=core1, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]})]),
        ViralRecord("rec1", seq=core1 + acc_tail, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 100, 241, 1, {"gene": ["Acc"]}),
        ]),
        ViralRecord("rec2", seq=core1_ins + acc_tail, features=[
            FeatureSpan("CDS", 0, 123, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 100, 244, 1, {"gene": ["Acc"]}),
        ]),
    ]
    blks = GenomePartitioner(
        recs,
        reference=recs[0],
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Acc"],
        mafft_bin=mafft,
    ).build_blocks()
    c1_blk = next(b for b in blks if "Core1" in b.name and b.block_type == "CDS")
    assert c1_blk.seq_coords["rec2"] != (0, 0)
    assert c1_blk.seq_coords["rec2"][1] > 80

    res = align_genomes(
        recs,
        reference=recs[0],
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Acc"],
        mafft_bin=mafft,
    )
    _assert_lossless(recs, res.records)
    outs = write_alignment_outputs(
        res, recs, tmp_path / "aln",
        blocks_bed=tmp_path / "b.bed", blocks_tsv=tmp_path / "b.tsv",
        manifest=tmp_path / "m.json", qc_tsv=tmp_path / "qc.tsv",
    )
    write_fasta(recs, tmp_path / "raw.fa")
    write_gff3(recs, tmp_path / "raw.gff")
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep = validate_alignment(
            outs["fasta"],
            raw_path=tmp_path / "raw.fa",
            gff_path=tmp_path / "raw.gff",
            qc_tsv_path=outs["qc_tsv"],
            block_mode="union",
            overlap_mode="primary",
            priority_genes=["Acc"],
            **kw,
        )
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, rep)


def test_t5_iter3_gap4_nonpartial_terminal_codon_1nt_deletion_rejected(tmp_path: Path) -> None:
    """
    Iteration 3 Gap 4:
      - Negative control: non-partial 1-nt frameshift deletions in the terminal codon
        (...TA- on +1 with is_partial_end=False, -AT... on -1 with is_partial_start=False)
        MUST be rejected across ALL 4 validation modes (manifest, blocks_tsv, blocks_bed, fallback).
      - Positive control: genuinely partial 89-nt CDS (is_partial_end=True on +1,
        is_partial_start=True on -1) passes cleanly.
    """
    rng = random.Random(5804)
    orf = _make_orf(rng, 30)  # 90 nt
    orf_del = orf[:-1]        # 89 nt (...TA)

    for strand in (1, -1):
        sub = tmp_path / f"neg_{strand}"
        sub.mkdir()
        gname = "GPlus" if strand == 1 else "GMinus"
        if strand == 1:
            raw_recs = [
                ViralRecord("ref", seq=orf, features=[FeatureSpan("CDS", 0, 90, 1, qualifiers={"gene": [gname]})]),
                ViralRecord("rec_fs", seq=orf_del, features=[FeatureSpan("CDS", 0, 89, 1, is_partial_end=False, qualifiers={"gene": [gname]})]),
            ]
            aln_recs = [ViralRecord("ref", seq=orf), ViralRecord("rec_fs", seq=orf_del + "-")]
        else:
            raw_recs = [
                ViralRecord("ref", seq=reverse_complement(orf), features=[FeatureSpan("CDS", 0, 90, -1, qualifiers={"gene": [gname]})]),
                ViralRecord("rec_fs", seq=reverse_complement(orf_del), features=[FeatureSpan("CDS", 0, 89, -1, is_partial_start=False, qualifiers={"gene": [gname]})]),
            ]
            aln_recs = [ViralRecord("ref", seq=reverse_complement(orf)), ViralRecord("rec_fs", seq="-" + reverse_complement(orf_del))]

        write_fasta(raw_recs, sub / "raw.fa")
        write_gff3(raw_recs, sub / "raw.gff")
        write_fasta(aln_recs, sub / "aln.fa")
        bname = f"CDS_{gname}_0_90"
        (sub / "b.tsv").write_text(
            "block_name\tblock_type\tstrand\tref_start\tref_end\taln_start\taln_end\tprefix_cols\tsuffix_cols\tpriority_gene\tcodon_fallback\n"
            f"{bname}\tCDS\t{strand}\t0\t90\t0\t90\t0\t0\t{gname}\t\n",
            encoding="utf-8",
        )
        (sub / "b.bed").write_text(
            f"ref\t0\t90\t{bname}\t0\t{'+' if strand == 1 else '-'}\tCDS\t{gname}\t.\n",
            encoding="utf-8",
        )
        (sub / "m.json").write_text(
            json.dumps({
                "reference_id": "ref",
                "block_mode": "reference",
                "blocks": [{
                    "block_name": bname,
                    "block_type": "CDS",
                    "strand": strand,
                    "ref_start": 0,
                    "ref_end": 90,
                    "aln_start": 0,
                    "aln_end": 90,
                    "prefix_cols": 0,
                    "suffix_cols": 0,
                    "priority_gene": gname,
                }],
            }),
            encoding="utf-8",
        )
        for kw in (
            {"manifest_path": sub / "m.json"},
            {"blocks_tsv_path": sub / "b.tsv"},
            {"blocks_bed_path": sub / "b.bed"},
            {},
        ):
            rep = validate_alignment(sub / "aln.fa", raw_path=sub / "raw.fa", gff_path=sub / "raw.gff", **kw)
            assert rep["passed"] is False, f"strand={strand}, kw={kw}: {rep}"
            assert rep["overall_consistency_pct"] < 100.0

    # Positive control: genuinely 3'-partial 89-nt CDS passes
    pos_d = tmp_path / "pos_partial"
    pos_d.mkdir()
    pos_raw = [
        ViralRecord("ref", seq=orf, features=[FeatureSpan("CDS", 0, 90, 1, qualifiers={"gene": ["GP"]})]),
        ViralRecord("rec_part", seq=orf_del, features=[FeatureSpan("CDS", 0, 89, 1, is_partial_end=True, qualifiers={"gene": ["GP"]})]),
    ]
    pos_aln = [ViralRecord("ref", seq=orf), ViralRecord("rec_part", seq=orf_del + "-")]
    write_fasta(pos_raw, pos_d / "raw.fa")
    write_gff3(pos_raw, pos_d / "raw.gff")
    write_fasta(pos_aln, pos_d / "aln.fa")
    rep_pos = validate_alignment(pos_d / "aln.fa", raw_path=pos_d / "raw.fa", gff_path=pos_d / "raw.gff")
    assert rep_pos["passed"] is True and rep_pos["overall_consistency_pct"] == 100.0


def test_t5_iter3_gap5_per_gene_msa_partial_phase_unannotated_carrier_and_minus_rna_u(tmp_path: Path) -> None:
    """
    Iteration 3 Gap 5 + stitcher -1 RNA U caveat:
      - In write_per_gene_msas, when f_r is None and seed_f has phase in (1, 2),
        r's effective 5' phase is computed from alignment columns against seed_f
        so leading gaps before r's start codon do NOT chop seed_f.phase bases off r.
      - On -1 strand RNA 'U' genes, write_per_gene_msas preserves 'U' accurately.
    """
    mafft = _mafft_bin()
    rng = random.Random(5805)
    gpart = _make_orf(rng, 22)  # 66 nt
    gother = _make_orf(rng, 20)
    recs = [
        ViralRecord("ref", seq="G" + gpart + gother, features=[
            FeatureSpan("CDS", 0, 67, 1, phase=1, is_partial_start=True, qualifiers={"gene": ["GPart"]}),
            FeatureSpan("CDS", 67, 127, 1, qualifiers={"gene": ["GOther"]}),
        ]),
        ViralRecord("r2", seq=_mutate_synonymous(rng, gpart[:-3]) + "TAA" + gother, features=[
            FeatureSpan("CDS", 66, 126, 1, qualifiers={"gene": ["GOther"]}),
        ]),
    ]
    d1 = tmp_path / "pg_ph1"
    d1.mkdir()
    res = align_genomes(recs, reference=recs[0], mafft_bin=mafft)
    write_alignment_outputs(res, recs, d1 / "aln", per_gene_dir=d1 / "pg", strip_stops=True)
    gp_fa = _read_fasta_dict(d1 / "pg" / "GPart.fasta")
    gp_aa = _read_fasta_dict(d1 / "pg" / "GPart.aa.fasta")
    assert gp_fa["ref"].startswith("ATG") and gp_fa["r2"].startswith("ATG")
    assert "X" not in gp_aa["r2"] and "*" not in gp_aa["r2"] and len(gp_aa["ref"]) == len(gp_aa["r2"])

    # -1 strand RNA 'U' per-gene extraction preserves 'U' and translates without internal stops
    orf_u = _make_orf(rng, 24)
    ref_m_u = reverse_complement(orf_u).replace("T", "U")
    q_m_u = reverse_complement(_mutate_synonymous(rng, orf_u[:-3]) + "TAA").replace("T", "U")
    recs_u = [
        ViralRecord("ref_u", seq=ref_m_u, features=[FeatureSpan("CDS", 0, len(ref_m_u), -1, qualifiers={"gene": ["GMU"]})]),
        ViralRecord("q_u", seq=q_m_u, features=[FeatureSpan("CDS", 0, len(q_m_u), -1, qualifiers={"gene": ["GMU"]})]),
    ]
    d2 = tmp_path / "pg_minus_u"
    d2.mkdir()
    res_u = align_genomes(recs_u, reference=recs_u[0], mafft_bin=mafft)
    write_alignment_outputs(res_u, recs_u, d2 / "aln", per_gene_dir=d2 / "pg", strip_stops=True)
    gmu_fa = _read_fasta_dict(d2 / "pg" / "GMU.fasta")
    gmu_aa = _read_fasta_dict(d2 / "pg" / "GMU.aa.fasta")
    assert "U" in gmu_fa["ref_u"] and "T" not in gmu_fa["ref_u"]
    assert gmu_fa["ref_u"] == orf_u[:-3].replace("T", "U")
    assert "*" not in gmu_aa["ref_u"] and "*" not in gmu_aa["q_u"]


def test_t5_iter3_gap6_fallback_qc_tsv_case4_edge_insertion_gbk_and_diff_ref(tmp_path: Path) -> None:
    """
    Iteration 3 Gap 6:
      - Fallback validation with --qc-tsv must map qc_rows_meta (seq_start..seq_end)
        into alignment-span QC before _infer_blocks_from_cds so both .gbk (r2a is None)
        and differing-reference (r2a) fallback paths pass at 100.0% when DEGRADED records
        carry Case-4 edge insertions.
      - Negative control: omitting --qc-tsv on the same DEGRADED Case-4 edge insertion fails.
    """
    mafft = _mafft_bin()
    rng = random.Random(5806)
    orf = _make_orf(rng, 30)  # 90 nt
    part = "GT" + orf         # 92 nt, phase=2
    deg = "G" + "A" + "T" + ("N" * 48) + orf[48:]  # 93 nt, >=50% N -> DEGRADED, 1-nt ins in 2-nt 5'-partial edge

    # 6A: .gbk (r2a is None) fallback with --qc-tsv
    recs_a = [
        ViralRecord("ref", seq=part, features=[FeatureSpan("CDS", 0, 92, 1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
        ViralRecord("rec2", seq="GT" + _mutate_synonymous(rng, orf[:-3]) + "TAA", features=[FeatureSpan("CDS", 0, 92, 1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
        ViralRecord("rec_deg", seq=deg, features=[FeatureSpan("CDS", 0, len(deg), 1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
    ]
    da = tmp_path / "gbk_fb"
    da.mkdir()
    res_a = align_genomes(recs_a, reference=recs_a[0], mafft_bin=mafft)
    assert {r["record_id"]: r["classification"] for r in res_a.qc_records}["rec_deg"] == "DEGRADED"
    outs_a = write_alignment_outputs(res_a, recs_a, da / "aln", qc_tsv=da / "qc.tsv")
    rep_gbk = validate_alignment(outs_a["gbk"], qc_tsv_path=outs_a["qc_tsv"])
    assert rep_gbk["passed"] is True and rep_gbk["overall_consistency_pct"] == 100.0, rep_gbk

    # 6B: Differing-reference (r2a) fallback with --qc-tsv
    utr15 = _dna(rng, 15)
    utr60 = _dna(rng, 45) + utr15
    recs_b = [
        ViralRecord("aligner_ref", seq=utr15 + part, features=[FeatureSpan("CDS", 15, 107, 1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
        ViralRecord("longer_ref", seq=utr60 + "GT" + _mutate_synonymous(rng, orf[:-3]) + "TAA", features=[FeatureSpan("CDS", 60, 152, 1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
        ViralRecord("rec_deg", seq=utr15 + deg, features=[FeatureSpan("CDS", 15, 15 + len(deg), 1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
    ]
    db = tmp_path / "diffref_fb"
    db.mkdir()
    res_b = align_genomes(recs_b, reference=recs_b[0], mafft_bin=mafft)
    assert {r["record_id"]: r["classification"] for r in res_b.qc_records}["rec_deg"] == "DEGRADED"
    outs_b = write_alignment_outputs(res_b, recs_b, db / "aln", qc_tsv=db / "qc.tsv")

    raw_dr = [
        ViralRecord("aligner_ref", seq=recs_b[0].seq, features=[]),
        recs_b[1],
        recs_b[2],
    ]
    write_fasta(raw_dr, db / "raw_dr.fa")
    write_gff3(raw_dr, db / "raw_dr.gff")
    rep_dr = validate_alignment(
        outs_b["fasta"], raw_path=db / "raw_dr.fa", gff_path=db / "raw_dr.gff", qc_tsv_path=outs_b["qc_tsv"]
    )
    assert rep_dr["passed"] is True and rep_dr["overall_consistency_pct"] == 100.0, rep_dr


def test_t5_iter3_gap7_minus_strand_rna_u_and_macse_shifted_5p_prefix(tmp_path: Path) -> None:
    """
    Iteration 3 Gap 7 + MACSE shifted_5p_prefixes caveat:
      - Minus-strand (strand == -1) CDS alignment preserves pure-U, overrun + refine_boundaries,
        and mixed T/U RNA sequences bit-for-bit (100% lossless and 100.0% validation).
      - MACSE backend on a cohort with shifted_5p_prefixes strips the 1-2 nt leading partial
        bases before sending to MACSE so MACSE receives frame-0 coding sequence, then restores
        them losslessly.
    """
    mafft = _mafft_bin()
    rng = random.Random(5807)
    orf = _make_orf(rng, 20)  # 60 nt
    ref_u = reverse_complement(orf).replace("T", "U")
    qry_u = reverse_complement(_mutate_synonymous(rng, orf[:-3]) + "TAA").replace("T", "U")

    # 7A: pure-U minus-strand CDS
    recs_a = [
        ViralRecord("ref_u", seq=ref_u, features=[FeatureSpan("CDS", 0, len(ref_u), -1, qualifiers={"gene": ["G7"]})]),
        ViralRecord("qry_u", seq=qry_u, features=[FeatureSpan("CDS", 0, len(qry_u), -1, qualifiers={"gene": ["G7"]})]),
    ]
    res_a = align_genomes(recs_a, reference=recs_a[0], mafft_bin=mafft)
    _assert_lossless(recs_a, res_a.records)

    # 7B: pure-U minus-strand CDS overrun + refine_boundaries=True + 4-mode validate
    utr_u = _dna(rng, 12).replace("T", "U")
    recs_b = [
        ViralRecord("ref_u", seq=utr_u + ref_u, features=[FeatureSpan("CDS", 12, 12 + len(ref_u), -1, qualifiers={"gene": ["G7"]})]),
        ViralRecord("qry_u", seq=utr_u + qry_u, features=[]),
    ]
    db = tmp_path / "u_refine"
    db.mkdir()
    write_fasta(recs_b, db / "raw.fa")
    write_gff3(recs_b, db / "raw.gff")
    res_b = align_genomes(recs_b, reference=recs_b[0], refine_boundaries=True, mafft_bin=mafft)
    _assert_lossless(recs_b, res_b.records)
    outs_b = write_alignment_outputs(
        res_b, recs_b, db / "aln",
        blocks_bed=db / "b.bed", blocks_tsv=db / "b.tsv", manifest=db / "m.json", qc_tsv=db / "qc.tsv",
    )
    for kw in (
        {"manifest_path": outs_b["manifest"]},
        {"blocks_tsv_path": outs_b["blocks_tsv"]},
        {"blocks_bed_path": outs_b["blocks_bed"]},
        {},
    ):
        rep = validate_alignment(outs_b["fasta"], raw_path=db / "raw.fa", gff_path=db / "raw.gff", qc_tsv_path=outs_b["qc_tsv"], **kw)
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, rep)

    # 7C: mixed T/U minus-strand CDS
    mix_chars = list(ref_u)
    for idx_m in range(0, len(mix_chars), 5):
        if mix_chars[idx_m] == "U":
            mix_chars[idx_m] = "T"
    ref_mix = "".join(mix_chars)
    recs_c = [
        ViralRecord("ref_mix", seq=ref_mix, features=[FeatureSpan("CDS", 0, len(ref_mix), -1, qualifiers={"gene": ["G7"]})]),
        ViralRecord("qry_u", seq=qry_u, features=[FeatureSpan("CDS", 0, len(qry_u), -1, qualifiers={"gene": ["G7"]})]),
    ]
    res_c = align_genomes(recs_c, reference=recs_c[0], mafft_bin=mafft)
    _assert_lossless(recs_c, res_c.records)

    # 7D: MACSE backend with shifted_5p_prefixes (2-nt 5'-partial prefix + leading codon gap)
    bin_dir = tmp_path / "macse_bin"
    bin_dir.mkdir()
    log_file = tmp_path / "macse_inputs.json"
    macse_spy = bin_dir / "macse"
    macse_spy.write_text(
        f"""#!{sys.executable}
import json, sys
from pathlib import Path
argv = sys.argv[1:]
opts = {{argv[i]: argv[i+1] for i in range(0, len(argv)-1, 2) if argv[i].startswith("-")}}
seq_text = Path(opts["-seq"]).read_text(encoding="utf-8")
seqs = {{}}
cur = None
for ln in seq_text.splitlines():
    if ln.startswith(">"):
        cur = ln[1:].split()[0]
        seqs[cur] = []
    elif cur is not None:
        seqs[cur].append(ln.strip())
seqs = {{k: "".join(v) for k, v in seqs.items()}}
Path({repr(str(log_file))}).write_text(json.dumps(seqs), encoding="utf-8")
# Simple stub: emit seqs aligned via mafft or simple padding with '!' on fs
import subprocess
with open(opts["-seq"], "r") as fin:
    proc = subprocess.run([{repr(mafft)}, "--quiet", "--nuc", opts["-seq"]], capture_output=True, text=True, check=True)
Path(opts["-out_NT"]).write_text(proc.stdout, encoding="utf-8")
Path(opts["-out_AA"]).write_text("", encoding="utf-8")
""",
        encoding="utf-8",
    )
    os.chmod(macse_spy, os.stat(macse_spy).st_mode | stat.S_IEXEC)

    orf_full = _make_orf(rng, 25)
    orf_part = "GC" + _mutate_synonymous(rng, orf_full[3:-3]) + "TAA"  # shifted_5p_prefix="GC", starts at codon 1
    orf_fs = _mutate_synonymous(rng, orf_full[:30]) + orf_full[31:]   # 1-nt frameshift
    recs_m = [
        ViralRecord("ref", seq=orf_full, features=[FeatureSpan("CDS", 0, len(orf_full), 1, qualifiers={"gene": ["GM"]})]),
        ViralRecord("part", seq=orf_part, features=[FeatureSpan("CDS", 0, len(orf_part), 1, phase=2, is_partial_start=True, qualifiers={"gene": ["GM"]})]),
        ViralRecord("fs", seq=orf_fs, features=[FeatureSpan("CDS", 0, len(orf_fs), 1, qualifiers={"gene": ["GM"]})]),
    ]
    res_m = align_genomes(
        recs_m,
        reference=recs_m[0],
        frameshift_backend="macse",
        macse_bin=str(macse_spy),
        mafft_bin=mafft,
    )
    _assert_lossless(recs_m, res_m.records)
    logged_macse = json.loads(log_file.read_text(encoding="utf-8"))
    # part must be sent to MACSE in frame 0 (mod 3, starting at codon 1 without leading "GC")
    assert len(logged_macse["part"]) % 3 == 0 and logged_macse["part"] == orf_part[2:]


def test_t5_iter3_gap8_auto_orient_tertiary_mafft_rna_u(tmp_path: Path) -> None:
    """
    Iteration 3 Gap 8:
      - _should_flip_record tertiary MAFFT fallback must normalize U->T via ref_norm/q_norm
        so divergent short RNA 'U' contigs yield identical orientation decisions to DNA 'T'.
    """
    mafft = _mafft_bin()
    ref_dna = "GTCATGTTTTATACTGCATGTT"
    q_dna = "AAGATTCACTAGAAGACGTGTC"
    ref_rna = ref_dna.replace("T", "U")
    q_rna = q_dna.replace("T", "U")

    assert _should_flip_record(ViralRecord("r", seq=ref_dna), ViralRecord("q", seq=q_dna), mafft_bin=mafft) is True
    assert _should_flip_record(ViralRecord("r", seq=ref_rna), ViralRecord("q", seq=q_rna), mafft_bin=mafft) is True
    assert _should_flip_record(
        ViralRecord("r", seq=ref_rna),
        ViralRecord("q", seq=reverse_complement(q_dna).replace("T", "U")),
        mafft_bin=mafft,
    ) is False


def test_t5_iter3b_finding1_circular_gff3_and_gbk_4mode_validation(tmp_path: Path) -> None:
    """
    Iteration 3b Finding 1:
      - Circular GFF3 alignments (+1 and -1 strands, including rot=401 non-mod-3 segments)
        propagate `circular` through parse_gff3, write_genbank LOCUS, and validate_alignment
        (auto-detected via manifest/GBK/GFF3 and explicit `--circular`) across all 4 modes + .gbk.
      - Negative control: 1-nt frameshift inside an origin-wrapped CDS fails across all 4 modes.
    """
    from smart_align import load_input_records

    mafft = _mafft_bin()
    rng = random.Random(316)
    pad1 = _dna(rng, 250)
    pad2 = _dna(rng, 250)
    orf = _make_orf(rng, 100)  # 300 nt
    canon = pad1 + "GC" + orf + pad2  # 802 bp, 2-bp partial prefix at 5'
    L = len(canon)
    orf_del = orf[:180] + orf[183:]
    q_canon = pad1 + "GC" + orf_del + pad2  # 799 bp

    ref_plus = canon[400:] + canon[:400]
    q_plus = q_canon[400:] + q_canon[:400]
    rc_canon = reverse_complement(canon)
    rc_q_canon = reverse_complement(q_canon)
    ref_minus_400 = rc_canon[400:] + rc_canon[:400]
    q_minus_400 = rc_q_canon[397:] + rc_q_canon[:397]
    ref_minus_401 = rc_canon[401:] + rc_canon[:401]
    q_minus_401 = rc_q_canon[398:] + rc_q_canon[:398]

    for tag, rseq, qseq, strand, p1_e, p2_s, ph2 in (
        ("plus_400", ref_plus, q_plus, "+", 152, 653, "2"),
        ("minus_400", ref_minus_400, q_minus_400, "-", 152, 653, "0"),
        ("minus_401", ref_minus_401, q_minus_401, "-", 151, 652, "1"),
    ):
        d = tmp_path / tag
        d.mkdir()
        fa = d / "raw.fa"
        gff = d / "raw.gff"
        fa.write_text(f">ref\n{rseq}\n>q\n{qseq}\n", encoding="utf-8")
        gff.write_text(
            "##gff-version 3\n"
            f"##sequence-region ref 1 {L}\n"
            f"##sequence-region q 1 {len(qseq)}\n"
            f"ref\tsrc\tCDS\t1\t{p1_e}\t.\t{strand}\t2\tID=c1;gene=Wrap\n"
            f"ref\tsrc\tCDS\t{p2_s}\t{L}\t.\t{strand}\t{ph2}\tID=c1;gene=Wrap\n"
            f"q\tsrc\tCDS\t1\t{p1_e}\t.\t{strand}\t2\tID=c2;gene=Wrap\n"
            f"q\tsrc\tCDS\t{p2_s}\t{len(qseq)}\t.\t{strand}\t{ph2}\tID=c2;gene=Wrap\n",
            encoding="utf-8",
        )
        parsed = parse_gff3(gff, seq_lengths={"ref": L, "q": len(qseq)}, circular=True)
        assert parsed["ref"][0].origin_wrapped is True
        assert parsed["ref"][0].phase == 2

        recs, ref = load_input_records(fa, gff_file=gff, reference_id="ref", circular=True)
        res = align_genomes(recs, reference=ref, circular=True, mafft_bin=mafft, threads=1)
        _assert_lossless(recs, res.records)
        outs = write_alignment_outputs(
            res,
            recs,
            d / "aln",
            blocks_tsv=d / "b.tsv",
            blocks_bed=d / "b.bed",
            manifest=d / "m.json",
            qc_tsv=d / "qc.tsv",
        )
        first_locus = outs["gbk"].read_text(encoding="utf-8").splitlines()[0]
        assert "circular" in first_locus.lower().split()

        for kw in (
            {"manifest_path": outs["manifest"]},
            {"blocks_tsv_path": outs["blocks_tsv"]},
            {"blocks_bed_path": outs["blocks_bed"]},
            {},
        ):
            rep = validate_alignment(
                outs["fasta"], raw_path=fa, gff_path=gff, qc_tsv_path=outs["qc_tsv"], **kw
            )
            assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (tag, kw, rep)

        rep_gbk = validate_alignment(outs["gbk"], qc_tsv_path=outs["qc_tsv"])
        assert rep_gbk["passed"] is True and rep_gbk["overall_consistency_pct"] == 100.0, (tag, rep_gbk)

        rc_cli = validate_cli([
            str(outs["fasta"]),
            "--raw", str(fa),
            "--gff", str(gff),
            "--qc-tsv", str(outs["qc_tsv"]),
            "--circular",
        ])
        assert rc_cli == 0

    # Unwrapped query rotated by align_genomes(..., circular=True) passes manifest validation
    d_unw = tmp_path / "unw_rot"
    d_unw.mkdir()
    fa_u = d_unw / "raw.fa"
    gff_u = d_unw / "raw.gff"
    fa_u.write_text(f">ref_m\n{ref_minus_400}\n>q_unw\n{reverse_complement(q_canon)}\n", encoding="utf-8")
    gff_u.write_text(
        "##gff-version 3\n"
        f"##sequence-region ref_m 1 {L}\n"
        f"ref_m\tsrc\tCDS\t1\t152\t.\t-\t2\tID=c1;gene=WrapM\n"
        f"ref_m\tsrc\tCDS\t653\t{L}\t.\t-\t0\tID=c1;gene=WrapM\n",
        encoding="utf-8",
    )
    recs_u, ref_u = load_input_records(fa_u, gff_file=gff_u, reference_id="ref_m", circular=True)
    res_u = align_genomes(recs_u, reference=ref_u, circular=True, mafft_bin=mafft, threads=1)
    outs_u = write_alignment_outputs(res_u, recs_u, d_unw / "aln", manifest=d_unw / "m.json", qc_tsv=d_unw / "qc.tsv")
    rep_u = validate_alignment(outs_u["fasta"], raw_path=fa_u, gff_path=gff_u, manifest_path=outs_u["manifest"], qc_tsv_path=outs_u["qc_tsv"])
    assert rep_u["passed"] is True and rep_u["overall_consistency_pct"] == 100.0

    # Negative control: 1-nt frameshift in wrapped CDS fails all 4 modes
    d_neg = tmp_path / "neg_wrap"
    d_neg.mkdir()
    d_base = tmp_path / "plus_400"
    aln_d = _read_fasta_dict(d_base / "aln.fasta")
    q_fs_seq = q_plus[:40] + q_plus[41:]
    q_fs_aln = aln_d["q"][:40] + "-" + aln_d["q"][41:]
    write_fasta([ViralRecord("ref", seq=ref_plus), ViralRecord("q", seq=q_fs_seq)], d_neg / "raw.fa")
    (d_neg / "raw.gff").write_text(
        "##gff-version 3\n"
        f"##sequence-region ref 1 {L}\n"
        f"##sequence-region q 1 {len(q_fs_seq)}\n"
        "ref\tsrc\tCDS\t1\t152\t.\t+\t2\tID=c1;gene=Wrap\n"
        f"ref\tsrc\tCDS\t653\t{L}\t.\t+\t2\tID=c1;gene=Wrap\n"
        "q\tsrc\tCDS\t1\t151\t.\t+\t2\tID=c2;gene=Wrap\n"
        f"q\tsrc\tCDS\t652\t{len(q_fs_seq)}\t.\t+\t2\tID=c2;gene=Wrap\n",
        encoding="utf-8",
    )
    write_fasta([ViralRecord("ref", seq=aln_d["ref"]), ViralRecord("q", seq=q_fs_aln)], d_neg / "aln.fa")
    for kw in (
        {"manifest_path": d_base / "m.json"},
        {"blocks_tsv_path": d_base / "b.tsv"},
        {"blocks_bed_path": d_base / "b.bed"},
        {},
    ):
        rep_n = validate_alignment(
            d_neg / "aln.fa", raw_path=d_neg / "raw.fa", gff_path=d_neg / "raw.gff", circular=True, **kw
        )
        assert rep_n["passed"] is False and rep_n["overall_consistency_pct"] < 100.0


def test_t5_iter3b_finding2_union_primary_core_vs_overlapping_3p_acc(tmp_path: Path) -> None:
    """
    Iteration 3b Finding 2:
      - In _match_cds_segments_by_overlap(check_ref_coverage=True), a >=45%-overlapping
        3'-terminal accessory ORF (Core1 0..120, Acc 40..170 / 41..170) must NOT steal Core1's
        Tier-1 match via stretched (ls, le) Jaccard. Core1 stays INTACT and Acc is retained as
        a separate union block.
    """
    mafft = _mafft_bin()
    rng = random.Random(5902)
    # Build Core1 (120 nt) such that frame +2 starting at pos 41 (41..120, 79 nt) is stop-free
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    core_codons = ["ATG"] + [rng.choice(safe) for _ in range(38)] + ["TAA"]
    core_codons[13] = "GCA"
    core_codons[14] = "TGG"
    core1 = "".join(core_codons)
    assert len(core1) == 120
    # 50-nt 3' tail completes Acc (41..170 = 129 nt = 43 codons, ending with TAA)
    acc_tail = "AA" + "".join(rng.choice(safe) for _ in range(15)) + "TAA"
    assert len(acc_tail) == 50

    recs = [
        ViralRecord("ref", seq=core1, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]})]),
        ViralRecord(
            "rec1",
            seq=core1 + acc_tail,
            features=[
                FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 41, 170, 1, {"gene": ["Acc"]}),
            ],
        ),
    ]
    blks = GenomePartitioner(
        recs,
        reference=recs[0],
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Acc"],
        mafft_bin=mafft,
    ).build_blocks()
    c1_blk = next(b for b in blks if "Core1" in b.name and b.block_type == "CDS")
    assert c1_blk.seq_coords["rec1"] == (0, 41)
    assert any("Acc" in b.name for b in blks)

    res = align_genomes(
        recs,
        reference=recs[0],
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Acc"],
        mafft_bin=mafft,
    )
    _assert_lossless(recs, res.records)
    core_qc = [q for q in res.qc_records if q["record_id"] == "rec1" and "Core1" in q["block_name"]]
    assert core_qc and all(q["classification"] == "INTACT" for q in core_qc)
    assert any("Acc" in b.name for b in res.blocks)

    # Also verify exact 40..170 geometry keeps CDS_Core1_0_40 INTACT and retains Acc union block
    recs_40 = [
        ViralRecord("ref", seq=core1, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]})]),
        ViralRecord(
            "rec1",
            seq=core1 + acc_tail,
            features=[
                FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 40, 170, 1, {"gene": ["Acc"]}),
            ],
        ),
    ]
    res_40 = align_genomes(
        recs_40,
        reference=recs_40[0],
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["Acc"],
        mafft_bin=mafft,
    )
    _assert_lossless(recs_40, res_40.records)
    c1_40_qc = next(q for q in res_40.qc_records if q["record_id"] == "rec1" and q["block_name"] == "CDS_Core1_0_40")
    assert c1_40_qc["classification"] == "INTACT"
    assert any("Acc" in b.name for b in res_40.blocks)

    write_fasta(recs, tmp_path / "raw.fa")
    write_gff3(recs, tmp_path / "raw.gff")
    outs = write_alignment_outputs(
        res,
        recs,
        tmp_path / "aln",
        blocks_bed=tmp_path / "b.bed",
        blocks_tsv=tmp_path / "b.tsv",
        manifest=tmp_path / "m.json",
        qc_tsv=tmp_path / "qc.tsv",
    )
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep = validate_alignment(
            outs["fasta"],
            raw_path=tmp_path / "raw.fa",
            gff_path=tmp_path / "raw.gff",
            qc_tsv_path=outs["qc_tsv"],
            block_mode="union",
            overlap_mode="primary",
            priority_genes=["Acc"],
            **kw,
        )
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, rep)


def test_t5_iter3b_finding3_macse_placed_5p_prefixes_n_lead_gaps_lt_spfx(tmp_path: Path) -> None:
    """
    Iteration 3b Finding 3:
      - When n_lead_gaps < len(spfx), spfx is placed into prefixes[k] rather than aligned_body[k];
        only `placed_5p_prefixes` may be passed to _repair_frameshifts_macse so aligned_body[k]
        starting with the same bases as spfx (e.g. spfx="AT" before "ATG...") is never stripped.
    """
    mafft = _mafft_bin()
    log_file = tmp_path / "macse_inputs.json"
    macse_spy = tmp_path / "macse"
    macse_spy.write_text(
        f"""#!{sys.executable}
import json, subprocess, sys
from pathlib import Path
argv = sys.argv[1:]
opts = {{argv[i]: argv[i+1] for i in range(0, len(argv)-1, 2) if argv[i].startswith("-")}}
seq_text = Path(opts["-seq"]).read_text(encoding="utf-8")
seqs, cur = {{}}, None
for ln in seq_text.splitlines():
    if ln.startswith(">"):
        cur = ln[1:].split()[0]
        seqs[cur] = []
    elif cur is not None:
        seqs[cur].append(ln.strip())
Path({repr(str(log_file))}).write_text(json.dumps({{k: "".join(v) for k, v in seqs.items()}}), encoding="utf-8")
proc = subprocess.run([{repr(mafft)}, "--quiet", "--nuc", opts["-seq"]], capture_output=True, text=True, check=True)
Path(opts["-out_NT"]).write_text(proc.stdout, encoding="utf-8")
Path(opts["-out_AA"]).write_text("", encoding="utf-8")
""",
        encoding="utf-8",
    )
    os.chmod(macse_spy, os.stat(macse_spy).st_mode | stat.S_IEXEC)

    rng = random.Random(5903)
    orf_full = _make_orf(rng, 25)  # starts with "ATG..."
    assert orf_full.startswith("ATG")
    part_seq = "AT" + orf_full  # unannotated, so spfx="AT", n_lead_gaps=0 < 2, aligned_body["part"]=orf_full
    orf_fs = orf_full[:30] + orf_full[31:]
    recs = [
        ViralRecord("ref", seq=orf_full, features=[FeatureSpan("CDS", 0, len(orf_full), 1, qualifiers={"gene": ["GM"]})]),
        ViralRecord("part", seq=part_seq, features=[]),
        ViralRecord("fs", seq=orf_fs, features=[FeatureSpan("CDS", 0, len(orf_fs), 1, qualifiers={"gene": ["GM"]})]),
    ]
    res = align_genomes(
        recs,
        reference=recs[0],
        frameshift_backend="macse",
        macse_bin=str(macse_spy),
        mafft_bin=mafft,
    )
    _assert_lossless(recs, res.records)
    logged = json.loads(log_file.read_text(encoding="utf-8"))
    assert len(logged["part"]) % 3 == 0
    assert logged["part"] == orf_full


def test_t5_iter4_bug1_reference_mode_core_vs_overlapping_3p_acc(tmp_path: Path) -> None:
    """
    R4-C1 Bug 1:
      - In default block_mode="reference", _detect_split_gene_spans and _match_cds_segments_by_overlap
        must use check_ref_coverage=True so a 3'-overlapping accessory ORF (Acc 31..170 or 41..170)
        cannot hijack an intact core CDS (Core1 0..120) into FRAMESHIFT_REPAIRED or OWN_CDS_SPLIT/DEGRADED.
      - Positive control: genuine split-gene WPDV NC_026811 GP4+GP5 remains OWN_CDS_SPLIT / DEGRADED.
      - Negative control: 1-nt frameshift in Core1 fails 4-mode validation.
    """
    mafft = _mafft_bin()
    rng = random.Random(6001)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    core_codons = ["ATG"] + [rng.choice(safe) for _ in range(38)] + ["TAA"]
    core1 = "".join(core_codons)
    assert len(core1) == 120
    acc_tail = "AA" + "".join(rng.choice(safe) for _ in range(15)) + "TAA"

    for acc_start, tag in ((31, "acc31"), (41, "acc41")):
        recs = [
            ViralRecord("ref", seq=core1, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]})]),
            ViralRecord(
                "rec1",
                seq=core1 + acc_tail,
                features=[
                    FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
                    FeatureSpan("CDS", acc_start, 170, 1, {"gene": ["Acc"]}),
                ],
            ),
        ]
        blks = GenomePartitioner(recs, reference=recs[0], block_mode="reference", mafft_bin=mafft).build_blocks()
        c1_blk = next(b for b in blks if b.block_type == "CDS" and "Core1" in b.name)
        assert c1_blk.seq_frames["rec1"] == 0, tag
        assert c1_blk.metadata["boundary_info"]["rec1"]["matched_gene"] == "Core1"
        assert c1_blk.metadata["boundary_info"]["rec1"]["tier"] == "OWN_CDS"
        assert c1_blk.metadata["boundary_info"]["rec1"]["own_start"] == 0
        assert c1_blk.metadata["boundary_info"]["rec1"]["own_end"] == 120

        res = align_genomes(recs, reference=recs[0], block_mode="reference", mafft_bin=mafft)
        _assert_lossless(recs, res.records)
        qc_rec1 = next(q for q in res.qc_records if q["record_id"] == "rec1" and "Core1" in q["block_name"])
        assert qc_rec1["boundary_source"] == "OWN_CDS"
        assert qc_rec1["frameshift_count"] == 0

        # When ref also has a downstream block (Core2), rec1's Core1 span is exact (0, 120) and INTACT
        core2 = _make_orf(rng, 30)
        recs_with_c2 = [
            ViralRecord("ref", seq=core1 + core2, features=[
                FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 120, 210, 1, {"gene": ["Core2"]}),
            ]),
            ViralRecord("rec1", seq=core1 + acc_tail + core2, features=[
                FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", acc_start, 170, 1, {"gene": ["Acc"]}),
                FeatureSpan("CDS", 170, 260, 1, {"gene": ["Core2"]}),
            ]),
        ]
        res2 = align_genomes(recs_with_c2, reference=recs_with_c2[0], block_mode="reference", mafft_bin=mafft)
        _assert_lossless(recs_with_c2, res2.records)
        qc2 = next(q for q in res2.qc_records if q["record_id"] == "rec1" and "Core1" in q["block_name"])
        assert (qc2["seq_start"], qc2["seq_end"]) == (0, 120), tag
        assert qc2["classification"] == "INTACT"
        assert qc2["frameshift_count"] == 0

    # Genuine split-gene positive control on WPDV.gb (NC_026811 GP4+GP5)
    wpdv_path = Path(__file__).resolve().parents[1] / "examples" / "public" / "WPDV.gb"
    wpdv_recs = parse_genbank(wpdv_path)
    wpdv_blks = GenomePartitioner(wpdv_recs, block_mode="reference", mafft_bin=mafft).build_blocks()
    gp4_blk = next(b for b in wpdv_blks if b.name.startswith("CDS_GP4_"))
    assert gp4_blk.metadata["boundary_info"]["NC_026811"]["tier"] == "OWN_CDS_SPLIT"
    assert gp4_blk.metadata["boundary_info"]["NC_026811"]["is_split_gene"] is True

    # Negative control: 1-nt deletion in rec1 Core1 fails validation
    d_neg = tmp_path / "neg_b1"
    d_neg.mkdir()
    core1_fs = core1[:50] + core1[51:]
    neg_raw = [
        ViralRecord("ref", seq=core1, features=[FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]})]),
        ViralRecord(
            "rec1",
            seq=core1_fs + acc_tail,
            features=[
                FeatureSpan("CDS", 0, 119, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 40, 169, 1, {"gene": ["Acc"]}),
            ],
        ),
    ]
    neg_aln = [
        ViralRecord("ref", seq=core1 + "-" * len(acc_tail)),
        ViralRecord("rec1", seq=core1[:50] + "-" + core1[51:] + acc_tail),
    ]
    write_fasta(neg_raw, d_neg / "raw.fa")
    write_gff3(neg_raw, d_neg / "raw.gff")
    write_fasta(neg_aln, d_neg / "aln.fa")
    rep_neg = validate_alignment(d_neg / "aln.fa", raw_path=d_neg / "raw.fa", gff_path=d_neg / "raw.gff")
    assert rep_neg["passed"] is False and rep_neg["overall_consistency_pct"] < 100.0


def test_t5_iter4_bug2_prf_slippage_q_sp_slicing_union_and_step1c(tmp_path: Path) -> None:
    """
    R4-C1 Bug 2:
      - For -1 PRF slippage segments (q_ps != q_fo on +1, q_pe != q_fo on -1),
        bio_nt must be trimmed by exact 5' frame offset at q_ps/q_pe using q_fo
        instead of bio_nt[q_sp:].
      - Divergent homologous AccPRF segment 2 (50-56% NT, >= 70% AA) clusters into
        ONE shared union CDS block containing both carriers (not split into singletons).
      - Negative control: 1-nt frameshift in rec2 AccPRF segment 2 fails 4-mode validation.
    """
    mafft = _mafft_bin()
    rng = random.Random(6002)
    c1 = _make_orf(rng, 40)
    c2 = _make_orf(rng, 40)
    # Build AccPRF: seg1 = 91 nt (0..91), seg2 = 122 nt (90..212, -1 PRF: 122 = 1 nt overlap + 1 nt trim + 120 nt = 40 codons)
    seg1_body = _make_orf(rng, 30, include_stop=False) + "A"  # 91 nt
    seg2_tail = "G" + _make_orf(rng, 40)  # 121 nt -> total seg2 from pos 90 = 122 nt; phys [91:212] = 121 nt -> skip 1 -> 120 nt!
    acc1 = seg1_body + seg2_tail
    assert len(acc1) == 212
    # Synonymous mutation on seg2_tail[1:] (the 120 nt coding part) -> lower NT id (<0.60) while keeping 100% AA id!
    # Use 6-fold/4-fold synonymous codons to push NT identity below 0.60 while AA identity >= 0.70
    syn_map = {
        "L": ("TTA", "CTG"),
        "R": ("AGA", "CGT"),
        "S": ("AGT", "TCC"),
        "A": ("GCT", "GCC"),
        "G": ("GGA", "GGC"),
        "V": ("GTA", "GTG"),
        "P": ("CCA", "CCG"),
        "T": ("ACA", "ACG"),
    }
    pool_aa = list(syn_map.keys())
    s2_c1 = []
    s2_c2 = []
    for _ in range(39):
        aa_ch = rng.choice(pool_aa)
        c_a, c_b = syn_map[aa_ch]
        s2_c1.append(c_a)
        s2_c2.append(c_b)
    s2_c1.append("TAA")
    s2_c2.append("TGA")
    seg2_1 = "G" + "".join(s2_c1)  # 121 nt
    seg2_2 = "T" + "".join(s2_c2)  # 121 nt (synonymous 100% AA identity, ~45% NT identity!)
    acc_rec1 = seg1_body + seg2_1  # 212 nt
    acc_rec2 = _mutate_synonymous(rng, seg1_body[:-1]) + "A" + seg2_2  # 212 nt

    recs = [
        ViralRecord("ref", seq=c1 + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 240, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec1", seq=c1 + acc_rec1 + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 332, 1, sub_locations=[(120, 211), (210, 332)], qualifiers={"gene": ["AccPRF"]}),
            FeatureSpan("CDS", 332, 452, 1, {"gene": ["Core2"]}),
        ]),
        ViralRecord("rec2", seq=c1 + acc_rec2 + c2, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 332, 1, sub_locations=[(120, 211), (210, 332)], qualifiers={"gene": ["AccPRF"]}),
            FeatureSpan("CDS", 332, 452, 1, {"gene": ["Core2"]}),
        ]),
    ]

    blks = GenomePartitioner(recs, reference=recs[0], block_mode="union", mafft_bin=mafft).build_blocks()
    prf_part2_blks = [b for b in blks if b.block_type == "CDS" and "AccPRF" in b.name and b.metadata.get("sub_idx") == 1]
    assert len(prf_part2_blks) == 1, f"Expected 1 shared PRF seg2 block, got {[b.name for b in prf_part2_blks]}"
    p2_blk = prf_part2_blks[0]
    assert p2_blk.seq_coords["rec1"] == (211, 332)
    assert p2_blk.seq_coords["rec2"] == (211, 332)
    assert p2_blk.seq_frames["rec1"] == 2 and p2_blk.seq_frames["rec2"] == 2

    res = align_genomes(recs, reference=recs[0], block_mode="union", mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    for rid_c in ("rec1", "rec2"):
        q_p2 = next(q for q in res.qc_records if q["record_id"] == rid_c and q["block_name"] == p2_blk.name)
        assert q_p2["classification"] == "INTACT"

    d_pos = tmp_path / "pos_prf"
    d_pos.mkdir()
    write_fasta(recs, d_pos / "raw.fa")
    write_gff3(recs, d_pos / "raw.gff")
    outs = write_alignment_outputs(
        res, recs, d_pos / "aln",
        blocks_bed=d_pos / "b.bed", blocks_tsv=d_pos / "b.tsv", manifest=d_pos / "m.json", qc_tsv=d_pos / "qc.tsv",
    )
    for kw in ({"manifest_path": outs["manifest"]}, {"blocks_tsv_path": outs["blocks_tsv"]}, {"blocks_bed_path": outs["blocks_bed"]}, {}):
        rep = validate_alignment(outs["fasta"], raw_path=d_pos / "raw.fa", gff_path=d_pos / "raw.gff", qc_tsv_path=outs["qc_tsv"], block_mode="union", **kw)
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, rep)

    # Negative control: 1-nt deletion in rec2 AccPRF seg 2 fails validation
    aln_d = _read_fasta_dict(outs["fasta"])
    # Find rec2 base inside seg2
    col_del = 250
    while aln_d["rec2"][col_del] == "-":
        col_del += 1
    raw_del_idx = len(aln_d["rec2"][:col_del].replace("-", ""))
    neg_recs = [
        recs[0],
        recs[1],
        ViralRecord(
            "rec2",
            seq=recs[2].seq[:raw_del_idx] + recs[2].seq[raw_del_idx + 1:],
            features=[
                FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 120, 331, 1, sub_locations=[(120, 211), (210, 331)], qualifiers={"gene": ["AccPRF"]}),
                FeatureSpan("CDS", 331, 451, 1, {"gene": ["Core2"]}),
            ],
        ),
    ]
    neg_aln = [
        ViralRecord("ref", seq=aln_d["ref"]),
        ViralRecord("rec1", seq=aln_d["rec1"]),
        ViralRecord("rec2", seq=aln_d["rec2"][:col_del] + "-" + aln_d["rec2"][col_del + 1:]),
    ]
    d_neg = tmp_path / "neg_prf"
    d_neg.mkdir()
    write_fasta(neg_recs, d_neg / "raw.fa")
    write_gff3(neg_recs, d_neg / "raw.gff")
    write_fasta(neg_aln, d_neg / "aln.fa")
    for kw in ({"manifest_path": outs["manifest"]}, {"blocks_tsv_path": outs["blocks_tsv"]}, {"blocks_bed_path": outs["blocks_bed"]}, {}):
        rep_n = validate_alignment(d_neg / "aln.fa", raw_path=d_neg / "raw.fa", gff_path=d_neg / "raw.gff", block_mode="union", **kw)
        assert rep_n["passed"] is False and rep_n["overall_consistency_pct"] < 100.0


def test_t5_iter4_bug3_union_nucleotide_ge50pct_overlap_4mode_parity(tmp_path: Path) -> None:
    """
    R4-C1 Bug 3:
      - Under block_mode="union" + overlap_mode="nucleotide", when a Case-4A overlapping
        accessory ORF overlaps a reference CDS by >= 50% (e.g. Acc 41..170 overlapping
        Core1 0..120 by 61.2%), fallback validation must still clip the NON_CODING
        OVERLAP_Core1_Acc_41_120 span so all 4 validation modes (manifest, blocks_tsv,
        blocks_bed, fallback) agree at 100.0%.
      - Negative control: 1-nt frameshift in non-overlapping CDS_Core1_0_41 or CDS_Acc_120_120
        fails across all 4 validation modes.
    """
    mafft = _mafft_bin()
    rng = random.Random(6003)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    core1 = "".join(["ATG"] + [rng.choice(safe) for _ in range(38)] + ["TAA"])  # 120 nt
    core2 = _make_orf(rng, 30)
    core3 = _make_orf(rng, 30)
    acc_tail = "AA" + "".join(rng.choice(safe) for _ in range(15)) + "TAA"  # 50 nt -> Acc 41..170 (129 nt; 79/129 = 61.2% overlap!)

    recs = [
        ViralRecord("ref", seq=core1 + core2 + core3, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 210, 1, {"gene": ["Core2"]}),
            FeatureSpan("CDS", 210, 300, 1, {"gene": ["Core3"]}),
        ]),
        ViralRecord("ref2", seq=core1 + core2 + core3, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 120, 210, 1, {"gene": ["Core2"]}),
            FeatureSpan("CDS", 210, 300, 1, {"gene": ["Core3"]}),
        ]),
        ViralRecord("rec1", seq=core1 + acc_tail + core2 + core3, features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 41, 170, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 170, 260, 1, {"gene": ["Core2"]}),
            FeatureSpan("CDS", 260, 350, 1, {"gene": ["Core3"]}),
        ]),
        # Unannotated rec2 with 1-nt deletion at pos 80 inside NON_CODING OVERLAP_Core1_Acc_41_120
        ViralRecord("rec2", seq=core1[:80] + core1[81:] + core2 + core3, features=[]),
    ]
    d = tmp_path / "ov50"
    d.mkdir()
    write_fasta(recs, d / "raw.fa")
    write_gff3(recs, d / "raw.gff")
    res = align_genomes(recs, reference=recs[0], block_mode="union", overlap_mode="nucleotide", mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    assert any(b.block_type == "NON_CODING" and "OVERLAP" in b.name for b in res.blocks)

    outs = write_alignment_outputs(
        res, recs, d / "aln",
        blocks_bed=d / "b.bed", blocks_tsv=d / "b.tsv", manifest=d / "m.json", qc_tsv=d / "qc.tsv",
    )
    for kw in ({"manifest_path": outs["manifest"]}, {"blocks_tsv_path": outs["blocks_tsv"]}, {"blocks_bed_path": outs["blocks_bed"]}, {}):
        for use_qc in (outs["qc_tsv"], None):
            rep = validate_alignment(
                outs["fasta"],
                raw_path=d / "raw.fa",
                gff_path=d / "raw.gff",
                qc_tsv_path=use_qc,
                block_mode="union",
                overlap_mode="nucleotide",
                **kw,
            )
            assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, use_qc, rep)

    # Negative control: 1-nt deletion inside non-overlapping CDS_Acc_120_120 tail (pos 140 in rec1)
    aln_d = _read_fasta_dict(outs["fasta"])
    # Find rec1 col corresponding to raw pos 140 in rec1
    c_pos = 0
    seen_r = 0
    while seen_r < 140:
        if aln_d["rec1"][c_pos] != "-":
            seen_r += 1
        c_pos += 1
    while aln_d["rec1"][c_pos] == "-":
        c_pos += 1
    neg_raw = [
        recs[0],
        recs[1],
        ViralRecord("rec1", seq=recs[2].seq[:140] + recs[2].seq[141:], features=[
            FeatureSpan("CDS", 0, 120, 1, {"gene": ["Core1"]}),
            FeatureSpan("CDS", 41, 169, 1, {"gene": ["Acc"]}),
            FeatureSpan("CDS", 169, 259, 1, {"gene": ["Core2"]}),
            FeatureSpan("CDS", 259, 349, 1, {"gene": ["Core3"]}),
        ]),
        recs[3],
    ]
    neg_aln = [
        ViralRecord("ref", seq=aln_d["ref"]),
        ViralRecord("ref2", seq=aln_d["ref2"]),
        ViralRecord("rec1", seq=aln_d["rec1"][:c_pos] + "-" + aln_d["rec1"][c_pos + 1:]),
        ViralRecord("rec2", seq=aln_d["rec2"]),
    ]
    dn = tmp_path / "neg_ov50"
    dn.mkdir()
    write_fasta(neg_raw, dn / "raw.fa")
    write_gff3(neg_raw, dn / "raw.gff")
    write_fasta(neg_aln, dn / "aln.fa")
    for kw in ({"manifest_path": outs["manifest"]}, {"blocks_tsv_path": outs["blocks_tsv"]}, {"blocks_bed_path": outs["blocks_bed"]}, {}):
        rep_n = validate_alignment(
            dn / "aln.fa", raw_path=dn / "raw.fa", gff_path=dn / "raw.gff",
            block_mode="union", overlap_mode="nucleotide", **kw,
        )
        assert rep_n["passed"] is False and rep_n["overall_consistency_pct"] < 100.0, (kw, rep_n)


def test_t5_iter4_bug4_write_genbank_ungapped_circular_origin_wrapped_false(tmp_path: Path) -> None:
    """
    R4-C1 Bug 4:
      - write_genbank(ungapped=True, circular=True) on a gapped circular record with
        origin_wrapped=False must pass seq_len=len(r.seq) (gapped length) to
        is_origin_wrapped_feature so it emits wrapped join(<233..282,1..134) order
        and /codon_start=3 consistently.
      - Negative control: circular=False with origin_wrapped=False keeps non-wrapped order.
    """
    rng = random.Random(6004)
    orf61 = _make_orf(rng, 61)  # 183 nt
    gapped_seq = orf61[49:] + _dna(rng, 47) + "---" + _dna(rng, 50) + "GG" + orf61[:49]
    assert len(gapped_seq) == 285
    assert len(gapped_seq.replace("-", "")) == 282

    rec = ViralRecord(
        "circ_g",
        seq=gapped_seq,
        features=[
            FeatureSpan(
                "CDS", 0, 285, 1,
                is_partial_start=True,
                sub_locations=[(0, 134), (234, 285)],
                phase=2,
                origin_wrapped=False,
                qualifiers={"gene": ["WrapG"]},
            )
        ],
    )
    gb_circ = tmp_path / "circ.gb"
    write_genbank([rec], gb_circ, ungapped=True, circular=True)
    text_c = gb_circ.read_text(encoding="utf-8")
    assert "join(<232..282,1..134)" in text_c
    assert '/codon_start="3"' in text_c or "/codon_start=3" in text_c

    parsed_c = parse_genbank(gb_circ)
    f_c = next(f for f in parsed_c[0].features if f.feature_type == "CDS")
    assert f_c.origin_wrapped is True
    assert f_c.phase == 2
    ug_seq = parsed_c[0].seq
    extracted = "".join(ug_seq[s:e] for s, e in [f_c.sub_locations[i] for i in bio_order_indices(f_c, len(ug_seq), circular=True)])[f_c.phase:]
    assert extracted == orf61

    # Negative control: circular=False, origin_wrapped=False does NOT wrap
    gb_lin = tmp_path / "lin.gb"
    write_genbank([rec], gb_lin, ungapped=True, circular=False)
    text_l = gb_lin.read_text(encoding="utf-8")
    assert "join(<1..134,232..282)" in text_l


def test_t5_iter4_finding1_rotate_record_intron_gap_origin_wrap(tmp_path: Path) -> None:
    """
    R4-C2 Finding 1:
      - rotate_record preserves biological 5'->3' exon order and sets origin_wrapped=True
        whenever circular rotation places 0/L inside an intron/gap (including +1, -1, and
        3-exon intron > intergenic cases).
      - GFF3/GBK round-trip, align_genomes(..., circular=True), write_per_gene_msas, and
        4-mode validate_alignment all pass 100.0%.
      - Negative control: 1-nt frameshift in exon 2 fails across all 4 modes.
    """
    mafft = _mafft_bin()
    rng = random.Random(6005)

    # 1A: 2-exon +1 and -1 circular genomes rotated into the intron (off=160 and off=143)
    orf = _make_orf(rng, 29)  # 87 nt
    orf_mut = _mutate_synonymous(rng, orf[:-3]) + "TAA"
    pad5 = _dna(rng, 100)
    intron = _dna(rng, 40)
    pad3 = _dna(rng, 100)
    seq_plus = pad5 + orf[:43] + intron + orf[43:] + pad3  # 327 bp
    seq_plus_mut = pad5 + orf_mut[:43] + intron + orf_mut[43:] + pad3
    assert len(seq_plus) == 327

    rec_p = ViralRecord(
        "rec_p",
        seq=seq_plus,
        features=[FeatureSpan("CDS", 100, 227, 1, sub_locations=[(100, 143), (183, 227)], qualifiers={"gene": ["Splice"]})],
    )
    for off in (143, 160):
        rot_p = rotate_record(rec_p, off)
        fp = rot_p.features[0]
        assert fp.origin_wrapped is True
        ord_p = bio_order_indices(fp, seq_len=327, circular=True)
        got_nt = "".join(rot_p.seq[fp.sub_locations[i][0]:fp.sub_locations[i][1]] for i in ord_p)
        assert got_nt == orf

    # -1 strand 2-exon rotated into intron
    seq_minus = reverse_complement(seq_plus)  # ex1 (5') at 184..227, ex2 (3') at 100..144
    rec_m = ViralRecord(
        "rec_m",
        seq=seq_minus,
        features=[FeatureSpan("CDS", 100, 227, -1, sub_locations=[(100, 144), (184, 227)], qualifiers={"gene": ["SpliceM"]})],
    )
    rot_m = rotate_record(rec_m, 160)
    fm = rot_m.features[0]
    assert fm.origin_wrapped is True
    ord_m = bio_order_indices(fm, seq_len=327, circular=True)
    got_m_nt = "".join(reverse_complement(rot_m.seq[fm.sub_locations[i][0]:fm.sub_locations[i][1]]) for i in ord_m)
    assert got_m_nt == orf

    # 1B: 3-exon +1 case where intron1 (150 nt) > intergenic (60 nt) and 0/L lands in intron1
    orf3 = _make_orf(rng, 30)  # 90 nt -> 29 + 31 + 30 = 90
    seq_3ex = _dna(rng, 30) + orf3[:29] + _dna(rng, 150) + orf3[29:60] + _dna(rng, 40) + orf3[60:] + _dna(rng, 30)
    # ex1=(30,59), ex2=(209,240), ex3=(280,310), total=340, intergenic=60, intron1=150
    rec_3ex = ViralRecord(
        "rec_3ex",
        seq=seq_3ex,
        features=[FeatureSpan("CDS", 30, 310, 1, sub_locations=[(30, 59), (209, 240), (280, 310)], qualifiers={"gene": ["Tri"]})],
    )
    rot_3ex = rotate_record(rec_3ex, 100)  # 0/L inside the 150-nt intron1!
    f3 = rot_3ex.features[0]
    assert f3.origin_wrapped is True
    ord_3 = bio_order_indices(f3, seq_len=len(seq_3ex), circular=True)
    got_3 = "".join(rot_3ex.seq[f3.sub_locations[i][0]:f3.sub_locations[i][1]] for i in ord_3)
    assert got_3 == orf3

    # GFF3 and GenBank round-trip on gap-wrapped rotated feature
    d_rt = tmp_path / "rt"
    d_rt.mkdir()
    write_gff3([rot_3ex], d_rt / "rot3.gff")
    write_genbank([rot_3ex], d_rt / "rot3.gb", circular=True)
    g3 = parse_gff3(d_rt / "rot3.gff", seq_lengths={"rec_3ex": len(seq_3ex)}, circular=True)["rec_3ex"][0]
    assert g3.origin_wrapped is True
    ord_g3 = bio_order_indices(g3, seq_len=len(seq_3ex), circular=True)
    assert "".join(rot_3ex.seq[g3.sub_locations[i][0]:g3.sub_locations[i][1]] for i in ord_g3) == orf3
    gb3 = parse_genbank(d_rt / "rot3.gb")[0]
    fgb3 = next(f for f in gb3.features if f.feature_type == "CDS")
    assert fgb3.origin_wrapped is True

    # 1C: End-to-end align_genomes(circular=True) with ref_rot (0/L in intron) + q_unrot + 4-mode validate
    ref_rot = rotate_record(
        ViralRecord("ref", seq=seq_plus, features=[FeatureSpan("CDS", 100, 227, 1, sub_locations=[(100, 143), (183, 227)], qualifiers={"gene": ["Splice"]})]),
        160,
    )
    q_unrot = ViralRecord(
        "q",
        seq=seq_plus_mut,
        features=[FeatureSpan("CDS", 100, 227, 1, sub_locations=[(100, 143), (183, 227)], qualifiers={"gene": ["Splice"]})],
    )
    de = tmp_path / "e2e"
    de.mkdir()
    write_fasta([ref_rot, q_unrot], de / "raw.fa")
    write_gff3([ref_rot, q_unrot], de / "raw.gff")
    res = align_genomes([ref_rot, q_unrot], reference=ref_rot, circular=True, mafft_bin=mafft)
    assert res.records[0].seq.replace("-", "") == ref_rot.seq
    assert res.records[1].seq.replace("-", "") == rotate_record(q_unrot, res.transforms["q"].rotation_offset).seq
    assert all(q["classification"] == "INTACT" and q["frameshift_count"] == 0 for q in res.qc_records)

    outs = write_alignment_outputs(
        res, [ref_rot, q_unrot], de / "aln",
        per_gene_dir=de / "pg", strip_stops=True,
        blocks_bed=de / "b.bed", blocks_tsv=de / "b.tsv", manifest=de / "m.json", qc_tsv=de / "qc.tsv",
    )
    pg_fa = _read_fasta_dict(de / "pg" / "Splice.fasta")
    assert pg_fa["ref"] == orf[:-3] and pg_fa["q"] == orf_mut[:-3]

    rep_m = validate_alignment(outs["fasta"], raw_path=de / "raw.fa", gff_path=de / "raw.gff", manifest_path=outs["manifest"], qc_tsv_path=outs["qc_tsv"], circular=True)
    assert rep_m["passed"] is True and rep_m["lossless_ok"] is True and rep_m["overall_consistency_pct"] == 100.0, rep_m

    # Also verify all 4 modes (manifest, blocks_tsv, blocks_bed, fallback) on same-origin gap-wrapped inputs
    q_rot = rotate_record(q_unrot, res.transforms["q"].rotation_offset)
    assert q_rot.features[0].origin_wrapped is True
    write_fasta([ref_rot, q_rot], de / "raw_rot.fa")
    write_gff3([ref_rot, q_rot], de / "raw_rot.gff")
    for kw in ({"manifest_path": outs["manifest"]}, {"blocks_tsv_path": outs["blocks_tsv"]}, {"blocks_bed_path": outs["blocks_bed"]}, {}):
        raw_use = (de / "raw.fa") if "manifest_path" in kw else (de / "raw_rot.fa")
        gff_use = (de / "raw.gff") if "manifest_path" in kw else (de / "raw_rot.gff")
        rep = validate_alignment(outs["fasta"], raw_path=raw_use, gff_path=gff_use, qc_tsv_path=outs["qc_tsv"], circular=True, **kw)
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, rep)
    rep_gbk = validate_alignment(outs["gbk"], qc_tsv_path=outs["qc_tsv"])
    assert rep_gbk["passed"] is True and rep_gbk["overall_consistency_pct"] == 100.0

    # Negative control: 1-nt deletion inside exon 2 of q_unrot fails all 4 modes
    aln_d = _read_fasta_dict(outs["fasta"])
    # q_unrot rotated by 160 moves exon 2 (183..227) to (23..67); delete at rotated raw pos 40
    q_rot_fs = rotate_record(q_unrot, 160).seq
    q_unrot_fs_seq = seq_plus_mut[:200] + seq_plus_mut[201:]
    # Find col in aln_d["q"] corresponding to rotated raw pos 40
    c_i, r_cnt = 0, 0
    while r_cnt < 40:
        if aln_d["q"][c_i] != "-":
            r_cnt += 1
        c_i += 1
    while aln_d["q"][c_i] == "-":
        c_i += 1
    assert q_rot_fs[40] == aln_d["q"][c_i]
    dn = tmp_path / "neg_f1"
    dn.mkdir()
    q_neg_raw = ViralRecord(
        "q",
        seq=q_unrot_fs_seq,
        features=[FeatureSpan("CDS", 100, 226, 1, sub_locations=[(100, 143), (183, 226)], qualifiers={"gene": ["Splice"]})],
    )
    write_fasta([ref_rot, q_neg_raw], dn / "raw.fa")
    write_gff3([ref_rot, q_neg_raw], dn / "raw.gff")
    write_fasta([ViralRecord("ref", seq=aln_d["ref"]), ViralRecord("q", seq=aln_d["q"][:c_i] + "-" + aln_d["q"][c_i + 1:])], dn / "aln.fa")
    for kw in ({"manifest_path": outs["manifest"]}, {"blocks_tsv_path": outs["blocks_tsv"]}, {"blocks_bed_path": outs["blocks_bed"]}, {}):
        rep_n = validate_alignment(dn / "aln.fa", raw_path=dn / "raw.fa", gff_path=dn / "raw.gff", circular=True, **kw)
        assert rep_n["passed"] is False and rep_n["overall_consistency_pct"] < 100.0, (kw, rep_n)


def test_t5_iter4_finding2_miniprot_origin_wrapped_circular_ref_cds(tmp_path: Path) -> None:
    """
    R4-C2 Finding 2:
      - _extract_cds_coding_nt uses bio_order_indices and resolve_feature_bio_5p_phase so
        origin-wrapped circular reference CDS proteins (+1 and -1) sent to miniprot
        match the exact biological translation.
      - Verified end-to-end with a miniprot spy logging the .faa query sent by align_genomes.
    """
    mafft = _mafft_bin()
    rng = random.Random(6006)
    pad1 = _dna(rng, 250)
    pad2 = _dna(rng, 250)
    orf = _make_orf(rng, 100)  # 300 nt
    canon = pad1 + "GC" + orf + pad2  # 802 bp
    L = len(canon)

    # +1 origin-wrapped: rotated by 400 -> (652, 802) [len 150, phase=2] then (0, 152) [len 152]
    seq_plus = canon[400:] + canon[:400]
    feat_plus = FeatureSpan(
        "CDS", 0, L, 1,
        sub_locations=[(0, 152), (652, L)],
        phase=2,
        sub_phases=[2, 2],
        origin_wrapped=True,
        qualifiers={"gene": ["WrapP"]},
    )
    rec_plus = ViralRecord("ref_p", seq=seq_plus, features=[feat_plus])
    got_nt_p = _extract_cds_coding_nt(rec_plus, feat_plus, circular=True)
    assert got_nt_p == orf
    expected_aa = translate_dna(orf[:-3], allow_partial=False)

    # -1 origin-wrapped: rotated by 400 on RC
    seq_minus = reverse_complement(canon)[400:] + reverse_complement(canon)[:400]
    feat_minus = FeatureSpan(
        "CDS", 0, L, -1,
        sub_locations=[(0, 152), (652, L)],
        phase=2,
        sub_phases=[2, 0],
        origin_wrapped=True,
        qualifiers={"gene": ["WrapM"]},
    )
    rec_minus = ViralRecord("ref_m", seq=seq_minus, features=[feat_minus])
    got_nt_m = _extract_cds_coding_nt(rec_minus, feat_minus, circular=True)
    assert got_nt_m == orf

    # End-to-end miniprot spy on +1 origin-wrapped circular reference + unannotated divergent query
    q_canon = pad1 + "GC" + _mutate_synonymous(rng, orf[:-3]) + "TAA" + pad2
    q_seq_plus = q_canon[400:] + q_canon[:400]
    q_unann = ViralRecord("q_unann", seq=q_seq_plus, features=[])

    mp_log = tmp_path / "miniprot_queries.json"
    mp_spy = _make_exec(
        tmp_path / "miniprot",
        f"""#!{sys.executable}
import json, sys
from pathlib import Path
faa_path = sys.argv[-1]
prots = {{}}
cur = None
for ln in Path(faa_path).read_text(encoding="utf-8").splitlines():
    if ln.startswith(">"):
        cur = ln[1:].split()[0]
        prots[cur] = []
    elif cur is not None:
        prots[cur].append(ln.strip())
Path({str(mp_log)!r}).write_text(json.dumps({{k: "".join(v) for k, v in prots.items()}}), encoding="utf-8")
# Emit valid GFF3 hits on q_unann for the two wrapped segments (or full hit)
sys.stdout.write("##gff-version 3\\n")
sys.stdout.write("q_unann\\tminiprot\\tmRNA\\t655\\t802\\t1500\\t+\\t.\\tID=mp1;Rank=1;Identity=0.95;Target=ref_cds_0 1 50\\n")
sys.stdout.write("q_unann\\tminiprot\\tCDS\\t655\\t802\\t1500\\t+\\t0\\tParent=mp1\\n")
""",
    )

    res = align_genomes(
        [rec_plus, q_unann],
        reference=rec_plus,
        circular=True,
        boundary_engine="miniprot",
        miniprot_bin=str(mp_spy),
        mafft_bin=mafft,
    )
    _assert_lossless([rec_plus, q_unann], res.records)
    logged_faa = json.loads(mp_log.read_text(encoding="utf-8"))
    assert logged_faa["ref_cds_0"] == expected_aa
    assert all(q["classification"] == "INTACT" for q in res.qc_records)


def test_t5_iter4_finding3_early_5p_frameshift_vs_boundary_drift(tmp_path: Path) -> None:
    """
    R4-C2 Finding 3:
      - An unannotated non-5'-partial CDS carrying an early-5' (codons 2-4) 1-nt frameshift
        insertion or deletion (with conserved frame-0 start codon ATG) must NOT steal 1-2
        leading bases into prefix_cols / shifted_5p_prefixes and get marked INTACT; it must
        route to _run_3frame_dp -> FRAMESHIFT_REPAIRED (frameshifts >= 1, prefix_cols == 0).
      - Positive boundary-drift control: unannotated "AT" + orf_full (2-nt boundary overrun)
        still shifts "AT" into shifted_5p_prefixes and stays INTACT.
    """
    mafft = _mafft_bin()
    rng = random.Random(6007)
    utr5 = _dna(rng, 30)
    # Build random 40-codon ORF such that inserting 'A' or deleting pos 4 hits a stop in frame 0
    while True:
        orf = _make_orf(rng, 40)
        ins4 = orf[:4] + "A" + orf[4:]
        del4 = orf[:4] + orf[5:]
        aa_ins = translate_dna(ins4[:(len(ins4) // 3) * 3], allow_partial=False)
        aa_del = translate_dna(del4[:(len(del4) // 3) * 3], allow_partial=False)
        if "*" in aa_ins[:-1] and "*" in aa_del[:-1]:
            break

    recs = [
        ViralRecord("ref", seq=utr5 + orf, features=[FeatureSpan("CDS", 30, 30 + len(orf), 1, {"gene": ["G"]})]),
        ViralRecord("q_ins4", seq=utr5 + ins4, features=[]),
        ViralRecord("q_del4", seq=utr5 + del4, features=[]),
    ]
    res = align_genomes(recs, reference=recs[0], mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    g_blk = next(b for b in res.blocks if b.block_type == "CDS" and "G" in b.name)
    assert g_blk.metrics["prefix_cols"] == 0
    qc_by_id = {q["record_id"]: q for q in res.qc_records if q["block_name"] == g_blk.name}
    for rid in ("q_ins4", "q_del4"):
        assert qc_by_id[rid]["classification"] == "FRAMESHIFT_REPAIRED", (rid, qc_by_id[rid])
        assert qc_by_id[rid]["frameshift_count"] >= 1, (rid, qc_by_id[rid])

    # Also test when CDS starts at genome position 0 (no 5' UTR) with conserved ATG + ins at pos 4
    recs_no_utr = [
        ViralRecord("ref", seq=orf, features=[FeatureSpan("CDS", 0, len(orf), 1, {"gene": ["G0"]})]),
        ViralRecord("q_ins4", seq=ins4, features=[]),
    ]
    res_no_utr = align_genomes(recs_no_utr, reference=recs_no_utr[0], mafft_bin=mafft)
    _assert_lossless(recs_no_utr, res_no_utr.records)
    qc_no_utr = next(q for q in res_no_utr.qc_records if q["record_id"] == "q_ins4")
    assert qc_no_utr["classification"] == "FRAMESHIFT_REPAIRED"
    assert qc_no_utr["frameshift_count"] >= 1

    # Positive boundary-drift control: "AT" + orf still shifts "AT" into shifted_5p_prefixes (INTACT)
    recs_drift = [
        ViralRecord("ref", seq=orf, features=[FeatureSpan("CDS", 0, len(orf), 1, {"gene": ["GD"]})]),
        ViralRecord("part", seq="AT" + orf, features=[]),
    ]
    res_drift = align_genomes(recs_drift, reference=recs_drift[0], mafft_bin=mafft)
    _assert_lossless(recs_drift, res_drift.records)
    qc_drift = next(q for q in res_drift.qc_records if q["record_id"] == "part")
    assert qc_drift["classification"] == "INTACT"
    assert res_drift.blocks[0].metrics["prefix_cols"] == 2


def test_t5_iter4_minor1_align_file_circular_propagation(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """
    R4-C2 Minor Note 1:
      - align_file(..., circular=True) forwards circular=circular to load_input_records
        so origin-wrapped GFF3 annotations are parsed with origin_wrapped=True at load time.
    """
    import smart_align as sa_mod

    mafft = _mafft_bin()
    rng = random.Random(6008)
    orf = _make_orf(rng, 29)  # 87 nt
    seq_327 = _dna(rng, 100) + orf[:43] + _dna(rng, 40) + orf[43:] + _dna(rng, 100)
    rot_ref = rotate_record(
        ViralRecord("ref", seq=seq_327, features=[FeatureSpan("CDS", 100, 227, 1, sub_locations=[(100, 143), (183, 227)], qualifiers={"gene": ["Sp"]})]),
        160,
    )
    q_rec = ViralRecord("q", seq=seq_327, features=[])
    fa = tmp_path / "in.fa"
    gff = tmp_path / "in.gff"
    write_fasta([rot_ref, q_rec], fa)
    write_gff3([rot_ref], gff)

    seen_circular: List[bool] = []
    orig_load = sa_mod.load_input_records

    def spy_load(*args, **kwargs):
        seen_circular.append(bool(kwargs.get("circular", False)))
        return orig_load(*args, **kwargs)

    monkeypatch.setattr(sa_mod, "load_input_records", spy_load)
    res = align_file(fa, gff_file=gff, reference_id="ref", circular=True, mafft_bin=mafft)
    assert seen_circular == [True]
    assert res.records[0].seq.replace("-", "") == rot_ref.seq
    assert res.records[1].seq.replace("-", "") == rotate_record(q_rec, res.transforms["q"].rotation_offset).seq
    assert all(q["classification"] == "INTACT" for q in res.qc_records)


def test_t5_iter4_minor2_macse_stop_cols_when_clean_gaps_shifted(tmp_path: Path) -> None:
    """
    R4-C2 Minor Note 2:
      - In _repair_frameshifts_macse, when MACSE shifts a gap in clean_keys (causing
        len(old_to_new) != l_before) AND inserts trailing codons on a frameshifted
        sequence past the clean cohort's stop codon, new_stop_cols must map to the
        clean cohort's actual stop-codon columns via ungapped residue indices rather
        than blindly using [new_body_len - 3, new_body_len - 2, new_body_len - 1].
    """
    mafft = _mafft_bin()
    rng = random.Random(6009)
    orf_long = _make_orf(rng, 25)  # 75 nt
    # orf_short deletes codon 10 (3 nt) so clean cohort (ref + short) has an internal "---" gap
    orf_short = orf_long[:30] + orf_long[33:]  # 72 nt
    # fs has 1-nt frameshift at pos 15 AND a 3-nt trailing codon after stop so MACSE pads clean_keys with trailing "---"
    orf_fs = orf_long[:15] + orf_long[16:-3] + "TAA" + "GGG"

    macse_spy = _make_exec(
        tmp_path / "macse",
        f"""#!{sys.executable}
import sys
from pathlib import Path
argv = sys.argv[1:]
opts = {{argv[i]: argv[i+1] for i in range(0, len(argv)-1, 2) if argv[i].startswith("-")}}
seqs, cur = {{}}, None
for ln in Path(opts["-seq"]).read_text(encoding="utf-8").splitlines():
    if ln.startswith(">"):
        cur = ln[1:].split()[0]
        seqs[cur] = []
    elif cur is not None:
        seqs[cur].append(ln.strip())
seqs = {{k: "".join(v) for k, v in seqs.items()}}
# Shift clean-cohort gap position (insert '---' at pos 18 in short instead of pos 30, and shift ref/short vs each other)
# Keep exact ungapped sequence per record; append '---' to clean_keys and extra 'GGG' at 3' of fs!
out_lines = []
for k, s in seqs.items():
    if k == "short":
        # Move gap to pos 18 vs 30 so clean_keys column alignment differs from MAFFT's clean_keys
        aln_s = s[:18] + "---" + s[18:] + "---"
    elif k == "ref":
        aln_s = s + "---" + "---"
    else:
        # fs: repair 1-nt deletion with '!' at pos 15 and keep trailing 'GGG' at end
        aln_s = s[:15] + "!" + s[15:-3] + "---" + s[-3:]
    # Ensure equal lengths across all 3 records
    out_lines.append((k, aln_s))
max_l = max(len(x[1]) for x in out_lines)
Path(opts["-out_NT"]).write_text(
    "".join(f">{{k}}\\n{{v.ljust(max_l, '-')}}\\n" for k, v in out_lines),
    encoding="utf-8",
)
Path(opts["-out_AA"]).write_text("", encoding="utf-8")
""",
    )

    recs = [
        ViralRecord("ref", seq=orf_long, features=[FeatureSpan("CDS", 0, len(orf_long), 1, {"gene": ["GM"]})]),
        ViralRecord("short", seq=orf_short, features=[FeatureSpan("CDS", 0, len(orf_short), 1, {"gene": ["GM"]})]),
        ViralRecord("fs", seq=orf_fs, features=[FeatureSpan("CDS", 0, len(orf_fs), 1, {"gene": ["GM"]})]),
    ]
    res = align_genomes(
        recs,
        reference=recs[0],
        frameshift_backend="macse",
        macse_bin=str(macse_spy),
        mafft_bin=mafft,
    )
    _assert_lossless(recs, res.records)
    blk = res.blocks[0]
    stop_cols = blk.metrics["stop_cols"]
    assert len(stop_cols) == 3
    ref_stop = "".join(blk.aligned_seqs["ref"][c] for c in stop_cols)
    short_stop = "".join(blk.aligned_seqs["short"][c] for c in stop_cols)
    assert ref_stop == "TAA", f"Expected ref stop 'TAA' at stop_cols={stop_cols}, got {ref_stop!r}"
    assert short_stop == "TAA", f"Expected short stop 'TAA' at stop_cols={stop_cols}, got {short_stop!r}"
    assert stop_cols[-1] < blk.aligned_length - 1


def test_t5_iter4b_plus_3exon_ascending_gff3_intron_gt_intergenic_gbk_roundtrip(tmp_path: Path) -> None:
    """
    Iter 4b Major 1:
      - Non-5'-partial +1 3-exon gap-wrapped circular CDS parsed from ascending GFF3
        where intron > intergenic and cand_order[0] has phase != 0 (e.g. phase=2):
        bio_order_indices must reject phase != 0 via _phases_ok and return true phase=0
        biological order [2, 0, 1].
      - write_genbank(..., ungapped=True, circular=True) must emit biological join(...)
        order (including gapped alignment input) and round-trip losslessly through
        parse_genbank with exact ORF nt reconstruction.
      - Also verifies is_partial_start=True allows non-zero initial phase, and end-to-end
        align_genomes(circular=True) + 4-mode validate_alignment (positive + negative).
    """
    mafft = _mafft_bin()
    rng = random.Random(6101)
    orf3 = _make_orf(rng, 30)  # 90 nt: ex1=29 (ph=0), ex2=32 (ph=1), ex3=29 (ph=2)
    orf3_mut = _mutate_synonymous(rng, orf3[:-3]) + "TAA"
    p_a = _dna(rng, 10)
    intron2 = _dna(rng, 119)  # > intergenic=41
    igr = _dna(rng, 41)
    p_b = _dna(rng, 10)

    seq_270 = p_a + orf3[29:61] + intron2 + orf3[61:] + igr + orf3[:29] + p_b
    seq_270_mut = p_a + orf3_mut[29:61] + intron2 + orf3_mut[61:] + igr + orf3_mut[:29] + p_b
    assert len(seq_270) == 270

    gff_asc = (
        "##gff-version 3\n"
        "##sequence-region c1 1 270\n"
        "c1\t.\tCDS\t11\t42\t.\t+\t1\tID=cds1;Name=Wrap3P\n"
        "c1\t.\tCDS\t162\t190\t.\t+\t2\tID=cds1;Name=Wrap3P\n"
        "c1\t.\tCDS\t232\t260\t.\t+\t0\tID=cds1;Name=Wrap3P\n"
    )
    feat = parse_gff3(gff_asc, seq_lengths={"c1": 270}, circular=True)["c1"][0]
    assert feat.origin_wrapped is True
    assert feat.sub_locations == [(10, 42), (161, 190), (231, 260)]
    assert feat.sub_phases == [1, 2, 0]
    assert feat.phase == 0
    assert bio_order_indices(feat, seq_len=270, circular=True) == [2, 0, 1]

    rec = ViralRecord("c1", seq=seq_270, features=[feat])
    gb_p = tmp_path / "plus3.gb"
    write_genbank([rec], gb_p, ungapped=True, circular=True)
    gb_txt = gb_p.read_text(encoding="utf-8")
    assert "join(232..260,11..42,162..190)" in gb_txt

    parsed = parse_genbank(gb_p)[0]
    pf = next(f for f in parsed.features if f.feature_type == "CDS")
    assert pf.origin_wrapped is True
    p_ord = bio_order_indices(pf, seq_len=len(parsed.seq), circular=True)
    assert "".join(parsed.seq[pf.sub_locations[i][0]:pf.sub_locations[i][1]] for i in p_ord) == orf3

    # Also verify ungapped=True on a gapped sequence preserves exact biological join order
    gapped_seq = seq_270[:100] + "---" + seq_270[100:]
    gapped_feat = FeatureSpan(
        "CDS",
        10,
        263,
        1,
        sub_locations=[(10, 42), (164, 193), (234, 263)],
        phase=0,
        sub_phases=[1, 2, 0],
        origin_wrapped=True,
        qualifiers={"gene": ["Wrap3P"]},
    )
    gb_gap = tmp_path / "plus3_gapped.gb"
    write_genbank([ViralRecord("c1g", seq=gapped_seq, features=[gapped_feat])], gb_gap, ungapped=True, circular=True)
    assert "join(232..260,11..42,162..190)" in gb_gap.read_text(encoding="utf-8")

    # 5'-partial control: is_partial_start=True permits phase != 0 on the first biological segment
    part_feat = FeatureSpan(
        "CDS",
        10,
        260,
        1,
        is_partial_start=True,
        sub_locations=[(10, 42), (161, 190), (231, 260)],
        phase=2,
        sub_phases=[1, 2, 0],
        origin_wrapped=True,
        qualifiers={"gene": ["PartWrap"]},
    )
    assert bio_order_indices(part_feat, seq_len=270, circular=True) == [1, 2, 0]

    # End-to-end align_genomes(circular=True) + 4-mode validate + negative control
    gff_both = (
        "##gff-version 3\n"
        "##sequence-region c1 1 270\n"
        "##sequence-region c2 1 270\n"
        "c1\t.\tCDS\t11\t42\t.\t+\t1\tID=cds1;Name=Wrap3P\n"
        "c1\t.\tCDS\t162\t190\t.\t+\t2\tID=cds1;Name=Wrap3P\n"
        "c1\t.\tCDS\t232\t260\t.\t+\t0\tID=cds1;Name=Wrap3P\n"
        "c2\t.\tCDS\t11\t42\t.\t+\t1\tID=cds2;Name=Wrap3P\n"
        "c2\t.\tCDS\t162\t190\t.\t+\t2\tID=cds2;Name=Wrap3P\n"
        "c2\t.\tCDS\t232\t260\t.\t+\t0\tID=cds2;Name=Wrap3P\n"
    )
    d_e2e = tmp_path / "e2e_p3"
    d_e2e.mkdir()
    raw_fa = d_e2e / "raw.fa"
    raw_gff = d_e2e / "raw.gff"
    raw_gff.write_text(gff_both, encoding="utf-8")
    recs = [
        ViralRecord("c1", seq=seq_270, features=[feat]),
        ViralRecord("c2", seq=seq_270_mut, features=parse_gff3(gff_both, seq_lengths={"c1": 270, "c2": 270}, circular=True)["c2"]),
    ]
    write_fasta(recs, raw_fa)
    res = align_genomes(recs, reference=recs[0], circular=True, mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    assert all(q["classification"] == "INTACT" and q["frameshift_count"] == 0 for q in res.qc_records)

    outs = write_alignment_outputs(
        res,
        recs,
        d_e2e / "aln",
        per_gene_dir=d_e2e / "pg",
        strip_stops=True,
        blocks_bed=d_e2e / "b.bed",
        blocks_tsv=d_e2e / "b.tsv",
        manifest=d_e2e / "m.json",
        qc_tsv=d_e2e / "qc.tsv",
    )
    pg_fa = _read_fasta_dict(d_e2e / "pg" / "Wrap3P.fasta")
    assert pg_fa["c1"] == orf3[:-3] and pg_fa["c2"] == orf3_mut[:-3]
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep = validate_alignment(
            outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], circular=True, **kw
        )
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, rep)

    # Negative control: 1-nt deletion in c2 exon 2 (11..42 -> 11..41) fails validation
    aln_d = _read_fasta_dict(outs["fasta"])
    col_del = 20
    while aln_d["c2"][col_del] == "-":
        col_del += 1
    raw_idx = len(aln_d["c2"][:col_del].replace("-", ""))
    dn = tmp_path / "neg_p3"
    dn.mkdir()
    neg_recs = [
        recs[0],
        ViralRecord("c2", seq=seq_270_mut[:raw_idx] + seq_270_mut[raw_idx + 1:], features=[]),
    ]
    write_fasta(neg_recs, dn / "raw.fa")
    (dn / "raw.gff").write_text(
        "##gff-version 3\n"
        "##sequence-region c1 1 270\n"
        "##sequence-region c2 1 269\n"
        "c1\t.\tCDS\t11\t42\t.\t+\t1\tID=cds1;Name=Wrap3P\n"
        "c1\t.\tCDS\t162\t190\t.\t+\t2\tID=cds1;Name=Wrap3P\n"
        "c1\t.\tCDS\t232\t260\t.\t+\t0\tID=cds1;Name=Wrap3P\n"
        "c2\t.\tCDS\t11\t41\t.\t+\t1\tID=cds2;Name=Wrap3P\n"
        "c2\t.\tCDS\t161\t189\t.\t+\t2\tID=cds2;Name=Wrap3P\n"
        "c2\t.\tCDS\t231\t259\t.\t+\t0\tID=cds2;Name=Wrap3P\n",
        encoding="utf-8",
    )
    write_fasta(
        [
            ViralRecord("c1", seq=aln_d["c1"]),
            ViralRecord("c2", seq=aln_d["c2"][:col_del] + "-" + aln_d["c2"][col_del + 1:]),
        ],
        dn / "aln.fa",
    )
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep_n = validate_alignment(
            dn / "aln.fa", raw_path=dn / "raw.fa", gff_path=dn / "raw.gff", circular=True, **kw
        )
        assert rep_n["passed"] is False and rep_n["overall_consistency_pct"] < 100.0, (kw, rep_n)


def test_t5_iter4b_minus_3exon_gap_wrapped_gbk_roundtrip_and_linear_minus(tmp_path: Path) -> None:
    """
    Iter 4b Major 2:
      - -1 3-exon gap-wrapped circular CDS with intron > intergenic rotated across 0/L:
        write_genbank(..., circular=True) -> parse_genbank(...) round-trip must preserve
        5'->3' biological exon order (not sort ascending) so bio_order_indices reconstructs
        the exact ORF nt sequence.
      - Also verifies -1 ascending GFF3 with intron > intergenic + internal phase != 0,
        join(complement(c), complement(b), complement(a)) circular wrap syntax, and
        that linear -1 complement(join(...)) and join(complement(...)) (both ascending
        and descending) remain intact without false origin_wrapped classification.
    """
    rng = random.Random(6102)
    orf3 = _make_orf(rng, 30)  # 90 nt
    # 400-bp -1 3-exon CDS: [(30, 60), (160, 191), (341, 370)], gaps 100, 150, 60
    # 5'->3' on -1: (341,370) [29] -> (160,191) [31] -> (30,60) [30]
    seq_400 = (
        _dna(rng, 30)
        + reverse_complement(orf3[60:])
        + _dna(rng, 100)
        + reverse_complement(orf3[29:60])
        + _dna(rng, 150)
        + reverse_complement(orf3[:29])
        + _dna(rng, 30)
    )
    assert len(seq_400) == 400
    rec_m = ViralRecord(
        "rm",
        seq=seq_400,
        features=[
            FeatureSpan(
                "CDS",
                30,
                370,
                -1,
                sub_locations=[(30, 60), (160, 191), (341, 370)],
                qualifiers={"gene": ["Wrap3M"]},
            )
        ],
    )
    rot_m = rotate_record(rec_m, 220)
    assert rot_m.features[0].origin_wrapped is True
    assert rot_m.features[0].sub_locations == [(121, 150), (340, 371), (210, 240)]

    gb_m = tmp_path / "minus3_rot.gb"
    write_genbank([rot_m], gb_m, circular=True)
    gb_m_txt = gb_m.read_text(encoding="utf-8")
    assert "complement(join(211..240,341..371,122..150))" in gb_m_txt

    pm_rec = parse_genbank(gb_m)[0]
    pmf = next(f for f in pm_rec.features if f.feature_type == "CDS")
    assert pmf.strand == -1
    assert pmf.origin_wrapped is True
    assert pmf.sub_locations == [(121, 150), (340, 371), (210, 240)]
    pm_ord = bio_order_indices(pmf, seq_len=400, circular=True)
    assert pm_ord == [0, 1, 2]
    got_m = "".join(
        reverse_complement(pm_rec.seq[pmf.sub_locations[i][0]:pmf.sub_locations[i][1]])
        for i in pm_ord
    )
    assert got_m == orf3

    # Also test join(complement(...)) 5'->3' biological circular wrap syntax in GenBank
    gb_join_comp = tmp_path / "minus3_jc.gb"
    gb_join_comp.write_text(
        f"LOCUS       RM_JC            400 bp    RNA     circular VRL 01-JAN-2025\n"
        f"DEFINITION  RM_JC.\n"
        f"ACCESSION   RM_JC\n"
        f"FEATURES             Location/Qualifiers\n"
        f"     CDS             join(complement(122..150),complement(341..371),complement(211..240))\n"
        f'                     /gene="Wrap3M"\n'
        f"ORIGIN\n"
        f"        1 {rot_m.seq.lower()}\n"
        f"//\n",
        encoding="utf-8",
    )
    jc_rec = parse_genbank(gb_join_comp)[0]
    jcf = next(f for f in jc_rec.features if f.feature_type == "CDS")
    assert jcf.origin_wrapped is True
    assert jcf.sub_locations == [(121, 150), (340, 371), (210, 240)]
    jc_ord = bio_order_indices(jcf, seq_len=400, circular=True)
    assert "".join(
        reverse_complement(jc_rec.seq[jcf.sub_locations[i][0]:jcf.sub_locations[i][1]])
        for i in jc_ord
    ) == orf3

    # -1 ascending GFF3 with intron > intergenic and non-zero internal phase
    # 5'->3' on -1: (10,39) [29, ph=0] -> (191,223) [32, ph=1] -> (60,89) [29, ph=2]
    seq_270_m = (
        _dna(rng, 10)
        + reverse_complement(orf3[:29])
        + _dna(rng, 21)
        + reverse_complement(orf3[61:])
        + _dna(rng, 102)
        + reverse_complement(orf3[29:61])
        + _dna(rng, 47)
    )
    assert len(seq_270_m) == 270
    gff_m_asc = (
        "##gff-version 3\n"
        "##sequence-region m1 1 270\n"
        "m1\t.\tCDS\t11\t39\t.\t-\t0\tID=cdsm1;Name=Wrap3M_asc\n"
        "m1\t.\tCDS\t61\t89\t.\t-\t2\tID=cdsm1;Name=Wrap3M_asc\n"
        "m1\t.\tCDS\t192\t223\t.\t-\t1\tID=cdsm1;Name=Wrap3M_asc\n"
    )
    fm_asc = parse_gff3(gff_m_asc, seq_lengths={"m1": 270}, circular=True)["m1"][0]
    assert fm_asc.origin_wrapped is True
    assert bio_order_indices(fm_asc, seq_len=270, circular=True) == [0, 2, 1]
    gb_ma = tmp_path / "minus3_asc.gb"
    write_genbank([ViralRecord("m1", seq=seq_270_m, features=[fm_asc])], gb_ma, ungapped=True, circular=True)
    assert "complement(join(61..89,192..223,11..39))" in gb_ma.read_text(encoding="utf-8")
    p_ma = parse_genbank(gb_ma)[0]
    fma = next(f for f in p_ma.features if f.feature_type == "CDS")
    ord_ma = bio_order_indices(fma, seq_len=270, circular=True)
    assert "".join(
        reverse_complement(p_ma.seq[fma.sub_locations[i][0]:fma.sub_locations[i][1]])
        for i in ord_ma
    ) == orf3

    # Linear -1 controls (ascending complement(join(...)) and descending join(complement(...)))
    assert parse_location_string("complement(join(100..400,500..800))")[5] == [(99, 400), (499, 800)]
    assert parse_location_string("join(complement(500..800),complement(100..400))")[5] == [(99, 400), (499, 800)]
    assert parse_location_string("complement(join(100..400,500..700,800..900))")[5] == [(99, 400), (499, 700), (799, 900)]
    assert parse_location_string("join(complement(800..900),complement(500..700),complement(100..400))")[5] == [
        (99, 400),
        (499, 700),
        (799, 900),
    ]

    # Even on a circular locus, linear 2-exon/3-exon join(complement(...)) in descending order is NOT origin_wrapped
    gb_lin_on_circ = tmp_path / "lin_on_circ.gb"
    gb_lin_on_circ.write_text(
        f"LOCUS       LOC_C           1000 bp    RNA     circular VRL 01-JAN-2025\n"
        f"DEFINITION  LOC_C.\n"
        f"ACCESSION   LOC_C\n"
        f"FEATURES             Location/Qualifiers\n"
        f"     CDS             join(complement(500..800),complement(100..400))\n"
        f'                     /gene="Lin2"\n'
        f"     CDS             join(complement(800..900),complement(500..700),complement(100..400))\n"
        f'                     /gene="Lin3"\n'
        f"ORIGIN\n"
        f"        1 {'a' * 1000}\n"
        f"//\n",
        encoding="utf-8",
    )
    lc_feats = [f for f in parse_genbank(gb_lin_on_circ)[0].features if f.feature_type == "CDS"]
    assert all(f.origin_wrapped is False for f in lc_feats)
    assert lc_feats[0].sub_locations == [(99, 400), (499, 800)]
    assert lc_feats[1].sub_locations == [(99, 400), (499, 700), (799, 900)]


def test_t5_iter4b_validator_acc_ov_spans_clipped_core2_contained_in_acc(tmp_path: Path) -> None:
    """
    Iter 4b Minor 1:
      - In validator.py fallback mode, Case-4A Acc overlapping Core1 (>= 50% of Acc in a
        different frame) must append only the clipped intersection (max(s_ov, c0_b),
        min(e_ov, c1_b)) to acc_ov_spans — NOT the full (s_ov, e_ov) — so a downstream
        3'-partial Core2 block completely contained inside Acc in the same frame is NOT
        wiped out by _subtract_spans.
      - Positive control: 4-mode validate_alignment (manifest, blocks_tsv, blocks_bed,
        fallback) passes 100.0%.
      - Negative control: 1-nt frameshift inside Core2 fails across ALL 4 modes
        (including fallback!).
    """
    mafft = _mafft_bin()
    rng = random.Random(6103)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    # Build 360-bp genome:
    # - Core1: 0..180 (frame 0, 180 nt, ends with TAA)
    # - Acc in rec1: 40..259 (frame 1: 40 % 3 == 1, 219 nt; overlaps Core1 40..180 = 140 nt = 63.9% >= 50%)
    #   Construct sequence 40..259 so frame 1 has NO stop codons in 40..256 and TAA at 256..259!
    # - Core2 in ref (3'-partial, frame 1): 190..220 (30 nt, completely inside Acc 40..259!)
    # - Core3: 260..350 (frame 2, 90 nt)
    # Ensure Core1 (0..180, frame 0) and Acc (40..259, frame 1) share valid bases with no internal stops in either frame:
    # Choose safe codons for Core1 whose shifted frame-1 codons also have no stop codons!
    # Every codon in safe starts with G/C/A/T? Only ACA/ACT start with A, others G/C/P ->
    # In frame 1, bases are (c0[1:3] + c1[0]): none of G,C,A,T ends with T? Wait:
    # GCT, GCC, GGA, GGC, CCA, CCT, ACA, ACT -> middle+last chars: CT, CC, GA, GC, CA, CT, CA, CT -> NONE start with T!
    # So frame-1 shifted codons NEVER start with T -> ZERO stop codons (TAA/TAG/TGA) possible in frame 1!
    core1_body = ["ATG"] + [rng.choice(safe) for _ in range(58)]  # 177 nt (frame 0)
    # Wait: core1 ends at 177..180 ("TAA"); in frame 1 at 178..181 that's "AA" + next[0], not a stop!
    # Wait: 58th codon ends with char 2 in {T,C,A,T}, + "T" from "TAA" -> e.g. "CTT","CCT","GAT","GCT","CAT","ACT" -> starts with C/G/A, NOT T!
    core1 = "".join(core1_body) + "TAA"
    assert len(core1) == 180
    # After 180..259 (79 nt): frame 1 positions are 181..259 (78 nt = 26 codons? wait: 40..259:
    # 178..181 is codon starting at 178; 181..256 is 75 nt = 25 codons; 256..259 is TAA!)
    # Wait: 40..178 is 138 nt = 46 codons (starts at 40, ends at 178). 178..181 is "AA" + "G" ("AAG").
    # 181..256 is 25 safe codons; 256..259 is "TAA"; 259..260 is "A".
    mid_acc = "G" + "".join(rng.choice(safe) for _ in range(25)) + "TAAA"
    assert len(core1 + mid_acc) == 260
    core3 = _make_orf(rng, 30)  # 90 nt at 260..350
    seq_350 = core1 + mid_acc + core3
    assert len(seq_350) == 350

    # Verify Acc (40..259) has no internal stops in frame 1 and ends with TAA
    acc_nt = seq_350[40:259]
    assert len(acc_nt) == 219
    assert "*" not in translate_dna(acc_nt[:-3], allow_partial=False)
    assert acc_nt[-3:] == "TAA"

    # Verify Core2 (190..220) is completely inside Acc (40..259) in frame 1 (190 % 3 == 40 % 3 == 1)
    assert "*" not in translate_dna(seq_350[190:220], allow_partial=False)

    recs = [
        ViralRecord(
            "ref",
            seq=seq_350,
            features=[
                FeatureSpan("CDS", 0, 180, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 190, 220, 1, is_partial_end=True, qualifiers={"gene": ["Core2"]}),
                FeatureSpan("CDS", 260, 350, 1, {"gene": ["Core3"]}),
            ],
        ),
        ViralRecord(
            "ref2",
            seq=seq_350,
            features=[
                FeatureSpan("CDS", 0, 180, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 190, 220, 1, is_partial_end=True, qualifiers={"gene": ["Core2"]}),
                FeatureSpan("CDS", 260, 350, 1, {"gene": ["Core3"]}),
            ],
        ),
        ViralRecord(
            "rec1",
            seq=seq_350,
            features=[
                FeatureSpan("CDS", 0, 180, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 40, 259, 1, {"gene": ["Acc"]}),
                FeatureSpan("CDS", 260, 350, 1, {"gene": ["Core3"]}),
            ],
        ),
    ]
    d = tmp_path / "c2_in_acc"
    d.mkdir()
    write_fasta(recs, d / "raw.fa")
    write_gff3(recs, d / "raw.gff")
    res = align_genomes(recs, reference=recs[0], block_mode="union", overlap_mode="nucleotide", mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    assert any(b.block_type == "CDS" and "Core2" in b.name for b in res.blocks)

    outs = write_alignment_outputs(
        res,
        recs,
        d / "aln",
        blocks_bed=d / "b.bed",
        blocks_tsv=d / "b.tsv",
        manifest=d / "m.json",
        qc_tsv=d / "qc.tsv",
    )
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        for use_qc in (outs["qc_tsv"], None):
            rep = validate_alignment(
                outs["fasta"],
                raw_path=d / "raw.fa",
                gff_path=d / "raw.gff",
                qc_tsv_path=use_qc,
                block_mode="union",
                overlap_mode="nucleotide",
                **kw,
            )
            assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, use_qc, rep)

    # Negative control: 1-nt frameshift inside Core2 (pos 205 in ref2) MUST fail across all 4 modes
    aln_d = _read_fasta_dict(outs["fasta"])
    # Find column in aln_d["ref2"] corresponding to raw pos 205
    c_pos, r_cnt = 0, 0
    while r_cnt < 205:
        if aln_d["ref2"][c_pos] != "-":
            r_cnt += 1
        c_pos += 1
    while aln_d["ref2"][c_pos] == "-":
        c_pos += 1
    dn = tmp_path / "neg_c2"
    dn.mkdir()
    neg_recs = [
        recs[0],
        ViralRecord(
            "ref2",
            seq=seq_350[:205] + seq_350[206:],
            features=[
                FeatureSpan("CDS", 0, 180, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 190, 219, 1, is_partial_end=True, qualifiers={"gene": ["Core2"]}),
                FeatureSpan("CDS", 259, 349, 1, {"gene": ["Core3"]}),
            ],
        ),
        recs[2],
    ]
    write_fasta(neg_recs, dn / "raw.fa")
    write_gff3(neg_recs, dn / "raw.gff")
    write_fasta(
        [
            ViralRecord("ref", seq=aln_d["ref"]),
            ViralRecord("ref2", seq=aln_d["ref2"][:c_pos] + "-" + aln_d["ref2"][c_pos + 1:]),
            ViralRecord("rec1", seq=aln_d["rec1"]),
        ],
        dn / "aln.fa",
    )
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep_n = validate_alignment(
            dn / "aln.fa",
            raw_path=dn / "raw.fa",
            gff_path=dn / "raw.gff",
            block_mode="union",
            overlap_mode="nucleotide",
            **kw,
        )
        assert rep_n["passed"] is False and rep_n["overall_consistency_pct"] < 100.0, (kw, rep_n)


def test_t5_iter4c_minus_5p_partial_3exon_ascending_gff3_gbk_roundtrip(tmp_path: Path) -> None:
    """
    Iter 4c Major 1 (5'-partial -1):
      - -1 strand 5'-partial (partial_end=true, partial_start=false) 3-exon circular CDS
        parsed from ascending GFF3 with intron > intergenic must resolve biological 5'
        partiality via is_partial_end (not is_partial_start), set origin_wrapped=True,
        return bio_order_indices == [0, 2, 1], and round-trip losslessly through
        write_genbank -> parse_genbank reconstructing the exact 5'-partial ORF suffix.
    """
    mafft = _mafft_bin()
    rng = random.Random(6201)
    orf3 = _make_orf(rng, 30)  # 90 nt
    orf_suffix = orf3[2:]  # 88 nt (5'-partial phase=1 -> 1 leading partial base + 29 codons)
    orf_mut = (_mutate_synonymous(rng, orf3[:-3]) + "TAA")[2:]

    # 400-bp -1 3-exon 5'-partial CDS in ascending coords:
    #   Exon 0: (10, 37)  len=27 ph=1  -> orf_suffix[:27]
    #   Exon 1: (100, 130) len=30 ph=0 -> orf_suffix[58:]
    #   Exon 2: (340, 371) len=31 ph=1 -> orf_suffix[27:58]
    # Intron2 = 210 > intergenic across 0/L = 10 + 29 = 39
    p0 = _dna(rng, 10)
    intron1 = _dna(rng, 63)
    intron2 = _dna(rng, 210)
    p3 = _dna(rng, 29)
    seq_400 = (
        p0
        + reverse_complement(orf_suffix[:27])
        + intron1
        + reverse_complement(orf_suffix[58:])
        + intron2
        + reverse_complement(orf_suffix[27:58])
        + p3
    )
    seq_400_mut = (
        p0
        + reverse_complement(orf_mut[:27])
        + intron1
        + reverse_complement(orf_mut[58:])
        + intron2
        + reverse_complement(orf_mut[27:58])
        + p3
    )
    assert len(seq_400) == 400

    gff_asc = (
        "##gff-version 3\n"
        "##sequence-region m5p 1 400\n"
        "m5p\t.\tCDS\t11\t37\t.\t-\t1\tID=cds_m5p;Name=WrapM5P;partial_end=true\n"
        "m5p\t.\tCDS\t101\t130\t.\t-\t0\tID=cds_m5p;Name=WrapM5P;partial_end=true\n"
        "m5p\t.\tCDS\t341\t371\t.\t-\t1\tID=cds_m5p;Name=WrapM5P;partial_end=true\n"
    )
    feat = parse_gff3(gff_asc, seq_lengths={"m5p": 400}, circular=True)["m5p"][0]
    assert feat.strand == -1
    assert feat.is_partial_start is False
    assert feat.is_partial_end is True
    assert feat.origin_wrapped is True
    assert feat.phase == 1
    assert bio_order_indices(feat, seq_len=400, circular=True) == [0, 2, 1]

    rec = ViralRecord("m5p", seq=seq_400, features=[feat])
    gb_p = tmp_path / "m5p.gb"
    write_genbank([rec], gb_p, ungapped=True, circular=True)
    gb_txt = gb_p.read_text(encoding="utf-8")
    assert "complement(join(101..130,341..371,11..>37))" in gb_txt

    parsed = parse_genbank(gb_p)[0]
    pf = next(f for f in parsed.features if f.feature_type == "CDS")
    assert pf.strand == -1
    assert pf.origin_wrapped is True
    assert pf.is_partial_end is True
    assert pf.is_partial_start is False
    assert pf.phase == 1
    p_ord = bio_order_indices(pf, seq_len=len(parsed.seq), circular=True)
    recon = "".join(
        reverse_complement(parsed.seq[pf.sub_locations[i][0]:pf.sub_locations[i][1]])
        for i in p_ord
    )
    assert recon == orf_suffix
    assert recon[pf.phase:] == orf3[3:]

    # End-to-end align_genomes(circular=True) + 4-mode validate_alignment
    gff_both = (
        "##gff-version 3\n"
        "##sequence-region m5p 1 400\n"
        "##sequence-region m5p2 1 400\n"
        "m5p\t.\tCDS\t11\t37\t.\t-\t1\tID=cds_m5p;Name=WrapM5P;partial_end=true\n"
        "m5p\t.\tCDS\t101\t130\t.\t-\t0\tID=cds_m5p;Name=WrapM5P;partial_end=true\n"
        "m5p\t.\tCDS\t341\t371\t.\t-\t1\tID=cds_m5p;Name=WrapM5P;partial_end=true\n"
        "m5p2\t.\tCDS\t11\t37\t.\t-\t1\tID=cds_m5p2;Name=WrapM5P;partial_end=true\n"
        "m5p2\t.\tCDS\t101\t130\t.\t-\t0\tID=cds_m5p2;Name=WrapM5P;partial_end=true\n"
        "m5p2\t.\tCDS\t341\t371\t.\t-\t1\tID=cds_m5p2;Name=WrapM5P;partial_end=true\n"
    )
    d_e2e = tmp_path / "e2e_m5p"
    d_e2e.mkdir()
    raw_fa = d_e2e / "raw.fa"
    raw_gff = d_e2e / "raw.gff"
    raw_gff.write_text(gff_both, encoding="utf-8")
    feats_both = parse_gff3(gff_both, seq_lengths={"m5p": 400, "m5p2": 400}, circular=True)
    recs = [
        ViralRecord("m5p", seq=seq_400, features=feats_both["m5p"]),
        ViralRecord("m5p2", seq=seq_400_mut, features=feats_both["m5p2"]),
    ]
    write_fasta(recs, raw_fa)
    res = align_genomes(recs, reference=recs[0], circular=True, mafft_bin=mafft)
    _assert_lossless(recs, res.records)
    outs = write_alignment_outputs(
        res,
        recs,
        d_e2e / "aln",
        blocks_bed=d_e2e / "b.bed",
        blocks_tsv=d_e2e / "b.tsv",
        manifest=d_e2e / "m.json",
        qc_tsv=d_e2e / "qc.tsv",
    )
    for kw in (
        {"manifest_path": outs["manifest"]},
        {"blocks_tsv_path": outs["blocks_tsv"]},
        {"blocks_bed_path": outs["blocks_bed"]},
        {},
    ):
        rep = validate_alignment(
            outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], circular=True, **kw
        )
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (kw, rep)


def test_t5_iter4c_minus_3p_partial_3exon_ascending_gff3_gbk_roundtrip(tmp_path: Path) -> None:
    """
    Iter 4c Major 1 (3'-partial -1):
      - -1 strand 3'-partial (partial_start=true, partial_end=false) 3-exon circular CDS
        parsed from ascending GFF3 with intron > intergenic must NOT accept unwrapped
        linear order starting at internal phase=1 exon; must set origin_wrapped=True,
        return bio_order_indices == [0, 2, 1] (both from GFF3 and with explicit
        origin_wrapped=True), and round-trip losslessly through write_genbank ->
        parse_genbank reconstructing the exact 3'-partial ORF nucleotide prefix.
    """
    rng = random.Random(6202)
    orf3 = _make_orf(rng, 30)  # 90 nt
    orf_prefix = orf3[:-1]     # 89 nt (3'-partial)

    # 270-bp -1 3-exon 3'-partial CDS in ascending coords:
    #   Exon 0: (10, 39)   len=29 ph=0 -> orf_prefix[:29]
    #   Exon 1: (100, 128) len=28 ph=2 -> orf_prefix[61:]
    #   Exon 2: (200, 232) len=32 ph=1 -> orf_prefix[29:61]
    # Intron2 = 72 > intergenic across 0/L = 10 + 38 = 48
    seq_270 = (
        _dna(rng, 10)
        + reverse_complement(orf_prefix[:29])
        + _dna(rng, 61)
        + reverse_complement(orf_prefix[61:])
        + _dna(rng, 72)
        + reverse_complement(orf_prefix[29:61])
        + _dna(rng, 38)
    )
    assert len(seq_270) == 270

    gff_asc = (
        "##gff-version 3\n"
        "##sequence-region m3p 1 270\n"
        "m3p\t.\tCDS\t11\t39\t.\t-\t0\tID=cds_m3p;Name=WrapM3P;partial_start=true\n"
        "m3p\t.\tCDS\t101\t128\t.\t-\t2\tID=cds_m3p;Name=WrapM3P;partial_start=true\n"
        "m3p\t.\tCDS\t201\t232\t.\t-\t1\tID=cds_m3p;Name=WrapM3P;partial_start=true\n"
    )
    feat = parse_gff3(gff_asc, seq_lengths={"m3p": 270}, circular=True)["m3p"][0]
    assert feat.strand == -1
    assert feat.is_partial_start is True
    assert feat.is_partial_end is False
    assert feat.origin_wrapped is True
    assert feat.phase == 0
    assert bio_order_indices(feat, seq_len=270, circular=True) == [0, 2, 1]

    # Explicit origin_wrapped=True check (must not return [1, 0, 2] or [2, 1, 0])
    explicit_feat = FeatureSpan(
        "CDS",
        10,
        232,
        -1,
        is_partial_start=True,
        is_partial_end=False,
        sub_locations=[(10, 39), (100, 128), (200, 232)],
        phase=0,
        sub_phases=[0, 2, 1],
        origin_wrapped=True,
        qualifiers={"gene": ["WrapM3P"]},
    )
    assert bio_order_indices(explicit_feat, seq_len=270, circular=True) == [0, 2, 1]

    rec = ViralRecord("m3p", seq=seq_270, features=[feat])
    gb_p = tmp_path / "m3p.gb"
    write_genbank([rec], gb_p, ungapped=True, circular=True)
    gb_txt = gb_p.read_text(encoding="utf-8")
    assert "complement(join(<101..128,201..232,11..39))" in gb_txt

    parsed = parse_genbank(gb_p)[0]
    pf = next(f for f in parsed.features if f.feature_type == "CDS")
    assert pf.strand == -1
    assert pf.origin_wrapped is True
    assert pf.is_partial_start is True
    assert pf.is_partial_end is False
    assert pf.phase == 0
    p_ord = bio_order_indices(pf, seq_len=len(parsed.seq), circular=True)
    recon = "".join(
        reverse_complement(parsed.seq[pf.sub_locations[i][0]:pf.sub_locations[i][1]])
        for i in p_ord
    )
    assert recon == orf_prefix


def test_t5_iter4c_bio_order_wrapped_rotation_precedence_over_k0() -> None:
    """
    Iter 4c Minor 2:
      - When origin_wrapped=True has ascending sub_locations and both unwrapped k=0
        and a genuine circular wrap rotation k in 1..n-1 pass _phases_ok,
        bio_order_indices must prefer wrapped rotations (*range(1, n), 0) over k=0
        for both +1 and -1 strands, while preserving k=0 as fallback for edge-touching
        linear features.
    """
    feat_plus = FeatureSpan(
        "CDS",
        10,
        231,
        1,
        sub_locations=[(10, 40), (100, 129), (200, 231)],
        phase=0,
        sub_phases=[0, 0, 1],
        origin_wrapped=True,
    )
    assert bio_order_indices(feat_plus, seq_len=270, circular=True) == [1, 2, 0]

    # -1 strand equivalent: [0, 2, 1] (k=1) vs [2, 1, 0] (k=0), while cand_order=[1, 0, 2] fails
    feat_minus = FeatureSpan(
        "CDS",
        10,
        231,
        -1,
        sub_locations=[(10, 40), (100, 129), (200, 231)],
        phase=0,
        sub_phases=[0, 2, 0],
        origin_wrapped=True,
    )
    assert bio_order_indices(feat_minus, seq_len=270, circular=True) == [0, 2, 1]

    # Linear edge-touching fallback (no wrapped rotation passes, k=0 passes)
    feat_lin_edge = FeatureSpan(
        "CDS",
        0,
        270,
        1,
        sub_locations=[(0, 31), (100, 130), (240, 270)],
        phase=0,
        sub_phases=[0, 2, 2],
        origin_wrapped=False,
    )
    assert bio_order_indices(feat_lin_edge, seq_len=270, circular=True) == [0, 1, 2]


def test_t5_iter5_bug1_2exon_minus_gap_wrapped_genbank_without_circular_locus(tmp_path: Path) -> None:
    """
    Iter 5 Bug 1:
      - 2-exon -1-strand gap-wrapped circular GenBank CDS `complement(join(855..900,101..144))`
        even when LOCUS lacks `circular` must set `origin_wrapped=True`, preserve biological
        5'->3' exon order `[0, 1]`, align INTACT with 100% consistency, and reject a 1-bp
        frameshift on validation, while linear `complement(join(101..144,855..900))` stays
        unwrapped (`origin_wrapped=False`, order `[1, 0]`).
    """
    from smart_align import load_input_records

    rng = random.Random(5101)
    orf = _make_orf(rng, 30)  # 90 nt
    rc_orf = reverse_complement(orf)  # bio 5' 44 nt (orf[:44]) = rc_orf[46:]; bio 3' 46 nt = rc_orf[:46]
    seq_ref = _dna(rng, 100) + rc_orf[46:] + _dna(rng, 710) + rc_orf[:46] + _dna(rng, 100)
    assert len(seq_ref) == 1000
    seq_q = seq_ref[300:] + seq_ref[:300]

    gb_p = tmp_path / "wrap2_minus_linear_locus.gb"
    gb_p.write_text(
        "LOCUS       g8_ref           1000 bp    DNA     linear   VRL 01-JAN-2026\n"
        "DEFINITION  wrapped minus without circular locus\n"
        "ACCESSION   g8_ref\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             complement(join(855..900,101..144))\n"
        '                     /gene="Rep"\n'
        "ORIGIN\n"
        f"        1 {seq_ref.lower()}\n"
        "//\n"
        "LOCUS       g8_q             1000 bp    DNA     linear   VRL 01-JAN-2026\n"
        "DEFINITION  rotated query\n"
        "ACCESSION   g8_q\n"
        "FEATURES             Location/Qualifiers\n"
        "ORIGIN\n"
        f"        1 {seq_q.lower()}\n"
        "//\n",
        encoding="utf-8",
    )

    recs, ref = load_input_records(gb_p, reference_id="g8_ref", circular=True)
    assert ref is not None
    f8 = recs[0].get_cds_features()[0]
    assert f8.origin_wrapped is True
    assert bio_order_indices(f8, seq_len=1000, circular=True) == [0, 1]

    res = align_genomes(recs, reference=ref, circular=True, mafft_bin=_mafft_bin(), threads=1)
    assert all(q["classification"] == "INTACT" and q["internal_stops"] == 0 for q in res.qc_records)

    out_p = tmp_path / "b1_out"
    outs = write_alignment_outputs(
        result=res,
        input_records=recs,
        output_prefix=out_p,
        manifest=Path(f"{out_p}.manifest.json"),
    )
    val_ok = validate_alignment(
        outs["fasta"], raw_path=gb_p, manifest_path=outs["manifest"], circular=True
    )
    assert val_ok["passed"] is True and val_ok["overall_consistency_pct"] == 100.0

    # Negative check: 1-bp frameshift in aligned g8_q must fail validation
    fa_map = _read_fasta_dict(outs["fasta"])
    bad_fa = tmp_path / "b1_bad.fasta"
    q_s = fa_map["g8_q"]
    write_fasta(
        [
            ViralRecord("g8_ref", seq=fa_map["g8_ref"][:115] + "-" + fa_map["g8_ref"][115:]),
            ViralRecord("g8_q", seq=q_s[:115] + "C" + q_s[115:]),
        ],
        bad_fa,
    )
    val_bad = validate_alignment(bad_fa, raw_path=outs["gbk"], circular=True)
    assert val_bad["passed"] is False

    # Control: ascending linear 2-exon complement(join(101..144,855..900)) remains linear
    gb_lin = tmp_path / "lin2_minus.gb"
    gb_lin.write_text(
        "LOCUS       lin_ref          1000 bp    DNA     linear   VRL 01-JAN-2026\n"
        "DEFINITION  linear minus\n"
        "ACCESSION   lin_ref\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             complement(join(101..144,855..900))\n"
        '                     /gene="LinRep"\n'
        "ORIGIN\n"
        f"        1 {seq_ref.lower()}\n"
        "//\n",
        encoding="utf-8",
    )
    f_lin = parse_genbank(gb_lin)[0].get_cds_features()[0]
    assert f_lin.origin_wrapped is False
    assert bio_order_indices(f_lin, seq_len=1000, circular=False) == [1, 0]


def test_t5_iter5_bug2_union_case4a_ext_member_lacking_core_annotation(tmp_path: Path) -> None:
    """
    Iter 5 Bug 2:
      - In --block-mode union, when a carrier record (q2) has the overlapping Case 4A
        accessory CDS (AccX) annotated without the overlapping core CDS annotation (CoreA),
        Case 4A left/right extensions must project CoreA's boundaries cleanly onto q2
        so CDS_AccX_left, OVERLAP_CoreA_AccX, and CDS_AccX_right match q1 (100% consistent).
    """
    rng = random.Random(5202)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq = "".join(buf)
    assert len(seq) == 501

    r_ref = ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]})])
    r_q1 = ViralRecord(
        "q1",
        seq=seq,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["AccX"]}),
        ],
    )
    r_q2 = ViralRecord("q2", seq=seq, features=[FeatureSpan("CDS", 49, 451, 1, {"gene": ["AccX"]})])

    res = align_genomes(
        [r_ref, r_q1, r_q2],
        reference=r_ref,
        block_mode="union",
        overlap_mode="primary",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    blk_lens = {
        b.name: {k: len(v.replace("-", "")) for k, v in b.aligned_seqs.items()}
        for b in res.blocks
    }
    assert blk_lens["CDS_AccX_102_102"] == {"ref": 0, "q1": 53, "q2": 53}
    assert blk_lens["OVERLAP_CoreA_AccX_102_402"] == {"ref": 300, "q1": 300, "q2": 300}
    assert blk_lens["CDS_AccX_402_402"] == {"ref": 0, "q1": 49, "q2": 49}
    assert all(
        q["classification"] == "INTACT"
        for q in res.qc_records
        if q["record_id"] in ("q1", "q2")
    )

    out_p = tmp_path / "b2_out"
    outs = write_alignment_outputs(
        result=res,
        input_records=[r_ref, r_q1, r_q2],
        output_prefix=out_p,
        manifest=Path(f"{out_p}.manifest.json"),
    )
    val_ok = validate_alignment(
        outs["fasta"], manifest_path=outs["manifest"], gff_path=outs["gff3"]
    )
    assert val_ok["passed"] is True and val_ok["overall_consistency_pct"] == 100.0

    # Negative check: 1-bp insertion inside q2's AccX right extension must fail validation
    fa_map = _read_fasta_dict(outs["fasta"])
    bad_fa = tmp_path / "b2_bad.fasta"
    write_fasta(
        [
            ViralRecord("ref", seq=fa_map["ref"][:420] + "-" + fa_map["ref"][420:]),
            ViralRecord("q1", seq=fa_map["q1"][:420] + "-" + fa_map["q1"][420:]),
            ViralRecord("q2", seq=fa_map["q2"][:420] + "C" + fa_map["q2"][420:]),
        ],
        bad_fa,
    )
    val_bad = validate_alignment(
        bad_fa, gff_path=outs["ungapped_gff3"], block_mode="union", overlap_mode="primary"
    )
    assert val_bad["passed"] is False


def test_t5_iter5_bug3_validate_zero_indel_auto_orient_and_circular_gff3(tmp_path: Path) -> None:
    """
    Iter 5 Bug 3:
      - Zero-indel --auto-orient and --circular alignments must NOT double-transform
        post-transform `out.gff3` or `out.ungapped.gff3`, while raw `in.gff` with `in.fasta`
        still transforms once and passes at 100% (and corrupted alignments fail).
    """
    rng = random.Random(5303)
    orf = _make_orf(rng, 40)  # 120 bp
    s_ref = _dna(rng, 20) + orf + _dna(rng, 20)
    assert len(s_ref) == 160

    # 3a: Zero-indel --auto-orient
    r_ref = ViralRecord("r1", seq=s_ref, features=[FeatureSpan("CDS", 20, 140, 1, {"gene": ["G1"]})])
    r_q_rc = ViralRecord(
        "q1",
        seq=reverse_complement(s_ref),
        features=[FeatureSpan("CDS", len(s_ref) - 140, len(s_ref) - 20, -1, {"gene": ["G1"]})],
    )
    in_fa_ao = tmp_path / "ao_in.fasta"
    in_gff_ao = tmp_path / "ao_in.gff3"
    write_fasta([r_ref, r_q_rc], in_fa_ao)
    write_gff3([r_ref, r_q_rc], in_gff_ao)

    res_ao = align_genomes([r_ref, r_q_rc], reference=r_ref, auto_orient=True, mafft_bin=_mafft_bin(), threads=1)
    out_ao = tmp_path / "ao_out"
    outs_ao = write_alignment_outputs(
        result=res_ao,
        input_records=[r_ref, r_q_rc],
        output_prefix=out_ao,
        manifest=Path(f"{out_ao}.manifest.json"),
    )
    for gff_opt in (outs_ao["gff3"], outs_ao["ungapped_gff3"]):
        rep = validate_alignment(outs_ao["fasta"], gff_path=gff_opt, manifest_path=outs_ao["manifest"])
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0
    rep_raw = validate_alignment(
        outs_ao["fasta"], raw_path=in_fa_ao, gff_path=in_gff_ao, manifest_path=outs_ao["manifest"]
    )
    assert rep_raw["passed"] is True and rep_raw["overall_consistency_pct"] == 100.0

    # Negative check: 1-bp deletion in q1 must fail validation even on zero-indel gff3 path
    fa_map_ao = _read_fasta_dict(outs_ao["fasta"])
    bad_ao = tmp_path / "ao_bad.fasta"
    write_fasta(
        [
            ViralRecord("r1", seq=fa_map_ao["r1"]),
            ViralRecord("q1", seq=fa_map_ao["q1"][:60] + "-" + fa_map_ao["q1"][61:]),
        ],
        bad_ao,
    )
    rep_ao_bad = validate_alignment(bad_ao, gff_path=outs_ao["ungapped_gff3"], manifest_path=outs_ao["manifest"])
    assert rep_ao_bad["passed"] is False

    # 3b: Zero-indel --circular
    r_circ_q = rotate_record(r_ref, 70)
    r_circ_q.id = "q_rot"
    res_c = align_genomes([r_ref, r_circ_q], reference=r_ref, circular=True, mafft_bin=_mafft_bin(), threads=1)
    out_c = tmp_path / "circ_out"
    outs_c = write_alignment_outputs(
        result=res_c,
        input_records=[r_ref, r_circ_q],
        output_prefix=out_c,
        manifest=Path(f"{out_c}.manifest.json"),
    )
    for gff_opt in (outs_c["gff3"], outs_c["ungapped_gff3"]):
        rep_c = validate_alignment(
            outs_c["fasta"], gff_path=gff_opt, manifest_path=outs_c["manifest"], circular=True
        )
        assert rep_c["passed"] is True and rep_c["overall_consistency_pct"] == 100.0


def test_t5_iter5_bug4_write_and_validate_geneious_circular_wrapped_and_partial(tmp_path: Path) -> None:
    """
    Iter 5 Bug 4:
      - write_geneious must emit <topology>circular</topology> when circular and order wrapped
        multi-exon intervals in wrap order with partial flags on biological 5'/3' ends.
      - _parse_geneious_for_validation / validate_alignment must preserve circular wrap order,
        topology, and interval partiality both with and without consensus tracks.
    """
    import xml.etree.ElementTree as ET
    import zipfile

    from smart_align import load_input_records

    rng = random.Random(5404)
    orf = _make_orf(rng, 30)  # 90 nt
    e1, e2, e3 = orf[:28], orf[28:59], orf[59:]  # 28 (ph0), 31 (ph2), 31 (ph1)
    seq = _dna(rng, 20) + e2 + _dna(rng, 99) + e3 + _dna(rng, 159) + e1 + _dna(rng, 32)
    assert len(seq) == 400

    fa_p = tmp_path / "wrap3.fasta"
    gff_p = tmp_path / "wrap3.gff3"
    write_fasta([ViralRecord("c1", seq=seq), ViralRecord("c2", seq=seq)], fa_p)
    # Emit in wrap order (341..368 -> 21..51 -> 151..181) with non-mod-3 exon phases (0, 2, 1) and partial=5'
    gff_p.write_text(
        "##gff-version 3\n"
        "c1\tsrc\tCDS\t341\t368\t.\t+\t0\tID=cap1;gene=Cap;partial=5'\n"
        "c1\tsrc\tCDS\t21\t51\t.\t+\t2\tID=cap1;gene=Cap\n"
        "c1\tsrc\tCDS\t151\t181\t.\t+\t1\tID=cap1;gene=Cap\n"
        "c2\tsrc\tCDS\t341\t368\t.\t+\t0\tID=cap2;gene=Cap;partial=5'\n"
        "c2\tsrc\tCDS\t21\t51\t.\t+\t2\tID=cap2;gene=Cap\n"
        "c2\tsrc\tCDS\t151\t181\t.\t+\t1\tID=cap2;gene=Cap\n",
        encoding="utf-8",
    )
    recs, ref = load_input_records(fa_p, gff_file=gff_p, reference_id="c1", circular=True)
    res = align_genomes(recs, reference=ref, circular=True, mafft_bin=_mafft_bin(), threads=1)
    out_p = tmp_path / "wrap3_out"
    outs = write_alignment_outputs(result=res, input_records=recs, output_prefix=out_p)

    with zipfile.ZipFile(outs["geneious"], "r") as zf:
        root = ET.fromstring(zf.read(zf.namelist()[0]))
    assert root.findtext(".//fields/topology") == "circular"
    cap_ann = next(
        a
        for a in root.findall(".//sequences/seq[1]/sequenceAnnotations/annotation")
        if a.findtext("type") == "CDS"
    )
    ivs = [
        (
            int(iv.findtext("minimumIndex") or "0"),
            int(iv.findtext("maximumIndex") or "0"),
            iv.attrib.get("beginsBeforeMinimumIndex"),
            iv.attrib.get("endsAfterMaximumIndex"),
        )
        for iv in cap_ann.findall("./intervals/interval")
    ]
    # Biological 5' exon (341..368) is first and carries beginsBeforeMinimumIndex="true"
    assert ivs == [(341, 368, "true", None), (21, 51, None, None), (151, 181, None, None)]

    val_no_circ = validate_alignment(outs["geneious"])
    val_circ = validate_alignment(outs["geneious"], circular=True)
    assert val_no_circ["passed"] is True and val_no_circ["overall_consistency_pct"] == 100.0
    assert val_circ["passed"] is True and val_circ["overall_consistency_pct"] == 100.0

    # Without consensus blocks + 88-nt 3'-partial CDS (endsAfterMaximumIndex="true")
    p_recs = [
        ViralRecord(
            "rec1",
            seq="AAAA" + orf[:88] + "TTTT",
            features=[FeatureSpan("CDS", 4, 92, 1, {"gene": ["G1"]}, is_partial_end=True)],
        ),
        ViralRecord(
            "rec2",
            seq="AAAA" + orf[:88] + "TTTT",
            features=[FeatureSpan("CDS", 4, 92, 1, {"gene": ["G1"]}, is_partial_end=True)],
        ),
    ]
    gen_nocons = tmp_path / "partial_nocons.geneious"
    write_geneious(p_recs, gen_nocons)
    val_p = validate_alignment(gen_nocons)
    assert val_p["passed"] is True and val_p["overall_consistency_pct"] == 100.0

    # Negative check: un-partial 88-nt CDS in .geneious without consensus blocks must fail
    bad_recs = [
        ViralRecord(
            "rec1",
            seq="AAAA" + orf[:88] + "TTTT",
            features=[FeatureSpan("CDS", 4, 92, 1, {"gene": ["G1"]}, is_partial_end=False)],
        ),
        ViralRecord(
            "rec2",
            seq="AAAA" + orf[:88] + "TTTT",
            features=[FeatureSpan("CDS", 4, 92, 1, {"gene": ["G1"]}, is_partial_end=False)],
        ),
    ]
    gen_bad = tmp_path / "unpartial_bad.geneious"
    write_geneious(bad_recs, gen_bad)
    val_bad = validate_alignment(gen_bad)
    assert val_bad["passed"] is False


def test_t5_iter5_bug5_validate_fallback_union_primary_audits_case4a_extensions(tmp_path: Path) -> None:
    """
    Iter 5 Bug 5:
      - Fallback validate_alignment (without manifest/blocks-tsv/blocks-bed) in union mode
        under --overlap-mode primary must still audit Case 4A non-overlapping accessory
        extensions (not drop them via >=50% seen_spans overlap), passing clean alignments
        and rejecting a 1-bp frameshift inside the accessory extension.
    """
    rng = random.Random(5505)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq_clean = "".join(buf)

    r_ref = ViralRecord("ref", seq=seq_clean, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]})])
    r_q1 = ViralRecord(
        "q1",
        seq=seq_clean,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["AccX"]}),
        ],
    )
    res_clean = align_genomes(
        [r_ref, r_q1],
        reference=r_ref,
        block_mode="union",
        overlap_mode="primary",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    out_clean = tmp_path / "b5_clean"
    outs_clean = write_alignment_outputs(result=res_clean, input_records=[r_ref, r_q1], output_prefix=out_clean)
    val_clean = validate_alignment(
        outs_clean["fasta"], gff_path=outs_clean["gff3"], block_mode="union", overlap_mode="primary"
    )
    assert val_clean["passed"] is True and val_clean["overall_consistency_pct"] == 100.0
    audited_names = [b["block_name"] for b in val_clean["per_block"]]
    assert any("AccX" in bn for bn in audited_names)

    # Negative check: 1-bp insertion inside AccX right extension (pos 417) must fail
    seq_fs = seq_clean[:417] + "C" + seq_clean[417:]
    fa_bad = tmp_path / "b5_bad.fasta"
    gff_bad = tmp_path / "b5_bad.gff3"
    write_fasta(
        [
            ViralRecord("ref", seq=seq_clean[:417] + "-" + seq_clean[417:]),
            ViralRecord("q1", seq=seq_fs),
        ],
        fa_bad,
    )
    gff_bad.write_text(
        "##gff-version 3\n"
        "ref\tsmart-align\tCDS\t103\t402\t.\t+\t0\tID=ref_c;Name=CoreA\n"
        "q1\tsmart-align\tCDS\t103\t402\t.\t+\t0\tID=q1_c;Name=CoreA\n"
        "q1\tsmart-align\tCDS\t50\t452\t.\t+\t0\tID=q1_a;Name=AccX\n",
        encoding="utf-8",
    )
    val_bad = validate_alignment(fa_bad, gff_path=gff_bad, block_mode="union", overlap_mode="primary")
    assert val_bad["passed"] is False


def test_t5_iter5_bug6_parse_gff3_pops_partial_and_genbank_quoted_slash_wrap(tmp_path: Path) -> None:
    """
    Iter 5 Bug 6:
      - parse_gff3 must pop `"partial"` from qualifiers so `--auto-orient` -> write_gff3 ->
        parse_gff3 does not retain stale `partial=start` contradicting `partial_end=true`.
      - _parse_genbank_entry must track open quoted qualifiers so a wrapped `/note` line
        starting with `/` is not split into a spurious new qualifier.
    """
    rng = random.Random(5606)
    orf = _make_orf(rng, 30)  # 90 nt
    s_fwd = "AAAAAA" + orf[:-2] + "TTTT"  # 3'-partial forward (88 nt)
    r_ref = ViralRecord(
        "r_fwd",
        seq=s_fwd,
        features=[FeatureSpan("CDS", 6, 94, 1, {"gene": ["G1"]}, is_partial_end=True)],
    )
    # q_rc is RC of s_fwd with GFF3 partial=start on -1 strand (meaning left/3' partial)
    s_rc = reverse_complement(s_fwd)
    gff_p = tmp_path / "b6.gff3"
    gff_p.write_text(
        "##gff-version 3\n"
        f"r_fwd\tsrc\tCDS\t7\t94\t.\t+\t0\tID=f1;gene=G1;partial=end\n"
        f"q_rc\tsrc\tCDS\t{len(s_rc) - 94 + 1}\t{len(s_rc) - 6}\t.\t-\t0\tID=q1;gene=G1;partial=start\n",
        encoding="utf-8",
    )
    parsed_gff = parse_gff3(gff_p)
    assert "partial" not in parsed_gff["q_rc"][0].qualifiers
    assert parsed_gff["q_rc"][0].is_partial_start is True
    assert parsed_gff["q_rc"][0].is_partial_end is False

    r_q = ViralRecord("q_rc", seq=s_rc, features=parsed_gff["q_rc"])
    res = align_genomes([r_ref, r_q], reference=r_ref, auto_orient=True, mafft_bin=_mafft_bin(), threads=1)
    out_p = tmp_path / "b6_out"
    outs = write_alignment_outputs(result=res, input_records=[r_ref, r_q], output_prefix=out_p)
    reparsed_ug = parse_gff3(outs["ungapped_gff3"])
    q_ug_feat = reparsed_ug["q_rc"][0]
    assert q_ug_feat.strand == 1
    assert q_ug_feat.is_partial_start is False
    assert q_ug_feat.is_partial_end is True
    assert "partial" not in q_ug_feat.qualifiers

    # GenBank wrapped quoted qualifier containing " /fake_qual=123"
    note_val = "A" * 45 + " /fake_qual=123 more text here"
    gb_p = tmp_path / "b6_slash.gb"
    write_genbank(
        [
            ViralRecord(
                "q6",
                seq="ATGAAACCCAAATGA",
                features=[FeatureSpan("CDS", 0, 15, 1, {"gene": ["G1"], "note": [note_val]})],
            )
        ],
        gb_p,
    )
    reparsed_gb = parse_genbank(gb_p)[0].get_cds_features()[0]
    assert "fake_qual" not in reparsed_gb.qualifiers
    assert reparsed_gb.qualifiers["note"] == [note_val]


def test_t5_iter5_bug7_find_circular_rotation_neg_shift_and_origin_indels() -> None:
    """
    Iter 5 Bug 7:
      - find_circular_rotation must run MAFFT origin-junction refinement symmetrically on
        small negative rotations (using q_triple instead of q_double bounds) and must not
        bypass refinement via `has_straddling_exact` when `l_q != l_r` (origin indels).
    """
    rng = random.Random(314)
    ref_seq = _dna(rng, 2000)
    chars = list(ref_seq)
    for idx in range(1955, 2000, 10):
        chars[idx] = "C" if chars[idx] != "C" else "A"
    # Mechanism A: 6-bp deletion at 5..11 + SNPs near end so no straddling exact k-mers
    q_mech_a = "".join(chars[:5]) + "".join(chars[11:])
    for shift in (-50, 50):
        q_rot = q_mech_a[shift:] + q_mech_a[:shift]
        true_off = (-shift) % len(q_mech_a)
        found = find_circular_rotation(ref_seq, q_rot, mafft_bin=_mafft_bin())
        assert found == true_off, f"Mechanism A shift={shift}: {found} != {true_off}"

    # Mechanism B: 6-bp deletion right at origin 0..6 (l_q != l_r)
    q_del0 = ref_seq[6:]
    for shift in (-50, 50):
        q_rot = q_del0[shift:] + q_del0[:shift]
        true_off = (-shift) % len(q_del0)
        found = find_circular_rotation(ref_seq, q_rot, mafft_bin=_mafft_bin())
        assert found == true_off, f"Mechanism B del0 shift={shift}: {found} != {true_off}"

    # E2E circular alignment with CDS(0..600) and 6-bp deletion at 12..18 rotated -50
    orf_600 = _make_orf(random.Random(315), 200)
    ref_circ = orf_600 + _dna(random.Random(316), 1400)
    q_circ_base = ref_circ[:12] + ref_circ[18:]
    q_circ_rot = q_circ_base[-50:] + q_circ_base[:-50]
    r_ref_c = ViralRecord("ref", seq=ref_circ, features=[FeatureSpan("CDS", 0, 600, 1, {"gene": ["Rep"]})])
    r_q_c = ViralRecord("qry", seq=q_circ_rot)
    res_c = align_genomes([r_ref_c, r_q_c], reference=r_ref_c, circular=True, mafft_bin=_mafft_bin(), threads=1)
    assert res_c.summary_report["rotated_records"]["qry"] == 50
    assert res_c.blocks[0].aligned_seqs["qry"].startswith("ATG")


def test_t5_iter5_bug8_cohort_has_3p_partial_does_not_mask_late_frameshift() -> None:
    """
    Iter 5 Bug 8:
      - One 3'-partial record (is_partial_end=True) in a cohort must NOT disable the
        `non_partial_non_mod3` guard for complete, non-partial records with late 1-2 nt
        frameshifts (both 0 internal stops and >=1 internal stop must classify DEGRADED).
    """
    rng = random.Random(808)
    cds1 = _make_orf(rng, 30)  # 90 nt
    g1 = "AAAAAA" + cds1 + "TTTTTT"
    g2 = "AAAAAA" + cds1[:80]  # genuinely 3'-partial contig
    g3_no_stop = "AAAAAA" + (cds1[:-6] + "GC" + "TAA") + "TTTTTT"  # 89 nt, 0 internal stops
    g3_with_stop = "AAAAAA" + (cds1[:30] + "TAA" + cds1[33:-6] + "GC" + "TAA") + "TTTTTT"  # 89 nt, 1 internal stop

    for label, g3_seq in (("0_istops", g3_no_stop), ("1_istop", g3_with_stop)):
        r1 = ViralRecord("r1", seq=g1, features=[FeatureSpan("CDS", 6, 6 + len(cds1), 1, {"gene": ["g1"]})])
        r2 = ViralRecord(
            "r2",
            seq=g2,
            features=[FeatureSpan("CDS", 6, len(g2), 1, {"gene": ["g1"]}, is_partial_end=True)],
        )
        r3 = ViralRecord("r3", seq=g3_seq, features=[FeatureSpan("CDS", 6, 6 + len(cds1) - 1, 1, {"gene": ["g1"]})])
        res = align_genomes([r1, r2, r3], reference=r1, mafft_bin=_mafft_bin(), threads=1)
        qc_map = {q["record_id"]: q["classification"] for q in res.qc_records}
        assert qc_map["r1"] == "INTACT", (label, qc_map)
        assert qc_map["r2"] == "INTACT", (label, qc_map)
        assert qc_map["r3"] == "DEGRADED", (label, qc_map)


def test_t5_iter6_g1_fallback_and_gbk_case4a_carrier_without_core(tmp_path: Path) -> None:
    """
    Iter 6 G1:
      - Fallback union validation (under both --overlap-mode primary and default auto)
        and .gbk validation (with and without qc.tsv) must pass at 100% for both
        same-strand and opposite-strand Case 4A overlaps when an accessory carrier (q2)
        lacks the overlapping core CDS annotation, including partial overlaps and
        --priority-genes overrides, while still rejecting genuine frame-corrupted
        negative controls.
    """
    # 1. Same-strand Case 4A (CoreA +1 at 102..402; AccX +1 alt-frame at 49..451; q2 lacks CoreA)
    rng = random.Random(6101)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq_same = "".join(buf)

    r_ref = ViralRecord("ref", seq=seq_same, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]})])
    r_q1 = ViralRecord(
        "q1",
        seq=seq_same,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["AccX"]}),
        ],
    )
    r_q2 = ViralRecord("q2", seq=seq_same, features=[FeatureSpan("CDS", 49, 451, 1, {"gene": ["AccX"]})])
    raw_same_gbk = tmp_path / "same_raw.gbk"
    write_genbank([r_ref, r_q1, r_q2], raw_same_gbk)

    res_same = align_genomes(
        [r_ref, r_q1, r_q2],
        reference=r_ref,
        block_mode="union",
        overlap_mode="primary",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_same = write_alignment_outputs(
        result=res_same,
        input_records=[r_ref, r_q1, r_q2],
        output_prefix=tmp_path / "same_out",
        qc_tsv=tmp_path / "same_out.qc.tsv",
    )
    for rep in (
        validate_alignment(outs_same["fasta"], raw_path=raw_same_gbk, overlap_mode="primary", block_mode="union"),
        validate_alignment(outs_same["fasta"], raw_path=raw_same_gbk, block_mode="union"),
        validate_alignment(outs_same["gbk"], qc_tsv_path=outs_same["qc_tsv"]),
        validate_alignment(outs_same["gbk"]),
    ):
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, rep

    # Negative check: 1-bp shift of q1 in CoreA (even with alias gene name 'S', no AccX) must FAIL
    neg_raw = tmp_path / "neg_shift.gbk"
    neg_fa = tmp_path / "neg_shift.fasta"
    write_genbank(
        [
            r_ref,
            ViralRecord("q1", seq=seq_same, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["S"]})]),
        ],
        neg_raw,
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_same[:101] + "-" + seq_same[101:]),
            ViralRecord("q1", seq=seq_same[:410] + "-" + seq_same[410:]),
        ],
        neg_fa,
    )
    rep_neg_shift = validate_alignment(neg_fa, raw_path=neg_raw, block_mode="union", overlap_mode="primary")
    assert rep_neg_shift["passed"] is False

    # 2. Opposite-strand Case 4A (CoreA +1 at 150..450; AccX -1 at 100..499; q2 lacks CoreA)
    safe_cods = ["GGC", "AAG", "GGG", "CCC", "GAG", "CTG", "GCG", "CAG"]
    rng_opp = random.Random(6102)
    while True:
        flank_l = "".join(rng_opp.choice("ACGT") for _ in range(150))
        flank_r = "".join(rng_opp.choice("ACGT") for _ in range(150))
        ca = "ATG" + "".join(rng_opp.choice(safe_cods) for _ in range(98)) + "TGA"
        seq_opp = flank_l[:100] + "TTA" + flank_l[103:150] + ca + flank_r[:46] + "CAT" + flank_r[49:]
        rc_acc = reverse_complement(seq_opp[100:499])
        aa_acc = translate_dna(rc_acc, allow_partial=False)
        if aa_acc[:-1].count("*") == 0:
            break

    o_ref = ViralRecord("ref", seq=seq_opp, features=[FeatureSpan("CDS", 150, 450, 1, {"gene": ["CoreA"]})])
    o_q1 = ViralRecord(
        "q1",
        seq=seq_opp,
        features=[
            FeatureSpan("CDS", 150, 450, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 100, 499, -1, {"gene": ["AccX"]}),
        ],
    )
    o_q2 = ViralRecord("q2", seq=seq_opp, features=[FeatureSpan("CDS", 100, 499, -1, {"gene": ["AccX"]})])
    raw_opp_gbk = tmp_path / "opp_raw.gbk"
    write_genbank([o_ref, o_q1, o_q2], raw_opp_gbk)

    res_opp = align_genomes(
        [o_ref, o_q1, o_q2],
        reference=o_ref,
        block_mode="union",
        overlap_mode="primary",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_opp = write_alignment_outputs(
        result=res_opp,
        input_records=[o_ref, o_q1, o_q2],
        output_prefix=tmp_path / "opp_out",
        qc_tsv=tmp_path / "opp_out.qc.tsv",
    )
    for rep in (
        validate_alignment(outs_opp["fasta"], raw_path=raw_opp_gbk, overlap_mode="primary", block_mode="union"),
        validate_alignment(outs_opp["fasta"], raw_path=raw_opp_gbk, block_mode="union"),
        validate_alignment(outs_opp["gbk"], qc_tsv_path=outs_opp["qc_tsv"]),
        validate_alignment(outs_opp["gbk"]),
    ):
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, rep

    # 3. Partial overlap + priority_genes=["AccX"] in fallback & .gbk validation
    p_q1 = ViralRecord(
        "q1",
        seq=seq_same,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 49, 250, 1, {"gene": ["AccX"]}),
        ],
    )
    p_q2 = ViralRecord("q2", seq=seq_same, features=[FeatureSpan("CDS", 49, 250, 1, {"gene": ["AccX"]})])
    raw_part_gbk = tmp_path / "part_raw.gbk"
    write_genbank([r_ref, p_q1, p_q2], raw_part_gbk)
    res_part = align_genomes(
        [r_ref, p_q1, p_q2],
        reference=r_ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["AccX"],
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_part = write_alignment_outputs(
        result=res_part,
        input_records=[r_ref, p_q1, p_q2],
        output_prefix=tmp_path / "part_out",
        qc_tsv=tmp_path / "part_out.qc.tsv",
    )
    for rep in (
        validate_alignment(
            outs_part["fasta"],
            raw_path=raw_part_gbk,
            overlap_mode="primary",
            priority_genes=["AccX"],
            block_mode="union",
        ),
        validate_alignment(outs_part["gbk"], qc_tsv_path=outs_part["qc_tsv"]),
    ):
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, rep


def test_t5_iter6_g2_write_geneious_and_gff3_circular_codon_start(tmp_path: Path) -> None:
    """
    Iter 6 G2:
      - write_geneious must pass circular=is_circular_doc to resolve_feature_bio_5p_phase
        so circular 0..seq_len multi-exon CDSs with origin_wrapped=False and sub_phases=[2, 0]
        emit codon_start=1 (not 3) and pass validate_alignment(..., circular=True).
      - write_gff3 must honor LOCUS circular metadata consistently across origin_wrapped,
        bio_order_indices, and resolve_feature_bio_5p_phase.
    """
    import xml.etree.ElementTree as ET
    import zipfile

    s900 = "ATG" + "GCT" * 298 + "TAA"
    rc1 = ViralRecord(
        "c1",
        seq=s900,
        features=[
            FeatureSpan(
                "CDS",
                0,
                900,
                1,
                {"gene": ["CircORF"]},
                sub_locations=[(0, 44), (854, 900)],
                phase=0,
                sub_phases=[2, 0],
                origin_wrapped=False,
            )
        ],
        metadata={"LOCUS": "c1 900 bp DNA circular VRL"},
    )
    rc2 = ViralRecord(
        "c2",
        seq=s900,
        features=[
            FeatureSpan(
                "CDS",
                0,
                900,
                1,
                {"gene": ["CircORF"]},
                sub_locations=[(0, 44), (854, 900)],
                phase=0,
                sub_phases=[2, 0],
                origin_wrapped=False,
            )
        ],
        metadata={"LOCUS": "c2 900 bp DNA circular VRL"},
    )
    gen_p = tmp_path / "circ_subphase.geneious"
    write_geneious([rc1, rc2], gen_p, circular=True)
    with zipfile.ZipFile(gen_p, "r") as zf:
        root = ET.fromstring(zf.read(zf.namelist()[0]))
    quals = [(q.findtext("name"), q.findtext("value")) for q in root.findall(".//qualifiers/qualifier")]
    assert [v for k, v in quals if k == "codon_start"] == ["1", "1"]

    val_g = validate_alignment(gen_p, circular=True)
    assert val_g["passed"] is True and val_g["overall_consistency_pct"] == 100.0, val_g

    gff_p = tmp_path / "circ_locus.gff3"
    write_gff3([rc1], gff_p)
    gff_text = gff_p.read_text(encoding="utf-8")
    assert "origin_wrapped=true" in gff_text
    reparsed = parse_gff3(gff_p)["c1"][0]
    assert reparsed.origin_wrapped is True
    assert reparsed.phase == 0


def test_t5_iter6_g3_union_case4a_multi_anchor_overlap(tmp_path: Path) -> None:
    """
    Iter 6 G3:
      - In --block-mode union, Case 4A accessory ORFs overlapping multiple Tier-1 core CDSs
        (e.g. CoreA and CoreB across an intergenic region, with or without an insertion)
        must partition across all overlapping anchors without stealing downstream core CDS
        sequence into 0-width blocks or truncating CoreB.
    """
    rng = random.Random(6301)

    def _mk(n_codons: int) -> str:
        cods = ["GCT", "AAA", "GGG", "CCC", "TTT", "GAT", "GAG", "CTG"]
        return "ATG" + "".join(rng.choice(cods) for _ in range(n_codons - 2)) + "TAA"

    # 1. Homologous IGR (9 nt) bridged by AccX (149..359) across CoreA (100..250) and CoreB (259..409)
    seq1 = _dna(rng, 100) + _mk(50) + _dna(rng, 9) + _mk(50) + _dna(rng, 191)
    r_ref = ViralRecord(
        "ref",
        seq=seq1,
        features=[
            FeatureSpan("CDS", 100, 250, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 259, 409, 1, {"gene": ["CoreB"]}),
        ],
    )
    r_q1 = ViralRecord(
        "q1",
        seq=seq1,
        features=[
            FeatureSpan("CDS", 100, 250, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 259, 409, 1, {"gene": ["CoreB"]}),
            FeatureSpan("CDS", 149, 359, 1, {"gene": ["AccX"]}),
        ],
    )
    r_q2 = ViralRecord(
        "q2",
        seq=seq1,
        features=[FeatureSpan("CDS", 149, 359, 1, {"gene": ["AccX"]})],
    )
    res1 = align_genomes(
        [r_ref, r_q1, r_q2],
        reference=r_ref,
        overlap_mode="primary",
        block_mode="union",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    by_name1 = {b.name: b for b in res1.blocks}
    assert "OVERLAP_CoreA_AccX_149_250" in by_name1
    assert "CDS_AccX_250_259" in by_name1
    assert "OVERLAP_CoreB_AccX_259_359" in by_name1
    assert "CDS_CoreB_359_409" in by_name1
    assert len(by_name1["CDS_CoreB_359_409"].aligned_seqs["q1"].replace("-", "")) == 50
    assert all(
        q["completeness"] == 100.0 and q["classification"] == "INTACT"
        for q in res1.qc_records
        if q["gene_name"] in ("CoreA", "CoreB")
    )
    assert all(
        q["outlier_flags"] == "NONE"
        for q in res1.qc_records
        if q["record_id"] == "q1" and q["block_name"] == "CDS_AccX_250_259"
    )
    outs1 = write_alignment_outputs(
        result=res1,
        input_records=[r_ref, r_q1, r_q2],
        output_prefix=tmp_path / "g3_igr",
        blocks_tsv=tmp_path / "g3_igr.blocks.tsv",
        qc_tsv=tmp_path / "g3_igr.qc.tsv",
        manifest=tmp_path / "g3_igr.manifest.json",
    )
    raw1_gb = tmp_path / "g3_igr_raw.gbk"
    write_genbank([r_ref, r_q1, r_q2], raw1_gb)
    for kw in (
        {"manifest_path": outs1["manifest"], "qc_tsv_path": outs1["qc_tsv"]},
        {"blocks_tsv_path": outs1["blocks_tsv"], "qc_tsv_path": outs1["qc_tsv"]},
        {"raw_path": raw1_gb, "overlap_mode": "primary", "block_mode": "union"},
    ):
        v1 = validate_alignment(outs1["fasta"], **kw)
        assert v1["passed"] is True and v1["overall_consistency_pct"] == 100.0, (kw, v1)

    # 2. Non-homologous 90-bp insertion between CoreA and CoreB in q1/q2 (0-width mid block)
    igr9 = _dna(rng, 9)
    ins90 = _dna(rng, 90)
    core_a = _mk(50)
    core_b = _mk(50)
    fl_l = _dna(rng, 100)
    fl_r = _dna(rng, 100)
    seq_r2 = fl_l + core_a + igr9 + core_b + fl_r
    seq_q2 = fl_l + core_a + igr9[:3] + ins90 + igr9[3:] + core_b + fl_r
    r2_ref = ViralRecord(
        "ref",
        seq=seq_r2,
        features=[
            FeatureSpan("CDS", 100, 250, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 259, 409, 1, {"gene": ["CoreB"]}),
        ],
    )
    r2_q1 = ViralRecord(
        "q1",
        seq=seq_q2,
        features=[
            FeatureSpan("CDS", 100, 250, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 349, 499, 1, {"gene": ["CoreB"]}),
            FeatureSpan("CDS", 149, 449, 1, {"gene": ["AccX"]}),
        ],
    )
    res2 = align_genomes(
        [r2_ref, r2_q1],
        reference=r2_ref,
        overlap_mode="primary",
        block_mode="union",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    mid_blks = [b for b in res2.blocks if b.name.startswith("CDS_AccX_") and b.ref_start == b.ref_end]
    assert len(mid_blks) == 1
    assert len(mid_blks[0].aligned_seqs["q1"].replace("-", "")) == 99
    assert all(
        q["completeness"] == 100.0 and q["classification"] == "INTACT"
        for q in res2.qc_records
        if q["gene_name"] in ("CoreA", "CoreB")
    )


def test_t5_iter6_g4_find_circular_rotation_large_indels() -> None:
    """
    Iter 6 G4:
      - find_circular_rotation must use origin-signed k-mer voting and uncapped
        origin-junction refinement pad so circular genomes differing by ~200 bp
        non-origin indels (deletions, insertions, and compensating indels) rotate
        accurately at both origin-0 and arbitrary rotated positions without tearing
        origin-spanning or 3' CDSs across the circular seam.
    """
    from smart_align.preprocess import find_circular_rotation

    rng = random.Random(123)
    cods = ["GCT", "AAA", "GGG", "CCC", "TTT", "GAT", "GAG", "CTG"]

    def _mk(n_codons: int) -> str:
        return "ATG" + "".join(rng.choice(cods) for _ in range(n_codons - 2)) + "TAA"

    # 1. ~201 bp deletion in first half with origin-spanning OriginCDS
    acc = _mk(66) + "AAA"  # 201 nt
    cds_wrap = _mk(100)  # 300 nt
    ref_seq = cds_wrap[200:] + _dna(rng, 300) + acc + _dna(rng, 1199) + cds_wrap[:200]
    q_del_seq = ref_seq[:400] + ref_seq[601:]
    assert find_circular_rotation(ref_seq, q_del_seq, mafft_bin=_mafft_bin()) == 0
    for rot_pos in (500, 1200):
        q_del_rot = q_del_seq[rot_pos:] + q_del_seq[:rot_pos]
        true_off = len(q_del_seq) - rot_pos
        assert find_circular_rotation(ref_seq, q_del_rot, mafft_bin=_mafft_bin()) == true_off

    r_ref = ViralRecord(
        "ref",
        seq=ref_seq,
        features=[
            FeatureSpan("CDS", 0, len(ref_seq), 1, {"gene": ["OriginCDS"]}, sub_locations=[(1800, 2000), (0, 100)], origin_wrapped=True),
            FeatureSpan("CDS", 400, 601, 1, {"gene": ["Acc"]}),
        ],
    )
    r_q_del = ViralRecord("q_del", seq=q_del_seq)
    res_del = align_genomes(
        [r_ref, r_q_del],
        reference=r_ref,
        circular=True,
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    assert not res_del.summary_report.get("rotated_records")
    blk_by_name = {b.name: b for b in res_del.blocks}
    assert len(blk_by_name["CDS_OriginCDS_part1_1800_2000"].aligned_seqs["q_del"].replace("-", "")) == 200
    assert len(blk_by_name["CDS_OriginCDS_part2_0_100"].aligned_seqs["q_del"].replace("-", "")) == 100

    # 2. ~200 bp insertion in first half (origin-0 and rotated)
    ref_ins = _dna(rng, 1800)
    ins200 = _dna(rng, 200)
    q_ins = ref_ins[:400] + ins200 + ref_ins[400:]
    assert find_circular_rotation(ref_ins, q_ins, mafft_bin=_mafft_bin()) == 0
    q_ins_r500 = q_ins[500:] + q_ins[:500]
    assert find_circular_rotation(ref_ins, q_ins_r500, mafft_bin=_mafft_bin()) == len(q_ins) - 500

    # 3. Compensating indels (200 bp del + 200 bp ins, l_q == l_r)
    ref_comp = _dna(rng, 2000)
    q_comp = ref_comp[:300] + ref_comp[500:1500] + ins200 + ref_comp[1500:]
    assert find_circular_rotation(ref_comp, q_comp, mafft_bin=_mafft_bin()) == 0
    q_comp_r700 = q_comp[700:] + q_comp[:700]
    assert find_circular_rotation(ref_comp, q_comp_r700, mafft_bin=_mafft_bin()) == len(q_comp) - 700


def test_t5_iter6b_finding1_truncated_ortholog_shift_not_masked_in_union(tmp_path: Path) -> None:
    """
    Iter 6b Finding 1 + Reviewer 1 Minor Obs 1:
      - A truncated alias ortholog ('S', 75% length of ref CoreA) with a genuine 1-bp
        alignment frameshift must NOT be promoted to CDS_OVERLAP or excluded as DEGRADED
        in fallback union validation (passed=False across reference, union+primary, union+auto),
        even when qc.tsv contains an unrelated OVERLAP_* row elsewhere in the genome.
    """
    rng = random.Random(6101)
    cods = ["GCT", "AAA", "GGG", "CCC", "TTT", "GAT", "GAG", "CTG"]
    seq_same = (
        "A" * 102
        + "ATG"
        + "".join(rng.choice(cods) for _ in range(73))
        + "TAA"
        + "".join(rng.choice(cods) for _ in range(24))
        + "TAA"
        + "T" * 100
    )
    assert seq_same[324:327] == "TAA"
    r_ref = ViralRecord(
        "ref",
        seq=seq_same,
        features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]})],
    )
    r_q1 = ViralRecord(
        "q1",
        seq=seq_same,
        features=[FeatureSpan("CDS", 102, 327, 1, {"gene": ["S"]})],
    )
    raw_gbk = tmp_path / "f1_raw.gbk"
    aln_fa = tmp_path / "f1_aln.fasta"
    write_genbank([r_ref, r_q1], raw_gbk)
    write_fasta(
        [
            ViralRecord("ref", seq=seq_same[:90] + "-" + seq_same[90:]),
            ViralRecord("q1", seq=seq_same[:410] + "-" + seq_same[410:]),
        ],
        aln_fa,
    )

    rep_ref = validate_alignment(aln_fa, raw_path=raw_gbk, block_mode="reference", overlap_mode="primary")
    rep_uni_pri = validate_alignment(aln_fa, raw_path=raw_gbk, block_mode="union", overlap_mode="primary")
    rep_uni_auto = validate_alignment(aln_fa, raw_path=raw_gbk, block_mode="union")
    assert rep_ref["passed"] is False
    assert rep_uni_pri["passed"] is False
    assert rep_uni_auto["passed"] is False

    # Reviewer 1 Minor Obs 1: unrelated OVERLAP_* row elsewhere in qc.tsv must not promote CoreA/S
    qc_unrelated = tmp_path / "unrelated_ov.qc.tsv"
    qc_unrelated.write_text(
        "record_id\tblock_name\tgene_name\tref_start\tref_end\tseq_start\tseq_end\tcompleteness\tinternal_stops\tframeshifts\tpct_n\tliftover_identity\tboundary_delta_5p\tboundary_delta_3p\tclassification\toutlier_flags\n"
        "ref\tOVERLAP_Other1_Other2_10_60\tOther1\t10\t60\t10\t60\t100.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n"
        "q1\tCDS_CoreA_102_402\tS\t102\t402\t102\t327\t75.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n",
        encoding="utf-8",
    )
    rep_uni_qc = validate_alignment(
        aln_fa,
        raw_path=raw_gbk,
        qc_tsv_path=qc_unrelated,
        block_mode="union",
        overlap_mode="primary",
    )
    assert rep_uni_qc["passed"] is False

    # Alias-named full-length union CDS block with qc.tsv in auto overlap mode must not be
    # misclipped as NON_CODING when ref_cand has an INTACT CDS QC row at the same coords.
    alias_raw = tmp_path / "f1_alias_raw.gbk"
    alias_fa = tmp_path / "f1_alias_aln.fasta"
    write_genbank(
        [
            r_ref,
            ViralRecord("q1", seq=seq_same, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["S"]})]),
        ],
        alias_raw,
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_same[:90] + "-" + seq_same[90:]),
            ViralRecord("q1", seq=seq_same[:410] + "-" + seq_same[410:]),
        ],
        alias_fa,
    )
    qc_alias = tmp_path / "alias_union.qc.tsv"
    qc_alias.write_text(
        "record_id\tblock_name\tgene_name\tref_start\tref_end\tseq_start\tseq_end\tcompleteness\tinternal_stops\tframeshifts\tpct_n\tliftover_identity\tboundary_delta_5p\tboundary_delta_3p\tclassification\toutlier_flags\n"
        "ref\tCDS_S_102_102\tS\t102\t102\t102\t402\t100.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n"
        "q1\tCDS_S_102_102\tS\t102\t102\t102\t402\t100.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n",
        encoding="utf-8",
    )
    rep_alias_qc = validate_alignment(
        alias_fa,
        raw_path=alias_raw,
        qc_tsv_path=qc_alias,
        block_mode="union",
    )
    assert rep_alias_qc["passed"] is False


def test_t5_iter6b_finding2_multi_anchor_priority_genes_missing_downstream_core_qc(
    tmp_path: Path,
) -> None:
    """
    Iter 6b Finding 2:
      - When priority_genes selects a multi-anchor accessory ORF (AccX spanning CoreA/B/C)
        and a carrier (q2) has CoreA + AccX but lacks downstream core annotations (CoreB/CoreC),
        Step 5 must fall back to segment bounds qs/qe rather than full gene q_ps/q_pe,
        avoiding bogus boundary_delta_5p/3p and HIGH_BOUNDARY_DELTA QC flags.
    """
    rng = random.Random(6202)
    safe_c = ["GCG", "GAG", "CCG", "GGG", "CGG"]
    core_a = "ATG" + "".join(rng.choice(safe_c) for _ in range(48)) + "TAA"
    igr1 = "GCG" * 3
    core_b = "ATG" + "".join(rng.choice(safe_c) for _ in range(48)) + "TAA"
    igr2 = "GAG" * 3
    core_c = "ATG" + "".join(rng.choice(safe_c) for _ in range(48)) + "TAA"
    seq3 = (
        "A" * 62
        + "ATG"
        + "GCG" * 11
        + "GC"
        + core_a
        + igr1
        + core_b
        + igr2
        + core_c
        + "GCG" * 13
        + "G"
        + "TAA"
        + "T" * 80
    )
    assert translate_dna(seq3[100:250], allow_partial=False)[:-1].count("*") == 0
    assert translate_dna(seq3[259:409], allow_partial=False)[:-1].count("*") == 0
    assert translate_dna(seq3[418:568], allow_partial=False)[:-1].count("*") == 0
    assert translate_dna(seq3[62:611], allow_partial=False)[:-1].count("*") == 0

    f_ref = ViralRecord(
        "ref",
        seq=seq3,
        features=[
            FeatureSpan("CDS", 100, 250, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 259, 409, 1, {"gene": ["CoreB"]}),
            FeatureSpan("CDS", 418, 568, 1, {"gene": ["CoreC"]}),
        ],
    )
    f_q1 = ViralRecord(
        "q1",
        seq=seq3,
        features=[
            FeatureSpan("CDS", 100, 250, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 259, 409, 1, {"gene": ["CoreB"]}),
            FeatureSpan("CDS", 418, 568, 1, {"gene": ["CoreC"]}),
            FeatureSpan("CDS", 62, 611, 1, {"gene": ["AccX"]}),
        ],
    )
    f_q2 = ViralRecord(
        "q2",
        seq=seq3,
        features=[
            FeatureSpan("CDS", 100, 250, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 62, 611, 1, {"gene": ["AccX"]}),
        ],
    )
    res = align_genomes(
        [f_ref, f_q1, f_q2],
        reference=f_ref,
        overlap_mode="primary",
        priority_genes=["AccX"],
        block_mode="union",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    q2_ov_rows = [
        q for q in res.qc_records if q["record_id"] == "q2" and q["block_name"].startswith("OVERLAP_")
    ]
    assert {q["block_name"] for q in q2_ov_rows} >= {
        "OVERLAP_CoreA_AccX_100_250",
        "OVERLAP_CoreB_AccX_259_409",
        "OVERLAP_CoreC_AccX_418_568",
    }
    for qr in q2_ov_rows:
        assert qr["boundary_delta_5p"] == 0, qr
        assert qr["boundary_delta_3p"] == 0, qr
        assert qr["outlier_flags"] == "NONE", qr

    outs = write_alignment_outputs(
        result=res,
        input_records=[f_ref, f_q1, f_q2],
        output_prefix=tmp_path / "f2_out",
        qc_tsv=tmp_path / "f2_out.qc.tsv",
        manifest=tmp_path / "f2_out.manifest.json",
    )
    val = validate_alignment(outs["fasta"], manifest_path=outs["manifest"], qc_tsv_path=outs["qc_tsv"])
    assert val["passed"] is True and val["overall_consistency_pct"] == 100.0, val


def test_t5_iter6b_finding3_genbank_comment_priority_genes_trailing_comment(
    tmp_path: Path,
) -> None:
    """
    Iter 6b Finding 3:
      - write_genbank must terminate Smart-Align COMMENT metadata with ';'.
      - GenBank COMMENT parsing in validator.py must not merge subsequent COMMENT lines
        into priority_genes even when no trailing ';' is present before the next COMMENT.
    """
    rng = random.Random(6303)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq_same = "".join(buf)

    r_ref = ViralRecord("ref", seq=seq_same, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]})])
    r_q1 = ViralRecord(
        "q1",
        seq=seq_same,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["AccX"]}),
        ],
    )
    r_q2 = ViralRecord("q2", seq=seq_same, features=[FeatureSpan("CDS", 49, 451, 1, {"gene": ["AccX"]})])
    res = align_genomes(
        [r_ref, r_q1, r_q2],
        reference=r_ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["AccX"],
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs = write_alignment_outputs(
        result=res,
        input_records=[r_ref, r_q1, r_q2],
        output_prefix=tmp_path / "f3_out",
    )
    gbk_txt = outs["gbk"].read_text(encoding="utf-8")
    assert "priority_genes=AccX;" in gbk_txt

    # Inject a trailing COMMENT line after priority_genes=AccX (without semicolon).
    gbk_lines = []
    skip_cont = False
    for ln in gbk_txt.splitlines():
        if ln.startswith("COMMENT ") and "Smart-Align:" in ln:
            gbk_lines.append("COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;")
            gbk_lines.append("            priority_genes=AccX")
            gbk_lines.append("COMMENT     Extra trailing comment")
            skip_cont = True
        elif skip_cont and ln.startswith("            "):
            continue
        else:
            skip_cont = False
            gbk_lines.append(ln)
    mod_gbk = tmp_path / "f3_trailing_comment.gbk"
    mod_gbk.write_text("\n".join(gbk_lines) + "\n", encoding="utf-8")
    parsed_mod = parse_genbank(mod_gbk)
    assert len(parsed_mod[0].metadata.get("comment_entries", [])) == 2
    val_clean = validate_alignment(mod_gbk)
    assert val_clean["passed"] is True and val_clean["overall_consistency_pct"] == 100.0, val_clean

    # Now create a shifted .gbk with the exact same trailing COMMENT line where AccX in q2 is shifted by 1 bp
    shift_gbk = tmp_path / "f3_shifted_raw_out.gbk"
    write_genbank(
        [
            ViralRecord("ref", seq=seq_same[:470] + "-" + seq_same[470:], features=r_ref.features),
            ViralRecord("q1", seq=seq_same[:470] + "-" + seq_same[470:], features=r_q1.features),
            ViralRecord(
                "q2",
                seq=seq_same[:150] + "-" + seq_same[150:],
                features=[FeatureSpan("CDS", 49, 452, 1, {"gene": ["AccX"]})],
            ),
        ],
        shift_gbk,
        overlap_mode="primary",
        block_mode="union",
        priority_genes=["AccX"],
    )
    shift_lines = []
    skip_cont = False
    for ln in shift_gbk.read_text(encoding="utf-8").splitlines():
        if ln.startswith("COMMENT ") and "Smart-Align:" in ln:
            shift_lines.append("COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;")
            shift_lines.append("            priority_genes=AccX")
            shift_lines.append("COMMENT     Extra trailing comment")
            skip_cont = True
        elif skip_cont and ln.startswith("            "):
            continue
        else:
            skip_cont = False
            shift_lines.append(ln)
    shift_gbk.write_text("\n".join(shift_lines) + "\n", encoding="utf-8")
    val_shift = validate_alignment(shift_gbk)
    assert val_shift["passed"] is False, val_shift


def test_t5_iter6c_union_nucleotide_alias_ortholog_and_clipped_coding(tmp_path: Path) -> None:
    """
    Iter 6c (Reviewer 1 Finding 1):
      - Under fallback block_mode="union" + overlap_mode="nucleotide", genuine 1-nt
        frameshifts in truncated/full-length alias orthologs ('S' vs 'CoreA') and in
        AUS-CoV-like accessory union blocks ('ORFx' vs 'hypothetical protein CDS')
        must NOT be masked by acc_ov_spans (passed=False with and without qc_tsv).
      - Genuine coexisting dual-coding overlaps in union+nucleotide still clip cleanly
        (clipped_coding clips _ref_seg_cols/_ref_seg_map to [rs_seg, re_seg)) and pass
        at 100.0% while rejecting 1-nt shifts inside the clipped coding segments.
    """
    rng = random.Random(6401)
    cods = ["GCT", "AAA", "GGG", "CCC", "TTT", "GAT", "GAG", "CTG"]
    seq_same = (
        "A" * 102
        + "ATG"
        + "".join(rng.choice(cods) for _ in range(73))
        + "TAA"
        + "".join(rng.choice(cods) for _ in range(24))
        + "TAA"
        + "T" * 100
    )
    r_ref = ViralRecord("ref", seq=seq_same, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]})])
    for tag, q_end in (("trunc", 327), ("full", 402)):
        raw_gbk = tmp_path / f"{tag}_raw.gbk"
        aln_fa = tmp_path / f"{tag}_aln.fasta"
        write_genbank(
            [r_ref, ViralRecord("q1", seq=seq_same, features=[FeatureSpan("CDS", 102, q_end, 1, {"gene": ["S"]})])],
            raw_gbk,
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_same[:90] + "-" + seq_same[90:]),
                ViralRecord("q1", seq=seq_same[:410] + "-" + seq_same[410:]),
            ],
            aln_fa,
        )
        qc_p = tmp_path / f"{tag}_qc.tsv"
        qc_p.write_text(
            "record_id\tblock_name\tgene_name\tref_start\tref_end\tseq_start\tseq_end\tcompleteness\tinternal_stops\tframeshifts\tpct_n\tliftover_identity\tboundary_delta_5p\tboundary_delta_3p\tclassification\toutlier_flags\n"
            f"ref\tCDS_CoreA_102_402\tCoreA\t102\t402\t102\t402\t100.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n"
            f"q1\tCDS_CoreA_102_402\tCoreA\t102\t402\t102\t{q_end}\t100.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n",
            encoding="utf-8",
        )
        for om in ("nucleotide", "primary", "auto"):
            for use_qc in (None, qc_p):
                rep = validate_alignment(
                    aln_fa,
                    raw_path=raw_gbk,
                    qc_tsv_path=use_qc,
                    block_mode="union",
                    overlap_mode=om,
                )
                assert rep["passed"] is False, (tag, om, use_qc, rep)

    # AUS-CoV-like accessory union block absent from reference: hypothetical protein CDS (609 nt) vs ORFx (570 nt)
    core_a = _make_orf(rng, 40)
    orfx_609 = "ATG" + "".join(rng.choice(cods) for _ in range(201)) + "TAA"
    orfx_570 = orfx_609[:567] + "TAA"
    core_b = _make_orf(rng, 40)
    rec_ref = ViralRecord(
        "ref",
        seq="A" * 30 + core_a + "C" * 20 + core_b + "T" * 30,
        features=[
            FeatureSpan("CDS", 30, 150, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 170, 290, 1, {"gene": ["CoreB"]}),
        ],
    )
    rec_hp = ViralRecord(
        "q_hp",
        seq="A" * 30 + core_a + "G" * 10 + orfx_609 + "C" * 20 + core_b + "T" * 30,
        features=[
            FeatureSpan("CDS", 30, 150, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 160, 769, 1, {"gene": ["hypothetical protein CDS"]}),
            FeatureSpan("CDS", 789, 909, 1, {"gene": ["CoreB"]}),
        ],
    )
    rec_orfx = ViralRecord(
        "q_orfx",
        seq="A" * 30 + core_a + "G" * 10 + orfx_570 + "C" * 20 + core_b + "T" * 30,
        features=[
            FeatureSpan("CDS", 30, 150, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 160, 730, 1, {"gene": ["ORFx"]}),
            FeatureSpan("CDS", 750, 870, 1, {"gene": ["CoreB"]}),
        ],
    )
    res_u = align_genomes(
        [rec_ref, rec_hp, rec_orfx],
        reference=rec_ref,
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    d_orfx = tmp_path / "orfx_u"
    d_orfx.mkdir()
    write_fasta([rec_ref, rec_hp, rec_orfx], d_orfx / "raw.fa")
    write_gff3([rec_ref, rec_hp, rec_orfx], d_orfx / "raw.gff")
    outs_u = write_alignment_outputs(
        res_u,
        [rec_ref, rec_hp, rec_orfx],
        d_orfx / "aln",
        qc_tsv=d_orfx / "qc.tsv",
        manifest=d_orfx / "m.json",
    )
    aln_u = _read_fasta_dict(outs_u["fasta"])
    # Shift q_orfx by 1 nt inside CDS_ORFx (around raw col 400 -> aln col where q_orfx has non-gap)
    c_pos, r_cnt = 0, 0
    while r_cnt < 400:
        if aln_u["q_orfx"][c_pos] != "-":
            r_cnt += 1
        c_pos += 1
    while aln_u["q_orfx"][c_pos] == "-":
        c_pos += 1
    s_orig = aln_u["q_orfx"]
    j_gap = s_orig.find("-", c_pos + 1)
    assert j_gap != -1
    s_shift = s_orig[:c_pos] + "-" + s_orig[c_pos:j_gap] + s_orig[j_gap + 1 :]
    assert s_shift.replace("-", "") == s_orig.replace("-", "")
    shift_fa = d_orfx / "shift.fa"
    write_fasta(
        [
            ViralRecord("ref", seq=aln_u["ref"]),
            ViralRecord("q_hp", seq=aln_u["q_hp"]),
            ViralRecord("q_orfx", seq=s_shift),
        ],
        shift_fa,
    )
    for om in ("nucleotide", "auto"):
        for use_qc in (outs_u["qc_tsv"], None):
            rep_s = validate_alignment(
                shift_fa,
                raw_path=d_orfx / "raw.fa",
                gff_path=d_orfx / "raw.gff",
                qc_tsv_path=use_qc,
                block_mode="union",
                overlap_mode=om,
            )
            assert rep_s["passed"] is False and rep_s["lossless_ok"] is True, (om, use_qc, rep_s)

    # Genuine interior dual-coding overlap in union+nucleotide splitting Core1 into two clipped segments
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    core1_long = "ATG" + "".join(rng.choice(safe) for _ in range(48)) + "TAA"  # 150 nt
    core2_long = _make_orf(rng, 30)
    # Acc spans 41..101 (60 nt) strictly inside Core1 (0..150) on frame 2 -> splits Core1 into [0,41) & [101,150)
    seq_c = core1_long + core2_long
    assert "*" not in translate_dna(seq_c[41:101], allow_partial=False)
    recs_clip = [
        ViralRecord(
            "ref",
            seq=seq_c,
            features=[
                FeatureSpan("CDS", 0, 150, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 150, 240, 1, {"gene": ["Core2"]}),
            ],
        ),
        ViralRecord(
            "rec1",
            seq=seq_c,
            features=[
                FeatureSpan("CDS", 0, 150, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 41, 101, 1, {"gene": ["Acc"]}),
                FeatureSpan("CDS", 150, 240, 1, {"gene": ["Core2"]}),
            ],
        ),
        ViralRecord("rec2", seq=seq_c[:60] + seq_c[61:], features=[]),
    ]
    d_clip = tmp_path / "clip_u"
    d_clip.mkdir()
    write_fasta(recs_clip, d_clip / "raw.fa")
    write_gff3(recs_clip, d_clip / "raw.gff")
    res_clip = align_genomes(
        recs_clip,
        reference=recs_clip[0],
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_clip = write_alignment_outputs(
        res_clip,
        recs_clip,
        d_clip / "aln",
        blocks_bed=d_clip / "b.bed",
        blocks_tsv=d_clip / "b.tsv",
        manifest=d_clip / "m.json",
        qc_tsv=d_clip / "qc.tsv",
    )
    for kw in (
        {"manifest_path": outs_clip["manifest"]},
        {"blocks_tsv_path": outs_clip["blocks_tsv"]},
        {"blocks_bed_path": outs_clip["blocks_bed"]},
        {},
    ):
        for use_qc in (outs_clip["qc_tsv"], None):
            rep_c = validate_alignment(
                outs_clip["fasta"],
                raw_path=d_clip / "raw.fa",
                gff_path=d_clip / "raw.gff",
                qc_tsv_path=use_qc,
                block_mode="union",
                overlap_mode="nucleotide",
                **kw,
            )
            assert rep_c["passed"] is True and rep_c["overall_consistency_pct"] == 100.0, (kw, use_qc, rep_c)

    # Shift inside clipped [101, 150) segment must fail
    aln_c = _read_fasta_dict(outs_clip["fasta"])
    # pos 120 in rec1 is inside [101, 150)
    c_p2, r_c2 = 0, 0
    while r_c2 < 120:
        if aln_c["rec1"][c_p2] != "-":
            r_c2 += 1
        c_p2 += 1
    while aln_c["rec1"][c_p2] == "-":
        c_p2 += 1
    d_cn = tmp_path / "clip_neg"
    d_cn.mkdir()
    recs_cn = [
        recs_clip[0],
        ViralRecord(
            "rec1",
            seq=seq_c[:120] + seq_c[121:],
            features=[
                FeatureSpan("CDS", 0, 149, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 41, 101, 1, {"gene": ["Acc"]}),
                FeatureSpan("CDS", 149, 239, 1, {"gene": ["Core2"]}),
            ],
        ),
        recs_clip[2],
    ]
    write_fasta(recs_cn, d_cn / "raw.fa")
    write_gff3(recs_cn, d_cn / "raw.gff")
    write_fasta(
        [
            ViralRecord("ref", seq=aln_c["ref"]),
            ViralRecord("rec1", seq=aln_c["rec1"][:c_p2] + "-" + aln_c["rec1"][c_p2 + 1 :]),
            ViralRecord("rec2", seq=aln_c["rec2"]),
        ],
        d_cn / "aln.fa",
    )
    rep_cn = validate_alignment(
        d_cn / "aln.fa",
        raw_path=d_cn / "raw.fa",
        gff_path=d_cn / "raw.gff",
        block_mode="union",
        overlap_mode="nucleotide",
    )
    assert rep_cn["passed"] is False, rep_cn


def test_t5_iter6c_genbank_space_wrapped_priority_genes_roundtrip(tmp_path: Path) -> None:
    """
    Iter 6c (Reviewer 2 Finding 1):
      - When write_genbank wraps a space-containing priority_genes entry across 68-col
        lines (e.g. 'hypothetical protein\\n            delta;'), validator.py must
        preserve the full gene name up to the closing ';' and match manifest validation
        (passed=True, 100.0%, identical DEGRADED exclusion on CDS_OVERLAP).
    """
    rng = random.Random(6501)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq_wrap = "".join(buf)

    seq_ref_w = seq_wrap[:249] + "G" + seq_wrap[249:270] + "CC" + seq_wrap[270:]
    rw_ref = ViralRecord(
        "ref",
        seq=seq_ref_w,
        features=[FeatureSpan("CDS", 102, 405, 1, {"gene": ["hypothetical protein"]})],
    )
    rw_q1 = ViralRecord(
        "q1",
        seq=seq_wrap,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["hypothetical protein"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["hypothetical protein delta"]}),
        ],
    )
    rw_q2 = ViralRecord(
        "q2",
        seq=seq_wrap,
        features=[
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["hypothetical protein delta"]}),
        ],
    )
    pg_list = ["GeneAlphaOnePlus", "GeneBetaTwo", "hypothetical protein delta"]
    res_w = align_genomes(
        [rw_ref, rw_q1, rw_q2],
        reference=rw_ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=pg_list,
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_w = write_alignment_outputs(
        res_w,
        [rw_ref, rw_q1, rw_q2],
        tmp_path / "wrap_out",
        qc_tsv=tmp_path / "wrap.qc.tsv",
        manifest=tmp_path / "wrap.manifest.json",
    )
    gbk_txt = outs_w["gbk"].read_text(encoding="utf-8")
    assert "hypothetical protein\n            delta;" in gbk_txt

    val_man = validate_alignment(outs_w["fasta"], manifest_path=outs_w["manifest"], qc_tsv_path=outs_w["qc_tsv"])
    val_gbk = validate_alignment(outs_w["gbk"])
    assert val_man["passed"] is True and val_man["overall_consistency_pct"] == 100.0, val_man
    assert val_gbk["passed"] is True and val_gbk["overall_consistency_pct"] == 100.0, val_gbk
    assert val_gbk["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}
    assert val_man["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}
    assert [b["block_type"] for b in val_gbk["per_block"]] == [
        "CDS",
        "CDS_OVERLAP",
        "CDS",
    ]

    # Negative control: lossless 1-bp shift in q2 inside the wrapped-priority-gene overlap must fail via .gbk
    gbk_recs = parse_genbank(outs_w["gbk"])
    q2_s = gbk_recs[2].seq
    # q2 has alignment gaps from ref's 3-nt insertion around col ~300; move one gap to col 200 (lossless)
    j_gap = q2_s.find("-", 201)
    if j_gap == -1:
        j_gap = q2_s.rfind("-", 0, 200)
    assert j_gap != -1
    q2_shift = (
        q2_s[:200] + "-" + q2_s[200:j_gap] + q2_s[j_gap + 1 :]
        if j_gap > 200
        else q2_s[:j_gap] + q2_s[j_gap + 1 : 200] + "-" + q2_s[200:]
    )
    assert q2_shift.replace("-", "") == q2_s.replace("-", "")
    shift_gbk = tmp_path / "wrap_shift.gbk"
    write_genbank(
        [
            gbk_recs[0],
            gbk_recs[1],
            ViralRecord(
                "q2",
                seq=q2_shift,
                features=[
                    FeatureSpan("CDS", f.start, f.end, f.strand, f.qualifiers)
                    for f in gbk_recs[2].features
                ],
            ),
        ],
        shift_gbk,
        overlap_mode="primary",
        block_mode="union",
        priority_genes=pg_list,
    )
    val_gbk_neg = validate_alignment(shift_gbk)
    assert val_gbk_neg["passed"] is False and val_gbk_neg["lossless_ok"] is True, val_gbk_neg


def test_t5_iter6c_has_qc_ov_boundary_overlap_threshold(tmp_path: Path) -> None:
    """
    Iter 6c (Reviewer 2 Minor Observation 1):
      - An adjacent OVERLAP_PrevGene_CoreA row in qc.tsv overlapping [ov_s, ov_e) by only
        3 boundary columns (with ov_g_hit=False) must NOT trigger has_qc_ov to falsely
        promote an alias-named truncated ortholog ('S') with a 1-bp shift.
    """
    rng = random.Random(6601)
    cods = ["GCT", "AAA", "GGG", "CCC", "TTT", "GAT", "GAG", "CTG"]
    seq_same = (
        "A" * 102
        + "ATG"
        + "".join(rng.choice(cods) for _ in range(73))
        + "TAA"
        + "".join(rng.choice(cods) for _ in range(24))
        + "TAA"
        + "T" * 100
    )
    r_ref = ViralRecord("ref", seq=seq_same, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]})])
    r_q1 = ViralRecord("q1", seq=seq_same, features=[FeatureSpan("CDS", 102, 327, 1, {"gene": ["S"]})])
    raw_gbk = tmp_path / "ov_raw.gbk"
    aln_fa = tmp_path / "ov_aln.fasta"
    write_genbank([r_ref, r_q1], raw_gbk)
    write_fasta(
        [
            ViralRecord("ref", seq=seq_same[:90] + "-" + seq_same[90:]),
            ViralRecord("q1", seq=seq_same[:410] + "-" + seq_same[410:]),
        ],
        aln_fa,
    )
    qc_adj = tmp_path / "adj_ov.qc.tsv"
    qc_adj.write_text(
        "record_id\tblock_name\tgene_name\tref_start\tref_end\tseq_start\tseq_end\tcompleteness\tinternal_stops\tframeshifts\tpct_n\tliftover_identity\tboundary_delta_5p\tboundary_delta_3p\tclassification\toutlier_flags\n"
        "ref\tOVERLAP_PrevGene_CoreA_50_105\tPrevGene\t50\t105\t50\t105\t100.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n",
        encoding="utf-8",
    )
    for om in ("auto", "primary"):
        rep = validate_alignment(
            aln_fa,
            raw_path=raw_gbk,
            qc_tsv_path=qc_adj,
            block_mode="union",
            overlap_mode=om,
        )
        assert rep["passed"] is False, (om, rep)


def test_t5_iter6d_no_self_coexistence_fc1_eq_fc2(tmp_path: Path) -> None:
    """
    Iter 6d (Reviewer 2 Finding 1):
      - has_coexisting in both acc_ov_spans and promoted_coding must require two
        distinct CDS features (fc2 is not fc1) sharing >= 3 columns inside the overlap.
      - A single frameshifted alias ortholog ('S' vs 'CoreA') or AUS-CoV-like accessory
        ORF ('ORFx' vs 'hypothetical protein CDS') shifted at <25% into the block must
        NOT satisfy fc1 == fc2 (passed=False, no CDS_OVERLAP promotion, no block erasure).
    """
    rng = random.Random(6701)
    cods = ["GCT", "AAA", "GGG", "CCC", "TTT", "GAT", "GAG", "CTG"]
    seq_same = (
        "A" * 102
        + "ATG"
        + "".join(rng.choice(cods) for _ in range(73))
        + "TAA"
        + "".join(rng.choice(cods) for _ in range(24))
        + "TAA"
        + "T" * 100
    )
    r_ref = ViralRecord("ref", seq=seq_same, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]})])
    r_q1 = ViralRecord("q1", seq=seq_same, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["S"]})])
    raw_gbk = tmp_path / "self_raw.gbk"
    aln_fa = tmp_path / "self_aln.fasta"
    write_genbank([r_ref, r_q1], raw_gbk)
    # 1-nt shift in q1 at col 150 -> first 48/300 = 16% < 25% in-frame, remaining 84% shifted
    write_fasta(
        [
            ViralRecord("ref", seq=seq_same[:90] + "-" + seq_same[90:]),
            ViralRecord("q1", seq=seq_same[:150] + "-" + seq_same[150:]),
        ],
        aln_fa,
    )
    qc_p = tmp_path / "self_qc.tsv"
    qc_p.write_text(
        "record_id\tblock_name\tgene_name\tref_start\tref_end\tseq_start\tseq_end\tcompleteness\tinternal_stops\tframeshifts\tpct_n\tliftover_identity\tboundary_delta_5p\tboundary_delta_3p\tclassification\toutlier_flags\n"
        "ref\tCDS_CoreA_102_402\tCoreA\t102\t402\t102\t402\t100.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n"
        "q1\tCDS_CoreA_102_402\tCoreA\t102\t402\t102\t402\t100.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n",
        encoding="utf-8",
    )
    for om in ("nucleotide", "primary", "auto"):
        for use_qc in (None, qc_p):
            rep = validate_alignment(
                aln_fa,
                raw_path=raw_gbk,
                qc_tsv_path=use_qc,
                block_mode="union",
                overlap_mode=om,
            )
            assert rep["passed"] is False, (om, use_qc, rep)
            assert [b["block_type"] for b in rep["per_block"]] == ["CDS"], (om, use_qc, rep["per_block"])

    # Accessory union_extra block (hypothetical protein CDS 609 nt vs ORFx 570 nt), shifted at ~18%
    core_a = _make_orf(rng, 40)
    orfx_609 = "ATG" + "".join(rng.choice(cods) for _ in range(201)) + "TAA"
    orfx_570 = orfx_609[:567] + "TAA"
    core_b = _make_orf(rng, 40)
    rec_ref = ViralRecord(
        "ref",
        seq="A" * 30 + core_a + "C" * 20 + core_b + "T" * 30,
        features=[
            FeatureSpan("CDS", 30, 150, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 170, 290, 1, {"gene": ["CoreB"]}),
        ],
    )
    rec_hp = ViralRecord(
        "q_hp",
        seq="A" * 30 + core_a + "G" * 10 + orfx_609 + "C" * 20 + core_b + "T" * 30,
        features=[
            FeatureSpan("CDS", 30, 150, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 160, 769, 1, {"gene": ["hypothetical protein CDS"]}),
            FeatureSpan("CDS", 789, 909, 1, {"gene": ["CoreB"]}),
        ],
    )
    rec_orfx = ViralRecord(
        "q_orfx",
        seq="A" * 30 + core_a + "G" * 10 + orfx_570 + "C" * 20 + core_b + "T" * 30,
        features=[
            FeatureSpan("CDS", 30, 150, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 160, 730, 1, {"gene": ["ORFx"]}),
            FeatureSpan("CDS", 750, 870, 1, {"gene": ["CoreB"]}),
        ],
    )
    res_u = align_genomes(
        [rec_ref, rec_hp, rec_orfx],
        reference=rec_ref,
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    d_orfx = tmp_path / "orfx_early_shift"
    d_orfx.mkdir()
    write_fasta([rec_ref, rec_hp, rec_orfx], d_orfx / "raw.fa")
    write_gff3([rec_ref, rec_hp, rec_orfx], d_orfx / "raw.gff")
    outs_u = write_alignment_outputs(
        res_u,
        [rec_ref, rec_hp, rec_orfx],
        d_orfx / "aln",
        qc_tsv=d_orfx / "qc.tsv",
    )
    aln_u = _read_fasta_dict(outs_u["fasta"])
    # Shift q_orfx at raw pos 260 (100 nt into ORFx = ~17.5% < 25% of 570 nt)
    c_pos, r_cnt = 0, 0
    while r_cnt < 260:
        if aln_u["q_orfx"][c_pos] != "-":
            r_cnt += 1
        c_pos += 1
    while aln_u["q_orfx"][c_pos] == "-":
        c_pos += 1
    s_orig = aln_u["q_orfx"]
    j_gap = s_orig.find("-", c_pos + 1)
    assert j_gap != -1
    s_shift = s_orig[:c_pos] + "-" + s_orig[c_pos:j_gap] + s_orig[j_gap + 1 :]
    assert s_shift.replace("-", "") == s_orig.replace("-", "")
    shift_fa = d_orfx / "shift.fa"
    write_fasta(
        [
            ViralRecord("ref", seq=aln_u["ref"]),
            ViralRecord("q_hp", seq=aln_u["q_hp"]),
            ViralRecord("q_orfx", seq=s_shift),
        ],
        shift_fa,
    )
    for om in ("nucleotide", "auto"):
        for use_qc in (outs_u["qc_tsv"], None):
            rep_s = validate_alignment(
                shift_fa,
                raw_path=d_orfx / "raw.fa",
                gff_path=d_orfx / "raw.gff",
                qc_tsv_path=use_qc,
                block_mode="union",
                overlap_mode=om,
            )
            assert rep_s["passed"] is False and rep_s["lossless_ok"] is True, (om, use_qc, rep_s)
            assert len(rep_s["per_block"]) == 3 and all(
                b["block_type"] == "CDS" for b in rep_s["per_block"]
            ), (om, use_qc, rep_s["per_block"])


def test_t5_iter6d_union_extra_case4a_and_case4b_qc_split(tmp_path: Path) -> None:
    """
    Iter 6d (Reviewer 2 Finding 2):
      - (2a) acc_ov_spans runs after union_extra so Case 4A dual-coding overlaps on
        non-ref union_extra CDS blocks clip cleanly to NON_CODING in union+nucleotide
        fallback mode (with and without qc.tsv), passing at 100.0% while rejecting
        1-nt shifts inside the clipped coding segments.
      - (2b) Case 4B strictly interior overlap with qc.tsv (flanking CDS sub-blocks in
        qc.tsv, omitting the interior overlap span) is recognized by acc_ov_spans
        in fallback union+nucleotide / union+auto validation (passed=True, 100.0%),
        while shifts inside the flanking CDS segments still fail.
    """
    rng = random.Random(6801)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")

    # (2a) union_extra Case 4A: CoreU (100..250) + AccU (141..201) absent from ref, rec3 1-nt del at 165
    core0 = "ATG" + "".join(rng.choice(safe) for _ in range(28)) + "TAA"
    core_u = "ATG" + "".join(rng.choice(safe) for _ in range(48)) + "TAA"
    seq_u = core0 + "A" * 10 + core_u + "T" * 30
    assert "*" not in translate_dna(seq_u[141:201], allow_partial=False)
    recs_2a = [
        ViralRecord("ref", seq=seq_u, features=[FeatureSpan("CDS", 0, 90, 1, {"gene": ["Core0"]})]),
        ViralRecord(
            "rec1",
            seq=seq_u,
            features=[
                FeatureSpan("CDS", 0, 90, 1, {"gene": ["Core0"]}),
                FeatureSpan("CDS", 100, 250, 1, {"gene": ["CoreU"]}),
            ],
        ),
        ViralRecord(
            "rec2",
            seq=seq_u,
            features=[
                FeatureSpan("CDS", 0, 90, 1, {"gene": ["Core0"]}),
                FeatureSpan("CDS", 100, 250, 1, {"gene": ["CoreU"]}),
                FeatureSpan("CDS", 141, 201, 1, {"gene": ["AccU"]}),
            ],
        ),
        ViralRecord("rec3", seq=seq_u[:165] + seq_u[166:], features=[FeatureSpan("CDS", 0, 90, 1, {"gene": ["Core0"]})]),
    ]
    d2a = tmp_path / "u_extra_4a"
    d2a.mkdir()
    write_fasta(recs_2a, d2a / "raw.fa")
    write_gff3(recs_2a, d2a / "raw.gff")
    res_2a = align_genomes(
        recs_2a,
        reference=recs_2a[0],
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_2a = write_alignment_outputs(
        res_2a,
        recs_2a,
        d2a / "aln",
        manifest=d2a / "m.json",
        qc_tsv=d2a / "qc.tsv",
    )
    rep_2a_m = validate_alignment(outs_2a["fasta"], manifest_path=outs_2a["manifest"], qc_tsv_path=outs_2a["qc_tsv"])
    assert rep_2a_m["passed"] is True and rep_2a_m["overall_consistency_pct"] == 100.0, rep_2a_m
    for use_qc in (outs_2a["qc_tsv"], None):
        rep_2a_fb = validate_alignment(
            outs_2a["fasta"],
            raw_path=d2a / "raw.fa",
            gff_path=d2a / "raw.gff",
            qc_tsv_path=use_qc,
            block_mode="union",
            overlap_mode="nucleotide",
        )
        assert rep_2a_fb["passed"] is True and rep_2a_fb["overall_consistency_pct"] == 100.0, (use_qc, rep_2a_fb)

    # Shift inside clipped [201, 250) coding segment of CoreU must fail
    aln_2a = _read_fasta_dict(outs_2a["fasta"])
    c_u, r_u = 0, 0
    while r_u < 220:
        if aln_2a["rec1"][c_u] != "-":
            r_u += 1
        c_u += 1
    while aln_2a["rec1"][c_u] == "-":
        c_u += 1
    d2a_neg = tmp_path / "u_extra_4a_neg"
    d2a_neg.mkdir()
    recs_2a_neg = [
        recs_2a[0],
        ViralRecord(
            "rec1",
            seq=seq_u[:220] + seq_u[221:],
            features=[
                FeatureSpan("CDS", 0, 90, 1, {"gene": ["Core0"]}),
                FeatureSpan("CDS", 100, 249, 1, {"gene": ["CoreU"]}),
            ],
        ),
        recs_2a[2],
        recs_2a[3],
    ]
    write_fasta(recs_2a_neg, d2a_neg / "raw.fa")
    write_gff3(recs_2a_neg, d2a_neg / "raw.gff")
    write_fasta(
        [
            ViralRecord("ref", seq=aln_2a["ref"]),
            ViralRecord("rec1", seq=aln_2a["rec1"][:c_u] + "-" + aln_2a["rec1"][c_u + 1 :]),
            ViralRecord("rec2", seq=aln_2a["rec2"]),
            ViralRecord("rec3", seq=aln_2a["rec3"]),
        ],
        d2a_neg / "aln.fa",
    )
    rep_2a_neg = validate_alignment(
        d2a_neg / "aln.fa",
        raw_path=d2a_neg / "raw.fa",
        gff_path=d2a_neg / "raw.gff",
        block_mode="union",
        overlap_mode="nucleotide",
    )
    assert rep_2a_neg["passed"] is False, rep_2a_neg

    # (2b) Case 4B strictly interior + qc.tsv: ref has Core1 (0..150), rec1 has only Acc4B (41..101), rec2 1-nt del at 65
    core1_long = "ATG" + "".join(rng.choice(safe) for _ in range(48)) + "TAA"
    core2_long = "ATG" + "".join(rng.choice(safe) for _ in range(28)) + "TAA"
    seq_4b = core1_long + core2_long
    assert "*" not in translate_dna(seq_4b[41:101], allow_partial=False)
    recs_4b = [
        ViralRecord(
            "ref",
            seq=seq_4b,
            features=[
                FeatureSpan("CDS", 0, 150, 1, {"gene": ["Core1"]}),
                FeatureSpan("CDS", 150, 240, 1, {"gene": ["Core2"]}),
            ],
        ),
        ViralRecord(
            "rec1",
            seq=seq_4b,
            features=[
                FeatureSpan("CDS", 41, 101, 1, {"gene": ["Acc4B"]}),
                FeatureSpan("CDS", 150, 240, 1, {"gene": ["Core2"]}),
            ],
        ),
        ViralRecord("rec2", seq=seq_4b[:65] + seq_4b[66:], features=[]),
    ]
    d4b = tmp_path / "case4b"
    d4b.mkdir()
    write_fasta(recs_4b, d4b / "raw.fa")
    write_gff3(recs_4b, d4b / "raw.gff")
    res_4b = align_genomes(
        recs_4b,
        reference=recs_4b[0],
        block_mode="union",
        overlap_mode="nucleotide",
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_4b = write_alignment_outputs(
        res_4b,
        recs_4b,
        d4b / "aln",
        manifest=d4b / "m.json",
        qc_tsv=d4b / "qc.tsv",
    )
    for om in ("nucleotide", "auto"):
        rep_4b = validate_alignment(
            outs_4b["fasta"],
            raw_path=d4b / "raw.fa",
            gff_path=d4b / "raw.gff",
            qc_tsv_path=outs_4b["qc_tsv"],
            block_mode="union",
            overlap_mode=om,
        )
        assert rep_4b["passed"] is True and rep_4b["overall_consistency_pct"] == 100.0, (om, rep_4b)


def test_t5_iter6d_genbank_comment_unsemicoloned_trailing_note(tmp_path: Path) -> None:
    """
    Iter 6d (Reviewer 2 Finding 3):
      - A legacy un-semicoloned Smart-Align COMMENT priority_genes line followed in the
        same COMMENT entry by a ';'-containing trailing Note/URL line must NOT leak
        the trailing Note into priority_genes.
      - A ';'-terminated Smart-Align line followed by a Note with foreign keys or
        priority_genes=FAKE; must NOT be absorbed either.
    """
    rng = random.Random(6901)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq_wrap = "".join(buf)

    seq_ref_w = seq_wrap[:249] + "G" + seq_wrap[249:270] + "CC" + seq_wrap[270:]
    rw_ref = ViralRecord(
        "ref",
        seq=seq_ref_w,
        features=[FeatureSpan("CDS", 102, 405, 1, {"gene": ["hypothetical protein"]})],
    )
    rw_q1 = ViralRecord(
        "q1",
        seq=seq_wrap,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["hypothetical protein"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["hypothetical protein delta epsilon zeta"]}),
        ],
    )
    rw_q2 = ViralRecord(
        "q2",
        seq=seq_wrap,
        features=[
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["hypothetical protein delta epsilon zeta"]}),
        ],
    )
    pg_list = [
        "GeneAlphaOnePlusExtraLong",
        "GeneBetaTwoExtraLong",
        "hypothetical protein delta epsilon zeta",
    ]
    res_w = align_genomes(
        [rw_ref, rw_q1, rw_q2],
        reference=rw_ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=pg_list,
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_w = write_alignment_outputs(res_w, [rw_ref, rw_q1, rw_q2], tmp_path / "base_out")
    base_lines = outs_w["gbk"].read_text(encoding="utf-8").splitlines()

    def _rewrite_comment(new_comment_lines: List[str], out_p: Path) -> None:
        out_lines = []
        skip_cont = False
        for ln in base_lines:
            if ln.startswith("COMMENT ") and "Smart-Align:" in ln:
                out_lines.extend(new_comment_lines)
                skip_cont = True
            elif skip_cont and ln.startswith("            "):
                continue
            else:
                skip_cont = False
                out_lines.append(ln)
        out_p.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    # Probe 1b: legacy un-semicoloned priority_genes + trailing Note with URL & semicolons
    gbk_1b = tmp_path / "probe_1b.gbk"
    _rewrite_comment(
        [
            "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
            "            priority_genes=hypothetical protein delta epsilon zeta",
            "            Note: see http://example.org/?a=1;b=2 for assembly details",
        ],
        gbk_1b,
    )
    val_1b = validate_alignment(gbk_1b)
    assert val_1b["passed"] is True and val_1b["overall_consistency_pct"] == 100.0, val_1b
    assert val_1b["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, val_1b["per_block"]

    # Probe 1c + semicolon-terminated Smart-Align followed by Note: priority_genes=FAKE;
    gbk_1c = tmp_path / "probe_1c.gbk"
    _rewrite_comment(
        [
            "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
            "            priority_genes=hypothetical protein delta epsilon zeta;",
            "            Note: overlap_mode=nucleotide; block_mode=reference;",
        ],
        gbk_1c,
    )
    val_1c = validate_alignment(gbk_1c)
    assert val_1c["passed"] is True and val_1c["overall_consistency_pct"] == 100.0, val_1c
    assert val_1c["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, val_1c["per_block"]


def test_t5_iter6d_has_qc_ov_tiny_adjacent_overlap_threshold(tmp_path: Path) -> None:
    """
    Iter 6d (Reviewer 2 Minor Observation 1):
      - A tiny 6-nt adjacent OVERLAP_PrevGene_CoreA_100_106 row in qc.tsv sharing 4 cols
        with [102, 327) (when ov_g_hit=False) must NOT trigger has_qc_ov to promote
        [102, 327) to CDS_OVERLAP.
    """
    rng = random.Random(6951)
    cods = ["GCT", "AAA", "GGG", "CCC", "TTT", "GAT", "GAG", "CTG"]
    seq_same = (
        "A" * 102
        + "ATG"
        + "".join(rng.choice(cods) for _ in range(73))
        + "TAA"
        + "".join(rng.choice(cods) for _ in range(24))
        + "TAA"
        + "T" * 100
    )
    r_ref = ViralRecord("ref", seq=seq_same, features=[FeatureSpan("CDS", 102, 402, 1, {"gene": ["CoreA"]})])
    r_q1 = ViralRecord("q1", seq=seq_same, features=[FeatureSpan("CDS", 102, 327, 1, {"gene": ["S"]})])
    raw_gbk = tmp_path / "ov6_raw.gbk"
    aln_fa = tmp_path / "ov6_aln.fasta"
    write_genbank([r_ref, r_q1], raw_gbk)
    write_fasta(
        [
            ViralRecord("ref", seq=seq_same[:90] + "-" + seq_same[90:]),
            ViralRecord("q1", seq=seq_same[:410] + "-" + seq_same[410:]),
        ],
        aln_fa,
    )
    qc_adj = tmp_path / "adj6_ov.qc.tsv"
    qc_adj.write_text(
        "record_id\tblock_name\tgene_name\tref_start\tref_end\tseq_start\tseq_end\tcompleteness\tinternal_stops\tframeshifts\tpct_n\tliftover_identity\tboundary_delta_5p\tboundary_delta_3p\tclassification\toutlier_flags\n"
        "ref\tOVERLAP_PrevGene_CoreA_100_106\tPrevGene\t100\t106\t100\t106\t100.0\t0\t0\t0.0\t100.0\t0\t0\tINTACT\tNONE\n",
        encoding="utf-8",
    )
    for om in ("auto", "primary"):
        rep = validate_alignment(
            aln_fa,
            raw_path=raw_gbk,
            qc_tsv_path=qc_adj,
            block_mode="union",
            overlap_mode=om,
        )
        assert rep["passed"] is False, (om, rep)
        assert [b["block_type"] for b in rep["per_block"]] == ["CDS"], (om, rep["per_block"])


def test_t5_iter6e_partial_and_interior_dual_coding_cannot_mask_full_alias_shift(
    tmp_path: Path,
) -> None:
    """
    Iter 6e (Reviewer 2 Finding 1):
      - _has_coexisting_dual_coding must require fc2 to genuinely span [ov_s, ov_e) and
        match feat_ov (strand and codon phase across shared columns in [ov_s, ov_e)).
      - A tiny partial dual-coding overlap (AccTail 324..372 -1) or an interior
        dual-coding overlap (Acc 100..200 +1 frame 2) on q1 must NOT allow a shifted
        full-length alias ortholog ('S' 30..330 @ 16%) on q2 to erase CoreA or promote
        the flanks to CDS_OVERLAP.
      - Positive AccTail coexistence (without q2 shift) still passes at 100.0%.
    """
    rng = random.Random(6991)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    # core_a: 300 nt (30..330). Put "TTA" at [324..327] so RC of [324..330] ends with "TAA"
    core_a = "ATG" + "".join(rng.choice(safe) for _ in range(97)) + "TTA" + "TAA"
    # tail_seq [330..372]: 13 x "AGC" (RC="GCT") + "CAT" (RC="ATG") -> AccTail [324..372] -1 is intact
    seq_b3 = "A" * 30 + core_a + ("AGC" * 13) + "CAT" + "T" * 20
    assert len(seq_b3) == 392
    assert "*" not in translate_dna(seq_b3[30:330][:-3], allow_partial=False)
    rc_acc = reverse_complement(seq_b3[324:372])
    assert rc_acc.startswith("ATG") and rc_acc.endswith("TAA")
    assert "*" not in translate_dna(rc_acc[:-3], allow_partial=False)

    # Sub-case A: Probe B3 negative (q2 has 'S' 30..330 shifted by 1 nt at col 78 = 16%)
    r_ref = ViralRecord("ref", seq=seq_b3, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})])
    r_q1 = ViralRecord(
        "q1",
        seq=seq_b3,
        features=[
            FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
            FeatureSpan("CDS", 324, 372, -1, {"gene": ["AccTail"]}),
        ],
    )
    r_q2_shift = ViralRecord("q2", seq=seq_b3, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["S"]})])
    d_b3 = tmp_path / "probe_b3"
    d_b3.mkdir()
    write_genbank([r_ref, r_q1, r_q2_shift], d_b3 / "raw.gbk")
    write_fasta(
        [
            ViralRecord("ref", seq=seq_b3[:375] + "-" + seq_b3[375:]),
            ViralRecord("q1", seq=seq_b3[:375] + "-" + seq_b3[375:]),
            ViralRecord("q2", seq=seq_b3[:78] + "-" + seq_b3[78:]),
        ],
        d_b3 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep_b3 = validate_alignment(
            d_b3 / "aln.fasta",
            raw_path=d_b3 / "raw.gbk",
            block_mode="union",
            overlap_mode=om,
        )
        assert rep_b3["passed"] is False and rep_b3["lossless_ok"] is True, (om, rep_b3)
        cds_blocks = [
            b for b in rep_b3["per_block"] if b["block_type"] == "CDS" and b["aln_start"] < 324
        ]
        assert cds_blocks, (om, rep_b3["per_block"])
        assert not any(
            b["block_type"] == "CDS_OVERLAP" and b["aln_start"] < 324 for b in rep_b3["per_block"]
        ), (om, rep_b3["per_block"])

    # Sub-case B: Positive AccTail coexistence (q2 unshifted) must pass at 100.0%
    d_b3_pos = tmp_path / "probe_b3_pos"
    d_b3_pos.mkdir()
    write_genbank(
        [
            r_ref,
            r_q1,
            ViralRecord("q2", seq=seq_b3, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
        ],
        d_b3_pos / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_b3),
            ViralRecord("q1", seq=seq_b3),
            ViralRecord("q2", seq=seq_b3),
        ],
        d_b3_pos / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep_pos = validate_alignment(
            d_b3_pos / "aln.fasta",
            raw_path=d_b3_pos / "raw.gbk",
            block_mode="union",
            overlap_mode=om,
        )
        assert rep_pos["passed"] is True and rep_pos["overall_consistency_pct"] == 100.0, (om, rep_pos)
        assert any(
            b["block_type"] == "CDS" and b["aln_start"] == 30 and b["aln_end"] == 324
            for b in rep_pos["per_block"]
        ), (om, rep_pos["per_block"])

    # Sub-case C: Interior dual-coding Acc (100..199 +1 frame 2, len=99) on q1 + shifted 'S' (30..330 @ 16%) on q2
    seq_int = "A" * 30 + "ATG" + "".join(rng.choice(safe) for _ in range(98)) + "TAA" + "T" * 40
    assert "*" not in translate_dna(seq_int[100:199], allow_partial=False)
    d_int = tmp_path / "interior_piggyback"
    d_int.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_int, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_int,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 100, 199, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_int, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["S"]})]),
        ],
        d_int / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_int[:350] + "-" + seq_int[350:]),
            ViralRecord("q1", seq=seq_int[:350] + "-" + seq_int[350:]),
            ViralRecord("q2", seq=seq_int[:78] + "-" + seq_int[78:]),
        ],
        d_int / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep_int = validate_alignment(
            d_int / "aln.fasta",
            raw_path=d_int / "raw.gbk",
            block_mode="union",
            overlap_mode=om,
        )
        assert rep_int["passed"] is False and rep_int["lossless_ok"] is True, (om, rep_int)
        assert any(
            b["block_type"] == "CDS" and b["aln_start"] == 30 and b["aln_end"] == 100
            for b in rep_int["per_block"]
        ), (om, rep_int["per_block"])
        assert any(
            b["block_type"] == "CDS" and b["aln_start"] == 199 and b["aln_end"] == 330
            for b in rep_int["per_block"]
        ), (om, rep_int["per_block"])

    # Sub-case D: Large interior dual-coding Acc (170..890 +1 frame 2, 720 nt inside 999-nt CoreA) + shifted 'S' (30..1029 @ 7%)
    seq_big = "A" * 30 + "ATG" + "".join(rng.choice(safe) for _ in range(331)) + "TAA" + "T" * 40
    assert len(seq_big) == 1069
    assert "*" not in translate_dna(seq_big[30:1029][:-3], allow_partial=False)
    assert "*" not in translate_dna(seq_big[170:890], allow_partial=False)
    d_big = tmp_path / "large_interior_piggyback"
    d_big.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_big, features=[FeatureSpan("CDS", 30, 1029, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_big,
                features=[
                    FeatureSpan("CDS", 30, 1029, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 170, 890, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_big, features=[FeatureSpan("CDS", 30, 1029, 1, {"gene": ["S"]})]),
        ],
        d_big / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_big[:1045] + "-" + seq_big[1045:]),
            ViralRecord("q1", seq=seq_big[:1045] + "-" + seq_big[1045:]),
            ViralRecord("q2", seq=seq_big[:100] + "-" + seq_big[100:]),
        ],
        d_big / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep_big = validate_alignment(
            d_big / "aln.fasta",
            raw_path=d_big / "raw.gbk",
            block_mode="union",
            overlap_mode=om,
        )
        assert rep_big["passed"] is False and rep_big["lossless_ok"] is True, (om, rep_big)
        assert any(
            b["block_type"] == "CDS" and b["aln_start"] == 30 and b["aln_end"] == 170
            for b in rep_big["per_block"]
        ), (om, rep_big["per_block"])
        assert any(
            b["block_type"] == "CDS" and b["aln_start"] == 890 and b["aln_end"] == 1029
            for b in rep_big["per_block"]
        ), (om, rep_big["per_block"])


def test_t5_iter6e_genbank_comment_wrapped_colon_priority_genes(tmp_path: Path) -> None:
    """
    Iter 6e (Reviewer 2 Finding 2):
      - When write_genbank() wraps a priority_genes gene name containing ': ' right
        before 'protein: alpha;', _is_non_meta_comment_line must NOT prematurely abort
        Smart-Align COMMENT parsing (Probe A4: .gbk matches manifest at 100.0%).
      - 3-line wrapped colon gene names also parse cleanly.
      - Trailing Note:/URL lines with ';' (Probe 1b & Probe 1c) still stop parsing cleanly.
    """
    rng = random.Random(6992)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq_wrap = "".join(buf)

    seq_ref_w = seq_wrap[:249] + "G" + seq_wrap[249:270] + "CC" + seq_wrap[270:]
    rw_ref = ViralRecord(
        "ref",
        seq=seq_ref_w,
        features=[FeatureSpan("CDS", 102, 405, 1, {"gene": ["hypothetical protein"]})],
    )
    rw_q1 = ViralRecord(
        "q1",
        seq=seq_wrap,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["hypothetical protein"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["nonstructural protein: alpha"]}),
        ],
    )
    rw_q2 = ViralRecord(
        "q2",
        seq=seq_wrap,
        features=[
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["nonstructural protein: alpha"]}),
        ],
    )
    pg_list = ["GeneAlphaOnePlusExtraLongGeneXYZ123", "nonstructural protein: alpha"]
    res_a4 = align_genomes(
        [rw_ref, rw_q1, rw_q2],
        reference=rw_ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=pg_list,
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_a4 = write_alignment_outputs(
        res_a4,
        [rw_ref, rw_q1, rw_q2],
        tmp_path / "probe_a4",
        manifest=tmp_path / "probe_a4_manifest.json",
    )
    gbk_txt = outs_a4["gbk"].read_text(encoding="utf-8")
    assert "\n            protein: alpha;" in gbk_txt, gbk_txt[:1500]

    val_man = validate_alignment(outs_a4["fasta"], manifest_path=outs_a4["manifest"])
    val_gbk = validate_alignment(outs_a4["gbk"])
    assert val_man["passed"] is True and val_man["overall_consistency_pct"] == 100.0, val_man
    assert val_gbk["passed"] is True and val_gbk["overall_consistency_pct"] == 100.0, val_gbk
    assert val_gbk["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, val_gbk["per_block"]

    # Helper to rewrite COMMENT block for 3-line wrap, Probe 1b, Probe 1c
    base_lines = gbk_txt.splitlines()

    def _rewrite_comment(new_comment_lines: List[str], out_p: Path) -> None:
        out_lines = []
        skip_cont = False
        for ln in base_lines:
            if ln.startswith("COMMENT ") and "Smart-Align:" in ln:
                out_lines.extend(new_comment_lines)
                skip_cont = True
            elif skip_cont and ln.startswith("            "):
                continue
            else:
                skip_cont = False
                out_lines.append(ln)
        out_p.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    # 3-line wrap where line 2 starts with 'protein: alpha' (no ';') and line 3 ends with ',GeneBetaExtraLong;'
    gbk_3l = tmp_path / "probe_3line.gbk"
    _rewrite_comment(
        [
            "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
            "            priority_genes=GeneAlphaOnePlusExtraLongGeneXYZ123,nonstructural",
            "            protein: alpha",
            "            ,GeneBetaExtraLong;",
        ],
        gbk_3l,
    )
    val_3l = validate_alignment(gbk_3l)
    assert val_3l["passed"] is True and val_3l["overall_consistency_pct"] == 100.0, val_3l
    assert val_3l["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, val_3l["per_block"]

    # Probe 1b & 1c negative-leak assertions alongside wrapped colon gene name
    gbk_1b = tmp_path / "probe_1b_colon.gbk"
    _rewrite_comment(
        [
            "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
            "            priority_genes=GeneAlphaOnePlusExtraLongGeneXYZ123,",
            "            nonstructural protein: alpha",
            "            Note: see http://example.org/?a=1;b=2 for assembly details",
        ],
        gbk_1b,
    )
    val_1b = validate_alignment(gbk_1b)
    assert val_1b["passed"] is True and val_1b["overall_consistency_pct"] == 100.0, val_1b
    assert val_1b["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, val_1b["per_block"]

    gbk_1c = tmp_path / "probe_1c_colon.gbk"
    _rewrite_comment(
        [
            "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
            "            priority_genes=GeneAlphaOnePlusExtraLongGeneXYZ123,nonstructural",
            "            protein: alpha;",
            "            Note: overlap_mode=nucleotide; block_mode=reference;",
        ],
        gbk_1c,
    )
    val_1c = validate_alignment(gbk_1c)
    assert val_1c["passed"] is True and val_1c["overall_consistency_pct"] == 100.0, val_1c
    assert val_1c["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, val_1c["per_block"]


def test_t5_iter6f_coexisting_dual_coding_bounded_span_and_gap_attacks(
    tmp_path: Path,
) -> None:
    """
    Iter 6f (Reviewers 1 & 2 Finding 1):
      - r6e_1 col 30 / col 31 probes: CoreA (30..330), q1 Acc (40..319), q2 'S' (30..330)
        shifted at col 30 or col 31 must fail across nucleotide/primary/auto with
        single-coding flanks [30, 40) and [319, 330) preserved as CDS.
      - r6e_2 Attack1: CoreA (30..330), q1 Acc (46..316), q2 'S' (30..330) shifted at
        col 31 must fail across all 3 modes with [30, 46) and [316, 330) preserved as CDS.
      - r6e_2 Attack2: CoreA (30..330), q1 Acc (184..334), q2 'S' with 151-nt gap
        (31..182) must preserve [30, 184) as CDS and fail across all 3 modes.
      - r6e_2 Attack3: CoreA (30..330), q1 Acc (34..46, 12 nt), q2 'S' (34..55) shifted
        at col 46 must fail across all 3 modes without small-overlap edge_tol masking.
    """
    rng = random.Random(7001)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    seq = "A" * 30 + "ATG" + "".join(rng.choice(safe) for _ in range(98)) + "TAA" + "C" * 30
    assert len(seq) == 360
    assert "*" not in translate_dna(seq[30:327], allow_partial=False)

    # 1. r6e_1 col 30 & col 31 probes
    for shift_col in (30, 31):
        d = tmp_path / f"col_{shift_col}"
        d.mkdir()
        r_ref = ViralRecord(
            "ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]
        )
        r_q1 = ViralRecord(
            "q1",
            seq=seq,
            features=[
                FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
            ],
        )
        q2_raw = seq[:shift_col] + seq[shift_col + 1 :]
        r_q2 = ViralRecord(
            "q2", seq=q2_raw, features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["S"]})]
        )
        write_genbank([r_ref, r_q1, r_q2], d / "raw.gbk")
        write_fasta(
            [
                ViralRecord("ref", seq=seq),
                ViralRecord("q1", seq=seq),
                ViralRecord("q2", seq=seq[:shift_col] + "-" + seq[shift_col + 1 :]),
            ],
            d / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d / "aln.fasta",
                raw_path=d / "raw.gbk",
                block_mode="union",
                overlap_mode=om,
            )
            blks = [(b["block_type"], b["aln_start"], b["aln_end"]) for b in rep["per_block"]]
            assert rep["passed"] is False and rep["lossless_ok"] is True, (shift_col, om, rep)
            assert ("CDS", 30, 40) in blks and ("CDS", 319, 330) in blks, (shift_col, om, blks)
            assert not any(bt == "CDS_OVERLAP" and (s < 40 or e > 319) for bt, s, e in blks), (
                shift_col,
                om,
                blks,
            )

    # 2. r6e_2 Attack1 (Acc 46..316 + shifted 'S' @ col 31)
    d1 = tmp_path / "attack1"
    d1.mkdir()
    write_genbank(
        [
            ViralRecord(
                "ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]
            ),
            ViralRecord(
                "q1",
                seq=seq,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 46, 316, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord(
                "q2",
                seq=seq[:31] + seq[32:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["S"]})],
            ),
        ],
        d1 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq),
            ViralRecord("q1", seq=seq),
            ViralRecord("q2", seq=seq[:31] + "-" + seq[32:]),
        ],
        d1 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep1 = validate_alignment(
            d1 / "aln.fasta", raw_path=d1 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        blks1 = [(b["block_type"], b["aln_start"], b["aln_end"]) for b in rep1["per_block"]]
        assert rep1["passed"] is False and rep1["lossless_ok"] is True, (om, rep1)
        assert ("CDS", 30, 46) in blks1 and ("CDS", 316, 330) in blks1, (om, blks1)
        assert not any(bt == "CDS_OVERLAP" and (s < 46 or e > 316) for bt, s, e in blks1), (
            om,
            blks1,
        )

    # 3. r6e_2 Attack2 (Acc 184..334 + 'S' with 151-nt gap 31..182)
    d2 = tmp_path / "attack2"
    d2.mkdir()
    write_genbank(
        [
            ViralRecord(
                "ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]
            ),
            ViralRecord(
                "q1",
                seq=seq,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 184, 334, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord(
                "q2",
                seq=seq[:31] + seq[182:],
                features=[FeatureSpan("CDS", 30, 183, 1, {"gene": ["S"]})],
            ),
        ],
        d2 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq),
            ViralRecord("q1", seq=seq),
            ViralRecord("q2", seq=seq[:31] + ("-" * 151) + seq[182:]),
        ],
        d2 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep2 = validate_alignment(
            d2 / "aln.fasta", raw_path=d2 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        blks2 = [(b["block_type"], b["aln_start"], b["aln_end"]) for b in rep2["per_block"]]
        assert rep2["passed"] is False and rep2["lossless_ok"] is True, (om, rep2)
        assert ("CDS", 30, 184) in blks2, (om, blks2)

    # 4. r6e_2 Attack3 (small 12-nt Acc 34..46 + 'S' 34..55 shifted @ col 46)
    d3 = tmp_path / "attack3"
    d3.mkdir()
    write_genbank(
        [
            ViralRecord(
                "ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]
            ),
            ViralRecord(
                "q1",
                seq=seq,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 34, 46, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord(
                "q2",
                seq=seq[:46] + seq[47:],
                features=[FeatureSpan("CDS", 34, 55, 1, {"gene": ["S"]})],
            ),
        ],
        d3 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq),
            ViralRecord("q1", seq=seq),
            ViralRecord("q2", seq=seq[:46] + "-" + seq[47:]),
        ],
        d3 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep3 = validate_alignment(
            d3 / "aln.fasta", raw_path=d3 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        blks3 = [(b["block_type"], b["aln_start"], b["aln_end"]) for b in rep3["per_block"]]
        assert rep3["passed"] is False and rep3["lossless_ok"] is True, (om, rep3)
        assert ("CDS", 46, 330) in blks3, (om, blks3)


def test_t5_iter6f_genbank_comment_source_colon_and_custom_prose_semi(
    tmp_path: Path,
) -> None:
    """
    Iter 6f (Reviewer 2 Finding 2):
      - source_colon: wrapped 'hypothetical source: alpha' before 'source: alpha;' in
        priority_genes must NOT truncate priority_genes (100.0%, excl={'ref': 'DEGRADED'}).
      - prose_custom_semi_after_unsemi: an un-semicoloned legacy priority_genes=... line
        followed by custom Title-Case prose ending in ';' (e.g. 'Curator remark: please verify;')
        or multi-line custom prose must NOT absorb the prose line into priority_genes.
      - Probe 1b and Probe 1c remain 100.0%.
    """
    rng = random.Random(7002)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq_wrap = "".join(buf)
    seq_ref_w = seq_wrap[:249] + "G" + seq_wrap[249:270] + "CC" + seq_wrap[270:]

    # 1. source_colon via write_genbank wrapping right before "source: alpha;"
    pg_src = ["GeneAlphaOnePlusExtraLongGeneXYZ123", "hypothetical source: alpha"]
    rw_ref = ViralRecord(
        "ref",
        seq=seq_ref_w,
        features=[FeatureSpan("CDS", 102, 405, 1, {"gene": ["hypothetical protein"]})],
    )
    rw_q1 = ViralRecord(
        "q1",
        seq=seq_wrap,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["hypothetical protein"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": ["hypothetical source: alpha"]}),
        ],
    )
    rw_q2 = ViralRecord(
        "q2",
        seq=seq_wrap,
        features=[FeatureSpan("CDS", 49, 451, 1, {"gene": ["hypothetical source: alpha"]})],
    )
    res_src = align_genomes(
        [rw_ref, rw_q1, rw_q2],
        reference=rw_ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=pg_src,
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_src = write_alignment_outputs(res_src, [rw_ref, rw_q1, rw_q2], tmp_path / "source_colon")
    gbk_src_txt = outs_src["gbk"].read_text(encoding="utf-8")
    assert "\n            source: alpha;" in gbk_src_txt, gbk_src_txt[:1500]
    val_src = validate_alignment(outs_src["gbk"])
    assert val_src["passed"] is True and val_src["overall_consistency_pct"] == 100.0, val_src
    assert val_src["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, val_src["per_block"]

    # 2. prose_custom_semi_after_unsemi (1-line & 2-line), prose_custom_semi_after_semi, Probe 1b/1c
    pg_base = "hypothetical protein delta epsilon zeta"
    rw_q1_b = ViralRecord(
        "q1",
        seq=seq_wrap,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["hypothetical protein"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": [pg_base]}),
        ],
    )
    rw_q2_b = ViralRecord(
        "q2",
        seq=seq_wrap,
        features=[FeatureSpan("CDS", 49, 451, 1, {"gene": [pg_base]})],
    )
    res_b = align_genomes(
        [rw_ref, rw_q1_b, rw_q2_b],
        reference=rw_ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["GeneAlphaOnePlusExtraLongGeneXYZ123", pg_base],
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_b = write_alignment_outputs(res_b, [rw_ref, rw_q1_b, rw_q2_b], tmp_path / "base_c")
    base_lines = outs_b["gbk"].read_text(encoding="utf-8").splitlines()

    def _write_custom_comment(name: str, comment_lines: List[str]) -> Path:
        out_lines = []
        skip_cont = False
        for ln in base_lines:
            if ln.startswith("COMMENT ") and "Smart-Align:" in ln:
                out_lines.extend(comment_lines)
                skip_cont = True
            elif skip_cont and ln.startswith("            "):
                continue
            else:
                skip_cont = False
                out_lines.append(ln)
        out_p = tmp_path / f"{name}.gbk"
        out_p.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
        return out_p

    for tag, clines in (
        (
            "prose_custom_semi_after_semi",
            [
                "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
                f"            priority_genes={pg_base};",
                "            Curator remark: please verify;",
            ],
        ),
        (
            "prose_custom_semi_after_unsemi",
            [
                "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
                f"            priority_genes={pg_base}",
                "            Curator remark: please verify;",
            ],
        ),
        (
            "prose_custom_multiline_after_unsemi",
            [
                "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
                f"            priority_genes={pg_base}",
                "            Curator remark: please",
                "            verify;",
            ],
        ),
        (
            "probe_1b",
            [
                "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
                f"            priority_genes={pg_base}",
                "            Note: see http://example.org/?a=1;b=2 for assembly details",
            ],
        ),
        (
            "probe_1c",
            [
                "COMMENT     Smart-Align: overlap_mode=primary; block_mode=union;",
                f"            priority_genes={pg_base};",
                "            Note: overlap_mode=nucleotide; block_mode=reference;",
            ],
        ),
    ):
        gbk_p = _write_custom_comment(tag, clines)
        val_p = validate_alignment(gbk_p)
        assert val_p["passed"] is True and val_p["overall_consistency_pct"] == 100.0, (tag, val_p)
        assert val_p["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, (tag, val_p)


def test_t5_iter6g_internal_gap_dual_coding_runs_and_pos_dual_offset(
    tmp_path: Path,
) -> None:
    """
    Iter 6g (Reviewer 2 Finding 1 & Finding 2):
      - X1_no_acc & X1: internal 151-nt alignment gap (31..182) in feat_ov with
        extends_outside=True must split into covered runs rather than bridging the gap,
        retaining [31, 182) as CDS and catching q3's frameshift at col 100 across all 3 modes.
      - X2: opposite-strand S_neg (-1) with internal alignment gap (31..181) must split
        into covered runs rather than bridging via is_opp_strand=True, retaining [31, 181)
        as CDS and catching q3's frameshift at col 100 across all 3 modes.
      - X4_simple: _has_coexisting_dual_coding must split at >=3-nt internal deletion gaps
        (q1 Acc deleted across 102..202), retaining [102, 202) as CDS and catching q3's
        frameshift across all 3 modes.
      - PosDualOffset: intact unshifted overlapping ORF S (37..319) alongside q1 Acc
        (40..319) passes at 100.0% in overlap_mode='nucleotide', while an indel-shifted
        variant (1-nt gap at col 35) still fails.
    """
    rng = random.Random(7007)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    seq = "A" * 30 + "ATG" + "".join(rng.choice(safe) for _ in range(98)) + "TAA" + "C" * 30
    assert len(seq) == 360

    # 1. X1_no_acc
    d1 = tmp_path / "x1_no_acc"
    d1.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q1", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q2",
                seq=seq[:31] + seq[182:],
                features=[FeatureSpan("CDS", 30, 196, 1, {"gene": ["S"]}, phase=1)],
            ),
            ViralRecord(
                "q3",
                seq=seq[:100] + seq[101:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d1 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq),
            ViralRecord("q1", seq=seq),
            ViralRecord("q2", seq=seq[:31] + ("-" * 151) + seq[182:]),
            ViralRecord("q3", seq=seq[:100] + "-" + seq[101:]),
        ],
        d1 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d1 / "aln.fasta", raw_path=d1 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        blks = [(b["block_type"], b["aln_start"], b["aln_end"]) for b in rep["per_block"]]
        assert rep["passed"] is False and rep["lossless_ok"] is True, (om, rep)
        assert ("CDS", 31, 182) in blks, (om, blks)

    # 2. X1 (with q1 Acc 182..347)
    d2 = tmp_path / "x1"
    d2.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 182, 347, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord(
                "q2",
                seq=seq[:31] + seq[182:],
                features=[FeatureSpan("CDS", 30, 196, 1, {"gene": ["S"]}, phase=1)],
            ),
            ViralRecord(
                "q3",
                seq=seq[:100] + seq[101:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d2 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq),
            ViralRecord("q1", seq=seq),
            ViralRecord("q2", seq=seq[:31] + ("-" * 151) + seq[182:]),
            ViralRecord("q3", seq=seq[:100] + "-" + seq[101:]),
        ],
        d2 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d2 / "aln.fasta", raw_path=d2 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        blks = [(b["block_type"], b["aln_start"], b["aln_end"]) for b in rep["per_block"]]
        assert rep["passed"] is False and rep["lossless_ok"] is True, (om, rep)
        assert ("CDS", 31, 182) in blks, (om, blks)

    # 3. X2 (minus-strand S_neg with internal gap 31..181 + q3 FS @ 100)
    d3 = tmp_path / "x2"
    d3.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q1", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q2",
                seq=seq[:31] + seq[181:],
                features=[FeatureSpan("CDS", 30, 180, -1, {"gene": ["S_neg"]})],
            ),
            ViralRecord(
                "q3",
                seq=seq[:100] + seq[101:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d3 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq),
            ViralRecord("q1", seq=seq),
            ViralRecord("q2", seq=seq[:31] + ("-" * 150) + seq[181:]),
            ViralRecord("q3", seq=seq[:100] + "-" + seq[101:]),
        ],
        d3 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d3 / "aln.fasta", raw_path=d3 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        blks = [(b["block_type"], b["aln_start"], b["aln_end"]) for b in rep["per_block"]]
        assert rep["passed"] is False and rep["lossless_ok"] is True, (om, rep)
        assert ("CDS", 31, 181) in blks, (om, blks)

    # 4. X4_simple (q1 Acc deleted across 102..202 + q3 del@130 & ins@170)
    d4 = tmp_path / "x4_simple"
    d4.mkdir()
    q1_raw_x4 = seq[:102] + seq[201:]
    q3_raw_x4 = seq[:130] + seq[131:170] + "G" + seq[170:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=q1_raw_x4,
                features=[
                    FeatureSpan("CDS", 30, 231, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 220, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord(
                "q3",
                seq=q3_raw_x4,
                features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d4 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq[:170] + "-" + seq[170:]),
            ViralRecord("q1", seq=seq[:102] + ("-" * 100) + seq[201:]),
            ViralRecord("q3", seq=seq[:130] + "-" + seq[131:170] + "G" + seq[170:]),
        ],
        d4 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d4 / "aln.fasta", raw_path=d4 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        blks = [(b["block_type"], b["aln_start"], b["aln_end"]) for b in rep["per_block"]]
        assert rep["passed"] is False and rep["lossless_ok"] is True, (om, rep)
        assert ("CDS", 102, 202) in blks, (om, blks)

    # 5. PosDualOffset (intact unshifted S 37..319 alongside q1 Acc 40..319 -> 100.0% in nucleotide)
    buf_p = list("A" * 30 + "ATG")
    for _ in range(33, 327):
        for cand in ("C", "G", "A", "T"):
            if cand in ("A", "G") and "".join(buf_p[-2:]) + cand in ("TAA", "TAG", "TGA"):
                continue
            buf_p.append(cand)
            break
    seq_pdo = "".join(buf_p) + "TAA" + "C" * 30
    assert len(seq_pdo) == 360
    assert "*" not in translate_dna(seq_pdo[30:327], allow_partial=False)
    assert "*" not in translate_dna(seq_pdo[37:319], allow_partial=False)

    d5 = tmp_path / "pos_dual_offset"
    d5.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
        ],
        d5 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
        ],
        d5 / "aln.fasta",
    )
    rep_pdo = validate_alignment(
        d5 / "aln.fasta", raw_path=d5 / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_pdo["passed"] is True and rep_pdo["overall_consistency_pct"] == 100.0, rep_pdo

    # Negative companion to PosDualOffset: 1-nt frameshift gap at col 35 in q2 must still fail
    d5_neg = tmp_path / "pos_dual_offset_neg"
    d5_neg.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord(
                "q2",
                seq=seq_pdo[:35] + seq_pdo[36:],
                features=[FeatureSpan("CDS", 36, 318, 1, {"gene": ["S"]})],
            ),
        ],
        d5_neg / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo[:35] + "-" + seq_pdo[36:]),
        ],
        d5_neg / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep_neg = validate_alignment(
            d5_neg / "aln.fasta", raw_path=d5_neg / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep_neg["passed"] is False and rep_neg["lossless_ok"] is True, (om, rep_neg)


def test_t5_iter6g_genbank_comment_pg_first(tmp_path: Path) -> None:
    """
    Iter 6g (Reviewer 2 Finding 2):
      - Comment pg-first: 'Smart-Align: priority_genes=...' as the first clause wrapped
        right before 'source: alpha;' must set in_pg_cont=True and preserve priority_genes,
        overlap_mode, and block_mode (100.0%, excl={'ref': 'DEGRADED'}).
    """
    rng = random.Random(7008)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq_wrap = "".join(buf)
    seq_ref_w = seq_wrap[:249] + "G" + seq_wrap[249:270] + "CC" + seq_wrap[270:]
    pg_base = "hypothetical source: alpha"
    rw_ref = ViralRecord(
        "ref",
        seq=seq_ref_w,
        features=[FeatureSpan("CDS", 102, 405, 1, {"gene": ["hypothetical protein"]})],
    )
    rw_q1 = ViralRecord(
        "q1",
        seq=seq_wrap,
        features=[
            FeatureSpan("CDS", 102, 402, 1, {"gene": ["hypothetical protein"]}),
            FeatureSpan("CDS", 49, 451, 1, {"gene": [pg_base]}),
        ],
    )
    rw_q2 = ViralRecord(
        "q2",
        seq=seq_wrap,
        features=[FeatureSpan("CDS", 49, 451, 1, {"gene": [pg_base]})],
    )
    res_w = align_genomes(
        [rw_ref, rw_q1, rw_q2],
        reference=rw_ref,
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["GeneAlphaOnePlusExtraLongGeneXYZ123", pg_base],
        mafft_bin=_mafft_bin(),
        threads=1,
    )
    outs_w = write_alignment_outputs(res_w, [rw_ref, rw_q1, rw_q2], tmp_path / "pg_first_out")
    out_lines = []
    skip_cont = False
    for ln in outs_w["gbk"].read_text(encoding="utf-8").splitlines():
        if ln.startswith("COMMENT ") and "Smart-Align:" in ln:
            out_lines.extend(
                [
                    "COMMENT     Smart-Align: priority_genes=GeneAlphaOnePlusExtraLongGeneXYZ123,hypothetical",
                    "            source: alpha; overlap_mode=primary; block_mode=union;",
                ]
            )
            skip_cont = True
        elif skip_cont and ln.startswith("            "):
            continue
        else:
            skip_cont = False
            out_lines.append(ln)
    gbk_pg_first = tmp_path / "pg_first.gbk"
    gbk_pg_first.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    val_pgf = validate_alignment(gbk_pg_first)
    assert val_pgf["passed"] is True and val_pgf["overall_consistency_pct"] == 100.0, val_pgf
    assert val_pgf["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, val_pgf["per_block"]


def test_t5_iter6h_sub3_gaps_swiss_cheese_and_attack_b1(tmp_path: Path) -> None:
    """
    Iter 6h (Reviewers 1 & 2 Remediation):
      - Major Finding 1 (_split_covered_runs gap_thresh=1):
        * Attack_A3_S_neg_priority: single 2-nt gap at 100..102 in S_neg (-1) + q3
          frameshift inside 100..102 must fail across nucleotide/primary/auto.
        * Attack_A1_S_neg_priority: alternating 2-nt/1-nt gaps (--X-X x 30) in S_neg (-1)
          + q3 frameshift at col 100 must fail across nucleotide/primary/auto.
        * Attack_A2_X1_sub3_gaps_plus_strand: alternating 2-nt/1-nt gaps (--X-X x 30) in
          +1 S (phase=2, extends_outside=True) + q3 frameshift at col 31 must fail across
          nucleotide/primary/auto without erasing CoreA.
        * Swiss-cheese 1-base/2-gap pattern (X-- x 30 across 31..121) in feat_ov + q3
          frameshift at col 32 must fail across nucleotide/primary/auto.
      - Minor Finding 2 (PosDualOffset blk_sm-scoped ungapped checks):
        * Attack_B1_codon_boundary: PosDualOffset + q4 carrying a valid 3-nt codon
          insertion ('GCT') at col 102 must pass at 100.0% in overlap_mode='nucleotide',
          while a 1-nt frameshift insertion/deletion companion still fails across all 3 modes.
    """
    rng = random.Random(7009)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    seq = "A" * 30 + "ATG" + "".join(rng.choice(safe) for _ in range(98)) + "TAA" + "C" * 130
    assert len(seq) == 460
    assert "*" not in translate_dna(seq[30:327], allow_partial=False)

    # 1. Attack_A3_S_neg_priority (single 2-nt gap at 100..102 + q3 frameshift inside 100..102)
    d_a3 = tmp_path / "attack_a3"
    d_a3.mkdir()
    q2_a3_aln = seq[:100] + "---" + seq[102:]
    q2_a3_raw = q2_a3_aln.replace("-", "")
    assert len(q2_a3_raw) == 458
    q3_a3_aln = seq[:100] + "-" + seq[101:102] + "G" + seq[102:]
    q3_a3_raw = q3_a3_aln.replace("-", "")
    assert len(q3_a3_raw) == 460
    write_genbank(
        [
            ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q1", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q2",
                seq=q2_a3_raw,
                features=[FeatureSpan("CDS", 30, 450, -1, {"gene": ["S_neg"]})],
            ),
            ViralRecord(
                "q3",
                seq=q3_a3_raw,
                features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d_a3 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq[:102] + "-" + seq[102:]),
            ViralRecord("q1", seq=seq[:102] + "-" + seq[102:]),
            ViralRecord("q2", seq=q2_a3_aln),
            ViralRecord("q3", seq=q3_a3_aln),
        ],
        d_a3 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_a3 / "aln.fasta", raw_path=d_a3 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        blks = [(b["block_type"], b["aln_start"], b["aln_end"]) for b in rep["per_block"]]
        assert rep["passed"] is False and rep["lossless_ok"] is True, (om, rep)
        assert ("CDS", 100, 103) in blks, (om, blks)

    # 2. Attack_A1_S_neg_priority (30 cycles of --X-X across 31..181 on -1 strand + q3 del @ col 100)
    d_a1 = tmp_path / "attack_a1"
    d_a1.mkdir()
    q2_a1_mid = "".join("--" + seq[31 + 5 * k + 2] + "-" + seq[31 + 5 * k + 4] for k in range(30))
    q2_a1_aln = seq[:31] + q2_a1_mid + seq[181:]
    assert len(q2_a1_aln) == len(seq)
    q2_a1_raw = q2_a1_aln.replace("-", "")
    # q2 lost 90 bases inside 31..181, so raw 30..360 corresponds to aln 30..450 (420 -> 330 nt mod 3)
    assert len(q2_a1_raw) == 370
    write_genbank(
        [
            ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q1", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q2",
                seq=q2_a1_raw,
                features=[FeatureSpan("CDS", 30, 360, -1, {"gene": ["S_neg"]})],
            ),
            ViralRecord(
                "q3",
                seq=seq[:100] + seq[101:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d_a1 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq),
            ViralRecord("q1", seq=seq),
            ViralRecord("q2", seq=q2_a1_aln),
            ViralRecord("q3", seq=seq[:100] + "-" + seq[101:]),
        ],
        d_a1 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_a1 / "aln.fasta", raw_path=d_a1 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, (om, rep)

    # 3. Attack_A2_X1_sub3_gaps_plus_strand (30 cycles of --X-X across 31..181 on +1 phase=2 + q3 del @ col 31)
    d_a2 = tmp_path / "attack_a2"
    d_a2.mkdir()
    # q2 raw 30..362 has 332 nt, phase=2 -> 330 nt mod 3; spans aln 30..452 (extends outside CoreA 30..330)
    write_genbank(
        [
            ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q1", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q2",
                seq=q2_a1_raw,
                features=[FeatureSpan("CDS", 30, 362, 1, {"gene": ["S"]}, phase=2)],
            ),
            ViralRecord(
                "q3",
                seq=seq[:31] + seq[32:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d_a2 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq),
            ViralRecord("q1", seq=seq),
            ViralRecord("q2", seq=q2_a1_aln),
            ViralRecord("q3", seq=seq[:31] + "-" + seq[32:]),
        ],
        d_a2 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_a2 / "aln.fasta", raw_path=d_a2 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, (om, rep)
        assert any(
            b["block_type"] == "CDS" and b["aln_start"] < 181 for b in rep["per_block"]
        ), (om, rep["per_block"])

    # 4. Swiss-cheese 1-base/2-gap pattern (X-- x 30 across 31..121) + q3 del @ col 32
    d_sc = tmp_path / "swiss_cheese"
    d_sc.mkdir()
    q2_sc_mid = "".join(seq[31 + 3 * k] + "--" for k in range(30))
    q2_sc_aln = seq[:31] + q2_sc_mid + seq[121:]
    assert len(q2_sc_aln) == len(seq)
    q2_sc_raw = q2_sc_aln.replace("-", "")
    # 60 gaps removed across 31..121 -> raw 30..390 (360 nt mod 3) maps to aln 30..450
    assert len(q2_sc_raw) == 400
    write_genbank(
        [
            ViralRecord("ref", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q1", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q2",
                seq=q2_sc_raw,
                features=[FeatureSpan("CDS", 30, 390, -1, {"gene": ["S_neg"]})],
            ),
            ViralRecord(
                "q3",
                seq=seq[:32] + seq[33:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d_sc / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq),
            ViralRecord("q1", seq=seq),
            ViralRecord("q2", seq=q2_sc_aln),
            ViralRecord("q3", seq=seq[:32] + "-" + seq[33:]),
        ],
        d_sc / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_sc / "aln.fasta", raw_path=d_sc / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, (om, rep)

    # 5. Attack_B1_codon_boundary (PosDualOffset + valid 3-nt codon insertion 'GCT' in q4 @ col 102)
    buf_p = list("A" * 30 + "ATG")
    for _ in range(33, 327):
        for cand in ("C", "G", "A", "T"):
            if cand in ("A", "G") and "".join(buf_p[-2:]) + cand in ("TAA", "TAG", "TGA"):
                continue
            buf_p.append(cand)
            break
    seq_pdo = "".join(buf_p) + "TAA" + "C" * 30
    assert len(seq_pdo) == 360
    assert "*" not in translate_dna(seq_pdo[30:327], allow_partial=False)
    assert "*" not in translate_dna(seq_pdo[37:319], allow_partial=False)

    d_b1 = tmp_path / "attack_b1"
    d_b1.mkdir()
    q4_raw_b1 = seq_pdo[:102] + "GCT" + seq_pdo[102:]
    assert "*" not in translate_dna(q4_raw_b1[30:330], allow_partial=False)
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_raw_b1, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
        ],
        d_b1 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:102] + "---" + seq_pdo[102:]),
            ViralRecord("q1", seq=seq_pdo[:102] + "---" + seq_pdo[102:]),
            ViralRecord("q2", seq=seq_pdo[:102] + "---" + seq_pdo[102:]),
            ViralRecord("q4", seq=q4_raw_b1),
        ],
        d_b1 / "aln.fasta",
    )
    rep_b1 = validate_alignment(
        d_b1 / "aln.fasta", raw_path=d_b1 / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_b1["passed"] is True and rep_b1["overall_consistency_pct"] == 100.0, rep_b1

    # Variant where ref is longer than q4 (ref selected as ref_cand, 102..105 absent from blk_sm)
    d_b1_rc = tmp_path / "attack_b1_refcand"
    d_b1_rc.mkdir()
    seq_pdo_long = seq_pdo + "TTTTTT"
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo_long, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_raw_b1, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
        ],
        d_b1_rc / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:102] + "---" + seq_pdo[102:] + "TTTTTT"),
            ViralRecord("q1", seq=seq_pdo[:102] + "---" + seq_pdo[102:] + "------"),
            ViralRecord("q2", seq=seq_pdo[:102] + "---" + seq_pdo[102:] + "------"),
            ViralRecord("q4", seq=q4_raw_b1 + "------"),
        ],
        d_b1_rc / "aln.fasta",
    )
    rep_b1_rc = validate_alignment(
        d_b1_rc / "aln.fasta", raw_path=d_b1_rc / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_b1_rc["passed"] is True and rep_b1_rc["overall_consistency_pct"] == 100.0, rep_b1_rc

    # Negative companion for Attack_B1: 1-nt frameshift insertion ('G--') in q4 @ col 102 must fail
    d_b1_neg = tmp_path / "attack_b1_neg"
    d_b1_neg.mkdir()
    q4_raw_neg = seq_pdo[:102] + "G" + seq_pdo[102:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_raw_neg, features=[FeatureSpan("CDS", 30, 331, 1, {"gene": ["CoreA"]})]),
        ],
        d_b1_neg / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:102] + "---" + seq_pdo[102:]),
            ViralRecord("q1", seq=seq_pdo[:102] + "---" + seq_pdo[102:]),
            ViralRecord("q2", seq=seq_pdo[:102] + "---" + seq_pdo[102:]),
            ViralRecord("q4", seq=seq_pdo[:102] + "G--" + seq_pdo[102:]),
        ],
        d_b1_neg / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep_b1_neg = validate_alignment(
            d_b1_neg / "aln.fasta", raw_path=d_b1_neg / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep_b1_neg["passed"] is False and rep_b1_neg["lossless_ok"] is True, (om, rep_b1_neg)


def test_t5_iter6i_c4_source_cols_rejects_frameshifts_and_handles_shifted_degraded(
    tmp_path: Path,
) -> None:
    """
    Iter 6i (Reviewer 2 Finding 1 — _collect_blk_source_c4_cols & shifted DEGRADED Case-4):
      - C4-uncomp: uncompensated 1-nt insertion 'G' at col 100 (len=301 % 3 == 1) on
        -1 ('S_neg') and +1 ('S' phase=2) strands (under both q1 longer & ref longer)
        must fail across nucleotide/primary/auto.
      - C4-ref-1nt+2nt-FS: stop-free 1-nt + 2-nt frameshift in ref (under both ref
        longer & q1 longer) must fail across nucleotide, primary (priority_genes=['S_neg']),
        and auto.
      - C4-1 & C4-1b: spoofed 297-nt frameshifted q1 with internal stops (and 4th q3 FS)
        must fail across nucleotide, primary (priority_genes=['S_neg']), and auto.
      - C4-2 & C4-2b: legitimate DEGRADED Case-4 ref shifted >50% of gene without --qc-tsv
        ('G'@120+'CC'@290, and 'G'@120+'A'@122+'T'@290 colliding with priority frame)
        must promote cleanly to one contiguous CDS_OVERLAP at 100.0% (both +1 and -1),
        while explicit INTACT QC metadata on ref still rejects.
    """
    rng = random.Random(7009)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    seq = "A" * 30 + "ATG" + "".join(rng.choice(safe) for _ in range(98)) + "TAA" + "C" * 130

    # 1. C4-uncomp (-1, +1 phase=2, and ref longer)
    for tag, feat_q2, ref_suf, pad_suf in [
        ("neg", FeatureSpan("CDS", 30, 450, -1, {"gene": ["S_neg"]}), "", ""),
        ("pos_p2", FeatureSpan("CDS", 30, 452, 1, {"gene": ["S"]}, phase=2), "", ""),
        ("neg_reflong", FeatureSpan("CDS", 30, 450, -1, {"gene": ["S_neg"]}), "TTTTTTTTTT", "----------"),
    ]:
        d_u = tmp_path / f"c4_uncomp_{tag}"
        d_u.mkdir()
        ref_raw = seq[:100] + "G" + seq[100:] + ref_suf
        gap_aln = seq[:100] + "-" + seq[100:] + pad_suf
        write_genbank(
            [
                ViralRecord("ref", seq=ref_raw, features=[FeatureSpan("CDS", 30, 331, 1, {"gene": ["CoreA"]})]),
                ViralRecord("q1", seq=seq, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord("q2", seq=seq, features=[feat_q2]),
            ],
            d_u / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=ref_raw),
                ViralRecord("q1", seq=gap_aln),
                ViralRecord("q2", seq=gap_aln),
            ],
            d_u / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep_u = validate_alignment(
                d_u / "aln.fasta", raw_path=d_u / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep_u["passed"] is False and rep_u["lossless_ok"] is True, (tag, om, rep_u)

    # 2. C4-ref-1nt+2nt-FS (stop-free 1+2 in ref, both ref longer & q1 longer)
    for tag, q1_suf, ref_pad in [("reflong", "", ""), ("q1long", "TTTTTTTTTT", "----------")]:
        d_fs = tmp_path / f"c4_fs_{tag}"
        d_fs.mkdir()
        ref_raw_fs = seq[:100] + "G" + seq[100:150] + "CC" + seq[150:]
        assert "*" not in translate_dna(ref_raw_fs[30:330], allow_partial=False)
        gap_aln_fs = seq[:100] + "-" + seq[100:150] + "--" + seq[150:]
        write_genbank(
            [
                ViralRecord("ref", seq=ref_raw_fs, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
                ViralRecord("q1", seq=seq + q1_suf, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord("q2", seq=seq, features=[FeatureSpan("CDS", 30, 450, -1, {"gene": ["S_neg"]})]),
            ],
            d_fs / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=ref_raw_fs + ref_pad),
                ViralRecord("q1", seq=gap_aln_fs + q1_suf),
                ViralRecord("q2", seq=gap_aln_fs + ref_pad),
            ],
            d_fs / "aln.fasta",
        )
        for om, pg in [("nucleotide", None), ("primary", ["S_neg"]), ("auto", None)]:
            rep_fs = validate_alignment(
                d_fs / "aln.fasta",
                raw_path=d_fs / "raw.gbk",
                block_mode="union",
                overlap_mode=om,
                priority_genes=pg,
            )
            assert rep_fs["passed"] is False and rep_fs["lossless_ok"] is True, (tag, om, pg, rep_fs)

    # 3. C4-1 & C4-1b (spoofed 297-nt frameshifted q1 with internal stops)
    rng_s = random.Random(7101)
    buf_s = list("A" * 30 + "ATG")
    while len(buf_s) < 327:
        b = rng_s.choice("ACGT")
        if "".join(buf_s[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf_s) - 2) % 3 == 0:
            continue
        buf_s.append(b)
    seq_s = "".join(buf_s) + "TAA" + "C" * 130
    assert "*" not in translate_dna(seq_s[30:327], allow_partial=False)
    q1_c41_raw = seq_s[:100] + seq_s[102:150] + seq_s[151:]
    assert translate_dna(q1_c41_raw[30:327], allow_partial=False)[:-1].count("*") > 0
    q1_c41_aln = seq_s[:100] + "--" + seq_s[102:150] + "-" + seq_s[151:]
    q2_c41_raw = q1_c41_aln.replace("-", "")

    for tag, include_q3 in [("c4_1", False), ("c4_1b", True)]:
        d_c1 = tmp_path / tag
        d_c1.mkdir()
        raw_recs = [
            ViralRecord("ref", seq=seq_s, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q1", seq=q1_c41_raw, features=[FeatureSpan("CDS", 30, 327, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q2", seq=q2_c41_raw, features=[FeatureSpan("CDS", 30, 447, -1, {"gene": ["S_neg"]})]),
        ]
        aln_recs = [
            ViralRecord("ref", seq=seq_s),
            ViralRecord("q1", seq=q1_c41_aln),
            ViralRecord("q2", seq=q1_c41_aln),
        ]
        if include_q3:
            raw_recs.append(
                ViralRecord("q3", seq=seq_s[:200] + seq_s[201:], features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["CoreA"]})])
            )
            aln_recs.append(ViralRecord("q3", seq=seq_s[:200] + "-" + seq_s[201:]))
        write_genbank(raw_recs, d_c1 / "raw.gbk")
        write_fasta(aln_recs, d_c1 / "aln.fasta")
        for om, pg in [("nucleotide", None), ("primary", ["S_neg"]), ("auto", None)]:
            rep_c1 = validate_alignment(
                d_c1 / "aln.fasta",
                raw_path=d_c1 / "raw.gbk",
                block_mode="union",
                overlap_mode=om,
                priority_genes=pg,
            )
            assert rep_c1["passed"] is False and rep_c1["lossless_ok"] is True, (tag, om, pg, rep_c1)

    # 4. C4-2 & C4-2b (>50% shifted DEGRADED Case-4 source without --qc-tsv, +1 & -1)
    rng2 = random.Random(7002)
    buf = list("A" * 49 + "ATG")
    while len(buf) < 102:
        b = rng2.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA"):
            continue
        buf.append(b)
    buf[102:105] = list("ATG")
    while len(buf) < 399:
        b = rng2.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 in (0, 1):
            continue
        buf.append(b)
    buf.extend("TAA")
    while len(buf) < 448:
        b = rng2.choice("ACGT")
        if "".join(buf[-2:]) + b in ("TAA", "TAG", "TGA") and (len(buf) - 2) % 3 == 1:
            continue
        buf.append(b)
    buf.extend("TAA" + "T" * 50)
    seq_wrap = "".join(buf)

    for tag, ref_aln, q_aln in [
        (
            "c4_2",
            seq_wrap[:120] + "G" + seq_wrap[120:290] + "CC" + seq_wrap[290:],
            seq_wrap[:120] + "-" + seq_wrap[120:290] + "--" + seq_wrap[290:],
        ),
        (
            "c4_2b",
            seq_wrap[:120] + "G" + seq_wrap[120:122] + "A" + seq_wrap[122:290] + "T" + seq_wrap[290:],
            seq_wrap[:120] + "-" + seq_wrap[120:122] + "-" + seq_wrap[122:290] + "-" + seq_wrap[290:],
        ),
    ]:
        gbk_p = tmp_path / f"{tag}.gbk"
        write_genbank(
            [
                ViralRecord("ref", seq=ref_aln, features=[FeatureSpan("CDS", 102, 405, 1, {"gene": ["hypothetical protein"]})]),
                ViralRecord(
                    "q1",
                    seq=q_aln,
                    features=[
                        FeatureSpan("CDS", 102, 405, 1, {"gene": ["hypothetical protein"]}),
                        FeatureSpan("CDS", 49, 454, 1, {"gene": ["hypothetical source: alpha"]}),
                    ],
                ),
                ViralRecord("q2", seq=q_aln, features=[FeatureSpan("CDS", 49, 454, 1, {"gene": ["hypothetical source: alpha"]})]),
            ],
            gbk_p,
            overlap_mode="primary",
            block_mode="union",
            priority_genes=["hypothetical source: alpha"],
        )
        rep_c2 = validate_alignment(gbk_p)
        assert rep_c2["passed"] is True and rep_c2["overall_consistency_pct"] == 100.0, (tag, rep_c2)
        assert [b["block_type"] for b in rep_c2["per_block"]] == ["CDS", "CDS_OVERLAP", "CDS"], (
            tag,
            rep_c2["per_block"],
        )
        assert rep_c2["per_block"][1]["excluded_records"] == {"ref": "DEGRADED"}, (tag, rep_c2["per_block"])

    # Explicit INTACT QC metadata on ref must block C4-2 unflagged fallback
    qc_intact = tmp_path / "c4_2_intact.qc.tsv"
    qc_intact.write_text(
        "record_id\tblock_name\tgene_name\tref_start\tref_end\tseq_start\tseq_end\tclassification\n"
        "ref\tCDS_hypothetical protein_102_405\thypothetical protein\t102\t405\t102\t405\tINTACT\n",
        encoding="utf-8",
    )
    rep_c2_intact = validate_alignment(tmp_path / "c4_2.gbk", qc_tsv_path=qc_intact)
    assert rep_c2_intact["passed"] is False, rep_c2_intact

    # Minus-strand C4-2 & C4-2b
    rc_wrap = reverse_complement(seq_wrap)
    rc_len = len(rc_wrap)
    for tag, ref_m, q_m in [
        (
            "neg_c4_2",
            rc_wrap[:150] + "G" + rc_wrap[150:330] + "CC" + rc_wrap[330:],
            rc_wrap[:150] + "-" + rc_wrap[150:330] + "--" + rc_wrap[330:],
        ),
        (
            "neg_c4_2b",
            rc_wrap[:150] + "G" + rc_wrap[150:152] + "A" + rc_wrap[152:330] + "T" + rc_wrap[330:],
            rc_wrap[:150] + "-" + rc_wrap[150:152] + "-" + rc_wrap[152:330] + "-" + rc_wrap[330:],
        ),
    ]:
        gbk_m = tmp_path / f"{tag}.gbk"
        write_genbank(
            [
                ViralRecord("ref", seq=ref_m, features=[FeatureSpan("CDS", rc_len - 402, rc_len - 99, -1, {"gene": ["hypothetical protein"]})]),
                ViralRecord(
                    "q1",
                    seq=q_m,
                    features=[
                        FeatureSpan("CDS", rc_len - 402, rc_len - 99, -1, {"gene": ["hypothetical protein"]}),
                        FeatureSpan("CDS", rc_len - 451, rc_len - 46, -1, {"gene": ["hypothetical source: alpha"]}),
                    ],
                ),
                ViralRecord("q2", seq=q_m, features=[FeatureSpan("CDS", rc_len - 451, rc_len - 46, -1, {"gene": ["hypothetical source: alpha"]})]),
            ],
            gbk_m,
            overlap_mode="primary",
            block_mode="union",
            priority_genes=["hypothetical source: alpha"],
        )
        rep_m = validate_alignment(gbk_m)
        assert rep_m["passed"] is True and rep_m["overall_consistency_pct"] == 100.0, (tag, rep_m)
        assert [b["block_type"] for b in rep_m["per_block"]] == ["CDS", "CDS_OVERLAP", "CDS"], (
            tag,
            rep_m["per_block"],
        )


def test_t5_iter6i_pos_dual_offset_outer_edge_codon_insertion(tmp_path: Path) -> None:
    """
    Iter 6i (Reviewer 2 Finding 2 — PosDualOffset outer-edge 3-nt codon insertion):
      - B1-edge@39: q4 carries a valid 3-nt CoreA codon insertion ('GCT') at col 39
        inside the left outer edge [37, 43) of PosDualOffset. Must pass at 100.0% in
        overlap_mode='nucleotide' under both q4 longer and ref longer.
      - Right outer edge B1-edge@321 (S 40..325, Acc 40..319, q4 'GCT'@321) also passes.
      - Negative companion: adding a 5th record q3 with a 1-nt frameshift at col 39
        inside the retained 39..42 CDS must fail across nucleotide/primary/auto.
    """
    buf_p = list("A" * 30 + "ATG")
    for _ in range(33, 327):
        for cand in ("C", "G", "A", "T"):
            if cand in ("A", "G") and "".join(buf_p[-2:]) + cand in ("TAA", "TAG", "TGA"):
                continue
            buf_p.append(cand)
            break
    seq_pdo = "".join(buf_p) + "TAA" + "C" * 30
    assert len(seq_pdo) == 360
    assert "*" not in translate_dna(seq_pdo[30:327], allow_partial=False)
    assert "*" not in translate_dna(seq_pdo[37:319], allow_partial=False)

    q4_left = seq_pdo[:39] + "GCT" + seq_pdo[39:]
    assert "*" not in translate_dna(q4_left[30:330], allow_partial=False)

    for tag, ref_suf, pad_suf in [("q4_longer", "", ""), ("ref_longer", "TTTTTT", "------")]:
        d_b = tmp_path / f"b1_edge39_{tag}"
        d_b.mkdir()
        write_genbank(
            [
                ViralRecord("ref", seq=seq_pdo + ref_suf, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
                ViralRecord("q4", seq=q4_left, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
            ],
            d_b / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_pdo[:39] + "---" + seq_pdo[39:] + ref_suf),
                ViralRecord("q1", seq=seq_pdo[:39] + "---" + seq_pdo[39:] + pad_suf),
                ViralRecord("q2", seq=seq_pdo[:39] + "---" + seq_pdo[39:] + pad_suf),
                ViralRecord("q4", seq=q4_left + pad_suf),
            ],
            d_b / "aln.fasta",
        )
        rep = validate_alignment(
            d_b / "aln.fasta", raw_path=d_b / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
        )
        assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (tag, rep)

    # Right outer edge B1-edge@321
    q4_right = seq_pdo[:321] + "GCT" + seq_pdo[321:]
    d_r = tmp_path / "b1_edge321_right"
    d_r.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 40, 325, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_right, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
        ],
        d_r / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:321] + "---" + seq_pdo[321:]),
            ViralRecord("q1", seq=seq_pdo[:321] + "---" + seq_pdo[321:]),
            ViralRecord("q2", seq=seq_pdo[:321] + "---" + seq_pdo[321:]),
            ViralRecord("q4", seq=q4_right),
        ],
        d_r / "aln.fasta",
    )
    rep_r = validate_alignment(
        d_r / "aln.fasta", raw_path=d_r / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_r["passed"] is True and rep_r["overall_consistency_pct"] == 100.0, rep_r

    # Negative companion: q3 with 1-nt frameshift at col 39 inside retained 39..42 CDS must fail
    d_neg = tmp_path / "b1_edge39_q3_fs"
    d_neg.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_left, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q3", seq=seq_pdo[:39] + "G" + seq_pdo[39:], features=[FeatureSpan("CDS", 30, 331, 1, {"gene": ["CoreA"]})]),
        ],
        d_neg / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:39] + "---" + seq_pdo[39:]),
            ViralRecord("q1", seq=seq_pdo[:39] + "---" + seq_pdo[39:]),
            ViralRecord("q2", seq=seq_pdo[:39] + "---" + seq_pdo[39:]),
            ViralRecord("q4", seq=q4_left),
            ViralRecord("q3", seq=seq_pdo[:39] + "G--" + seq_pdo[39:]),
        ],
        d_neg / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep_n = validate_alignment(
            d_neg / "aln.fasta", raw_path=d_neg / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep_n["passed"] is False and rep_n["lossless_ok"] is True, (om, rep_n)


def test_t5_iter6j_coexisting_runs_fourth_carrier_frameshifts_and_positives(
    tmp_path: Path,
) -> None:
    """
    Iter 6j (Reviewer 2 Finding 1 — _has_coexisting_dual_coding & coexisting_runs):
      - Attack_I9: PosDualOffset + 4th CoreA carrier q4 with 1-nt del @ 102 + 2-nt del @ 150..152
        (len=297 mod 3 == 0, stop-free) must fail across nucleotide/primary/auto.
      - Attack_I9b: PosDualOffset (S 37..331) + q4 with uncompensated 1-nt del @ 102
        must fail across nucleotide/primary/auto.
      - Attack_I10: PosDualOffset (ref/q1/q2 with 'GCT'@45) + q4 with 1-nt 'G'@105 + 2-nt 'CC'@153
        must fail across nucleotide/primary/auto (including when q4 is longer than ref).
      - Attack_I12b: PosDualOffset (S 37..331, ref longer via TTTTTT) + q4 with 1-nt 'G'@39
        at left outer edge must fail across nucleotide/primary/auto.
      - Attack_I12c: PosDualOffset (S 37..331) + q4 with 1-nt del @ 38 at left outer edge
        must fail across nucleotide/primary/auto.
      - Positives: Attack_I5 (B1-edge both edges 39 & 321) and Attack_I12 (B1-edge@39 with ref
        chosen as ref_cand) must continue to pass at 100.0% in overlap_mode='nucleotide'.
    """
    buf_p = list("A" * 30 + "ATG")
    for _ in range(33, 327):
        for cand in ("C", "G", "A", "T"):
            if cand in ("A", "G") and "".join(buf_p[-2:]) + cand in ("TAA", "TAG", "TGA"):
                continue
            buf_p.append(cand)
            break
    seq_pdo = "".join(buf_p) + "TAA" + "C" * 30
    assert len(seq_pdo) == 360
    assert "*" not in translate_dna(seq_pdo[30:327], allow_partial=False)
    assert "*" not in translate_dna(seq_pdo[37:319], allow_partial=False)

    # 1. Attack_I9 (4th-carrier 1-nt del @ 102 + 2-nt del @ 150..152, len=297)
    d_i9 = tmp_path / "attack_i9"
    d_i9.mkdir()
    q4_i9_raw = seq_pdo[:102] + seq_pdo[103:150] + seq_pdo[152:]
    assert "*" not in translate_dna(q4_i9_raw[30:324], allow_partial=False)
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_i9_raw, features=[FeatureSpan("CDS", 30, 327, 1, {"gene": ["CoreA"]})]),
        ],
        d_i9 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:102] + "-" + seq_pdo[103:150] + "--" + seq_pdo[152:]),
        ],
        d_i9 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_i9 / "aln.fasta", raw_path=d_i9 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("I9", om, rep)
    # Also verify primary with priority_genes=['S'] cannot mask q4's frameshift
    rep_i9_s = validate_alignment(
        d_i9 / "aln.fasta",
        raw_path=d_i9 / "raw.gbk",
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["S"],
    )
    assert rep_i9_s["passed"] is False and rep_i9_s["lossless_ok"] is True, rep_i9_s

    # 2. Attack_I9b (4th-carrier uncompensated 1-nt del @ 102, S 37..331)
    d_i9b = tmp_path / "attack_i9b"
    d_i9b.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 331, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:102] + seq_pdo[103:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d_i9b / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:102] + "-" + seq_pdo[103:]),
        ],
        d_i9b / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_i9b / "aln.fasta", raw_path=d_i9b / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("I9b", om, rep)

    # 3. Attack_I10 (4th-carrier 1-nt G@105 + 2-nt CC@153 when ref has GCT@45)
    d_i10 = tmp_path / "attack_i10"
    d_i10.mkdir()
    seq_45 = seq_pdo[:45] + "GCT" + seq_pdo[45:]
    q4_i10_raw = seq_45[:105] + "G" + seq_45[105:153] + "CC" + seq_45[153:]
    pad_45 = seq_45[:105] + "-" + seq_45[105:153] + "--" + seq_45[153:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_45, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_45,
                features=[
                    FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 322, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_45, features=[FeatureSpan("CDS", 37, 322, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_i10_raw, features=[FeatureSpan("CDS", 30, 336, 1, {"gene": ["CoreA"]})]),
        ],
        d_i10 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=pad_45),
            ViralRecord("q1", seq=pad_45),
            ViralRecord("q2", seq=pad_45),
            ViralRecord("q4", seq=q4_i10_raw),
        ],
        d_i10 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_i10 / "aln.fasta", raw_path=d_i10 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("I10", om, rep)

    # 4. Attack_I12b (4th-carrier outer-edge 1-nt G@39 when ref longer via TTTTTT)
    d_i12b = tmp_path / "attack_i12b"
    d_i12b.mkdir()
    q4_i12b_raw = seq_pdo[:39] + "G" + seq_pdo[39:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo + "TTTTTT", features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 331, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_i12b_raw, features=[FeatureSpan("CDS", 30, 331, 1, {"gene": ["CoreA"]})]),
        ],
        d_i12b / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:39] + "-" + seq_pdo[39:] + "TTTTTT"),
            ViralRecord("q1", seq=seq_pdo[:39] + "-" + seq_pdo[39:] + "------"),
            ViralRecord("q2", seq=seq_pdo[:39] + "-" + seq_pdo[39:] + "------"),
            ViralRecord("q4", seq=q4_i12b_raw + "------"),
        ],
        d_i12b / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_i12b / "aln.fasta", raw_path=d_i12b / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("I12b", om, rep)

    # 5. Attack_I12c (4th-carrier outer-edge 1-nt del @ 38)
    d_i12c = tmp_path / "attack_i12c"
    d_i12c.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 331, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:38] + seq_pdo[39:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d_i12c / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:38] + "-" + seq_pdo[39:]),
        ],
        d_i12c / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_i12c / "aln.fasta", raw_path=d_i12c / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("I12c", om, rep)

    # 6. Positives: Attack_I5 (both edges 39 & 321) and Attack_I12 (B1-edge@39 ref-chosen)
    d_i5 = tmp_path / "attack_i5"
    d_i5.mkdir()
    q4_i5 = seq_pdo[:39] + "GCT" + seq_pdo[39:321] + "GCC" + seq_pdo[321:]
    pad_i5 = seq_pdo[:39] + "---" + seq_pdo[39:321] + "---" + seq_pdo[321:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 325, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_i5, features=[FeatureSpan("CDS", 30, 336, 1, {"gene": ["CoreA"]})]),
        ],
        d_i5 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=pad_i5),
            ViralRecord("q1", seq=pad_i5),
            ViralRecord("q2", seq=pad_i5),
            ViralRecord("q4", seq=q4_i5),
        ],
        d_i5 / "aln.fasta",
    )
    rep_i5 = validate_alignment(
        d_i5 / "aln.fasta", raw_path=d_i5 / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_i5["passed"] is True and rep_i5["overall_consistency_pct"] == 100.0, rep_i5

    d_i12 = tmp_path / "attack_i12"
    d_i12.mkdir()
    q4_i12 = seq_pdo[:39] + "GCT" + seq_pdo[39:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo + "TTTTTT", features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 331, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_i12, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
        ],
        d_i12 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:39] + "---" + seq_pdo[39:] + "TTTTTT"),
            ViralRecord("q1", seq=seq_pdo[:39] + "---" + seq_pdo[39:] + "------"),
            ViralRecord("q2", seq=seq_pdo[:39] + "---" + seq_pdo[39:] + "------"),
            ViralRecord("q4", seq=q4_i12 + "------"),
        ],
        d_i12 / "aln.fasta",
    )
    rep_i12 = validate_alignment(
        d_i12 / "aln.fasta", raw_path=d_i12 / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_i12["passed"] is True and rep_i12["overall_consistency_pct"] == 100.0, rep_i12


def test_t5_iter6j_ov_priority_override_auto_and_spliced_intron_sliver(
    tmp_path: Path,
) -> None:
    """
    Iter 6j (Reviewer 2 Finding 2 & spliced-intron caveat):
      - Attack_I1: unflagged, stop-free 1-nt + 2-nt frameshifted ref ('G'@100 + 'CC'@150)
        with q1 carrying both CoreA & S_neg must FAIL in overlap_mode='nucleotide' and
        overlap_mode='auto' (both priority_genes=None and priority_genes=['S_neg']).
      - Attack_I1_part_mod3: when S_neg only partially overlaps CoreA (120..450) and does
        not cover 'G'@100, primary with priority_genes=['S_neg'] must also FAIL.
      - Spliced CDS intron all-gap sliver (validator.py:1653): an all-gap insertion sliver
        strictly inside an intron between two exons of a spliced CDS must not falsely trigger
        the interior non-mod-3 exon gap failure.
    """
    rng = random.Random(7009)
    safe = ("GCT", "GCC", "GGA", "GGC", "CCA", "CCT", "ACA", "ACT")
    seq = "A" * 30 + "ATG" + "".join(rng.choice(safe) for _ in range(98)) + "TAA" + "C" * 130
    ref_raw = seq[:100] + "G" + seq[100:150] + "CC" + seq[150:]
    gap_aln = seq[:100] + "-" + seq[100:150] + "--" + seq[150:]
    assert "*" not in translate_dna(ref_raw[30:330], allow_partial=False)

    d_i1 = tmp_path / "attack_i1"
    d_i1.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=ref_raw, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 30, 450, -1, {"gene": ["S_neg"]}),
                ],
            ),
            ViralRecord("q2", seq=seq, features=[FeatureSpan("CDS", 30, 450, -1, {"gene": ["S_neg"]})]),
        ],
        d_i1 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=ref_raw),
            ViralRecord("q1", seq=gap_aln),
            ViralRecord("q2", seq=gap_aln),
        ],
        d_i1 / "aln.fasta",
    )
    for om, pg in [("nucleotide", None), ("auto", None), ("auto", ["S_neg"])]:
        rep = validate_alignment(
            d_i1 / "aln.fasta",
            raw_path=d_i1 / "raw.gbk",
            block_mode="union",
            overlap_mode=om,
            priority_genes=pg,
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, (om, pg, rep)

    # Partial S_neg overlap (120..450) does not cover ref's 'G'@100 -> fails even in primary
    d_part = tmp_path / "attack_i1_part"
    d_part.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=ref_raw, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 120, 450, -1, {"gene": ["S_neg"]}),
                ],
            ),
            ViralRecord("q2", seq=seq, features=[FeatureSpan("CDS", 120, 450, -1, {"gene": ["S_neg"]})]),
        ],
        d_part / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=ref_raw),
            ViralRecord("q1", seq=gap_aln),
            ViralRecord("q2", seq=gap_aln),
        ],
        d_part / "aln.fasta",
    )
    rep_part = validate_alignment(
        d_part / "aln.fasta",
        raw_path=d_part / "raw.gbk",
        block_mode="union",
        overlap_mode="primary",
        priority_genes=["S_neg"],
    )
    assert rep_part["passed"] is False and rep_part["lossless_ok"] is True, rep_part

    # Spliced CDS intron sliver check: _audit_coding_block must not treat an intron gap
    # between exon1 [0..60) and exon2 [120..180) as an interior exon frameshift.
    from smart_align.validator import _audit_coding_block

    spliced_seq = ("ATG" + "GCT" * 19) + ("A" * 60) + ("GCC" * 19 + "TAA")
    assert len(spliced_seq) == 180
    spliced_feat = FeatureSpan(
        "CDS",
        0,
        180,
        1,
        {"gene": ["SplicedGene"]},
        sub_locations=[(0, 60), (120, 180)],
        sub_phases=[0, 0],
    )
    spliced_fm = {ci: ci % 3 for ci in list(range(0, 60)) + list(range(120, 180))}
    spliced_ps = [
        (0, 60, {ci: ci % 3 for ci in range(0, 60)}),
        (120, 180, {ci: ci % 3 for ci in range(120, 180)}),
    ]
    res_intron = _audit_coding_block(
        {"block_name": "CDS_IntronSliver_90_91", "block_type": "CDS", "strand": 1, "aln_start": 90, "aln_end": 91, "prefix_cols": 1, "suffix_cols": 0, "priority_gene": "SplicedGene"},
        {"ref": spliced_seq[:90] + "-" + spliced_seq[91:], "q1": spliced_seq[:90] + "-" + spliced_seq[91:], "q2": spliced_seq},
        {"ref": [(spliced_feat, spliced_fm, spliced_ps)], "q1": [(spliced_feat, spliced_fm, spliced_ps)], "q2": []},
        {},
        {},
        len(spliced_seq),
    )
    assert res_intron is not None and res_intron["consistency_pct"] == 100.0, res_intron


def _make_iter6k_pdo_seq() -> str:
    buf_p = list("A" * 30 + "ATG")
    for _ in range(33, 327):
        for cand in ("C", "G", "A", "T"):
            if cand in ("A", "G") and "".join(buf_p[-2:]) + cand in ("TAA", "TAG", "TGA"):
                continue
            buf_p.append(cand)
            break
    seq_pdo = "".join(buf_p) + "TAA" + "C" * 30
    assert len(seq_pdo) == 360
    assert "*" not in translate_dna(seq_pdo[30:327], allow_partial=False)
    assert "*" not in translate_dna(seq_pdo[37:319], allow_partial=False)
    assert "*" not in translate_dna(seq_pdo[37:331], allow_partial=False)
    return seq_pdo


def test_t5_iter6k_acc_ov_spans_else_branch_and_opppg_positives(tmp_path: Path) -> None:
    """
    Iter 6k (Reviewer 2 Finding 1 — acc_ov_spans / ov_hits else: branch):
      - OppStrand_S_neg_40_319_plus_q4_1plus2_del must fail across nucleotide/primary/auto.
      - ExtendsOutside_S_37_340_plus_q4_1plus2_del must fail across nucleotide/primary/auto.
      - Novel7_PosDualOffset_minus_strand_q4_1plus2_del must fail across nucleotide/primary/auto.
      - Positive OppPG (priority_genes=['S_neg']) passes in primary/auto while failing in nucleotide.
      - Positive valid 3-nt deletion in q4 inside CoreA passes at 100.0% in nucleotide.
    """
    seq_pdo = _make_iter6k_pdo_seq()
    q4_1p2_raw = seq_pdo[:102] + seq_pdo[103:150] + seq_pdo[152:]
    q4_1p2_aln = seq_pdo[:102] + "-" + seq_pdo[103:150] + "--" + seq_pdo[152:]

    # 1. OppStrand_S_neg_40_319_plus_q4_1plus2_del
    d_opp = tmp_path / "opp_strand"
    d_opp.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 40, 319, -1, {"gene": ["S_neg"]})]),
            ViralRecord("q4", seq=q4_1p2_raw, features=[FeatureSpan("CDS", 30, 327, 1, {"gene": ["CoreA"]})]),
        ],
        d_opp / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=q4_1p2_aln),
        ],
        d_opp / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_opp / "aln.fasta", raw_path=d_opp / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("OppStrand", om, rep)

    # Positive OppPG: explicit priority_genes=['S_neg'] passes in primary/auto, fails in nucleotide
    for om, exp_pass in (("nucleotide", False), ("primary", True), ("auto", True)):
        rep_pg = validate_alignment(
            d_opp / "aln.fasta",
            raw_path=d_opp / "raw.gbk",
            block_mode="union",
            overlap_mode=om,
            priority_genes=["S_neg"],
        )
        assert rep_pg["passed"] is exp_pass and rep_pg["lossless_ok"] is True, ("OppPG", om, rep_pg)

    # 2. ExtendsOutside_S_37_340_plus_q4_1plus2_del
    d_ext = tmp_path / "extends_outside"
    d_ext.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 340, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_1p2_raw, features=[FeatureSpan("CDS", 30, 327, 1, {"gene": ["CoreA"]})]),
        ],
        d_ext / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=q4_1p2_aln),
        ],
        d_ext / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_ext / "aln.fasta", raw_path=d_ext / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("ExtendsOutside", om, rep)

    # 3. Novel7_PosDualOffset_minus_strand_q4_1plus2_del
    d_n7 = tmp_path / "novel7"
    d_n7.mkdir()
    seq_neg = reverse_complement(seq_pdo)
    q4_neg_raw = seq_neg[:50] + seq_neg[51:150] + seq_neg[152:]
    q4_neg_aln = seq_neg[:50] + "-" + seq_neg[51:150] + "--" + seq_neg[152:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_neg, features=[FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]})]),
            ViralRecord(
                "q1",
                seq=seq_neg,
                features=[
                    FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]}),
                    FeatureSpan("CDS", 40, 319, -1, {"gene": ["Acc_neg"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_neg, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S_pos"]})]),
            ViralRecord("q4", seq=q4_neg_raw, features=[FeatureSpan("CDS", 30, 327, -1, {"gene": ["CoreA_neg"]})]),
        ],
        d_n7 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_neg),
            ViralRecord("q1", seq=seq_neg),
            ViralRecord("q2", seq=seq_neg),
            ViralRecord("q4", seq=q4_neg_aln),
        ],
        d_n7 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_n7 / "aln.fasta", raw_path=d_n7 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Novel7", om, rep)

    # 4. Positive: valid 3-nt deletion in q4 inside CoreA + S_neg
    d_pos3 = tmp_path / "pos_3nt_del"
    d_pos3.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 40, 319, -1, {"gene": ["S_neg"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:102] + seq_pdo[105:],
                features=[FeatureSpan("CDS", 30, 327, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d_pos3 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:102] + "---" + seq_pdo[105:]),
        ],
        d_pos3 / "aln.fasta",
    )
    rep_pos3 = validate_alignment(
        d_pos3 / "aln.fasta", raw_path=d_pos3 / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_pos3["passed"] is True and rep_pos3["overall_consistency_pct"] == 100.0, rep_pos3


def test_t5_iter6k_partial_spliced_and_out_of_frame_carriers(tmp_path: Path) -> None:
    """
    Iter 6k (Reviewer 2 Finding 2 — partial/spliced per-segment cutoff & frame/intactness):
      - Novel1_short_partial_q4_1plus2_del (<183..330, <50% of block) must fail across all 3 modes.
      - Novel2_3exon_spliced_q4_1plus2_del (3 exons <50% each) must fail across all 3 modes.
      - Novel3_partial_start_44_330_nonmod3 (ungapped and 14-nt gapped) must fail across all 3 modes.
      - Novel9_q4_42_330_phase1_out_of_frame (ungapped and 12-nt gapped) must fail across all 3 modes.
      - Positive valid 5'-partial phase=1 carrier must pass at 100.0% in nucleotide.
    """
    seq_pdo = _make_iter6k_pdo_seq()

    # 1. Novel1_short_partial_q4_1plus2_del
    d_n1 = tmp_path / "novel1"
    d_n1.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:200] + seq_pdo[201:250] + seq_pdo[252:],
                features=[FeatureSpan("CDS", 183, 327, 1, {"gene": ["CoreA"]}, is_partial_start=True)],
            ),
        ],
        d_n1 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:200] + "-" + seq_pdo[201:250] + "--" + seq_pdo[252:]),
        ],
        d_n1 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_n1 / "aln.fasta", raw_path=d_n1 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Novel1", om, rep)

    # 2. Novel2_3exon_spliced_q4_1plus2_del
    d_n2 = tmp_path / "novel2"
    d_n2.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:50] + seq_pdo[51:150] + seq_pdo[152:],
                features=[
                    FeatureSpan(
                        "CDS",
                        30,
                        327,
                        1,
                        {"gene": ["CoreA"]},
                        sub_locations=[(30, 119), (119, 207), (207, 327)],
                        sub_phases=[0, 2, 0],
                    )
                ],
            ),
        ],
        d_n2 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:50] + "-" + seq_pdo[51:150] + "--" + seq_pdo[152:]),
        ],
        d_n2 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_n2 / "aln.fasta", raw_path=d_n2 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Novel2", om, rep)

    # 3. Novel3_partial_start_44_330_nonmod3 (ungapped and 14-nt gapped)
    for tag, q4_raw, q4_aln, q4_s in (
        ("ungapped", seq_pdo, seq_pdo, 44),
        ("gapped", seq_pdo[:30] + seq_pdo[44:], seq_pdo[:30] + "-" * 14 + seq_pdo[44:], 30),
    ):
        d_n3 = tmp_path / f"novel3_{tag}"
        d_n3.mkdir()
        write_genbank(
            [
                ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 331, 1, {"gene": ["S"]})]),
                ViralRecord(
                    "q4",
                    seq=q4_raw,
                    features=[
                        FeatureSpan("CDS", q4_s, len(q4_raw) - 30, 1, {"gene": ["CoreA"]}, is_partial_start=True)
                    ],
                ),
            ],
            d_n3 / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_pdo),
                ViralRecord("q1", seq=seq_pdo),
                ViralRecord("q2", seq=seq_pdo),
                ViralRecord("q4", seq=q4_aln),
            ],
            d_n3 / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d_n3 / "aln.fasta", raw_path=d_n3 / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep["passed"] is False and rep["lossless_ok"] is True, ("Novel3", tag, om, rep)

    # 4. Novel9_q4_42_330_phase1_out_of_frame (ungapped and 12-nt gapped)
    for tag, q4_raw, q4_aln, q4_s in (
        ("ungapped", seq_pdo, seq_pdo, 42),
        ("gapped", seq_pdo[:30] + seq_pdo[42:], seq_pdo[:30] + "-" * 12 + seq_pdo[42:], 30),
    ):
        d_n9 = tmp_path / f"novel9_{tag}"
        d_n9.mkdir()
        write_genbank(
            [
                ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 331, 1, {"gene": ["S"]})]),
                ViralRecord(
                    "q4",
                    seq=q4_raw,
                    features=[FeatureSpan("CDS", q4_s, len(q4_raw) - 30, 1, {"gene": ["CoreA"]}, phase=1)],
                ),
            ],
            d_n9 / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_pdo),
                ViralRecord("q1", seq=seq_pdo),
                ViralRecord("q2", seq=seq_pdo),
                ViralRecord("q4", seq=q4_aln),
            ],
            d_n9 / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d_n9 / "aln.fasta", raw_path=d_n9 / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep["passed"] is False and rep["lossless_ok"] is True, ("Novel9", tag, om, rep)

    # 5. Positive: valid 5'-partial phase=1 carrier (286 - 1 = 285 % 3 == 0, in-frame)
    d_pos_p = tmp_path / "pos_5p_partial"
    d_pos_p.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 331, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[44:],
                features=[
                    FeatureSpan("CDS", 0, 286, 1, {"gene": ["ORF_homolog"]}, is_partial_start=True, phase=1)
                ],
            ),
        ],
        d_pos_p / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq="-" * 44 + seq_pdo[44:]),
        ],
        d_pos_p / "aln.fasta",
    )
    rep_pos_p = validate_alignment(
        d_pos_p / "aln.fasta", raw_path=d_pos_p / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_pos_p["passed"] is True and rep_pos_p["overall_consistency_pct"] == 100.0, rep_pos_p


def test_t5_iter6k_synonym_ortholog_gene_names(tmp_path: Path) -> None:
    """
    Iter 6k (Reviewer 1 Finding 1 — synonym gene names in carrier scans):
      - I9_syn, I10_refwin_ORF_homolog, I12b_syn, and I12c_syn (q4 annotated as 'ORF_homolog'
        instead of 'CoreA') must all fail across nucleotide/primary/auto.
      - Positive: valid 3-nt codon insertion in q4 ('ORF_homolog') still passes at 100.0%.
    """
    seq_pdo = _make_iter6k_pdo_seq()

    # 1. I9_syn
    d_i9s = tmp_path / "i9_syn"
    d_i9s.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:102] + seq_pdo[103:150] + seq_pdo[152:],
                features=[FeatureSpan("CDS", 30, 327, 1, {"gene": ["ORF_homolog"]})],
            ),
        ],
        d_i9s / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:102] + "-" + seq_pdo[103:150] + "--" + seq_pdo[152:]),
        ],
        d_i9s / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_i9s / "aln.fasta", raw_path=d_i9s / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("I9_syn", om, rep)

    # 2. I10_refwin_ORF_homolog
    d_i10s = tmp_path / "i10_syn"
    d_i10s.mkdir()
    seq_45 = seq_pdo[:45] + "GCTGCC" + seq_pdo[45:]
    q4_i10 = seq_45[:111] + "G" + seq_45[111:159] + "CC" + seq_45[159:]
    pad_45 = seq_45[:111] + "-" + seq_45[111:159] + "--" + seq_45[159:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_45, features=[FeatureSpan("CDS", 30, 336, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_45,
                features=[
                    FeatureSpan("CDS", 30, 336, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 325, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_45, features=[FeatureSpan("CDS", 37, 325, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_i10, features=[FeatureSpan("CDS", 30, 339, 1, {"gene": ["ORF_homolog"]})]),
        ],
        d_i10s / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=pad_45),
            ViralRecord("q1", seq=pad_45),
            ViralRecord("q2", seq=pad_45),
            ViralRecord("q4", seq=q4_i10),
        ],
        d_i10s / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_i10s / "aln.fasta", raw_path=d_i10s / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("I10_syn", om, rep)

    # 3. I12b_syn
    d_i12bs = tmp_path / "i12b_syn"
    d_i12bs.mkdir()
    q4_12b = seq_pdo[:39] + "G" + seq_pdo[39:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo + "TTTTTT", features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 331, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_12b, features=[FeatureSpan("CDS", 30, 331, 1, {"gene": ["ORF_homolog"]})]),
        ],
        d_i12bs / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:39] + "-" + seq_pdo[39:] + "TTTTTT"),
            ViralRecord("q1", seq=seq_pdo[:39] + "-" + seq_pdo[39:] + "------"),
            ViralRecord("q2", seq=seq_pdo[:39] + "-" + seq_pdo[39:] + "------"),
            ViralRecord("q4", seq=q4_12b + "------"),
        ],
        d_i12bs / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_i12bs / "aln.fasta", raw_path=d_i12bs / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("I12b_syn", om, rep)

    # 4. I12c_syn
    d_i12cs = tmp_path / "i12c_syn"
    d_i12cs.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 331, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:38] + seq_pdo[39:],
                features=[FeatureSpan("CDS", 30, 329, 1, {"gene": ["ORF_homolog"]})],
            ),
        ],
        d_i12cs / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:38] + "-" + seq_pdo[39:]),
        ],
        d_i12cs / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_i12cs / "aln.fasta", raw_path=d_i12cs / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("I12c_syn", om, rep)

    # 5. Positive: valid 3-nt outer-edge codon insertion in 'ORF_homolog' passes at 100.0%
    d_pos_syn = tmp_path / "pos_syn"
    d_pos_syn.mkdir()
    q4_3nt = seq_pdo[:39] + "GCT" + seq_pdo[39:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 325, 1, {"gene": ["S"]})]),
            ViralRecord("q4", seq=q4_3nt, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["ORF_homolog"]})]),
        ],
        d_pos_syn / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:39] + "---" + seq_pdo[39:]),
            ViralRecord("q1", seq=seq_pdo[:39] + "---" + seq_pdo[39:]),
            ViralRecord("q2", seq=seq_pdo[:39] + "---" + seq_pdo[39:]),
            ViralRecord("q4", seq=q4_3nt),
        ],
        d_pos_syn / "aln.fasta",
    )
    rep_pos_syn = validate_alignment(
        d_pos_syn / "aln.fasta", raw_path=d_pos_syn / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_pos_syn["passed"] is True and rep_pos_syn["overall_consistency_pct"] == 100.0, rep_pos_syn


def test_t5_iter6l_flank_trim_gaps_and_outer_edge_gap_frameshifts(tmp_path: Path) -> None:
    """
    Iter 6l (Defects A & B — r6k_2 Finding 1 & r6k_1 Finding 1):
      - Probe1, Probe1b, Probe8c (flanking 1-nt/2-nt deletions in prefix_cols/suffix_cols)
        and EdgeA (5'-deleted out-of-frame non-mod-3 CoreA/ORF_homolog 37..330 alongside
        ExtendsOutside S 37..340, is_partial_start=True and False) must fail across
        nucleotide/primary/auto with lossless_ok=True.
      - Positive control: valid 3-nt deletion straddling body_cols and suffix_cols (34..37)
        still passes at 100.0%.
    """
    seq_pdo = _make_iter6k_pdo_seq()
    seq_neg = reverse_complement(seq_pdo)

    # 1. Probe1 (+1, 1-nt del @ 36 + 2-nt del @ 319..321, S 37..319) under CoreA & ORF_homolog
    for gname in ("CoreA", "ORF_homolog"):
        d_p1 = tmp_path / f"probe1_{gname}"
        d_p1.mkdir()
        write_genbank(
            [
                ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
                ViralRecord(
                    "q4",
                    seq=seq_pdo[:36] + seq_pdo[37:319] + seq_pdo[321:],
                    features=[FeatureSpan("CDS", 30, 327, 1, {"gene": [gname]})],
                ),
            ],
            d_p1 / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_pdo),
                ViralRecord("q1", seq=seq_pdo),
                ViralRecord("q2", seq=seq_pdo),
                ViralRecord("q4", seq=seq_pdo[:36] + "-" + seq_pdo[37:319] + "--" + seq_pdo[321:]),
            ],
            d_p1 / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d_p1 / "aln.fasta", raw_path=d_p1 / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep["passed"] is False and rep["lossless_ok"] is True, ("Probe1", gname, om, rep)

    # 2. Probe1b (OppStrand S_neg 40..319 -1, 1-nt del @ 39 + 2-nt del @ 319..321)
    d_p1b = tmp_path / "probe1b"
    d_p1b.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 40, 319, -1, {"gene": ["S_neg"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:39] + seq_pdo[40:319] + seq_pdo[321:],
                features=[FeatureSpan("CDS", 30, 327, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d_p1b / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:39] + "-" + seq_pdo[40:319] + "--" + seq_pdo[321:]),
        ],
        d_p1b / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_p1b / "aln.fasta", raw_path=d_p1b / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Probe1b", om, rep)

    # 3. Probe8c (minus-strand Novel7 geometry, 1-nt del @ 36 + 2-nt del @ 319..321)
    d_p8c = tmp_path / "probe8c"
    d_p8c.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_neg, features=[FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]})]),
            ViralRecord(
                "q1",
                seq=seq_neg,
                features=[
                    FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]}),
                    FeatureSpan("CDS", 40, 319, -1, {"gene": ["Acc_neg"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_neg, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S_pos"]})]),
            ViralRecord(
                "q4",
                seq=seq_neg[:36] + seq_neg[37:319] + seq_neg[321:],
                features=[FeatureSpan("CDS", 30, 327, -1, {"gene": ["CoreA_neg"]})],
            ),
        ],
        d_p8c / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_neg),
            ViralRecord("q1", seq=seq_neg),
            ViralRecord("q2", seq=seq_neg),
            ViralRecord("q4", seq=seq_neg[:36] + "-" + seq_neg[37:319] + "--" + seq_neg[321:]),
        ],
        d_p8c / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_p8c / "aln.fasta", raw_path=d_p8c / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Probe8c", om, rep)

    # 4. EdgeA (5'-deleted out-of-frame non-mod-3 37..330 + ExtendsOutside S 37..340)
    for ps_flag in (True, False):
        for gname in ("CoreA", "ORF_homolog"):
            d_ea = tmp_path / f"edge_a_ps{ps_flag}_{gname}"
            d_ea.mkdir()
            write_genbank(
                [
                    ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                    ViralRecord(
                        "q1",
                        seq=seq_pdo,
                        features=[
                            FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                            FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                        ],
                    ),
                    ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 340, 1, {"gene": ["S"]})]),
                    ViralRecord(
                        "q4",
                        seq=seq_pdo[37:],
                        features=[FeatureSpan("CDS", 0, 293, 1, {"gene": [gname]}, is_partial_start=ps_flag)],
                    ),
                ],
                d_ea / "raw.gbk",
            )
            write_fasta(
                [
                    ViralRecord("ref", seq=seq_pdo),
                    ViralRecord("q1", seq=seq_pdo),
                    ViralRecord("q2", seq=seq_pdo),
                    ViralRecord("q4", seq="-" * 37 + seq_pdo[37:]),
                ],
                d_ea / "aln.fasta",
            )
            for om in ("nucleotide", "primary", "auto"):
                rep = validate_alignment(
                    d_ea / "aln.fasta", raw_path=d_ea / "raw.gbk", block_mode="union", overlap_mode=om
                )
                assert rep["passed"] is False and rep["lossless_ok"] is True, ("EdgeA", ps_flag, gname, om, rep)

    # 5. Positive control: valid 3-nt deletion straddling body_cols and suffix_cols (34..37)
    d_pos3 = tmp_path / "pos_3nt_straddle"
    d_pos3.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:34] + seq_pdo[37:],
                features=[FeatureSpan("CDS", 30, 327, 1, {"gene": ["CoreA"]})],
            ),
        ],
        d_pos3 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:34] + "---" + seq_pdo[37:]),
        ],
        d_pos3 / "aln.fasta",
    )
    rep_pos3 = validate_alignment(
        d_pos3 / "aln.fasta", raw_path=d_pos3 / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_pos3["passed"] is True and rep_pos3["overall_consistency_pct"] == 100.0, rep_pos3


def test_t5_iter6l_dual_feature_and_partial_synonym_carriers(tmp_path: Path) -> None:
    """
    Iter 6l (Defects C & D — r6k_2 Finding 2a & 2b):
      - Probe12: dual-feature carrier (CoreA 30..45 + frameshifted ORF_homolog 45..327,
        both partial, <5% CoreA fragment, and non-partial variants) must fail across all 3 modes.
      - Probe14: 5'- and 3'-partial synonym (<40..200> ORF_homolog with 1-nt del @ 40 + 2-nt
        del @ 150..152, 2-nt extra ins @ 150, or unflagged internal stops) must fail across all 3 modes.
      - Positive control: intact 3'-partial synonym + intact Acc passes at 100.0%.
    """
    seq_pdo = _make_iter6k_pdo_seq()

    # 1. Probe12 variants
    for tag, split_end, p_flags in (
        ("partial", 45, True),
        ("lt5pct", 40, True),
        ("nonpartial", 45, False),
    ):
        d_p12 = tmp_path / f"probe12_{tag}"
        d_p12.mkdir()
        write_genbank(
            [
                ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
                ViralRecord(
                    "q4",
                    seq=seq_pdo[:102] + seq_pdo[103:150] + seq_pdo[152:],
                    features=[
                        FeatureSpan("CDS", 30, split_end, 1, {"gene": ["CoreA"]}, is_partial_end=p_flags),
                        FeatureSpan(
                            "CDS",
                            split_end,
                            327,
                            1,
                            {"gene": ["ORF_homolog"]},
                            is_partial_start=p_flags,
                            phase=(3 - ((split_end - 30) % 3)) % 3,
                        ),
                    ],
                ),
            ],
            d_p12 / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_pdo),
                ViralRecord("q1", seq=seq_pdo),
                ViralRecord("q2", seq=seq_pdo),
                ViralRecord("q4", seq=seq_pdo[:102] + "-" + seq_pdo[103:150] + "--" + seq_pdo[152:]),
            ],
            d_p12 / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d_p12 / "aln.fasta", raw_path=d_p12 / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep["passed"] is False and rep["lossless_ok"] is True, ("Probe12", tag, om, rep)

    # 2. Probe14 (1+2 del), Probe14_ins (1-nt del @ 40 + 2-nt ins @ 150), Probe14_stop
    d_p14 = tmp_path / "probe14_del"
    d_p14.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:40] + seq_pdo[41:150] + seq_pdo[152:],
                features=[
                    FeatureSpan(
                        "CDS",
                        40,
                        197,
                        1,
                        {"gene": ["ORF_homolog"]},
                        is_partial_start=True,
                        is_partial_end=True,
                    )
                ],
            ),
        ],
        d_p14 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo[:40] + "-" + seq_pdo[41:150] + "--" + seq_pdo[152:]),
        ],
        d_p14 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_p14 / "aln.fasta", raw_path=d_p14 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Probe14", om, rep)

    d_p14i = tmp_path / "probe14_ins"
    d_p14i.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo[:40] + seq_pdo[41:150] + "GG" + seq_pdo[150:],
                features=[
                    FeatureSpan(
                        "CDS",
                        40,
                        201,
                        1,
                        {"gene": ["ORF_homolog"]},
                        is_partial_start=True,
                        is_partial_end=True,
                    )
                ],
            ),
        ],
        d_p14i / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo[:150] + "--" + seq_pdo[150:]),
            ViralRecord("q1", seq=seq_pdo[:150] + "--" + seq_pdo[150:]),
            ViralRecord("q2", seq=seq_pdo[:150] + "--" + seq_pdo[150:]),
            ViralRecord("q4", seq=seq_pdo[:40] + "-" + seq_pdo[41:150] + "GG" + seq_pdo[150:]),
        ],
        d_p14i / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_p14i / "aln.fasta", raw_path=d_p14i / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Probe14_ins", om, rep)

    d_p14s = tmp_path / "probe14_stop"
    d_p14s.mkdir()
    q4_stop_raw = seq_pdo[:40] + seq_pdo[41:101] + "TAA" + seq_pdo[104:]
    assert "*" in translate_dna(q4_stop_raw[40:199], allow_partial=False)
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=q4_stop_raw,
                features=[
                    FeatureSpan(
                        "CDS",
                        40,
                        199,
                        1,
                        {"gene": ["ORF_homolog"]},
                        is_partial_start=True,
                        is_partial_end=True,
                    )
                ],
            ),
        ],
        d_p14s / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=q4_stop_raw[:40] + "-" + q4_stop_raw[40:]),
        ],
        d_p14s / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_p14s / "aln.fasta", raw_path=d_p14s / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Probe14_stop", om, rep)

    # 3. Positive control: intact both-partial synonym (39..201, phase=0) passes at 100.0%
    d_p14_ok = tmp_path / "probe14_pos"
    d_p14_ok.mkdir()
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=seq_pdo,
                features=[
                    FeatureSpan(
                        "CDS",
                        39,
                        201,
                        1,
                        {"gene": ["ORF_homolog"]},
                        is_partial_start=True,
                        is_partial_end=True,
                    )
                ],
            ),
        ],
        d_p14_ok / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=seq_pdo),
        ],
        d_p14_ok / "aln.fasta",
    )
    rep_ok = validate_alignment(
        d_p14_ok / "aln.fasta", raw_path=d_p14_ok / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_ok["passed"] is True and rep_ok["overall_consistency_pct"] == 100.0, rep_ok


def test_t5_iter6l_minus_strand_5p_partial_cds_and_controls(tmp_path: Path) -> None:
    """
    Iter 6l (Defect E — r6k_1 Finding 2):
      - Valid minus-strand 5'-partial CDSs (30..327 phase=0, 30..316 phase=1, and
        30..317 phase=2, all is_partial_end=True, is_partial_start=False with genuine
        terminal stop) must pass at 100.0% across nucleotide/primary/auto.
      - Minus-strand 5'-partial negative controls (out-of-frame phase=0 at 317/316,
        1+2 indel frameshift, and genuine internal stop) must fail across all 3 modes.
    """
    seq_pdo = _make_iter6k_pdo_seq()
    seq_neg = reverse_complement(seq_pdo)

    # 1. Valid -1 5'-partial controls
    for tag, end_c, ph_val in (
        ("327_p0", 327, 0),
        ("316_p1", 316, 1),
        ("317_p2", 317, 2),
    ):
        d_ok = tmp_path / f"neg_5p_ok_{tag}"
        d_ok.mkdir()
        write_genbank(
            [
                ViralRecord("ref", seq=seq_neg, features=[FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_neg,
                    features=[
                        FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]}),
                        FeatureSpan("CDS", 40, 319, -1, {"gene": ["Acc_neg"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_neg, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S_pos"]})]),
                ViralRecord(
                    "q4",
                    seq=seq_neg[:end_c] + seq_neg[330:],
                    features=[
                        FeatureSpan(
                            "CDS",
                            30,
                            end_c,
                            -1,
                            {"gene": ["CoreA_neg"]},
                            is_partial_start=False,
                            is_partial_end=True,
                            phase=ph_val,
                        )
                    ],
                ),
            ],
            d_ok / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_neg),
                ViralRecord("q1", seq=seq_neg),
                ViralRecord("q2", seq=seq_neg),
                ViralRecord("q4", seq=seq_neg[:end_c] + "-" * (330 - end_c) + seq_neg[330:]),
            ],
            d_ok / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d_ok / "aln.fasta", raw_path=d_ok / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0, (tag, om, rep)

    # 2. Negative -1 5'-partial out-of-frame controls (317 phase=0, 316 phase=0)
    for end_bad in (317, 316):
        d_oof = tmp_path / f"neg_5p_oof_{end_bad}"
        d_oof.mkdir()
        write_genbank(
            [
                ViralRecord("ref", seq=seq_neg, features=[FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_neg,
                    features=[
                        FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]}),
                        FeatureSpan("CDS", 40, 319, -1, {"gene": ["Acc_neg"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_neg, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S_pos"]})]),
                ViralRecord(
                    "q4",
                    seq=seq_neg[:end_bad] + seq_neg[330:],
                    features=[
                        FeatureSpan(
                            "CDS",
                            30,
                            end_bad,
                            -1,
                            {"gene": ["CoreA_neg"]},
                            is_partial_start=False,
                            is_partial_end=True,
                            phase=0,
                        )
                    ],
                ),
            ],
            d_oof / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_neg),
                ViralRecord("q1", seq=seq_neg),
                ViralRecord("q2", seq=seq_neg),
                ViralRecord("q4", seq=seq_neg[:end_bad] + "-" * (330 - end_bad) + seq_neg[330:]),
            ],
            d_oof / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d_oof / "aln.fasta", raw_path=d_oof / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep["passed"] is False and rep["lossless_ok"] is True, ("oof", end_bad, om, rep)

    # 3. Negative -1 5'-partial 1+2 frameshift control
    d_fs = tmp_path / "neg_5p_fs"
    d_fs.mkdir()
    q4_fs_raw = seq_neg[:100] + seq_neg[101:150] + seq_neg[152:327] + seq_neg[330:]
    q4_fs_aln = seq_neg[:100] + "-" + seq_neg[101:150] + "--" + seq_neg[152:327] + "---" + seq_neg[330:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_neg, features=[FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]})]),
            ViralRecord(
                "q1",
                seq=seq_neg,
                features=[
                    FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]}),
                    FeatureSpan("CDS", 40, 319, -1, {"gene": ["Acc_neg"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_neg, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S_pos"]})]),
            ViralRecord(
                "q4",
                seq=q4_fs_raw,
                features=[
                    FeatureSpan(
                        "CDS",
                        30,
                        324,
                        -1,
                        {"gene": ["CoreA_neg"]},
                        is_partial_start=False,
                        is_partial_end=True,
                        phase=0,
                    )
                ],
            ),
        ],
        d_fs / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_neg),
            ViralRecord("q1", seq=seq_neg),
            ViralRecord("q2", seq=seq_neg),
            ViralRecord("q4", seq=q4_fs_aln),
        ],
        d_fs / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_fs / "aln.fasta", raw_path=d_fs / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("neg_5p_fs", om, rep)

    # 4. Negative -1 5'-partial with genuine internal stop (RC of TAA = TTA -> RC of TTA at [150..153] is TAA!)
    d_istop = tmp_path / "neg_5p_istop"
    d_istop.mkdir()
    q4_istop = seq_neg[:150] + "TTA" + seq_neg[153:327] + seq_neg[330:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_neg, features=[FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]})]),
            ViralRecord(
                "q1",
                seq=seq_neg,
                features=[
                    FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]}),
                    FeatureSpan("CDS", 40, 319, -1, {"gene": ["Acc_neg"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_neg, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S_pos"]})]),
            ViralRecord(
                "q4",
                seq=q4_istop,
                features=[
                    FeatureSpan(
                        "CDS",
                        30,
                        327,
                        -1,
                        {"gene": ["CoreA_neg"]},
                        is_partial_start=False,
                        is_partial_end=True,
                        phase=0,
                    )
                ],
            ),
        ],
        d_istop / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_neg),
            ViralRecord("q1", seq=seq_neg),
            ViralRecord("q2", seq=seq_neg),
            ViralRecord("q4", seq=q4_istop[:327] + "---" + q4_istop[327:]),
        ],
        d_istop / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_istop / "aln.fasta", raw_path=d_istop / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("neg_5p_istop", om, rep)


def test_t5_iter6m_flanking_non_mod3_insertions_and_boundary_audit(tmp_path: Path) -> None:
    """
    Iter 6m (Reviewer 1 Finding 1 — flanking non-mod-3 insertions & clipped-boundary audit):
      - opp_ins (CoreA & ORF_homolog, S_neg 38..320 -1, q4 1-nt ins @ 38 + 2-nt ins @ 320)
        and nov7_C (CoreA_neg -1, S_pos 38..320 +1, q4 1-nt ins @ 38 + 2-nt ins @ 320) must
        fail across nucleotide/primary/auto with lossless_ok=True.
      - Direct clipped-boundary insertion audit: a non-excluded record's 1-nt/2-nt gap at a
        clipped block boundary caused by another carrier's insertion (CDS_CoreA_30_39) must
        NOT be excused via is_interior_left/is_interior_right.
      - Positive controls: valid 3-nt flanking insertions (GCT @ 38 + GCC @ 320) pass at 100.0%.
    """
    seq_pdo = _make_iter6k_pdo_seq()
    seq_neg = reverse_complement(seq_pdo)

    # 1. opp_ins (CoreA & ORF_homolog)
    for gname in ("CoreA", "ORF_homolog"):
        d_oi = tmp_path / f"opp_ins_{gname}"
        d_oi.mkdir()
        q4_raw = seq_pdo[:38] + "G" + seq_pdo[38:320] + "CC" + seq_pdo[320:]
        assert "*" not in translate_dna(q4_raw[30:330], allow_partial=False)
        pad = seq_pdo[:38] + "-" + seq_pdo[38:320] + "--" + seq_pdo[320:]
        write_genbank(
            [
                ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 38, 320, -1, {"gene": ["S_neg"]})]),
                ViralRecord("q4", seq=q4_raw, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": [gname]})]),
            ],
            d_oi / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=pad),
                ViralRecord("q1", seq=pad),
                ViralRecord("q2", seq=pad),
                ViralRecord("q4", seq=q4_raw),
            ],
            d_oi / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d_oi / "aln.fasta", raw_path=d_oi / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep["passed"] is False and rep["lossless_ok"] is True, ("opp_ins", gname, om, rep)

    # 2. nov7_C (minus-strand CoreA_neg -1, S_pos 38..320 +1)
    d_n7c = tmp_path / "nov7_c"
    d_n7c.mkdir()
    q4_n7_raw = seq_neg[:38] + "C" + seq_neg[38:320] + "GG" + seq_neg[320:]
    pad_n7 = seq_neg[:38] + "-" + seq_neg[38:320] + "--" + seq_neg[320:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_neg, features=[FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]})]),
            ViralRecord(
                "q1",
                seq=seq_neg,
                features=[
                    FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]}),
                    FeatureSpan("CDS", 40, 319, -1, {"gene": ["Acc_neg"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_neg, features=[FeatureSpan("CDS", 38, 320, 1, {"gene": ["S_pos"]})]),
            ViralRecord("q4", seq=q4_n7_raw, features=[FeatureSpan("CDS", 30, 333, -1, {"gene": ["CoreA_neg"]})]),
        ],
        d_n7c / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=pad_n7),
            ViralRecord("q1", seq=pad_n7),
            ViralRecord("q2", seq=pad_n7),
            ViralRecord("q4", seq=q4_n7_raw),
        ],
        d_n7c / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_n7c / "aln.fasta", raw_path=d_n7c / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("nov7_C", om, rep)

    # 3. Direct clipped-boundary insertion audit via explicit blocks_tsv_path (pref=0, suff=0)
    d_clip = tmp_path / "clipped_ins_boundary"
    d_clip.mkdir()
    q4_clip_raw = seq_pdo[:38] + "G" + seq_pdo[38:320] + "CC" + seq_pdo[320:]
    pad_clip = seq_pdo[:38] + "-" + seq_pdo[38:320] + "--" + seq_pdo[320:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord("q4", seq=q4_clip_raw, features=[FeatureSpan("CDS", 30, 333, 1, {"gene": ["CoreA"]})]),
        ],
        d_clip / "raw.gbk",
    )
    write_fasta(
        [ViralRecord("ref", seq=pad_clip), ViralRecord("q4", seq=q4_clip_raw)],
        d_clip / "aln.fasta",
    )
    tsv_clip = d_clip / "blocks.tsv"
    tsv_clip.write_text(
        "block_name\tblock_type\tstrand\tref_start\tref_end\taln_start\taln_end\t"
        "prefix_cols\tsuffix_cols\tcase4_insertion_cols\tpriority_gene\tcodon_fallback\n"
        "CDS_CoreA_30_39\tCDS\t1\t30\t38\t30\t39\t0\t0\t\tCoreA\t\n"
        "NON_CODING_39_321\tNON_CODING\t1\t38\t320\t39\t321\t0\t0\t\t\t\n"
        "CDS_CoreA_321_333\tCDS\t1\t320\t330\t321\t333\t0\t0\t\tCoreA\t\n",
        encoding="utf-8",
    )
    rep_clip = validate_alignment(
        d_clip / "aln.fasta", raw_path=d_clip / "raw.gbk", blocks_tsv_path=tsv_clip
    )
    assert rep_clip["passed"] is False and rep_clip["lossless_ok"] is True, rep_clip

    # 4. Positive control: valid 3-nt flanking insertions (GCT @ 38 + GCC @ 320, S_neg 38..320 -1)
    d_pos3i = tmp_path / "pos_3nt_flank_ins"
    d_pos3i.mkdir()
    q4_3i_raw = seq_pdo[:38] + "GCT" + seq_pdo[38:320] + "GCC" + seq_pdo[320:]
    pad_3i = seq_pdo[:38] + "---" + seq_pdo[38:320] + "---" + seq_pdo[320:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 38, 320, -1, {"gene": ["S_neg"]})]),
            ViralRecord("q4", seq=q4_3i_raw, features=[FeatureSpan("CDS", 30, 336, 1, {"gene": ["CoreA"]})]),
        ],
        d_pos3i / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=pad_3i),
            ViralRecord("q1", seq=pad_3i),
            ViralRecord("q2", seq=pad_3i),
            ViralRecord("q4", seq=q4_3i_raw),
        ],
        d_pos3i / "aln.fasta",
    )
    rep_pos3i = validate_alignment(
        d_pos3i / "aln.fasta", raw_path=d_pos3i / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_pos3i["passed"] is True and rep_pos3i["overall_consistency_pct"] == 100.0, rep_pos3i


def test_t5_iter6m_split_gene_degraded_override_and_edge_gaps(tmp_path: Path) -> None:
    """
    Iter 6m (Reviewer 1 Finding 2 & Reviewer 2 Finding 1 — SPLIT_GENE_DEGRADED overrides):
      - split_edge_gap & split_edge_gap_at_boundary (non-partial CoreA + out-of-frame
        non-partial ORF_homolog bounded by 1-nt & 2-nt edge deletions) must fail across
        nucleotide/primary/auto with lossless_ok=True.
      - Stress2_3piece, Stress2b_2piece, Stress2_minus_2piece (<50% ORF_homolog piece with
        interior 1+2 non-mod-3 deletions) must fail across nucleotide/primary/auto.
      - Positive control: intact gap-free in-frame split gene (GP4 0..90 + GP5 90..180)
        remains excluded as SPLIT_GENE_DEGRADED at 100.0%.
    """
    seq_pdo = _make_iter6k_pdo_seq()
    seq_neg = reverse_complement(seq_pdo)

    # 1. split_edge_gap & split_edge_gap_at_boundary
    for tag, split_col in (("interior_60", 60), ("boundary_39", 39)):
        d_seg = tmp_path / f"split_edge_{tag}"
        d_seg.mkdir()
        q4_raw = seq_pdo[:split_col] + seq_pdo[split_col + 1 : 325] + seq_pdo[327:]
        q4_aln = seq_pdo[:split_col] + "-" + seq_pdo[split_col + 1 : 325] + "--" + seq_pdo[327:]
        write_genbank(
            [
                ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", 40, 325, 1, {"gene": ["Acc"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 40, 325, -1, {"gene": ["S_neg"]})]),
                ViralRecord(
                    "q4",
                    seq=q4_raw,
                    features=[
                        FeatureSpan("CDS", 30, split_col, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", split_col, 324, 1, {"gene": ["ORF_homolog"]}),
                    ],
                ),
            ],
            d_seg / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_pdo),
                ViralRecord("q1", seq=seq_pdo),
                ViralRecord("q2", seq=seq_pdo),
                ViralRecord("q4", seq=q4_aln),
            ],
            d_seg / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d_seg / "aln.fasta", raw_path=d_seg / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep["passed"] is False and rep["lossless_ok"] is True, ("split_edge_gap", tag, om, rep)

    # 2. Stress2_3piece
    d_s2 = tmp_path / "stress2_3piece"
    d_s2.mkdir()
    q4_s2_raw = seq_pdo[:100] + seq_pdo[101:130] + seq_pdo[132:]
    q4_s2_aln = seq_pdo[:100] + "-" + seq_pdo[101:130] + "--" + seq_pdo[132:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=q4_s2_raw,
                features=[
                    FeatureSpan("CDS", 30, 45, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 45, 159, 1, {"gene": ["ORF_homolog"]}),
                    FeatureSpan("CDS", 159, 327, 1, {"gene": ["CoreA_2"]}),
                ],
            ),
        ],
        d_s2 / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=q4_s2_aln),
        ],
        d_s2 / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_s2 / "aln.fasta", raw_path=d_s2 / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Stress2_3piece", om, rep)

    # 3. Stress2b_2piece
    d_s2b = tmp_path / "stress2b_2piece"
    d_s2b.mkdir()
    q4_s2b_raw = seq_pdo[:200] + seq_pdo[201:250] + seq_pdo[252:]
    q4_s2b_aln = seq_pdo[:200] + "-" + seq_pdo[201:250] + "--" + seq_pdo[252:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
            ViralRecord(
                "q1",
                seq=seq_pdo,
                features=[
                    FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
            ViralRecord(
                "q4",
                seq=q4_s2b_raw,
                features=[
                    FeatureSpan("CDS", 30, 180, 1, {"gene": ["CoreA"]}),
                    FeatureSpan("CDS", 180, 327, 1, {"gene": ["ORF_homolog"]}),
                ],
            ),
        ],
        d_s2b / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_pdo),
            ViralRecord("q1", seq=seq_pdo),
            ViralRecord("q2", seq=seq_pdo),
            ViralRecord("q4", seq=q4_s2b_aln),
        ],
        d_s2b / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_s2b / "aln.fasta", raw_path=d_s2b / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Stress2b_2piece", om, rep)

    # 4. Stress2_minus_2piece
    d_s2m = tmp_path / "stress2_minus_2piece"
    d_s2m.mkdir()
    q4_s2m_raw = seq_neg[:80] + seq_neg[81:120] + seq_neg[122:]
    q4_s2m_aln = seq_neg[:80] + "-" + seq_neg[81:120] + "--" + seq_neg[122:]
    write_genbank(
        [
            ViralRecord("ref", seq=seq_neg, features=[FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]})]),
            ViralRecord(
                "q1",
                seq=seq_neg,
                features=[
                    FeatureSpan("CDS", 30, 330, -1, {"gene": ["CoreA_neg"]}),
                    FeatureSpan("CDS", 40, 319, -1, {"gene": ["Acc_neg"]}),
                ],
            ),
            ViralRecord("q2", seq=seq_neg, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S_pos"]})]),
            ViralRecord(
                "q4",
                seq=q4_s2m_raw,
                features=[
                    FeatureSpan("CDS", 30, 174, -1, {"gene": ["ORF_homolog"]}),
                    FeatureSpan("CDS", 174, 327, -1, {"gene": ["CoreA_neg"]}),
                ],
            ),
        ],
        d_s2m / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_neg),
            ViralRecord("q1", seq=seq_neg),
            ViralRecord("q2", seq=seq_neg),
            ViralRecord("q4", seq=q4_s2m_aln),
        ],
        d_s2m / "aln.fasta",
    )
    for om in ("nucleotide", "primary", "auto"):
        rep = validate_alignment(
            d_s2m / "aln.fasta", raw_path=d_s2m / "raw.gbk", block_mode="union", overlap_mode=om
        )
        assert rep["passed"] is False and rep["lossless_ok"] is True, ("Stress2_minus_2piece", om, rep)

    # 5. Positive control: intact split gene (GP4 0..90 + GP5 90..180) stays SPLIT_GENE_DEGRADED
    d_sp_ok = tmp_path / "intact_split_ok"
    d_sp_ok.mkdir()
    seq_sp = "ATG" + ("GCC" * 58) + "TAA"
    write_genbank(
        [
            ViralRecord("ref", seq=seq_sp, features=[FeatureSpan("CDS", 0, 180, 1, {"gene": ["GP4"]})]),
            ViralRecord("q1", seq=seq_sp, features=[FeatureSpan("CDS", 0, 180, 1, {"gene": ["GP4"]})]),
            ViralRecord(
                "split",
                seq=seq_sp,
                features=[
                    FeatureSpan("CDS", 0, 90, 1, {"gene": ["GP4"]}),
                    FeatureSpan("CDS", 90, 180, 1, {"gene": ["GP5"]}),
                ],
            ),
        ],
        d_sp_ok / "raw.gbk",
    )
    write_fasta(
        [
            ViralRecord("ref", seq=seq_sp),
            ViralRecord("q1", seq=seq_sp),
            ViralRecord("split", seq=seq_sp),
        ],
        d_sp_ok / "aln.fasta",
    )
    rep_sp_ok = validate_alignment(
        d_sp_ok / "aln.fasta", raw_path=d_sp_ok / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
    )
    assert rep_sp_ok["passed"] is True and rep_sp_ok["overall_consistency_pct"] == 100.0, rep_sp_ok
    assert rep_sp_ok["per_block"][0]["excluded_records"].get("split") == "SPLIT_GENE_DEGRADED", rep_sp_ok["per_block"]


def test_t5_iter6m_name_match_overlap_defective_orf_homolog_and_stress3_control(
    tmp_path: Path,
) -> None:
    """
    Iter 6m (Reviewer 2 Finding 2 — positional name_match_cols overlap suppressing defective ORF_homolog):
      - Stress3b (CoreA 30..201 is_partial_end=True + defective non-mod-3 ORF_homolog 40..318)
        and Stress3b_91pct (CoreA 30..305 + defective ORF_homolog 40..323) must fail across
        nucleotide/primary/auto with lossless_ok=True.
      - Positive control Stress3 (intact CoreA 30..201 is_partial_end=True + intact alt-frame
        ORF_homolog 40..319 phase=0 and 40..320 phase=1) passes at 100.0% in nucleotide mode.
    """
    seq_pdo = _make_iter6k_pdo_seq()

    # 1. Stress3b (57% CoreA + defective ORF_homolog 40..318) & Stress3b_91pct
    for tag, core_end, hom_end in (("57pct", 201, 318), ("91pct", 305, 323)):
        d_s3b = tmp_path / f"stress3b_{tag}"
        d_s3b.mkdir()
        write_genbank(
            [
                ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
                ViralRecord(
                    "q4",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, core_end, 1, {"gene": ["CoreA"]}, is_partial_end=True),
                        FeatureSpan("CDS", 40, hom_end, 1, {"gene": ["ORF_homolog"]}),
                    ],
                ),
            ],
            d_s3b / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_pdo),
                ViralRecord("q1", seq=seq_pdo),
                ViralRecord("q2", seq=seq_pdo),
                ViralRecord("q4", seq=seq_pdo),
            ],
            d_s3b / "aln.fasta",
        )
        for om in ("nucleotide", "primary", "auto"):
            rep = validate_alignment(
                d_s3b / "aln.fasta", raw_path=d_s3b / "raw.gbk", block_mode="union", overlap_mode=om
            )
            assert rep["passed"] is False and rep["lossless_ok"] is True, ("Stress3b", tag, om, rep)

    # 2. Positive control Stress3 (intact CoreA 30..201 + intact alt-frame ORF_homolog)
    for tag, hom_start, hom_end, hom_phase in (
        ("40_319_p0", 40, 319, 0),
        ("39_319_p1", 39, 319, 1),
    ):
        d_s3 = tmp_path / f"stress3_pos_{tag}"
        d_s3.mkdir()
        write_genbank(
            [
                ViralRecord("ref", seq=seq_pdo, features=[FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]})]),
                ViralRecord(
                    "q1",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 330, 1, {"gene": ["CoreA"]}),
                        FeatureSpan("CDS", 40, 319, 1, {"gene": ["Acc"]}),
                    ],
                ),
                ViralRecord("q2", seq=seq_pdo, features=[FeatureSpan("CDS", 37, 319, 1, {"gene": ["S"]})]),
                ViralRecord(
                    "q4",
                    seq=seq_pdo,
                    features=[
                        FeatureSpan("CDS", 30, 201, 1, {"gene": ["CoreA"]}, is_partial_end=True),
                        FeatureSpan("CDS", hom_start, hom_end, 1, {"gene": ["ORF_homolog"]}, phase=hom_phase),
                    ],
                ),
            ],
            d_s3 / "raw.gbk",
        )
        write_fasta(
            [
                ViralRecord("ref", seq=seq_pdo),
                ViralRecord("q1", seq=seq_pdo),
                ViralRecord("q2", seq=seq_pdo),
                ViralRecord("q4", seq=seq_pdo),
            ],
            d_s3 / "aln.fasta",
        )
        rep_s3 = validate_alignment(
            d_s3 / "aln.fasta", raw_path=d_s3 / "raw.gbk", block_mode="union", overlap_mode="nucleotide"
        )
        assert rep_s3["passed"] is True and rep_s3["overall_consistency_pct"] == 100.0, (tag, rep_s3)






