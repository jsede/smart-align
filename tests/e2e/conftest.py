"""Shared fixtures, CLI runner, PATH binary spies/stubs, and marker registration for E2E tests."""
from __future__ import annotations

import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
VENV_SMART_ALIGN = REPO_ROOT / ".venv" / "bin" / "smart-align"
VENV_PYTHON = REPO_ROOT / ".venv" / "bin" / "python"
PYTHON_BIN = str(VENV_PYTHON if VENV_PYTHON.exists() else Path(sys.executable))
REAL_MAFFT = shutil.which("mafft") or (
    "/opt/homebrew/bin/mafft" if Path("/opt/homebrew/bin/mafft").exists() else None
)


def pytest_configure(config: pytest.Config) -> None:
    """Register milestone and slow markers without altering pyproject.toml."""
    for spec in (
        "m1: Milestone 1 E2E tests (CLI, parsers, overlaps, liftover/report/scheduling)",
        "m2: Milestone 2 E2E tests (boundary anchoring, terminal stops, 4-case frameshift & QC)",
        "m3: Milestone 3 E2E tests (minus strand, auto-orient, circular, segmented)",
        "m4: Milestone 4 E2E tests (per-gene, NEXUS partitions, BED/TSV, scale/accuracy, validate, manifest)",
        "m5: Milestone 5 E2E tests (union block architecture)",
        "slow: Long-running benchmark or large-panel E2E tests",
    ):
        config.addinivalue_line("markers", spec)


def tool_available(name: str) -> bool:
    """Return True if an external binary is discoverable on the current PATH."""
    return shutil.which(name) is not None


def build_path_without(
    excluded_tools: Sequence[str],
    work_dir: Path,
    include_real_mafft: bool = True,
) -> Path:
    """Build a directory containing symlinks to safe essential binaries excluding `excluded_tools`."""
    isolated_bin = work_dir / "isolated_bin"
    isolated_bin.mkdir(parents=True, exist_ok=True)
    excluded_set = set(excluded_tools)

    if include_real_mafft and "mafft" not in excluded_set and REAL_MAFFT:
        dst = isolated_bin / "mafft"
        if not dst.exists():
            dst.symlink_to(REAL_MAFFT)

    for basic_tool in ("sh", "bash", "env", "python3", "uname", "sed", "awk", "tr", "cat", "rm", "mktemp"):
        if basic_tool in excluded_set:
            continue
        found = shutil.which(basic_tool)
        if found:
            dst = isolated_bin / basic_tool
            if not dst.exists():
                dst.symlink_to(found)
    return isolated_bin


def _write_executable(path: Path, body: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")
    mode = path.stat().st_mode
    path.chmod(mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


_MAFFT_SPY_SCRIPT = f"""#!{PYTHON_BIN}
import json
import os
import sys
from pathlib import Path

log_path = os.environ.get("SMART_ALIGN_MAFFT_SPY_LOG")
argv = sys.argv[1:]
fasta_path = None
for arg in reversed(argv):
    if not arg.startswith("-") and Path(arg).is_file():
        fasta_path = Path(arg)
        break

seq_ids = []
fasta_text = ""
if fasta_path is not None:
    try:
        fasta_text = fasta_path.read_text(encoding="utf-8", errors="replace")
        for line in fasta_text.splitlines():
            if line.startswith(">"):
                seq_ids.append(line[1:].strip().split()[0])
    except Exception:
        pass

if log_path:
    entry = {{"tool": "mafft", "argv": argv, "seq_ids": seq_ids}}
    with open(log_path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry) + "\\n")

fail_pattern = os.environ.get("SMART_ALIGN_MAFFT_FAIL_PATTERN")
if fail_pattern and fail_pattern in fasta_text:
    sys.stderr.write(f"MAFFT_SIMULATED_LIFTOVER_FAIL: matched pattern {{fail_pattern}}\\n")
    sys.exit(1)

real_mafft = os.environ.get("SMART_ALIGN_REAL_MAFFT", {REAL_MAFFT!r})
if not real_mafft or not Path(real_mafft).exists():
    sys.stderr.write("Real mafft binary not found\\n")
    sys.exit(127)

os.execv(real_mafft, [real_mafft] + argv)
"""


def _passthrough_spy_script(tool_name: str, real_bin: str) -> str:
    return f"""#!{PYTHON_BIN}
import json
import os
import sys

log_path = os.environ.get("SMART_ALIGN_TOOL_SPY_LOG")
if log_path:
    with open(log_path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps({{"tool": {tool_name!r}, "argv": sys.argv[1:]}}) + "\\n")
os.execv({real_bin!r}, [{real_bin!r}] + sys.argv[1:])
"""


def _miniprot_stub_script() -> str:
    return f"""#!{PYTHON_BIN}
import json
import os
import sys
from pathlib import Path

log_path = os.environ.get("SMART_ALIGN_TOOL_SPY_LOG")
argv = sys.argv[1:]
if log_path:
    with open(log_path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps({{"tool": "miniprot", "argv": argv}}) + "\\n")

emit_gff = "--gff" in argv or "--gtf" in argv
positionals = []
i = 0
value_flags = {{"-t", "-G", "-O", "-E", "-J", "-F", "-C", "-B", "-S", "-N", "-k", "-l", "-j", "-m", "-p", "-n"}}
while i < len(argv):
    a = argv[i]
    if a in value_flags and i + 1 < len(argv):
        i += 2
        continue
    if a.startswith("-"):
        i += 1
        continue
    positionals.append(a)
    i += 1

if len(positionals) < 2:
    sys.stderr.write("miniprot stub: expected <target.fa> <query.faa>\\n")
    sys.exit(2)

target_fa = Path(positionals[-2])
query_faa = Path(positionals[-1])

def read_fa(path):
    recs = []
    curr_id = None
    buf = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if curr_id is not None:
                recs.append((curr_id, "".join(buf).upper()))
            curr_id = line[1:].split()[0]
            buf = []
        else:
            buf.append(line)
    if curr_id is not None:
        recs.append((curr_id, "".join(buf).upper()))
    return recs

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
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

def rc(s):
    return s.translate(COMP)[::-1]

def translate(dna):
    return "".join(CODON_TABLE.get(dna[j:j+3], "X") for j in range(0, len(dna) - 2, 3))

targets = read_fa(target_fa)
queries = read_fa(query_faa)

out_lines = []
if emit_gff:
    out_lines.append("##gff-version 3")

hit_idx = 0
for qid, qprot in queries:
    qprot_clean = qprot.rstrip("*")
    qlen = len(qprot_clean)
    if qlen < 5:
        continue
    k = 4
    q_kmers = {{qprot_clean[j:j+k]: j for j in range(0, qlen - k + 1)}}
    for tid, tseq in targets:
        best = None
        for strand, seq in (("+", tseq), ("-", rc(tseq))):
            tlen = len(seq)
            for frame in (0, 1, 2):
                aa = translate(seq[frame:])
                offsets = {{}}
                for pos in range(0, len(aa) - k + 1):
                    km = aa[pos:pos+k]
                    if km in q_kmers:
                        off = pos - q_kmers[km]
                        offsets[off] = offsets.get(off, 0) + 1
                if not offsets:
                    continue
                best_off = max(offsets, key=offsets.get)
                if best_off < 0 or best_off + qlen > len(aa):
                    aa_start = max(0, best_off)
                    aa_end = min(len(aa), best_off + qlen)
                else:
                    aa_start = best_off
                    aa_end = best_off + qlen
                # Check if next codon in target is a stop codon and include it in GFF/PAF span
                has_stop = aa_end < len(aa) and aa[aa_end] == "*"
                matches = sum(
                    1 for a, b in zip(aa[aa_start:aa_start + qlen], qprot_clean) if a == b
                )
                score = matches
                nt_s = frame + aa_start * 3
                nt_e = frame + (aa_end + (1 if has_stop else 0)) * 3
                if strand == "-":
                    g_s = tlen - nt_e
                    g_e = tlen - nt_s
                else:
                    g_s = nt_s
                    g_e = nt_e
                if best is None or score > best[0]:
                    best = (score, strand, g_s, g_e, matches, qlen)
        if best and best[0] >= max(5, int(0.3 * qlen)):
            hit_idx += 1
            score, strand, g_s, g_e, matches, plen = best
            ident = matches / max(1, plen)
            if emit_gff:
                mp_id = f"MP{{hit_idx:06d}}"
                out_lines.append(
                    f"{{tid}}\\tminiprot\\tmRNA\\t{{g_s + 1}}\\t{{g_e}}\\t{{score}}\\t{{strand}}\\t.\\t"
                    f"ID={{mp_id}};Rank=1;Identity={{ident:.4f}};Target={{qid}} 1 {{plen}}"
                )
                out_lines.append(
                    f"{{tid}}\\tminiprot\\tCDS\\t{{g_s + 1}}\\t{{g_e}}\\t{{score}}\\t{{strand}}\\t0\\t"
                    f"Parent={{mp_id}};Rank=1;Identity={{ident:.4f}};Target={{qid}} 1 {{plen}}"
                )
            else:
                out_lines.append(
                    f"{{qid}}\\t{{plen}}\\t0\\t{{plen}}\\t{{strand}}\\t{{tid}}\\t{{len(tseq)}}\\t"
                    f"{{g_s}}\\t{{g_e}}\\t{{matches * 3}}\\t{{plen * 3}}\\t60\\tAS:i:{{score * 5}}\\tcg:Z:{{plen}}M"
                )

sys.stdout.write("\\n".join(out_lines) + ("\\n" if out_lines else ""))
"""


def _macse_stub_script() -> str:
    return f"""#!{PYTHON_BIN}
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

log_path = os.environ.get("SMART_ALIGN_TOOL_SPY_LOG")
argv = sys.argv[1:]
if log_path:
    with open(log_path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps({{"tool": "macse", "argv": argv}}) + "\\n")

opts = {{}}
i = 0
while i < len(argv):
    if argv[i].startswith("-") and i + 1 < len(argv) and not argv[i + 1].startswith("-"):
        opts[argv[i]] = argv[i + 1]
        i += 2
    else:
        i += 1

seq_path = Path(opts.get("-seq") or opts.get("-align") or "")
if not seq_path.is_file():
    sys.stderr.write("macse stub: -seq input file not found\\n")
    sys.exit(2)

out_nt = Path(opts.get("-out_NT") or str(seq_path.with_name(seq_path.stem + "_NT.fasta")))
out_aa = Path(opts.get("-out_AA") or str(seq_path.with_name(seq_path.stem + "_AA.fasta")))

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

def read_fa(path):
    recs = []
    curr_id = None
    buf = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if curr_id is not None:
                recs.append((curr_id, "".join(buf).upper()))
            curr_id = line[1:].split()[0]
            buf = []
        else:
            buf.append(line)
    if curr_id is not None:
        recs.append((curr_id, "".join(buf).upper()))
    return recs

def trans(dna):
    return "".join(CODON_TABLE.get(dna[j:j+3], "X") for j in range(0, len(dna) - 2, 3))

recs = read_fa(seq_path)
intact = [(rid, s) for rid, s in recs if len(s) % 3 == 0 and "*" not in trans(s)[:-1]]
frameshifted = [(rid, s) for rid, s in recs if (rid, s) not in intact]
ref_id, ref_dna = intact[0] if intact else recs[0]
ref_len = len(ref_dna)

def repair_to_ref_len(dna, target_dna):
    # Align DNA against reference at nucleotide level via real mafft to find exact indel position(s),
    # then pad non-triplet gaps with '!' (MACSE frameshift marker) while keeping every base intact.
    real_mafft = os.environ.get("SMART_ALIGN_REAL_MAFFT", {REAL_MAFFT!r})
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".fa") as tf:
        tf.write(f">ref\\n{{target_dna}}\\n>qry\\n{{dna}}\\n")
        tpath = tf.name
    try:
        proc = subprocess.run([real_mafft, "--auto", "--quiet", tpath], capture_output=True, text=True, check=True)
    finally:
        Path(tpath).unlink(missing_ok=True)
    aln = {{}}
    cur = None
    for ln in proc.stdout.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            aln[cur] = []
        elif cur:
            aln[cur].append(ln.strip().upper())
    r_a = "".join(aln["ref"])
    q_a = "".join(aln["qry"])
    # Map columns where ref has bases into codon-aligned qry using '!' for frameshift gap inside a codon,
    # and preserve inserted query bases where rc == '-' so no bases are dropped.
    out_chars = []
    for rc, qc in zip(r_a, q_a):
        if rc != "-":
            out_chars.append(qc if qc != "-" else "!")
        elif qc != "-":
            out_chars.append(qc)
    nt_str = "".join(out_chars)
    # Pad to multiple of 3 if needed
    while len(nt_str) % 3 != 0:
        nt_str += "!"
    return nt_str

nt_out = {{}}
aa_out = {{}}
if intact and len(intact) >= 2:
    # Align intact proteins via mafft and back-translate
    real_mafft = os.environ.get("SMART_ALIGN_REAL_MAFFT", {REAL_MAFFT!r})
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".faa") as tf:
        for rid, s in intact:
            tf.write(f">{{rid}}\\n{{trans(s).rstrip('*')}}\\n")
        tpath = tf.name
    try:
        proc = subprocess.run([real_mafft, "--amino", "--auto", "--quiet", tpath], capture_output=True, text=True, check=True)
    finally:
        Path(tpath).unlink(missing_ok=True)
    prot_aln = {{}}
    cur = None
    for ln in proc.stdout.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            prot_aln[cur] = []
        elif cur:
            prot_aln[cur].append(ln.strip())
    prot_aln = {{k: "".join(v) for k, v in prot_aln.items()}}
    any_stop = any(trans(ss).endswith("*") for _, ss in intact)
    for rid, s in intact:
        pa = prot_aln[rid]
        has_stop = trans(s).endswith("*")
        nt_parts = []
        ci = 0
        for ch in pa:
            if ch == "-":
                nt_parts.append("---")
            else:
                nt_parts.append(s[ci*3:(ci+1)*3])
                ci += 1
        aa_suffix = ""
        if any_stop:
            if has_stop and (ci + 1) * 3 <= len(s):
                nt_parts.append(s[ci*3:(ci+1)*3])
                aa_suffix = "*"
            else:
                nt_parts.append("---")
                aa_suffix = "-"
        nt_out[rid] = "".join(nt_parts)
        aa_out[rid] = pa + aa_suffix
else:
    for rid, s in intact:
        nt_out[rid] = s
        aa_out[rid] = trans(s)

target_nt_len = len(next(iter(nt_out.values()))) if nt_out else len(ref_dna)
ref_aligned_nt = next(iter(nt_out.values())) if nt_out else ref_dna
ref_ungapped = ref_aligned_nt.replace("-", "")
for rid, s in frameshifted:
    repaired = repair_to_ref_len(s, ref_ungapped)
    # Project repaired onto ref_aligned_nt gaps
    res = []
    ri = 0
    for c_i in range(0, len(ref_aligned_nt), 3):
        ref_cod = ref_aligned_nt[c_i:c_i+3]
        if ref_cod == "---":
            res.append("---")
        else:
            res.append(repaired[ri:ri+3] if ri + 3 <= len(repaired) else "---")
            ri += 3
    if ri < len(repaired):
        res.append(repaired[ri:])
    nt_s = "".join(res)
    nt_out[rid] = nt_s
    aa_s = []
    for c_i in range(0, len(nt_s), 3):
        cod = nt_s[c_i:c_i+3]
        if cod == "---":
            aa_s.append("-")
        elif "!" in cod:
            aa_s.append("!")
        else:
            aa_s.append(CODON_TABLE.get(cod, "X"))
    aa_out[rid] = "".join(aa_s)

max_nt_len = max((len(v) for v in nt_out.values()), default=0)
for rid in list(nt_out):
    if len(nt_out[rid]) < max_nt_len:
        pad_codons = (max_nt_len - len(nt_out[rid])) // 3
        nt_out[rid] += "---" * pad_codons
        aa_out[rid] += "-" * pad_codons

with open(out_nt, "w", encoding="utf-8") as fh:
    for rid, _ in recs:
        fh.write(f">{{rid}}\\n{{nt_out[rid]}}\\n")
with open(out_aa, "w", encoding="utf-8") as fh:
    for rid, _ in recs:
        fh.write(f">{{rid}}\\n{{aa_out[rid]}}\\n")
"""


def _famsa_stub_script() -> str:
    return f"""#!{PYTHON_BIN}
import json
import os
import subprocess
import sys
from pathlib import Path

log_path = os.environ.get("SMART_ALIGN_TOOL_SPY_LOG")
argv = sys.argv[1:]
if log_path:
    with open(log_path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps({{"tool": "famsa", "argv": argv}}) + "\\n")

positionals = []
i = 0
value_flags = {{"-t", "-gt", "-dist_export", "-r", "-gd"}}
while i < len(argv):
    a = argv[i]
    if a in value_flags and i + 1 < len(argv):
        i += 2
        continue
    if a.startswith("-") and a != "-":
        i += 1
        continue
    positionals.append(a)
    i += 1

if len(positionals) < 2:
    sys.stderr.write("famsa stub: expected <input_file> <output_file>\\n")
    sys.exit(2)

in_path, out_path = positionals[0], positionals[1]
real_mafft = os.environ.get("SMART_ALIGN_REAL_MAFFT", {REAL_MAFFT!r})
proc = subprocess.run([real_mafft, "--amino", "--auto", "--quiet", in_path], capture_output=True, text=True, check=True)
if out_path == "-" or out_path == "STDOUT":
    sys.stdout.write(proc.stdout)
else:
    Path(out_path).write_text(proc.stdout, encoding="utf-8")
"""


def _mash_stub_script() -> str:
    return f"""#!{PYTHON_BIN}
import json
import math
import os
import sys
from pathlib import Path

log_path = os.environ.get("SMART_ALIGN_TOOL_SPY_LOG")
argv = sys.argv[1:]
if log_path:
    with open(log_path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps({{"tool": "mash", "argv": argv}}) + "\\n")

if not argv:
    sys.exit(2)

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

def read_fa(path):
    recs = []
    cur = None
    buf = []
    for ln in Path(path).read_text(encoding="utf-8").splitlines():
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

def kmers(seq, klen):
    if len(seq) < klen:
        return {{seq}}
    return {{seq[j:j+klen] for j in range(len(seq) - klen + 1)}}

def mash_dist(s1, s2, klen):
    k1, k2 = kmers(s1, klen), kmers(s2, klen)
    inter = len(k1 & k2)
    union = len(k1 | k2)
    if union == 0 or inter == 0:
        return 1.0, 0, union
    j = inter / union
    d = max(0.0, min(1.0, -math.log(2.0 * j / (1.0 + j)) / max(1, klen)))
    return d, inter, union

if subcmd == "sketch":
    recs = []
    for inp in inputs:
        fa_recs = read_fa(inp)
        if individual:
            recs.extend(fa_recs)
        else:
            recs.append((str(inp), "".join(seq for _rid, seq in fa_recs)))
    msh_path = Path((out_prefix or Path(inputs[0]).stem) + ".msh")
    msh_path.write_text(json.dumps({{"k": k, "records": recs}}), encoding="utf-8")
elif subcmd == "dist":
    def load_any(p):
        txt = Path(p).read_text(encoding="utf-8")
        if txt.lstrip().startswith("{{"):
            data = json.loads(txt)
            return data["records"]
        return read_fa(p)
    refs = load_any(inputs[0])
    qrys = load_any(inputs[1] if len(inputs) > 1 else inputs[0])
    for rid, rseq in refs:
        for qid, qseq in qrys:
            d, shared, tot = mash_dist(rseq, qseq, k)
            sys.stdout.write(f"{{rid}}\\t{{qid}}\\t{{d:.6f}}\\t0\\t{{shared}}/{{tot}}\\n")
elif subcmd == "triangle":
    recs = []
    for inp in inputs:
        txt = Path(inp).read_text(encoding="utf-8")
        if txt.lstrip().startswith("{{"):
            recs.extend(json.loads(txt)["records"])
        else:
            recs.extend(read_fa(inp))
    sys.stdout.write(f"\\t{{len(recs)}}\\n")
    for idx, (rid, rseq) in enumerate(recs):
        dists = [f"{{mash_dist(rseq, recs[j][1], k)[0]:.6f}}" for j in range(idx)]
        sys.stdout.write("\\t".join([rid] + dists) + "\\n")
else:
    sys.stderr.write(f"mash stub: unsupported subcommand {{subcmd}}\\n")
    sys.exit(2)
"""


@pytest.fixture(scope="session")
def smart_align_cmd() -> List[str]:
    """Resolve the Smart-Align CLI command cleanly with fallbacks."""
    if VENV_SMART_ALIGN.exists():
        return [str(VENV_SMART_ALIGN)]
    on_path = shutil.which("smart-align")
    if on_path:
        return [on_path]
    if VENV_PYTHON.exists():
        return [str(VENV_PYTHON), "-m", "smart_align.cli"]
    return [sys.executable, "-m", "smart_align.cli"]


@pytest.fixture
def run_smart_align(
    tmp_path: Path,
    smart_align_cmd: List[str],
) -> Callable[..., subprocess.CompletedProcess]:
    """Run smart-align CLI via subprocess inside an isolated working directory."""

    def _runner(
        args: Sequence[str],
        *,
        cwd: Optional[Path] = None,
        env_overrides: Optional[Dict[str, str]] = None,
        prepend_path: Optional[Path] = None,
        timeout: int = 120,
    ) -> subprocess.CompletedProcess:
        env = os.environ.copy()
        if prepend_path is not None:
            env["PATH"] = f"{prepend_path}{os.pathsep}{env.get('PATH', '')}"
        if env_overrides:
            env.update(env_overrides)
        return subprocess.run(
            list(smart_align_cmd) + list(args),
            cwd=str(cwd or tmp_path),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )

    return _runner


@pytest.fixture
def mafft_spy(tmp_path: Path) -> Dict[str, Path]:
    """Create a logging spy/fault-injector wrapper around real mafft."""
    spy_bin = tmp_path / "spy_bin"
    spy_bin.mkdir(parents=True, exist_ok=True)
    log_file = tmp_path / "mafft_calls.jsonl"
    _write_executable(spy_bin / "mafft", _MAFFT_SPY_SCRIPT)
    return {"bin_dir": spy_bin, "log_file": log_file}


@pytest.fixture
def ensure_tool(tmp_path: Path) -> Callable[[str], Dict[str, Path]]:
    """Return a factory wrapping real binaries if on PATH or creating authentic Python stubs."""
    stub_bin = tmp_path / "tool_bin"
    stub_bin.mkdir(parents=True, exist_ok=True)
    log_file = tmp_path / "tool_calls.jsonl"

    stub_generators = {
        "miniprot": _miniprot_stub_script,
        "macse": _macse_stub_script,
        "famsa": _famsa_stub_script,
        "mash": _mash_stub_script,
    }

    def _ensure(name: str) -> Dict[str, Path]:
        real_bin = shutil.which(name)
        if real_bin and str(stub_bin) not in real_bin:
            script = _passthrough_spy_script(name, real_bin)
        elif name in stub_generators:
            script = stub_generators[name]()
        else:
            raise ValueError(f"No stub generator registered for optional tool '{name}'")
        _write_executable(stub_bin / name, script)
        return {"bin_dir": stub_bin, "log_file": log_file}

    return _ensure


@pytest.fixture(scope="session")
def wpdv_gb_path() -> Path:
    path = REPO_ROOT / "examples" / "public" / "WPDV.gb"
    assert path.exists(), f"Missing public example dataset: {path}"
    return path


@pytest.fixture(scope="session")
def wpdv_fasta_path() -> Path:
    path = REPO_ROOT / "examples" / "public" / "WPDV.fasta"
    assert path.exists(), f"Missing public example dataset: {path}"
    return path


@pytest.fixture(scope="session")
def wpdv_gff_path() -> Path:
    path = REPO_ROOT / "examples" / "public" / "WPDV.gff"
    assert path.exists(), f"Missing public example dataset: {path}"
    return path


@pytest.fixture(scope="session")
def nobeco_gb_path() -> Path:
    path = REPO_ROOT / "examples" / "public" / "Nobeco.gb"
    assert path.exists(), f"Missing public example dataset: {path}"
    return path


@pytest.fixture(scope="session")
def nobeco_fasta_path() -> Path:
    path = REPO_ROOT / "examples" / "public" / "Nobeco.fasta"
    assert path.exists(), f"Missing public example dataset: {path}"
    return path


@pytest.fixture(scope="session")
def nobeco_gff_path() -> Path:
    path = REPO_ROOT / "examples" / "public" / "Nobeco.gff"
    assert path.exists(), f"Missing public example dataset: {path}"
    return path


@pytest.fixture(scope="session")
def aus_cov_fasta_path() -> Path:
    path = REPO_ROOT / "examples" / "private" / "AUS.CoV.Genomes.20261017.fasta"
    if not path.exists():
        pytest.skip(f"Private AUS.CoV dataset not present: {path}")
    return path


@pytest.fixture(scope="session")
def aus_cov_gff_path() -> Path:
    path = REPO_ROOT / "examples" / "private" / "AUS.CoV.Genomes.20261017.gff"
    if not path.exists():
        pytest.skip(f"Private AUS.CoV dataset not present: {path}")
    return path
