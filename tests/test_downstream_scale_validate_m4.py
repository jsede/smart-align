"""
Unit and regression tests for Milestone 4 (Features #14, #15, #16):
  - Feature #14: write_nexus_partitions, write_per_gene_msas, --strip-stops, segmented outputs
  - Feature #15: --accuracy presets, --protein-aligner famsa, select_core_record_ids, --scale-mode + --mapout
  - Feature #16: smart-align validate subcommand & --manifest provenance completeness
"""
from __future__ import annotations

import json
import os
import random
import shutil
import stat
import sys
from pathlib import Path
from typing import Dict, List, Set

import pytest

from smart_align import (
    AlignedBlock,
    ExternalToolError,
    FeatureSpan,
    ViralRecord,
    align_file,
    align_genomes,
    select_core_record_ids,
    validate_alignment,
    write_alignment_outputs,
    write_manifest_json,
    write_nexus_partitions,
    write_per_gene_msas,
)
from smart_align.aligner import _resolve_mafft_flags
from smart_align.cli import find_mafft
from smart_align.cli import main as cli_main
from smart_align.codon import reverse_complement, translate_dna
from smart_align.io import parse_fasta, write_fasta
from smart_align.liftover import PairwiseLiftover

_STOP_CODONS = {"TAA", "TAG", "TGA"}


def _make_orf(rng: random.Random, n_codons: int, include_stop: bool = True) -> str:
    sense = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if a + b + c not in _STOP_CODONS
    ]
    codons = ["ATG"] + [rng.choice(sense) for _ in range(max(0, n_codons - (2 if include_stop else 1)))]
    if include_stop:
        codons.append("TAA")
    return "".join(codons)


def _mutate_synonymous(rng: random.Random, dna: str, rate: float = 0.2) -> str:
    by_aa: Dict[str, List[str]] = {}
    for a in "ACGT":
        for b in "ACGT":
            for c in "ACGT":
                cod = a + b + c
                aa = translate_dna(cod)
                if aa != "*":
                    by_aa.setdefault(aa, []).append(cod)
    out: List[str] = []
    for i in range(0, len(dna) - (len(dna) % 3), 3):
        cod = dna[i:i + 3]
        if cod in _STOP_CODONS:
            out.append(cod)
            continue
        aa = translate_dna(cod)
        alts = by_aa.get(aa, [cod])
        if rng.random() < rate and len(alts) > 1:
            out.append(rng.choice([c for c in alts if c != cod]))
        else:
            out.append(cod)
    rem = len(dna) % 3
    if rem:
        out.append(dna[-rem:])
    return "".join(out)


def _dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def _mafft_available() -> bool:
    m = find_mafft()
    return bool(shutil.which(m) or Path(m).is_file())


# ---------------------------------------------------------------------------
# Feature #14: NEXUS partitions & per-gene MSAs
# ---------------------------------------------------------------------------


def test_write_nexus_partitions_disjoint_coverage_and_strands(tmp_path: Path) -> None:
    blocks = [
        AlignedBlock(
            name="5UTR",
            block_type="NON_CODING",
            aligned_seqs={"r1": "ATGC", "r2": "ATGC"},
            aligned_length=4,
            ref_start=0,
            ref_end=4,
            strand=1,
            reading_frame=0,
        ),
        AlignedBlock(
            name="CDS_pos1/gene",
            block_type="CDS",
            aligned_seqs={"r1": "A" + "ATGAAACCC" + "TT", "r2": "A" + "ATGAAACCC" + "TT"},
            aligned_length=12,
            ref_start=4,
            ref_end=16,
            strand=1,
            reading_frame=1,
            metrics={"prefix_cols": 1, "suffix_cols": 2, "stop_cols": []},
        ),
        AlignedBlock(
            name="EMPTY_IGR",
            block_type="NON_CODING",
            aligned_seqs={"r1": "", "r2": ""},
            aligned_length=0,
            ref_start=16,
            ref_end=16,
            strand=1,
            reading_frame=0,
        ),
        AlignedBlock(
            name="CDS_rev",
            block_type="CDS",
            aligned_seqs={"r1": "TTATTTCAT", "r2": "TTATTTCAT"},
            aligned_length=9,
            ref_start=16,
            ref_end=25,
            strand=-1,
            reading_frame=0,
            metrics={"prefix_cols": 0, "suffix_cols": 0, "stop_cols": [0, 1, 2]},
        ),
        AlignedBlock(
            name="CDS_case4",
            block_type="CDS",
            aligned_seqs={"r1": "AT-GAAACCC", "r2": "ATAGAAACCC"},
            aligned_length=10,
            ref_start=25,
            ref_end=34,
            strand=1,
            reading_frame=0,
            metrics={"prefix_cols": 0, "suffix_cols": 0, "case4_insertion_cols": [2]},
        ),
    ]
    nex_path = tmp_path / "parts" / "out.nex"
    write_nexus_partitions(blocks, nex_path)
    text = nex_path.read_text(encoding="utf-8")
    assert text.startswith("#NEXUS\nbegin sets;\n")
    assert text.rstrip().endswith("end;")

    covered: Set[int] = set()
    charsets: Dict[str, Set[int]] = {}
    for ln in text.splitlines():
        s = ln.strip()
        if not s.startswith("charset "):
            continue
        lhs, rhs = s[:-1].split("=", 1)
        cname = lhs.split()[1].strip()
        assert cname not in charsets
        cols: Set[int] = set()
        for tok in rhs.strip().split():
            if "-" in tok:
                if "\\" in tok:
                    rng_part, stride_s = tok.split("\\", 1)
                    a_s, b_s = rng_part.split("-", 1)
                    vals = list(range(int(a_s), int(b_s) + 1, int(stride_s)))
                else:
                    a_s, b_s = tok.split("-", 1)
                    assert int(a_s) <= int(b_s)
                    vals = list(range(int(a_s), int(b_s) + 1))
            else:
                vals = [int(tok)]
            for v in vals:
                assert v not in covered, f"Overlap at column {v}"
                covered.add(v)
                cols.add(v)
        charsets[cname] = cols

    # Total length = 4 + 12 + 0 + 9 + 10 = 35
    assert covered == set(range(1, 36))
    # Prefix (col 5) and suffix (cols 15-16) must not have pos1/pos2/pos3
    for cname, cols in charsets.items():
        if 5 in cols or 15 in cols or 16 in cols:
            assert "pos1" not in cname and "pos2" not in cname and "pos3" not in cname
    # Forward CDS coding span 6..14
    assert charsets["CDS_p1_gene_pos1"] == {6, 9, 12}
    assert charsets["CDS_p1_gene_pos2"] == {7, 10, 13}
    assert charsets["CDS_p1_gene_pos3"] == {8, 11, 14}
    # Minus-strand CDS coding span 17..25: col 17 is pos3, 18 is pos2, 19 is pos1
    assert charsets["CDS_rev_pos3"] == {17, 20, 23}
    assert charsets["CDS_rev_pos2"] == {18, 21, 24}
    assert charsets["CDS_rev_pos1"] == {19, 22, 25}
    # Case-4 insertion column (col 28) is isolated
    assert any(cols == {28} and "ins" in cname for cname, cols in charsets.items())


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_write_per_gene_msas_slippage_minus_and_strip_stops(tmp_path: Path) -> None:
    rng = random.Random(41401)
    u5 = _dna(rng, 20)
    igr = _dna(rng, 15)
    u3 = _dna(rng, 20)

    seg1_base = _make_orf(rng, 20, include_stop=False)[:-3] + "AAA"  # 60 nt
    seg2_base = _make_orf(rng, 20, include_stop=True)  # 60 nt
    rev_orf = _make_orf(rng, 18, include_stop=True)  # 54 nt

    recs: List[ViralRecord] = []
    for i in range(3):
        s1 = seg1_base if i == 0 else _mutate_synonymous(rng, seg1_base[:-3], 0.15) + "AAA"
        s2 = seg2_base if i == 0 else "ATG" + _mutate_synonymous(rng, seg2_base[3:], 0.15)
        if i == 2:
            s2 = s2[:12] + s2[15:]  # 3-nt deletion
        joined = s1 + s2[1:]  # 1-nt PRF overlap
        rv = rev_orf if i == 0 else _mutate_synonymous(rng, rev_orf, 0.15)
        rv_gen = reverse_complement(rv)
        p0 = len(u5)
        r0 = p0 + len(joined) + len(igr)
        seq = u5 + joined + igr + rv_gen + u3
        recs.append(
            ViralRecord(
                id=f"iso_{i+1}",
                seq=seq,
                features=[
                    FeatureSpan(
                        "CDS",
                        p0,
                        p0 + len(joined),
                        strand=1,
                        sub_locations=[(p0, p0 + len(s1)), (p0 + len(s1) - 1, p0 + len(joined))],
                        qualifiers={"gene": ["ORF1ab/pp"]},
                    ),
                    FeatureSpan(
                        "CDS",
                        r0,
                        r0 + len(rv_gen),
                        strand=-1,
                        qualifiers={"gene": ["RevGene"]},
                    ),
                ],
            )
        )

    res = align_genomes(recs, reference=recs[0], mafft_bin=find_mafft(), threads=2)
    pg_dir = tmp_path / "per_gene"
    written = write_per_gene_msas(
        res,
        pg_dir,
        strip_stops=True,
        mafft_bin=find_mafft(),
        threads=2,
    )
    assert "ORF1ab_pp.fasta" in written
    assert "ORF1ab_pp.aa.fasta" in written
    assert "RevGene.fasta" in written
    assert "RevGene.aa.fasta" in written

    orf_nt = {r.id: r.seq for r in parse_fasta(written["ORF1ab_pp.fasta"])}
    orf_aa = {r.id: r.seq for r in parse_fasta(written["ORF1ab_pp.aa.fasta"])}
    # 120 nt - 3 nt stop = 117 nt (39 AA) for iso_1 and iso_2; 114 nt for iso_3
    assert len(orf_nt["iso_1"].replace("-", "")) == 117
    assert len(orf_nt["iso_3"].replace("-", "")) == 114
    assert "*" not in orf_aa["iso_1"]
    assert len(orf_nt["iso_1"]) == 3 * len(orf_aa["iso_1"])

    rev_nt = {r.id: r.seq for r in parse_fasta(written["RevGene.fasta"])}
    rev_aa = {r.id: r.seq for r in parse_fasta(written["RevGene.aa.fasta"])}
    assert rev_nt["iso_1"].replace("-", "") == rev_orf[:-3]
    assert rev_aa["iso_1"].startswith("M")
    assert "*" not in rev_aa["iso_1"]


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_segmented_partitions_and_per_gene_manifest(tmp_path: Path) -> None:
    rng = random.Random(41402)
    s_orf = _make_orf(rng, 25)
    l_orf = _make_orf(rng, 30)
    pad_s = _dna(rng, 20)
    pad_l = _dna(rng, 20)

    recs = [
        ViralRecord("s1_S", seq=pad_s + s_orf + pad_s, features=[FeatureSpan("CDS", 20, 20 + len(s_orf), strand=1, qualifiers={"gene": ["GP"]})]),
        ViralRecord("s2_S", seq=pad_s + _mutate_synonymous(rng, s_orf, 0.2) + pad_s),
        ViralRecord("s1_L", seq=pad_l + l_orf + pad_l, features=[FeatureSpan("CDS", 20, 20 + len(l_orf), strand=1, qualifiers={"gene": ["L"]})]),
        ViralRecord("s2_L", seq=pad_l + _mutate_synonymous(rng, l_orf, 0.2) + pad_l),
    ]
    in_fa = tmp_path / "seg.fasta"
    write_fasta(recs, in_fa)
    # Use align_genomes + write_alignment_outputs directly
    res = align_genomes(recs, segmented=True, mafft_bin=find_mafft(), threads=2)
    out_p = tmp_path / "out_seg"
    nex_p = tmp_path / "parts.nex"
    pg_dir = tmp_path / "genes"
    man_p = tmp_path / "manifest.json"
    outputs = write_alignment_outputs(
        res,
        recs,
        out_p,
        partitions=nex_p,
        per_gene_dir=pg_dir,
        strip_stops=True,
        manifest=man_p,
        mafft_bin=find_mafft(),
        input_paths=[in_fa],
    )
    assert "s1_S:partitions" in outputs and outputs["s1_S:partitions"].is_file()
    assert "s1_L:partitions" in outputs and outputs["s1_L:partitions"].is_file()
    assert (pg_dir / "s1_S" / "GP.fasta").is_file()
    assert (pg_dir / "s1_L" / "L.fasta").is_file()
    man = json.loads(man_p.read_text(encoding="utf-8"))
    assert str(outputs["s1_S:partitions"]) in man["checksums"]["outputs"]
    assert str(pg_dir / "s1_S" / "GP.fasta") in man["checksums"]["outputs"]


# ---------------------------------------------------------------------------
# Feature #15: Accuracy presets, FAMSA, Core Selection & Scale Mode
# ---------------------------------------------------------------------------


def test_resolve_mafft_flags_presets_and_algorithm_override() -> None:
    assert _resolve_mafft_flags("auto", "fast") == ["--retree", "2"]
    assert _resolve_mafft_flags("auto", "default") == ["--auto"]
    assert _resolve_mafft_flags("auto", "high") == ["--localpair", "--maxiterate", "1000"]
    assert _resolve_mafft_flags("localpair", "fast") == ["--localpair", "--maxiterate", "1000"]
    assert _resolve_mafft_flags("genafpair", "default") == ["--genafpair", "--maxiterate", "1000"]


def test_pairwise_liftover_fast_accuracy_uses_retree2(tmp_path: Path) -> None:
    spy_log = tmp_path / "spy.txt"
    real_mafft = find_mafft()
    fake_mafft = tmp_path / "mafft"
    fake_mafft.write_text(
        f"#!{sys.executable}\n"
        "import os, subprocess, sys\n"
        f"open({str(spy_log)!r}, 'a').write(' '.join(sys.argv[1:]) + '\\n')\n"
        f"sys.exit(subprocess.run([{real_mafft!r}] + sys.argv[1:]).returncode)\n",
        encoding="utf-8",
    )
    fake_mafft.chmod(fake_mafft.stat().st_mode | stat.S_IEXEC)

    lo = PairwiseLiftover("ATGCGTACGT", "ATGCAAACGT", mafft_bin=str(fake_mafft), accuracy="fast")
    assert lo.map_ref_position(4) >= 0
    assert "--retree 2" in spy_log.read_text(encoding="utf-8")


def test_select_core_record_ids_validation_and_diversity() -> None:
    rng = random.Random(41501)
    base_a = _dna(rng, 300)
    base_b = _dna(rng, 300)
    recs = [
        ViralRecord("ref", seq=base_a),
        ViralRecord("a1", seq=base_a[:50] + "A" + base_a[51:]),
        ViralRecord("a2", seq=base_a[:80] + "C" + base_a[81:]),
        ViralRecord("b1", seq=base_b),
        ViralRecord("b2", seq=base_b[:40] + "G" + base_b[41:]),
    ]
    with pytest.raises(ValueError, match="core_size"):
        select_core_record_ids(recs, recs[0], core_size=0)

    assert select_core_record_ids(recs, recs[0], core_size=1) == {"ref"}
    assert select_core_record_ids(recs, recs[0], core_size=10) == {r.id for r in recs}

    core2 = select_core_record_ids(recs, recs[0], core_size=2)
    assert "ref" in core2
    assert len(core2) == 2
    assert core2 & {"b1", "b2"}, f"Expected divergent Clade B representative in {core2}"


def test_select_core_record_ids_mash_error_surfaces_stderr(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    bad_mash = tmp_path / "mash"
    bad_mash.write_text("#!/bin/sh\necho 'mash fatal failure' >&2\nexit 9\n", encoding="utf-8")
    bad_mash.chmod(bad_mash.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ.get('PATH', '')}")

    recs = [ViralRecord("r1", seq="ATGC" * 40), ViralRecord("r2", seq="CGTA" * 40), ViralRecord("r3", seq="TTTT" * 40)]
    with pytest.raises(ExternalToolError, match="mash fatal failure"):
        select_core_record_ids(recs, recs[0], core_size=2)


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_scale_mode_core_size_1_and_novel_insertion_lossless(tmp_path: Path) -> None:
    rng = random.Random(41502)
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    orf = _make_orf(rng, 35)
    recs: List[ViralRecord] = []
    for i in range(6):
        g = orf if i == 0 else _mutate_synonymous(rng, orf, 0.12)
        if i == 5:
            # Novel 6-nt in-frame codon insertion inside non-core record
            g = g[:30] + "GCTGGT" + g[30:]
        recs.append(
            ViralRecord(
                id=f"iso_{i+1}",
                seq=u5 + g + u3,
                features=[FeatureSpan("CDS", len(u5), len(u5) + len(g), strand=1, qualifiers={"gene": ["GeneA"]})],
            )
        )

    for csize in (1, 2):
        res = align_genomes(
            recs,
            reference=recs[0],
            mafft_bin=find_mafft(),
            scale_mode=True,
            core_size=csize,
            threads=2,
        )
        aln_map = {r.id: r.seq for r in res.records}
        for r in recs:
            assert aln_map[r.id].replace("-", "") == r.seq
        assert "GCTGGT" in aln_map["iso_6"].replace("-", "")
        fa_p = tmp_path / f"scale_{csize}.fasta"
        gb_p = tmp_path / f"raw_{csize}.fasta"
        write_fasta(res.records, fa_p)
        write_fasta(recs, gb_p)
        # Validate codon consistency via built-in validator
        from smart_align.io import write_blocks_tsv

        tsv_p = tmp_path / f"blocks_{csize}.tsv"
        write_blocks_tsv(res.blocks, tsv_p)
        val_rep = validate_alignment(fa_p, raw_path=gb_p, blocks_tsv_path=tsv_p, min_codon_consistency=100.0)
        assert val_rep["passed"] is True, val_rep


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_protein_aligner_famsa_missing_and_stub(tmp_path: Path) -> None:
    rng = random.Random(41503)
    orf = _make_orf(rng, 25)
    recs = [
        ViralRecord("r1", seq=orf, features=[FeatureSpan("CDS", 0, len(orf), strand=1, qualifiers={"gene": ["G1"]})]),
        ViralRecord("r2", seq=_mutate_synonymous(rng, orf, 0.2), features=[FeatureSpan("CDS", 0, len(orf), strand=1, qualifiers={"gene": ["G1"]})]),
    ]
    with pytest.raises(ExternalToolError, match="FAMSA"):
        align_genomes(recs, mafft_bin=find_mafft(), protein_aligner="famsa", famsa_bin=str(tmp_path / "no_famsa"))

    real_mafft = find_mafft()
    famsa_stub = tmp_path / "famsa"
    famsa_stub.write_text(
        f"#!{sys.executable}\n"
        "import subprocess, sys\n"
        "from pathlib import Path\n"
        "args = sys.argv[1:]\n"
        "pos = []\n"
        "i = 0\n"
        "while i < len(args):\n"
        "    if args[i] == '-t': i += 2\n"
        "    else: pos.append(args[i]); i += 1\n"
        f"p = subprocess.run([{real_mafft!r}, '--amino', '--auto', '--quiet', pos[0]], capture_output=True, text=True, check=True)\n"
        "Path(pos[1]).write_text(p.stdout, encoding='utf-8')\n",
        encoding="utf-8",
    )
    famsa_stub.chmod(famsa_stub.stat().st_mode | stat.S_IEXEC)
    res = align_genomes(recs, mafft_bin=real_mafft, protein_aligner="famsa", famsa_bin=str(famsa_stub), threads=1)
    assert res.records[0].seq.replace("-", "") == orf


# ---------------------------------------------------------------------------
# Feature #16: smart-align validate & --manifest
# ---------------------------------------------------------------------------


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_validate_cli_passes_clean_and_rejects_corruptions(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    rng = random.Random(41601)
    u5, igr, u3 = _dna(rng, 20), _dna(rng, 15), _dna(rng, 20)
    g1 = _make_orf(rng, 25)
    g2 = _make_orf(rng, 25)
    recs: List[ViralRecord] = []
    for i in range(4):
        s1 = g1 if i == 0 else _mutate_synonymous(rng, g1, 0.15)
        s2 = g2 if i == 0 else _mutate_synonymous(rng, g2, 0.15)
        if i == 2:
            s1 = s1[:15] + s1[18:]
        seq = u5 + s1 + igr + s2 + u3
        recs.append(
            ViralRecord(
                id=f"iso_{i+1}",
                seq=seq,
                features=[
                    FeatureSpan("CDS", len(u5), len(u5) + len(s1), strand=1, qualifiers={"gene": ["Gene1"]}),
                    FeatureSpan("CDS", len(u5) + len(s1) + len(igr), len(seq) - len(u3), strand=1, qualifiers={"gene": ["Gene2"]}),
                ],
            )
        )

    raw_fa = tmp_path / "raw.fasta"
    write_fasta(recs, raw_fa)
    from smart_align.io import write_gff3

    raw_gff = tmp_path / "raw.gff3"
    write_gff3(recs, raw_gff)

    out_p = tmp_path / "clean_out"
    tsv_p = tmp_path / "blocks.tsv"
    man_p = tmp_path / "manifest.json"
    align_file(
        raw_fa,
        output_prefix=out_p,
        gff_file=raw_gff,
        blocks_tsv=tsv_p,
        manifest=man_p,
        mafft_bin=find_mafft(),
        threads=2,
    )

    # 1. Clean FASTA + JSON passes
    rc = cli_main(
        [
            "validate",
            f"{out_p}.fasta",
            "--raw",
            str(raw_fa),
            "--gff",
            str(raw_gff),
            "--blocks-tsv",
            str(tsv_p),
            "--manifest",
            str(man_p),
            "--json",
        ]
    )
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["passed"] is True
    assert payload["lossless_ok"] is True
    assert payload["uniform_length_ok"] is True
    assert all(b["consistency_pct"] == 100.0 for b in payload["per_block"])

    # 2. Self-contained .gbk and .geneious pass
    assert cli_main(["validate", f"{out_p}.gbk", "--min-codon-consistency", "100"]) == 0
    assert cli_main(["validate", f"{out_p}.geneious", "--min-codon-consistency", "100"]) == 0
    capsys.readouterr()

    # 3. Lossless 1-base swap into '---' inside Gene2 fails validate while lossless_ok=True
    aln_recs = parse_fasta(f"{out_p}.fasta")
    rows = [ln.split("\t") for ln in tsv_p.read_text(encoding="utf-8").splitlines()[1:] if ln.strip()]
    g2_row = next(r for r in rows if "Gene2" in r[0])
    g2_s = int(g2_row[6])
    corrupted_recs = []
    for r in aln_recs:
        if r.id == "iso_3":
            s_list = list(r.seq)
            # Introduce a 1-base swap with adjacent codon gap or insert '---' and shift 1 nt
            # Replace first 3 chars of g2 with '---' and place them 1 nt shifted inside a gap
            mid = g2_s + 9
            # Swap base at mid with base at mid+3? Better: pad all seqs with '---' at mid, move 1 base in iso_3 into gap
            s_list = s_list[:mid] + ["-", "-", "-"] + s_list[mid:]
            # Move char at mid+3 into mid+2 (inside the new '---' gap) -> lossless!
            s_list[mid + 2], s_list[mid + 3] = s_list[mid + 3], s_list[mid + 2]
            corrupted_recs.append(ViralRecord(id=r.id, seq="".join(s_list)))
        else:
            s_list = list(r.seq)
            mid = g2_s + 9
            s_list = s_list[:mid] + ["-", "-", "-"] + s_list[mid:]
            corrupted_recs.append(ViralRecord(id=r.id, seq="".join(s_list)))

    # Update blocks.tsv end coords for the 3 inserted cols in Gene2
    new_tsv_lines = [tsv_p.read_text(encoding="utf-8").splitlines()[0]]
    shift = 0
    for r in rows:
        a0, a1, alen = int(r[6]) + shift, int(r[7]) + shift, int(r[8])
        if "Gene2" in r[0]:
            a1 += 3
            alen += 3
            shift += 3
        r_new = list(r)
        r_new[6], r_new[7], r_new[8] = str(a0), str(a1), str(alen)
        new_tsv_lines.append("\t".join(r_new))
    bad_tsv = tmp_path / "bad_blocks.tsv"
    bad_tsv.write_text("\n".join(new_tsv_lines) + "\n", encoding="utf-8")
    bad_fa = tmp_path / "bad_swap.fasta"
    write_fasta(corrupted_recs, bad_fa)

    rc_bad = cli_main(
        [
            "validate",
            str(bad_fa),
            "--raw",
            str(raw_fa),
            "--gff",
            str(raw_gff),
            "--blocks-tsv",
            str(bad_tsv),
            "--min-codon-consistency",
            "100",
            "--json",
        ]
    )
    assert rc_bad == 1
    bad_json = json.loads(capsys.readouterr().out)
    assert bad_json["passed"] is False
    assert bad_json["lossless_ok"] is True
    assert any("Gene2" in b["block_name"] and b["consistency_pct"] < 100.0 for b in bad_json["per_block"])

    # 4. Uneven lengths fail
    uneven_fa = tmp_path / "uneven.fasta"
    uneven_fa.write_text(">a\nATGC\n>b\nATG\n", encoding="utf-8")
    assert cli_main(["validate", str(uneven_fa)]) == 1
    capsys.readouterr()

    # 5. Out-of-range --min-codon-consistency fails
    assert cli_main(["validate", f"{out_p}.fasta", "--min-codon-consistency", "105"]) == 1
    assert cli_main(["validate", str(tmp_path / "does_not_exist.fasta")]) == 1


def test_validate_auto_excludes_split_gene_without_qc_tsv(tmp_path: Path) -> None:
    # WPDV-like split gene (2 same-strand CDS parts each < 80% covering >= 80% of block)
    fa = tmp_path / "aln.fasta"
    write_fasta(
        [
            ViralRecord("ref", seq="ATGAAACCCGGGTTTTAA"),
            ViralRecord("split", seq="ATGAAA-CCGGGTTTTAA"),
        ],
        fa,
    )
    from smart_align.io import write_gff3

    gff = tmp_path / "raw.gff3"
    write_gff3(
        [
            ViralRecord("ref", seq="ATGAAACCCGGGTTTTAA", features=[FeatureSpan("CDS", 0, 18, strand=1, qualifiers={"gene": ["GP4"]})]),
            ViralRecord(
                "split",
                seq="ATGAAACCGGGTTTTAA",
                features=[
                    FeatureSpan("CDS", 0, 6, strand=1, qualifiers={"gene": ["GP4"]}),
                    FeatureSpan("CDS", 6, 17, strand=1, qualifiers={"gene": ["GP5"]}),
                ],
            ),
        ],
        gff,
    )
    tsv = tmp_path / "blocks.tsv"
    tsv.write_text(
        "block_name\tblock_type\tstrand\treading_frame\tref_start\tref_end\taln_start\taln_end\taln_length\tprefix_cols\tsuffix_cols\tstop_cols\tnt_identity\tpriority_gene\tcodon_fallback\n"
        "CDS_GP4_0_18\tCDS\t1\t0\t0\t18\t0\t18\t18\t0\t0\t15,16,17\t95.00\t\t\n",
        encoding="utf-8",
    )
    rep = validate_alignment(fa, gff_path=gff, blocks_tsv_path=tsv, min_codon_consistency=100.0)
    assert rep["passed"] is True
    assert "split" in rep["per_block"][0]["excluded_records"]


def test_manifest_logs_skipped_records_and_path_cli_args(tmp_path: Path) -> None:
    man = tmp_path / "man.json"
    payload = write_manifest_json(
        man,
        mafft_bin=find_mafft(),
        cli_args={"input": Path("in.fasta"), "threads": 2},
        reference_id="ref_1",
        block_mode="reference",
        blocks_data=[],
        skipped_records=[{"id": "bad_q", "reason": "liftover failed"}],
    )
    assert payload["qc_summary"]["skipped_count"] == 1
    assert payload["qc_summary"]["skipped_records"][0]["id"] == "bad_q"
    assert "mafft" in payload["tool_versions"]
    assert "miniprot" in payload["tool_versions"]
    assert "famsa" in payload["tool_versions"]
    assert "mash" in payload["tool_versions"]
    loaded = json.loads(man.read_text(encoding="utf-8"))
    assert loaded["cli_args"]["input"] == "in.fasta"


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_validate_partial_boundary_slippage_overlap_all_formats_and_corruptions(tmp_path: Path) -> None:
    rng = random.Random(41602)
    u5 = _dna(rng, 20)
    igr = _dna(rng, 18)
    u3 = _dna(rng, 20)

    # ORF1ab: 1-bp PRF slippage + ORF1a overlapping ORF1ab_part2 by 24 nt (creates rf=1 prefix=2 on part2)
    # Gene2 + Gene3 overlapping in nucleotide mode with 37-nt overlap (creates suffix/prefix cuts)
    seg1_base = _make_orf(rng, 25, include_stop=False)[:-3] + "AAA"  # 75 nt
    seg2_base = _make_orf(rng, 30, include_stop=True)  # 90 nt
    g2_base = _make_orf(rng, 30, include_stop=True)  # 90 nt
    g3_base = _make_orf(rng, 28, include_stop=True)  # 84 nt

    recs: List[ViralRecord] = []
    for i in range(4):
        s1 = seg1_base if i == 0 else _mutate_synonymous(rng, seg1_base[:-3], 0.15) + "AAA"
        s2 = seg2_base if i == 0 else "ATG" + _mutate_synonymous(rng, seg2_base[3:], 0.15)
        if i == 2:
            s2 = s2[:45] + s2[48:]  # 3-nt codon deletion in non-overlapping part of ORF1ab_part2
        joined_orf1 = s1 + s2[1:]  # 1-bp slippage overlap
        orf1a_end = len(s1) + 23  # overlaps part2 by 24 nt in different frame
        g2 = g2_base if i == 0 else _mutate_synonymous(rng, g2_base, 0.15)
        g3 = g3_base if i == 0 else _mutate_synonymous(rng, g3_base, 0.15)
        # Overlap between g2 and g3: splice a fixed 37-nt shared segment (19-nt + 18-nt) or independent 37-nt region
        # Keep g2 intact and build g3 starting inside g2's last 37 nt (non-triplet overlap!)
        # For i==3, shift overlap slightly? No, keep g2 and g3 exact ORFs with an overlapping 37-nt junction:
        ov_len = 37
        g2_tail = g2[-ov_len:]
        g3_full = g2_tail + g3[ov_len:]
        if i == 1:
            # Indel inside the NON_CODING overlap region? No, keep g2/g3 intact; test 37-nt non-triplet overlap
            pass

        p0 = len(u5)
        g2_s = p0 + len(joined_orf1) + len(igr)
        g3_s = g2_s + len(g2) - ov_len
        seq = u5 + joined_orf1 + igr + g2 + g3_full[ov_len:] + u3
        recs.append(
            ViralRecord(
                id=f"iso_{i+1}",
                seq=seq,
                features=[
                    FeatureSpan(
                        "CDS",
                        p0,
                        p0 + len(joined_orf1),
                        strand=1,
                        sub_locations=[(p0, p0 + len(s1)), (p0 + len(s1) - 1, p0 + len(joined_orf1))],
                        qualifiers={"gene": ["ORF1ab"]},
                    ),
                    FeatureSpan("CDS", p0, p0 + orf1a_end, strand=1, qualifiers={"gene": ["ORF1a"]}),
                    FeatureSpan("CDS", g2_s, g2_s + len(g2), strand=1, qualifiers={"gene": ["Gene2"]}),
                    FeatureSpan("CDS", g3_s, g3_s + len(g3_full), strand=1, qualifiers={"gene": ["Gene3"]}),
                ],
            )
        )

    from smart_align.io import write_gff3

    raw_fa = tmp_path / "raw.fasta"
    raw_gff = tmp_path / "raw.gff3"
    write_fasta(recs, raw_fa)
    write_gff3(recs, raw_gff)

    out_p = tmp_path / "aln_out"
    tsv_p = tmp_path / "blocks.tsv"
    bed_p = tmp_path / "blocks.bed"
    man_p = tmp_path / "manifest.json"
    qc_p = tmp_path / "qc.tsv"
    align_file(
        raw_fa,
        gff_file=raw_gff,
        output_prefix=out_p,
        blocks_tsv=tsv_p,
        blocks_bed=bed_p,
        manifest=man_p,
        qc_tsv=qc_p,
        mafft_bin=find_mafft(),
        threads=2,
    )

    # All output formats pass standalone and with manifest/bed
    assert cli_main(["validate", f"{out_p}.geneious", "--raw", str(raw_fa), "--gff", str(raw_gff)]) == 0
    assert cli_main(["validate", f"{out_p}.geneious", "--manifest", str(man_p), "--raw", str(raw_fa), "--gff", str(raw_gff)]) == 0
    assert cli_main(["validate", f"{out_p}.gbk", "--raw", str(raw_fa), "--gff", str(raw_gff)]) == 0
    assert cli_main(["validate", f"{out_p}.gbk"]) == 0
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff)]) == 0
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff), "--blocks-bed", str(bed_p)]) == 0

    # Negative controls: lossless 1-base frame shift inside Gene2 fails across standalone FASTA, --blocks-bed, and .gbk
    aln_recs = parse_fasta(f"{out_p}.fasta")
    rows = [ln.split("\t") for ln in tsv_p.read_text(encoding="utf-8").splitlines()[1:] if ln.strip()]
    g2_row = next(r for r in rows if r[0].startswith("CDS_Gene2_"))
    shift_pos = int(g2_row[6]) + 12

    corrupted_fa = tmp_path / "corrupt.fasta"
    corrupted_recs = []
    for r in aln_recs:
        s_list = list(r.seq)
        s_list = s_list[:shift_pos] + ["-", "-", "-"] + s_list[shift_pos:]
        if r.id == "iso_1":
            s_list[shift_pos + 2], s_list[shift_pos + 3] = s_list[shift_pos + 3], s_list[shift_pos + 2]
        corrupted_recs.append(ViralRecord(id=r.id, seq="".join(s_list)))
    write_fasta(corrupted_recs, corrupted_fa)

    assert cli_main(["validate", str(corrupted_fa), "--raw", str(raw_fa), "--gff", str(raw_gff)]) == 1
    assert cli_main(["validate", str(corrupted_fa), "--raw", str(raw_fa), "--gff", str(raw_gff), "--blocks-bed", str(bed_p)]) == 1

    # Raw-corrupted control
    raw_bad_fa = tmp_path / "raw_bad.fasta"
    bad_raw = [ViralRecord(id=r.id, seq=("T" + r.seq[1:] if r.id == "iso_1" else r.seq)) for r in recs]
    write_fasta(bad_raw, raw_bad_fa)
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_bad_fa), "--gff", str(raw_gff)]) == 1


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_case4_degraded_interior_insertion_per_gene_and_validate_both_strands(tmp_path: Path) -> None:
    rng = random.Random(41603)
    u5 = _dna(rng, 20)
    igr = _dna(rng, 20)
    u3 = _dna(rng, 20)
    g_pos = _make_orf(rng, 40, include_stop=True)  # 120 nt
    g_neg = _make_orf(rng, 40, include_stop=True)  # 120 nt

    # >=50% N DEGRADED record with interior insertions flanked on both sides by homologous sequence
    deg_pos = g_pos[:21] + "ATGCT" + g_pos[21:42] + ("N" * 70)  # 117 nt, 59.8% N, +5 nt interior insertion
    deg_neg_sense = g_neg[:21] + "A" + g_neg[21:42] + ("N" * 70)  # 113 nt, 61.9% N, +1 nt interior insertion
    deg_neg_rc = reverse_complement(deg_neg_sense)

    recs = [
        ViralRecord(
            id="ref",
            seq=u5 + g_pos + igr + reverse_complement(g_neg) + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(g_pos), strand=1, qualifiers={"gene": ["Gpos"]}),
                FeatureSpan("CDS", 40 + len(g_pos), 40 + len(g_pos) + len(g_neg), strand=-1, qualifiers={"gene": ["Gneg"]}),
            ],
        ),
        ViralRecord(
            id="iso2",
            seq=u5 + _mutate_synonymous(rng, g_pos, 0.15) + igr + reverse_complement(_mutate_synonymous(rng, g_neg, 0.15)) + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(g_pos), strand=1, qualifiers={"gene": ["Gpos"]}),
                FeatureSpan("CDS", 40 + len(g_pos), 40 + len(g_pos) + len(g_neg), strand=-1, qualifiers={"gene": ["Gneg"]}),
            ],
        ),
        ViralRecord(
            id="deg",
            seq=u5 + deg_pos + igr + deg_neg_rc + u3,
            features=[
                FeatureSpan("CDS", 20, 20 + len(deg_pos), strand=1, qualifiers={"gene": ["Gpos"]}),
                FeatureSpan("CDS", 40 + len(deg_pos), 40 + len(deg_pos) + len(deg_neg_rc), strand=-1, qualifiers={"gene": ["Gneg"]}),
            ],
        ),
    ]

    from smart_align.io import BLOCKS_TSV_COLUMNS, write_gff3

    raw_fa = tmp_path / "c4.fasta"
    raw_gff = tmp_path / "c4.gff3"
    write_fasta(recs, raw_fa)
    write_gff3(recs, raw_gff)

    out_p = tmp_path / "c4_out"
    pg_dir = tmp_path / "per_gene"
    tsv_p = tmp_path / "blocks.tsv"
    bed_p = tmp_path / "blocks.bed"
    man_p = tmp_path / "manifest.json"
    qc_p = tmp_path / "qc.tsv"
    res = align_file(
        raw_fa,
        gff_file=raw_gff,
        output_prefix=out_p,
        per_gene_dir=pg_dir,
        strip_stops=True,
        blocks_tsv=tsv_p,
        blocks_bed=bed_p,
        manifest=man_p,
        qc_tsv=qc_p,
        mafft_bin=find_mafft(),
        threads=2,
    )

    # Both +1 and -1 blocks must have interior case4_insertion_cols recorded
    cds_blks = [b for b in res.blocks if b.block_type == "CDS"]
    assert len(cds_blks) == 2
    for b in cds_blks:
        c4_cols = (b.metrics or {}).get("case4_insertion_cols") or []
        assert len(c4_cols) > 0, f"Expected Case-4 insertion cols on {b.name}"

    # Verify trailing column in blocks.tsv and manifest.json
    tsv_lines = tsv_p.read_text(encoding="utf-8").splitlines()
    assert tsv_lines[0].split("\t") == list(BLOCKS_TSV_COLUMNS)
    assert BLOCKS_TSV_COLUMNS[-1] == "case4_insertion_cols"
    man_data = json.loads(man_p.read_text(encoding="utf-8"))
    assert all("case4_insertion_cols" in blk for blk in man_data["blocks"])

    # Per-gene MSAs must be valid codon MSAs on both +1 and -1 strands with DEGRADED gap-padded
    def _read_raw_fa(fp: Path) -> Dict[str, str]:
        seqs: Dict[str, str] = {}
        cur = ""
        for ln in fp.read_text(encoding="utf-8").splitlines():
            if ln.startswith(">"):
                cur = ln[1:].strip().split()[0]
                seqs[cur] = ""
            elif cur:
                seqs[cur] += ln.strip()
        return seqs

    for gname in ("Gpos", "Gneg"):
        nt = _read_raw_fa(pg_dir / f"{gname}.fasta")
        aa = _read_raw_fa(pg_dir / f"{gname}.aa.fasta")
        assert set(nt.keys()) == {"ref", "iso2", "deg"}
        nt_len = len(nt["ref"])
        aa_len = len(aa["ref"])
        assert nt_len > 0 and nt_len % 3 == 0
        assert nt_len == 3 * aa_len
        assert set(nt["deg"]) == {"-"}
        for rid in ("ref", "iso2"):
            for i in range(0, nt_len, 3):
                cod = nt[rid][i:i + 3]
                assert not ("-" in cod and cod != "---"), f"Split-codon gap in {gname} {rid}: {cod}"

    # smart-align validate must pass across all invocation modes
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff), "--blocks-tsv", str(tsv_p), "--qc-tsv", str(qc_p)]) == 0
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff), "--manifest", str(man_p)]) == 0
    assert cli_main(["validate", f"{out_p}.geneious", "--raw", str(raw_fa), "--gff", str(raw_gff)]) == 0
    assert cli_main(["validate", f"{out_p}.gbk", "--raw", str(raw_fa), "--gff", str(raw_gff)]) == 0
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff), "--qc-tsv", str(qc_p)]) == 0
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff), "--blocks-bed", str(bed_p)]) == 0


def test_validate_duplicate_ids_malformed_geneious_and_tool_version_fallback(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # 1. Duplicate IDs in FASTA
    dup_fa = tmp_path / "dup.fasta"
    dup_fa.write_text(">seq1\nATGC\n>seq1\nATGC\n", encoding="utf-8")
    assert cli_main(["validate", str(dup_fa)]) == 1
    with pytest.raises(ValueError, match="Duplicate"):
        validate_alignment(dup_fa)

    # 2. Duplicate IDs in .geneious
    import zipfile

    dup_gen = tmp_path / "dup.geneious"
    xml_dup = (
        '<?xml version="1.0" encoding="UTF-8"?><geneious><geneiousDocument><originalElement>'
        "<DefaultAlignmentDocument><sequences>"
        "<seq><name>s1</name><charSequence>ATGC</charSequence></seq>"
        "<seq><name>s1</name><charSequence>ATGC</charSequence></seq>"
        "</sequences></DefaultAlignmentDocument>"
        "</originalElement></geneiousDocument></geneious>"
    )
    with zipfile.ZipFile(dup_gen, "w") as zf:
        zf.writestr("dup.geneious", xml_dup.encode("utf-8"))
    assert cli_main(["validate", str(dup_gen)]) == 1
    rep_dup = validate_alignment(dup_gen)
    assert rep_dup["passed"] is False
    assert any("Duplicate" in e for e in rep_dup["errors"])
    capsys.readouterr()

    # 3. Malformed .geneious archive produces clean Validation error and exit 1
    bad_zip = tmp_path / "bad.geneious"
    bad_zip.write_bytes(b"not a zip archive")
    assert cli_main(["validate", str(bad_zip)]) == 1
    err_out = capsys.readouterr().err
    assert "Validation error:" in err_out

    bad_xml = tmp_path / "bad_xml.geneious"
    with zipfile.ZipFile(bad_xml, "w") as zf:
        zf.writestr("bad.geneious", b"<geneious><unclosed>")
    assert cli_main(["validate", str(bad_xml)]) == 1
    err_out2 = capsys.readouterr().err
    assert "Validation error:" in err_out2

    # 4. _detect_tool_version dirname PATH fallback for mafft
    from smart_align.io import _detect_tool_version

    shim = tmp_path / "mafft"
    shim.write_text("#!/bin/sh\ndirname \"$0\" >/dev/null || exit 1\necho 'mafft v7.test'\n", encoding="utf-8")
    shim.chmod(shim.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", str(tmp_path))
    assert _detect_tool_version([str(shim), "--version"]) == "mafft v7.test"


# ---------------------------------------------------------------------------
# Iteration 3 Remediation Regression Tests (Explorers 1, 2, 3)
# ---------------------------------------------------------------------------


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_validate_overlap_primary_corruptions_caught_all_formats(tmp_path: Path) -> None:
    from smart_align.io import parse_genbank, write_genbank, write_geneious, write_gff3

    rng = random.Random(41611)
    u5, u3 = _dna(rng, 20), _dna(rng, 20)
    g1_base = _make_orf(rng, 40, include_stop=True)  # 120 nt

    # Build 3-seq cohort with a 24-nt dual-frame CDS overlap (frame +1 relative to G1)
    # G1 occupies [0..120), G2 starts at p0+97 (23 nt overlap + 61 nt tail = 84 nt = 28 codons)
    def _build_ov_cohort(n_seqs: int, tag: str) -> List[ViralRecord]:
        out: List[ViralRecord] = []
        ov_part = g1_base[96:120]  # 24 nt fixed across cohort so both frames stay intact
        # Make G2 tail 61 nt (1 nt to complete the codon at 120, plus 20 codons = 61 nt)
        g2_prefix_pad = g1_base[97:120]  # 23 nt
        g2_tail_60 = _make_orf(rng, 20, include_stop=True)  # 60 nt
        first_codon_end = "A"
        g2_tail_61 = first_codon_end + g2_tail_60
        assert (len(g2_prefix_pad) + len(g2_tail_61)) % 3 == 0
        for i in range(n_seqs):
            g1_head = g1_base[:96] if i == 0 else _mutate_synonymous(rng, g1_base[:96], 0.15)
            g2_rest = (
                g2_tail_61
                if i == 0
                else first_codon_end + _mutate_synonymous(rng, g2_tail_60, 0.15)
            )
            seq = u5 + g1_head + ov_part + g2_rest + u3
            p0 = len(u5)
            out.append(
                ViralRecord(
                    id=f"{tag}_{i+1}",
                    seq=seq,
                    features=[
                        FeatureSpan("CDS", p0, p0 + 120, strand=1, qualifiers={"gene": ["G1"]}),
                        FeatureSpan(
                            "CDS",
                            p0 + 97,
                            p0 + 120 + len(g2_rest),
                            strand=1,
                            qualifiers={"gene": ["G2"]},
                        ),
                    ],
                )
            )
        return out

    # A. 3-seq cohort aligned with --overlap-mode primary --priority-genes G1
    recs3 = _build_ov_cohort(3, "s3")
    raw3_fa = tmp_path / "raw3.fasta"
    raw3_gff = tmp_path / "raw3.gff3"
    write_fasta(recs3, raw3_fa)
    write_gff3(recs3, raw3_gff)

    out3 = tmp_path / "out3"
    tsv3 = tmp_path / "blocks3.tsv"
    bed3 = tmp_path / "blocks3.bed"
    man3 = tmp_path / "man3.json"
    res3 = align_file(
        raw3_fa,
        gff_file=raw3_gff,
        output_prefix=out3,
        overlap_mode="primary",
        priority_genes=["G1"],
        blocks_tsv=tsv3,
        blocks_bed=bed3,
        manifest=man3,
        mafft_bin=find_mafft(),
        threads=2,
    )
    # BED6+3 encodes block_type, priority_gene, codon_fallback
    bed_lines = [ln.split("\t") for ln in bed3.read_text(encoding="utf-8").splitlines() if ln.strip()]
    ov_bed_row = next(r for r in bed_lines if r[3].startswith("OVERLAP_"))
    assert len(ov_bed_row) == 9
    assert ov_bed_row[6] == "CDS_OVERLAP"
    assert ov_bed_row[7] == "G1"
    assert ov_bed_row[8] == "."

    # Clean outputs pass across all 6 formats
    assert cli_main(["validate", f"{out3}.geneious", "--raw", str(raw3_fa), "--gff", str(raw3_gff)]) == 0
    assert cli_main(["validate", f"{out3}.gbk", "--raw", str(raw3_fa), "--gff", str(raw3_gff)]) == 0
    assert cli_main(["validate", f"{out3}.gbk"]) == 0
    assert cli_main(["validate", f"{out3}.fasta", "--raw", str(raw3_fa), "--gff", str(raw3_gff), "--blocks-tsv", str(tsv3)]) == 0
    assert cli_main(["validate", f"{out3}.fasta", "--raw", str(raw3_fa), "--gff", str(raw3_gff), "--manifest", str(man3)]) == 0
    assert cli_main(["validate", f"{out3}.fasta", "--raw", str(raw3_fa), "--gff", str(raw3_gff), "--blocks-bed", str(bed3)]) == 0
    assert cli_main(["validate", f"{out3}.fasta", "--raw", str(raw3_fa), "--gff", str(raw3_gff)]) == 0

    ov_blk = next(b for b in res3.blocks if b.block_type == "CDS_OVERLAP")
    rows3 = [ln.split("\t") for ln in tsv3.read_text(encoding="utf-8").splitlines()[1:] if ln.strip()]
    ov_tsv = next(r for r in rows3 if r[1] == "CDS_OVERLAP")
    ov_c0 = int(ov_tsv[6])
    ov_mid = ov_c0 + 9

    # Corruption (a): 1-base lossless shift into '---' inside OVERLAP (85.71% consistency, coding_width % 3 == 0)
    aln3 = parse_fasta(f"{out3}.fasta")
    bad_a_recs = []
    for r in aln3:
        sl = list(r.seq)
        sl = sl[:ov_mid] + ["-", "-", "-"] + sl[ov_mid:]
        if r.id == "s3_1":
            sl[ov_mid + 2], sl[ov_mid + 3] = sl[ov_mid + 3], sl[ov_mid + 2]
        bad_a_recs.append(ViralRecord(id=r.id, seq="".join(sl)))

    bad_a_fa = tmp_path / "bad_a.fasta"
    write_fasta(bad_a_recs, bad_a_fa)

    # Shift blocks.tsv +3 cols for corruption (a)
    bad_a_tsv = tmp_path / "bad_a.tsv"
    hdr = tsv3.read_text(encoding="utf-8").splitlines()[0]
    new_lines = [hdr]
    shift = 0
    for r in rows3:
        a0, a1, alen = int(r[6]) + shift, int(r[7]) + shift, int(r[8])
        if r[0] == ov_tsv[0]:
            a1 += 3
            alen += 3
            shift += 3
        rn = list(r)
        rn[6], rn[7], rn[8] = str(a0), str(a1), str(alen)
        new_lines.append("\t".join(rn))
    bad_a_tsv.write_text("\n".join(new_lines) + "\n", encoding="utf-8")

    # Corrupted .gbk and .geneious
    gbk_recs = parse_genbank(f"{out3}.gbk")
    bad_gbk_recs = []
    for r in gbk_recs:
        seq_map = {x.id: x.seq for x in bad_a_recs}
        new_feats = []
        for f in r.features:
            nf = f.copy()
            if nf.end > ov_mid:
                nf.end += 3
            if nf.start > ov_mid:
                nf.start += 3
            nf.sub_locations = [(s + (3 if s > ov_mid else 0), e + (3 if e > ov_mid else 0)) for s, e in nf.sub_locations]
            new_feats.append(nf)
        bad_gbk_recs.append(ViralRecord(id=r.id, seq=seq_map[r.id], features=new_feats, metadata=dict(r.metadata)))
    bad_a_gbk = tmp_path / "bad_a.gbk"
    write_genbank(bad_gbk_recs, bad_a_gbk, overlap_mode="primary", priority_genes=["G1"])

    bad_a_gen = tmp_path / "bad_a.geneious"
    bad_blks = []
    for b in res3.blocks:
        nb = AlignedBlock(
            name=b.name,
            block_type=b.block_type,
            aligned_seqs={rid: seq_s for rid, seq_s in b.aligned_seqs.items()},
            aligned_length=b.aligned_length,
            ref_start=b.ref_start,
            ref_end=b.ref_end,
            strand=b.strand,
            reading_frame=b.reading_frame,
            metrics=dict(b.metrics),
        )
        if b.name == ov_blk.name:
            rel_mid = ov_mid - ov_c0
            for rid, seq_s in list(nb.aligned_seqs.items()):
                sl = list(seq_s)
                sl = sl[:rel_mid] + ["-", "-", "-"] + sl[rel_mid:]
                if rid == "s3_1":
                    sl[rel_mid + 2], sl[rel_mid + 3] = sl[rel_mid + 3], sl[rel_mid + 2]
                nb.aligned_seqs[rid] = "".join(sl)
            nb.aligned_length += 3
        bad_blks.append(nb)
    write_geneious(bad_gbk_recs, bad_a_gen, aligned_blocks=bad_blks)

    # ALL 6 formats + raw auto/primary MUST exit 1 on corruption (a)
    assert cli_main(["validate", str(bad_a_fa), "--raw", str(raw3_fa), "--gff", str(raw3_gff), "--blocks-tsv", str(bad_a_tsv)]) == 1
    assert cli_main(["validate", str(bad_a_fa), "--raw", str(raw3_fa), "--gff", str(raw3_gff), "--blocks-bed", str(bed3)]) == 1
    assert cli_main(["validate", str(bad_a_fa), "--raw", str(raw3_fa), "--gff", str(raw3_gff)]) == 1
    assert cli_main(["validate", str(bad_a_fa), "--raw", str(raw3_fa), "--gff", str(raw3_gff), "--overlap-mode", "primary"]) == 1
    assert cli_main(["validate", str(bad_a_gbk)]) == 1
    assert cli_main(["validate", str(bad_a_gen), "--raw", str(raw3_fa), "--gff", str(raw3_gff)]) == 1

    # Corruption (b): coding_width % 3 != 0 (+1 col shift inside OVERLAP)
    bad_b_recs = [
        ViralRecord(
            id=r.id,
            seq=(
                r.seq[: ov_mid + 2] + "-" + r.seq[ov_mid + 2 :]
                if r.id == "s3_1"
                else r.seq[:ov_mid] + "-" + r.seq[ov_mid:]
            ),
        )
        for r in aln3
    ]
    bad_b_fa = tmp_path / "bad_b.fasta"
    write_fasta(bad_b_recs, bad_b_fa)
    assert cli_main(["validate", str(bad_b_fa), "--raw", str(raw3_fa), "--gff", str(raw3_gff), "--blocks-bed", str(bed3)]) == 1
    assert cli_main(["validate", str(bad_b_fa), "--raw", str(raw3_fa), "--gff", str(raw3_gff)]) == 1

    # Corruption (c): 2-seq overlap 0.00% consistency shift
    recs2 = _build_ov_cohort(2, "s2")
    raw2_fa = tmp_path / "raw2.fasta"
    raw2_gff = tmp_path / "raw2.gff3"
    write_fasta(recs2, raw2_fa)
    write_gff3(recs2, raw2_gff)
    out2 = tmp_path / "out2"
    tsv2 = tmp_path / "blocks2.tsv"
    bed2 = tmp_path / "blocks2.bed"
    align_file(
        raw2_fa,
        gff_file=raw2_gff,
        output_prefix=out2,
        overlap_mode="primary",
        priority_genes=["G1"],
        blocks_tsv=tsv2,
        blocks_bed=bed2,
        mafft_bin=find_mafft(),
        threads=1,
    )
    rows2 = [ln.split("\t") for ln in tsv2.read_text(encoding="utf-8").splitlines()[1:] if ln.strip()]
    ov2_tsv = next(r for r in rows2 if r[1] == "CDS_OVERLAP")
    ov2_mid = int(ov2_tsv[6]) + 9
    aln2 = parse_fasta(f"{out2}.fasta")
    bad2_recs = []
    for r in aln2:
        sl = list(r.seq)
        sl = sl[:ov2_mid] + ["-", "-", "-"] + sl[ov2_mid:]
        if r.id == "s2_2":
            sl[ov2_mid + 2], sl[ov2_mid + 3] = sl[ov2_mid + 3], sl[ov2_mid + 2]
        bad2_recs.append(ViralRecord(id=r.id, seq="".join(sl)))
    bad2_fa = tmp_path / "bad2.fasta"
    write_fasta(bad2_recs, bad2_fa)
    assert cli_main(["validate", str(bad2_fa), "--raw", str(raw2_fa), "--gff", str(raw2_gff), "--blocks-bed", str(bed2)]) == 1
    assert cli_main(["validate", str(bad2_fa), "--raw", str(raw2_fa), "--gff", str(raw2_gff)]) == 1


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_validate_overlap_nucleotide_mode_preserves_non_coding_overlaps(tmp_path: Path) -> None:
    from smart_align.io import write_gff3

    rng = random.Random(41612)
    u5, u3 = _dna(rng, 20), _dna(rng, 20)
    g1 = _make_orf(rng, 35, include_stop=True)  # 105 nt
    g2_tail = "A" + _make_orf(rng, 20, include_stop=True)  # 61 nt so 14 + 61 = 75 nt (valid 3k CDS)

    # 1) 15-nt overlap with a 1-nt indel inside the NON_CODING overlap under nucleotide mode
    ov_r1 = g1[90:105]
    ov_r2 = ov_r1[:6] + "A" + ov_r1[6:]  # 16 nt in n2
    # In n2: G1 is absent/unannotated and G2 starts at len(u5)+92 (14 nt in ov_r2 + 61 nt tail = 75 nt valid CDS)
    recs_nt = [
        ViralRecord(
            "n1",
            seq=u5 + g1[:90] + ov_r1 + g2_tail + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + 105, strand=1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", len(u5) + 91, len(u5) + 105 + len(g2_tail), strand=1, qualifiers={"gene": ["G2"]}),
            ],
        ),
        ViralRecord(
            "n2",
            seq=u5 + _mutate_synonymous(rng, g1[:90], 0.1) + ov_r2 + "A" + _mutate_synonymous(rng, g2_tail[1:], 0.1) + u3,
            features=[
                FeatureSpan("CDS", len(u5) + 92, len(u5) + 90 + len(ov_r2) + len(g2_tail), strand=1, qualifiers={"gene": ["G2"]}),
            ],
        ),
    ]
    fa_nt = tmp_path / "nt.fasta"
    gff_nt = tmp_path / "nt.gff3"
    write_fasta(recs_nt, fa_nt)
    write_gff3(recs_nt, gff_nt)
    out_nt = tmp_path / "out_nt"
    tsv_nt = tmp_path / "nt_blocks.tsv"
    bed_nt = tmp_path / "nt_blocks.bed"
    man_nt = tmp_path / "nt_man.json"
    align_file(
        fa_nt,
        gff_file=gff_nt,
        output_prefix=out_nt,
        overlap_mode="nucleotide",
        blocks_tsv=tsv_nt,
        blocks_bed=bed_nt,
        manifest=man_nt,
        mafft_bin=find_mafft(),
        threads=1,
    )
    assert cli_main(["validate", f"{out_nt}.geneious", "--raw", str(fa_nt), "--gff", str(gff_nt)]) == 0
    assert cli_main(["validate", f"{out_nt}.gbk"]) == 0
    assert cli_main(["validate", f"{out_nt}.fasta", "--raw", str(fa_nt), "--gff", str(gff_nt), "--blocks-tsv", str(tsv_nt)]) == 0
    assert cli_main(["validate", f"{out_nt}.fasta", "--raw", str(fa_nt), "--gff", str(gff_nt), "--manifest", str(man_nt)]) == 0
    assert cli_main(["validate", f"{out_nt}.fasta", "--raw", str(fa_nt), "--gff", str(gff_nt), "--blocks-bed", str(bed_nt)]) == 0
    assert cli_main(["validate", f"{out_nt}.fasta", "--raw", str(fa_nt), "--gff", str(gff_nt), "--overlap-mode", "nucleotide"]) == 0

    # 2) < 1 codon (1-nt) overlap with indel is skipped even under default --overlap-mode auto
    g1_1nt = _make_orf(rng, 25, include_stop=True)  # ends with TAA (last 'A' overlaps ATG of g2)
    g2_1nt = "ATG" + _make_orf(rng, 20, include_stop=True)[3:]
    recs_1nt = [
        ViralRecord(
            "o1",
            seq=u5 + g1_1nt + g2_1nt[1:] + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(g1_1nt), strand=1, qualifiers={"gene": ["A"]}),
                FeatureSpan("CDS", len(u5) + len(g1_1nt) - 1, len(u5) + len(g1_1nt) - 1 + len(g2_1nt), strand=1, qualifiers={"gene": ["B"]}),
            ],
        ),
        ViralRecord(
            "o2",
            seq=u5 + _mutate_synonymous(rng, g1_1nt, 0.1) + "C" + _mutate_synonymous(rng, g2_1nt, 0.1) + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(g1_1nt), strand=1, qualifiers={"gene": ["A"]}),
                FeatureSpan("CDS", len(u5) + len(g1_1nt) + 1, len(u5) + len(g1_1nt) + 1 + len(g2_1nt), strand=1, qualifiers={"gene": ["B"]}),
            ],
        ),
    ]
    fa_1nt = tmp_path / "one_nt.fasta"
    gff_1nt = tmp_path / "one_nt.gff3"
    write_fasta(recs_1nt, fa_1nt)
    write_gff3(recs_1nt, gff_1nt)
    out_1nt = tmp_path / "out_1nt"
    align_file(
        fa_1nt,
        gff_file=gff_1nt,
        output_prefix=out_1nt,
        overlap_mode="nucleotide",
        mafft_bin=find_mafft(),
        threads=1,
    )
    assert cli_main(["validate", f"{out_1nt}.fasta", "--raw", str(fa_1nt), "--gff", str(gff_1nt)]) == 0


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_validate_split_codon_grid_topologies_and_zero_false_positives(tmp_path: Path) -> None:
    from smart_align.io import write_gff3

    # Helper to validate single-block FASTA+GFF+TSV
    def _run_block_audit(
        sub: str,
        aln_seqs: Dict[str, str],
        raw_recs: List[ViralRecord],
        strand: int = 1,
        pref: int = 0,
        suff: int = 0,
        btype: str = "CDS",
    ) -> Dict[str, object]:
        d = tmp_path / sub
        d.mkdir(parents=True, exist_ok=True)
        fa_p = d / "aln.fasta"
        raw_fa = d / "raw.fasta"
        raw_gff = d / "raw.gff3"
        tsv_p = d / "blocks.tsv"
        write_fasta([ViralRecord(rid, seq=s) for rid, s in aln_seqs.items()], fa_p)
        write_fasta(raw_recs, raw_fa)
        write_gff3(raw_recs, raw_gff)
        aln_len = len(next(iter(aln_seqs.values())))
        tsv_p.write_text(
            "block_name\tblock_type\tstrand\treading_frame\tref_start\tref_end\taln_start\taln_end\taln_length\tprefix_cols\tsuffix_cols\tstop_cols\tnt_identity\tpriority_gene\tcodon_fallback\tcase4_insertion_cols\n"
            f"CDS_G1_0_{aln_len}\t{btype}\t{strand}\t0\t0\t{len(raw_recs[0].seq)}\t0\t{aln_len}\t{aln_len}\t{pref}\t{suff}\t\t100.00\tG1\t\t\n",
            encoding="utf-8",
        )
        return validate_alignment(
            fa_p,
            raw_path=raw_fa,
            gff_path=raw_gff,
            blocks_tsv_path=tsv_p,
            min_codon_consistency=100.0,
        )

    base_r1 = "ATGAAACCCGGGTTT"  # 15 nt (5 codons)
    base_r2 = "ATGAAACCCGGGTTT"

    # 1. Clean shifted_5p_prefix '-CG' at 5' edge (+1 strand), all-gap '---', 3-nt indel
    r1_sh = ViralRecord("r1", seq="CGATGAAACCCGGGTTT", features=[FeatureSpan("CDS", 0, 17, strand=1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})])
    r2_sh = ViralRecord("r2", seq="ATGAAACCCAAAGGGTTT", features=[FeatureSpan("CDS", 0, 18, strand=1, qualifiers={"gene": ["G1"]})])
    rep_sh = _run_block_audit(
        "shifted_5p_ok",
        {"r1": "-CGATGAAACCC---GGGTTT", "r2": "---ATGAAACCCAAAGGGTTT"},
        [r1_sh, r2_sh],
        pref=0,
    )
    assert rep_sh["passed"] is True, rep_sh

    # 2. Split-codon corruption topologies MUST ALL FAIL with consistency_pct < 100.0:
    # (a) (0, 1, 1, 2): single-base shift into '---' at pos 1
    r1_15 = ViralRecord("r1", seq=base_r1, features=[FeatureSpan("CDS", 0, 15, strand=1, qualifiers={"gene": ["G1"]})])
    r2_15 = ViralRecord("r2", seq=base_r2, features=[FeatureSpan("CDS", 0, 15, strand=1, qualifiers={"gene": ["G1"]})])
    for name, aln_pair in [
        ("mode_0012", {"r1": "ATG---AAACCCGGGTTT", "r2": "AT---GAAACCCGGGTTT"}),
        ("mode_0112", {"r1": "ATGA--A-ACCCGGGTTT", "r2": "ATG---AAACCCGGGTTT"}),
        ("mode_0122", {"r1": "ATGAA-A--CCCGGGTTT", "r2": "ATG---AAACCCGGGTTT"}),
        ("mode_01122", {"r1": "ATG-AA--ACCCGGGTTT", "r2": "AT---GAAACCCGGGTTT"}),
        ("all_gap_pos1", {"r1": "AT---GAAACCCGGGTTT", "r2": "AT---GAAACCCGGGTTT"}),
        ("edge_5p_shift", {"r1": "--A-TGAAACCCGGGTTT", "r2": "GCTATGAAACCCGGGTTT"}),
    ]:
        raw_pair = [
            ViralRecord("r1", seq=aln_pair["r1"].replace("-", ""), features=[FeatureSpan("CDS", 0, len(aln_pair["r1"].replace("-", "")), strand=1, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq=aln_pair["r2"].replace("-", ""), features=[FeatureSpan("CDS", 0, len(aln_pair["r2"].replace("-", "")), strand=1, qualifiers={"gene": ["G1"]})]),
        ]
        rep = _run_block_audit(name, aln_pair, raw_pair)
        assert rep["passed"] is False, f"{name} unexpectedly passed: {rep}"
        assert any(b["consistency_pct"] < 100.0 for b in rep["per_block"]), f"{name}: {rep}"

    # (b) Minus strand (2, 1, 1, 0)
    r1_rev = ViralRecord("r1", seq="AAACCCTTT", features=[FeatureSpan("CDS", 0, 9, strand=-1, qualifiers={"gene": ["G1"]})])
    r2_rev = ViralRecord("r2", seq="AAACCCTTT", features=[FeatureSpan("CDS", 0, 9, strand=-1, qualifiers={"gene": ["G1"]})])
    rep_rev = _run_block_audit(
        "rev_2110",
        {"r1": "AAAC-C--CTTT", "r2": "AAA---CCCTTT"},
        [r1_rev, r2_rev],
        strand=-1,
    )
    assert rep_rev["passed"] is False
    assert any(b["consistency_pct"] < 100.0 for b in rep_rev["per_block"])

    # (c) Unannotated query split-codon inside ref '---'
    rep_unann = _run_block_audit(
        "unann_split",
        {"r1": "ATG---AAACCCGGGTTT", "r2": "ATGA-CAAACCCGGGTTT"},
        [
            r1_15,
            ViralRecord("r2", seq="ATGACAAACCCGGGTTT", features=[]),
        ],
    )
    assert rep_unann["passed"] is False
    assert any(b["consistency_pct"] < 100.0 for b in rep_unann["per_block"])

    # (d) 3' 1-bp orphan (unannotated)
    rep_orphan = _run_block_audit(
        "orphan_3p",
        {"r1": "ATGAAACCCGGGTTT-", "r2": "ATGAAACCCGGGTTTA"},
        [r1_15, ViralRecord("r2", seq="ATGAAACCCGGGTTTA", features=[])],
    )
    assert rep_orphan["passed"] is False
    assert any(b["consistency_pct"] < 100.0 for b in rep_orphan["per_block"])

    # (e) CDS_OVERLAP (0, 1, 1, 2)
    rep_ov = _run_block_audit(
        "ov_0112",
        {"r1": "ATGA--A-ACCCGGGTTT", "r2": "ATG---AAACCCGGGTTT"},
        [r1_15, r2_15],
        btype="CDS_OVERLAP",
    )
    assert rep_ov["passed"] is False
    assert any(b["consistency_pct"] < 100.0 for b in rep_ov["per_block"])


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_validate_blocks_bed_chrom_projection_and_boundary_trims(tmp_path: Path) -> None:
    from smart_align.io import parse_genbank, write_genbank, write_gff3

    rng = random.Random(41613)
    orf60 = _make_orf(rng, 20, include_stop=True)  # 60 nt

    # 1. Shorter ref vs longer isolate (+1 and -1), plus whitespace-sanitized BED chrom lookup
    for strand in (1, -1):
        sub_d = tmp_path / f"short_ref_{strand}"
        sub_d.mkdir()
        seq_ref = orf60 if strand == 1 else reverse_complement(orf60)
        seq_iso = "AAAAA" + (orf60 if strand == 1 else reverse_complement(orf60))
        recs = [
            ViralRecord("ref_short", seq=seq_ref, features=[FeatureSpan("CDS", 0, 60, strand=strand, qualifiers={"gene": ["G1"]})]),
            ViralRecord("iso_long", seq=seq_iso, features=[FeatureSpan("CDS", 5, 65, strand=strand, qualifiers={"gene": ["G1"]})]),
        ]
        out_p = sub_d / "out"
        bed_p = sub_d / "blocks.bed"
        raw_fa = sub_d / "raw.fasta"
        raw_gff = sub_d / "raw.gff3"
        write_fasta(recs, raw_fa)
        write_gff3(recs, raw_gff)
        res = align_genomes(recs, reference=recs[0], mafft_bin=find_mafft(), threads=1)
        write_alignment_outputs(res, recs, out_p, blocks_bed=bed_p)

        # Must pass across FASTA+raw+GFF+BED, .gbk+BED, and gapped .gff3+BED
        assert validate_alignment(f"{out_p}.fasta", raw_path=raw_fa, gff_path=raw_gff, blocks_bed_path=bed_p)["passed"] is True
        assert validate_alignment(f"{out_p}.gbk", blocks_bed_path=bed_p)["passed"] is True
        assert validate_alignment(f"{out_p}.fasta", gff_path=f"{out_p}.gff3", blocks_bed_path=bed_p)["passed"] is True

        if strand == 1:
            # Verify whitespace-containing record ID matches sanitized BED chrom
            sp_d = tmp_path / "space_chrom"
            sp_d.mkdir()
            sp_gbk = sp_d / "sp.gbk"
            sp_bed = sp_d / "sp.bed"
            sp_recs = [
                ViralRecord(
                    "ref short" if r.id == "ref_short" else r.id,
                    seq=r.seq,
                    features=[f.copy() for f in r.features],
                )
                for r in parse_genbank(f"{out_p}.gbk")
            ]
            write_genbank(sp_recs, sp_gbk)
            sp_bed.write_text(bed_p.read_text(encoding="utf-8"), encoding="utf-8")
            assert validate_alignment(sp_gbk, blocks_bed_path=sp_bed)["passed"] is True

    # 2. Flanked Case-4 interior insertion + Case-4 DEGRADED reference + Case-4 inside partial 2-nt boundary codon
    orf_full = _make_orf(rng, 20, include_stop=True)  # 60 nt
    deg_flanked = orf_full[:12] + "A" + orf_full[12:18] + ("N" * 32) + orf_full[50:]  # 61 nt (> ref 60 nt)
    recs_fl = [
        ViralRecord("r1", seq=orf_full, features=[FeatureSpan("CDS", 0, 60, strand=1, qualifiers={"gene": ["G1"]})]),
        ViralRecord("r2", seq=_mutate_synonymous(rng, orf_full, 0.1), features=[FeatureSpan("CDS", 0, 60, strand=1, qualifiers={"gene": ["G1"]})]),
        ViralRecord("r3_deg", seq=deg_flanked, features=[FeatureSpan("CDS", 0, len(deg_flanked), strand=1, qualifiers={"gene": ["G1"]})]),
    ]
    fl_d = tmp_path / "c4_flanked"
    fl_d.mkdir()
    fl_fa = fl_d / "raw.fasta"
    fl_gff = fl_d / "raw.gff3"
    write_fasta(recs_fl, fl_fa)
    write_gff3(recs_fl, fl_gff)
    out_fl = fl_d / "out"
    bed_fl = fl_d / "blocks.bed"
    qc_fl = fl_d / "qc.tsv"
    res_fl = align_genomes(recs_fl, reference=recs_fl[0], mafft_bin=find_mafft(), threads=1)
    write_alignment_outputs(res_fl, recs_fl, out_fl, blocks_bed=bed_fl, qc_tsv=qc_fl)
    assert validate_alignment(f"{out_fl}.fasta", raw_path=fl_fa, gff_path=fl_gff, blocks_bed_path=bed_fl, qc_tsv_path=qc_fl)["passed"] is True
    assert validate_alignment(f"{out_fl}.gbk", blocks_bed_path=bed_fl, qc_tsv_path=qc_fl)["passed"] is True
    assert validate_alignment(f"{out_fl}.fasta", gff_path=f"{out_fl}.gff3", blocks_bed_path=bed_fl, qc_tsv_path=qc_fl)["passed"] is True

    # Case-4 insertion inside a 2-nt partial 3' suffix (in .gbk preserving is_partial_end=True)
    # 59 nt CDS: indices 0..56 body (57 nt), 57..59 2-nt partial suffix; Case-4 insertion placed at col 58 (between base 57 and 58)
    from smart_align.io import write_genbank

    c4_d = tmp_path / "c4_partial_sfx"
    c4_d.mkdir()
    g1_partial = orf_full[:59]
    raw_c4_recs = [
        ViralRecord("r1", seq=g1_partial, features=[FeatureSpan("CDS", 0, 59, strand=1, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
        ViralRecord("r2", seq=g1_partial, features=[FeatureSpan("CDS", 0, 59, strand=1, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
        ViralRecord("r3_deg", seq=g1_partial[:24] + ("N" * 33) + g1_partial[57:58] + "T" + g1_partial[58:], features=[FeatureSpan("CDS", 0, 60, strand=1, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
    ]
    c4_raw_gb = c4_d / "raw.gbk"
    write_genbank(raw_c4_recs, c4_raw_gb)
    c4_aln_recs = [
        ViralRecord("r1", seq=g1_partial[:58] + "-" + g1_partial[58:], features=[FeatureSpan("CDS", 0, 60, strand=1, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
        ViralRecord("r2", seq=g1_partial[:58] + "-" + g1_partial[58:], features=[FeatureSpan("CDS", 0, 60, strand=1, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
        ViralRecord("r3_deg", seq=g1_partial[:24] + ("N" * 33) + g1_partial[57:58] + "T" + g1_partial[58:], features=[FeatureSpan("CDS", 0, 60, strand=1, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
    ]
    c4_aln_fa = c4_d / "aln.fasta"
    c4_bed = c4_d / "blocks.bed"
    write_fasta(c4_aln_recs, c4_aln_fa)
    c4_bed.write_text("r1\t0\t59\tCDS_G1_0_59\t1000\t+\tCDS\tG1\t.\n", encoding="utf-8")
    assert validate_alignment(c4_aln_fa, raw_path=c4_raw_gb, blocks_bed_path=c4_bed)["passed"] is True


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_validate_minus_strand_spliced_overlap_shifted_names(tmp_path: Path) -> None:
    from smart_align.io import write_gff3

    rng = random.Random(41614)
    u5, u3 = _dna(rng, 20), _dna(rng, 20)
    # Minus-strand 2-exon spliced CDS A + overlapping minus-strand CDS B (offset 1)
    ex1 = _make_orf(rng, 16, include_stop=False)  # 48 nt
    intron = _dna(rng, 18)
    # 24 nt shared overlap inside exon 2
    ex2 = _make_orf(rng, 24, include_stop=True)  # 72 nt
    # On coding strand of B (overlapping ex2[24:48], 24 nt, frame offset +1 -> 1+21+2)
    # b_tail is 49 nt (1 nt + 16 codons = 49 nt) so 49 + 47 = 96 nt (valid 3k minus-strand CDS!)
    b_tail = _make_orf(rng, 16, include_stop=True) + "A"  # 49 nt on coding strand -> 49 + 47 = 96 nt

    def _make_neg_rec(rid: str, a_name: str, b_name: str, mut: bool) -> ViralRecord:
        e1 = ex1 if not mut else _mutate_synonymous(rng, ex1, 0.15)
        e2_head = ex2[:24] if not mut else _mutate_synonymous(rng, ex2[:24], 0.15)
        e2_ov = ex2[24:48]
        e2_end = ex2[48:] if not mut else _mutate_synonymous(rng, ex2[48:], 0.15)
        e2_full = e2_head + e2_ov + e2_end
        rc_e2 = reverse_complement(e2_full)
        rc_e1 = reverse_complement(e1)
        rc_b_tail = reverse_complement(b_tail if not mut else (_mutate_synonymous(rng, b_tail[:-1], 0.15) + "A"))
        # Put B overlapping rc_e2[24:48] (the 24-nt e2_ov in rc coords: [len(e2_end):len(e2_end)+24])
        # Build genomic DNA cleanly: u5 + rc_b_tail + rc_e2 + intron + rc_e1 + u3
        p_e2 = len(u5) + len(rc_b_tail)
        p_e1 = p_e2 + len(rc_e2) + len(intron)
        # B spans from u5 end through rc_b_tail + rc_e2[:len(e2_end)+24], wait: rc_e2 starts with rc(e2_end) (24 nt) + rc(e2_ov) (24 nt)
        # Easier: splice B strictly inside e2's 3' coding end (genomic left of rc_e2)
        b_s = len(u5)
        b_e = p_e2 + 24 + 23  # overlaps rc_e2[0:47] in different frame
        seq = u5 + rc_b_tail + rc_e2 + intron + rc_e1 + u3
        return ViralRecord(
            id=rid,
            seq=seq,
            features=[
                FeatureSpan(
                    "CDS",
                    p_e2,
                    p_e1 + len(rc_e1),
                    strand=-1,
                    sub_locations=[(p_e2, p_e2 + len(rc_e2)), (p_e1, p_e1 + len(rc_e1))],
                    qualifiers={"gene": [a_name]},
                ),
                FeatureSpan("CDS", b_s, b_e, strand=-1, qualifiers={"gene": [b_name]}),
            ],
        )

    recs = [
        _make_neg_rec("n1", "GeneA", "GeneB", mut=False),
        _make_neg_rec("n2", "alt_A", "alt_B", mut=True),
        _make_neg_rec("n3", "GeneB", "GeneX", mut=True),  # intentionally shifted/mislabeled gene names!
    ]
    raw_fa = tmp_path / "neg.fasta"
    raw_gff = tmp_path / "neg.gff3"
    write_fasta(recs, raw_fa)
    write_gff3(recs, raw_gff)
    out_p = tmp_path / "neg_out"
    tsv_p = tmp_path / "neg_blocks.tsv"
    bed_p = tmp_path / "neg_blocks.bed"
    man_p = tmp_path / "neg_man.json"
    align_file(
        raw_fa,
        gff_file=raw_gff,
        output_prefix=out_p,
        overlap_mode="primary",
        priority_genes=["GeneA"],
        blocks_tsv=tsv_p,
        blocks_bed=bed_p,
        manifest=man_p,
        mafft_bin=find_mafft(),
        threads=2,
    )
    assert cli_main(["validate", f"{out_p}.geneious", "--raw", str(raw_fa), "--gff", str(raw_gff)]) == 0
    assert cli_main(["validate", f"{out_p}.gbk"]) == 0
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff), "--blocks-tsv", str(tsv_p)]) == 0
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff), "--blocks-bed", str(bed_p)]) == 0
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff), "--manifest", str(man_p)]) == 0
    assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_fa), "--gff", str(raw_gff)]) == 0


@pytest.mark.skipif(
    not _mafft_available() or not Path("examples/public/WPDV.gb").is_file(),
    reason="MAFFT binary and examples/public/WPDV.gb required",
)
def test_validate_wpdv_primary_synonymous_names_and_gp4_corruptions(tmp_path: Path) -> None:
    from smart_align.io import parse_genbank, write_genbank

    wpdv_gb = Path("examples/public/WPDV.gb")

    # 1. WPDV --overlap-mode primary (-r MN508192, -r MN508192 --priority-genes GP2, -r NC_026811)
    for tag, ref_id, pri, exp_blocks in [
        ("mn", "MN508192", None, 13),
        ("mn_gp2", "MN508192", ["GP2"], 13),
        ("nc", "NC_026811", None, 19),
    ]:
        d = tmp_path / f"wpdv_{tag}"
        d.mkdir()
        out_p = d / "wpdv"
        tsv_p = d / "blocks.tsv"
        bed_p = d / "blocks.bed"
        man_p = d / "man.json"
        qc_p = d / "qc.tsv"
        align_file(
            wpdv_gb,
            output_prefix=out_p,
            reference_id=ref_id,
            overlap_mode="primary",
            priority_genes=pri,
            blocks_tsv=tsv_p,
            blocks_bed=bed_p,
            manifest=man_p,
            qc_tsv=qc_p,
            mafft_bin=find_mafft(),
            threads=4,
        )
        for rep, check_cnt in (
            (validate_alignment(f"{out_p}.geneious", raw_path=wpdv_gb, qc_tsv_path=qc_p), True),
            (validate_alignment(f"{out_p}.fasta", raw_path=wpdv_gb, manifest_path=man_p, qc_tsv_path=qc_p), True),
            (validate_alignment(f"{out_p}.gbk", qc_tsv_path=qc_p), ref_id != "NC_026811"),
            (validate_alignment(f"{out_p}.fasta", raw_path=wpdv_gb, blocks_tsv_path=tsv_p, qc_tsv_path=qc_p), True),
            (validate_alignment(f"{out_p}.fasta", raw_path=wpdv_gb, blocks_bed_path=bed_p, qc_tsv_path=qc_p), True),
            (validate_alignment(f"{out_p}.fasta", raw_path=wpdv_gb, qc_tsv_path=qc_p, priority_genes=pri), ref_id != "NC_026811"),
        ):
            assert rep["passed"] is True, rep
            assert rep["overall_consistency_pct"] == 100.0
            if check_cnt:
                assert len(rep["per_block"]) == exp_blocks
            else:
                assert len(rep["per_block"]) == 13

        if tag == "mn":
            # Corrupt OVERLAP_M_N (w3 and w1) and confirm exit 1 across all 6 formats
            rows = [ln.split("\t") for ln in tsv_p.read_text(encoding="utf-8").splitlines()[1:] if ln.strip()]
            ov_mn = next(r for r in rows if r[0].startswith("OVERLAP_M_N"))
            c_mid = int(ov_mn[6]) + 15
            aln_recs = parse_fasta(f"{out_p}.fasta")

            # w3 (lossless 1-bp shift inside '---')
            w3_recs = []
            for r in aln_recs:
                sl = list(r.seq)
                sl = sl[:c_mid] + ["-", "-", "-"] + sl[c_mid:]
                if r.id in ("MN508188", "MN508191", "MN508189"):
                    sl[c_mid + 2], sl[c_mid + 3] = sl[c_mid + 3], sl[c_mid + 2]
                w3_recs.append(ViralRecord(id=r.id, seq="".join(sl)))
            w3_fa = d / "w3.fasta"
            write_fasta(w3_recs, w3_fa)
            assert cli_main(["validate", str(w3_fa), "--raw", str(wpdv_gb), "--qc-tsv", str(qc_p), "--blocks-bed", str(bed_p)]) == 1
            assert cli_main(["validate", str(w3_fa), "--raw", str(wpdv_gb), "--qc-tsv", str(qc_p)]) == 1

            # w1 (non-triplet width shift)
            w1_recs = [
                ViralRecord(
                    id=r.id,
                    seq=(r.seq[:c_mid + 2] + "-" + r.seq[c_mid + 2:] if r.id == "MN508188" else r.seq[:c_mid] + "-" + r.seq[c_mid:]),
                )
                for r in aln_recs
            ]
            w1_fa = d / "w1.fasta"
            write_fasta(w1_recs, w1_fa)
            assert cli_main(["validate", str(w1_fa), "--raw", str(wpdv_gb), "--qc-tsv", str(qc_p), "--blocks-bed", str(bed_p)]) == 1
            assert cli_main(["validate", str(w1_fa), "--raw", str(wpdv_gb), "--qc-tsv", str(qc_p)]) == 1

            # Corrupt CDS_GP4 with (0, 1, 1, 2) lossless 1-base shift at pos 1
            gp4_row = next(r for r in rows if r[0].startswith("CDS_GP4"))
            gp4_mid = int(gp4_row[6]) + 30
            gp4_recs = []
            for r in aln_recs:
                sl = list(r.seq)
                sl = sl[:gp4_mid] + ["-", "-", "-"] + sl[gp4_mid:]
                if r.id == "MN508192":
                    sl[gp4_mid + 2], sl[gp4_mid + 3] = sl[gp4_mid + 3], sl[gp4_mid + 2]
                gp4_recs.append(ViralRecord(id=r.id, seq="".join(sl)))
            gp4_fa = d / "gp4_bad.fasta"
            write_fasta(gp4_recs, gp4_fa)
            hdr = tsv_p.read_text(encoding="utf-8").splitlines()[0]
            new_lines = [hdr]
            shift = 0
            for r in rows:
                a0, a1, alen = int(r[6]) + shift, int(r[7]) + shift, int(r[8])
                if r[0] == gp4_row[0]:
                    a1 += 3
                    alen += 3
                    shift += 3
                rn = list(r)
                rn[6], rn[7], rn[8] = str(a0), str(a1), str(alen)
                new_lines.append("\t".join(rn))
            gp4_tsv = d / "gp4_bad.tsv"
            gp4_tsv.write_text("\n".join(new_lines) + "\n", encoding="utf-8")

            gbk_orig = parse_genbank(f"{out_p}.gbk")
            seq_by_id = {x.id: x.seq for x in gp4_recs}
            gp4_gbk_recs = []
            for r in gbk_orig:
                nfs = []
                for f in r.features:
                    nf = f.copy()
                    if nf.end > gp4_mid:
                        nf.end += 3
                    if nf.start > gp4_mid:
                        nf.start += 3
                    nf.sub_locations = [(s + (3 if s > gp4_mid else 0), e + (3 if e > gp4_mid else 0)) for s, e in nf.sub_locations]
                    nfs.append(nf)
                gp4_gbk_recs.append(ViralRecord(id=r.id, seq=seq_by_id[r.id], features=nfs, metadata=dict(r.metadata)))
            gp4_gbk = d / "gp4_bad.gbk"
            write_genbank(gp4_gbk_recs, gp4_gbk, overlap_mode="primary")

            assert cli_main(["validate", str(gp4_fa), "--raw", str(wpdv_gb)]) == 1
            assert cli_main(["validate", str(gp4_fa), "--raw", str(wpdv_gb), "--blocks-bed", str(bed_p)]) == 1
            assert cli_main(["validate", str(gp4_fa), "--raw", str(wpdv_gb), "--blocks-tsv", str(gp4_tsv)]) == 1
            assert cli_main(["validate", str(gp4_gbk)]) == 1


# ---------------------------------------------------------------------------
# Iteration 4 Remediation Regression Tests (Challenger 2 Bugs 1-3 + Reviewer 2 Finding 1)
# ---------------------------------------------------------------------------


def test_validate_unannotated_edge_split_codon_gaps_and_valid_partials(tmp_path: Path) -> None:
    from smart_align.io import write_gff3

    def _check_case(
        name: str,
        aln_seqs: Dict[str, str],
        raw_recs: List[ViralRecord],
        strand: int = 1,
        expect_pass: bool = True,
        check_inferred: bool = True,
    ) -> None:
        d = tmp_path / name
        d.mkdir(parents=True, exist_ok=True)
        aln_fa = d / "aln.fasta"
        raw_fa = d / "raw.fasta"
        raw_gff = d / "raw.gff3"
        tsv_p = d / "blocks.tsv"
        write_fasta([ViralRecord(rid, seq=s) for rid, s in aln_seqs.items()], aln_fa)
        write_fasta(raw_recs, raw_fa)
        write_gff3(raw_recs, raw_gff)
        aln_len = len(next(iter(aln_seqs.values())))
        ref_len = len(raw_recs[0].seq)
        tsv_p.write_text(
            "block_name\tblock_type\tstrand\treading_frame\tref_start\tref_end\taln_start\taln_end\taln_length\tprefix_cols\tsuffix_cols\tstop_cols\tnt_identity\tpriority_gene\tcodon_fallback\tcase4_insertion_cols\n"
            f"CDS_G1_0_{aln_len}\tCDS\t{strand}\t0\t0\t{ref_len}\t0\t{aln_len}\t{aln_len}\t0\t0\t\t100.00\tG1\t\t\n",
            encoding="utf-8",
        )
        rc_tsv = cli_main(["validate", str(aln_fa), "--raw", str(raw_fa), "--gff", str(raw_gff), "--blocks-tsv", str(tsv_p)])
        rc_inf = cli_main(["validate", str(aln_fa), "--raw", str(raw_fa), "--gff", str(raw_gff)])
        rep = validate_alignment(aln_fa, raw_path=raw_fa, gff_path=raw_gff, blocks_tsv_path=tsv_p)
        if expect_pass:
            assert rc_tsv == 0, f"{name} tsv failed: {rep}"
            if check_inferred:
                assert rc_inf == 0, f"{name} inferred failed"
            assert rep["passed"] is True
            assert rep["overall_consistency_pct"] == 100.0
        else:
            assert rc_tsv == 1, f"{name} tsv unexpectedly passed: {rep}"
            if check_inferred:
                assert rc_inf == 1, f"{name} inferred unexpectedly passed"
            assert rep["passed"] is False
            assert any(b["consistency_pct"] < 100.0 for b in rep["per_block"])

    # Valid +1 and -1 edge partials MUST PASS
    _check_case(
        "valid_5p_pos",
        {"r1": "-CGATGAAACCCGGGTTT", "r2": "---ATGAAACCCGGGTTT", "r3": "-CGATGAAACCCGGGTTT"},
        [
            ViralRecord("r1", seq="CGATGAAACCCGGGTTT", features=[FeatureSpan("CDS", 0, 17, strand=1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq="ATGAAACCCGGGTTT", features=[FeatureSpan("CDS", 0, 15, strand=1, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r3", seq="CGATGAAACCCGGGTTT", features=[]),
        ],
        strand=1,
        expect_pass=True,
    )
    _check_case(
        "valid_5p_neg",
        {
            "r1": reverse_complement("-CGATGAAACCCGGGTTT"),
            "r2": reverse_complement("---ATGAAACCCGGGTTT"),
            "r3": reverse_complement("-CGATGAAACCCGGGTTT"),
        },
        [
            ViralRecord("r1", seq=reverse_complement("CGATGAAACCCGGGTTT"), features=[FeatureSpan("CDS", 0, 17, strand=-1, phase=2, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq=reverse_complement("ATGAAACCCGGGTTT"), features=[FeatureSpan("CDS", 0, 15, strand=-1, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r3", seq=reverse_complement("CGATGAAACCCGGGTTT"), features=[]),
        ],
        strand=-1,
        expect_pass=True,
    )
    _check_case(
        "valid_3p_pos",
        {"r1": "ATGAAACCCGGGTTTCCC", "r2": "ATGAAACCCGGGTTTAT-", "r3": "ATGAAACCCGGGTTTA--"},
        [
            ViralRecord("r1", seq="ATGAAACCCGGGTTTCCC", features=[FeatureSpan("CDS", 0, 18, strand=1, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq="ATGAAACCCGGGTTTAT", features=[]),
            ViralRecord("r3", seq="ATGAAACCCGGGTTTA", features=[]),
        ],
        strand=1,
        expect_pass=True,
    )
    _check_case(
        "valid_3p_neg",
        {
            "r1": reverse_complement("ATGAAACCCGGGTTTCCC"),
            "r2": reverse_complement("ATGAAACCCGGGTTTAT-"),
        },
        [
            ViralRecord("r1", seq=reverse_complement("ATGAAACCCGGGTTTCCC"), features=[FeatureSpan("CDS", 0, 18, strand=-1, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq=reverse_complement("ATGAAACCCGGGTTTAT"), features=[]),
        ],
        strand=-1,
        expect_pass=True,
    )

    # All 5 Challenger 2 edge split-codon gap attacks MUST FAIL
    _check_case(
        "atk1_5p_split_gap_vs_2nt",
        {"r1": "-CGATGAAACCCGGGTTT", "r2": "-C-ATGAAACCCGGGTTT"},
        [
            ViralRecord("r1", seq="CGATGAAACCCGGGTTT", features=[FeatureSpan("CDS", 0, 17, strand=1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq="CATGAAACCCGGGTTT", features=[]),
        ],
        strand=1,
        expect_pass=False,
        check_inferred=False,
    )
    _check_case(
        "atk1_5p_split_gap_inferred",
        {"r0": "GCTATGAAACCCGGGTTT", "r1": "-CGATGAAACCCGGGTTT", "r2": "-C-ATGAAACCCGGGTTT"},
        [
            ViralRecord("r0", seq="GCTATGAAACCCGGGTTT", features=[FeatureSpan("CDS", 0, 18, strand=1, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r1", seq="CGATGAAACCCGGGTTT", features=[FeatureSpan("CDS", 0, 17, strand=1, phase=2, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq="CATGAAACCCGGGTTT", features=[]),
        ],
        strand=1,
        expect_pass=False,
        check_inferred=True,
    )
    _check_case(
        "atk1b_5p_split_gap_vs_1nt",
        {"r1": "--GATGAAACCCGGGTTT", "r2": "-C-ATGAAACCCGGGTTT"},
        [
            ViralRecord("r1", seq="GATGAAACCCGGGTTT", features=[FeatureSpan("CDS", 0, 16, strand=1, phase=1, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq="CATGAAACCCGGGTTT", features=[]),
        ],
        strand=1,
        expect_pass=False,
        check_inferred=False,
    )
    _check_case(
        "atk2_5p_split_gap_vs_allgap",
        {"r1": "---ATGAAACCCGGGTTT", "r2": "-C-ATGAAACCCGGGTTT"},
        [
            ViralRecord("r1", seq="ATGAAACCCGGGTTT", features=[FeatureSpan("CDS", 0, 15, strand=1, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq="CATGAAACCCGGGTTT", features=[]),
        ],
        strand=1,
        expect_pass=False,
        check_inferred=False,
    )
    _check_case(
        "atk_neg_5p_split_gap",
        {
            "r1": reverse_complement("-CGATGAAACCCGGGTTT"),
            "r2": reverse_complement("-G-ATGAAACCCGGGTTT"),
        },
        [
            ViralRecord("r1", seq=reverse_complement("CGATGAAACCCGGGTTT"), features=[FeatureSpan("CDS", 0, 17, strand=-1, phase=2, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq=reverse_complement("GATGAAACCCGGGTTT"), features=[]),
        ],
        strand=-1,
        expect_pass=False,
        check_inferred=False,
    )
    _check_case(
        "atk_neg_5p_split_gap_inferred",
        {
            "r0": reverse_complement("GCTATGAAACCCGGGTTT"),
            "r1": reverse_complement("-CGATGAAACCCGGGTTT"),
            "r2": reverse_complement("-G-ATGAAACCCGGGTTT"),
        },
        [
            ViralRecord("r0", seq=reverse_complement("GCTATGAAACCCGGGTTT"), features=[FeatureSpan("CDS", 0, 18, strand=-1, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r1", seq=reverse_complement("CGATGAAACCCGGGTTT"), features=[FeatureSpan("CDS", 0, 17, strand=-1, phase=2, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq=reverse_complement("GATGAAACCCGGGTTT"), features=[]),
        ],
        strand=-1,
        expect_pass=False,
        check_inferred=True,
    )
    _check_case(
        "atk_3p_unann_mid_gap",
        {"r1": "ATGAAACCCGGGTTT---", "r2": "ATGAAACCCGGGTTT-A-", "r3": "ATGAAACCCGGGTTTCCC"},
        [
            ViralRecord("r1", seq="ATGAAACCCGGGTTT", features=[FeatureSpan("CDS", 0, 15, strand=1, qualifiers={"gene": ["G1"]})]),
            ViralRecord("r2", seq="ATGAAACCCGGGTTTA", features=[]),
            ViralRecord("r3", seq="ATGAAACCCGGGTTTCCC", features=[FeatureSpan("CDS", 0, 18, strand=1, qualifiers={"gene": ["G1"]})]),
        ],
        strand=1,
        expect_pass=False,
        check_inferred=True,
    )


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_validate_overlap_missing_priority_gene_and_embedded_internal_orf(tmp_path: Path) -> None:
    from smart_align.io import write_gff3

    rng = random.Random(41615)

    # 1. Minus-strand 2-exon spliced GeneA (48 + 72 nt) + GeneB (96 nt, 47/72 = 65.28% overlap on exon 2)
    # where n3_missA lacks GeneA annotation (only GeneB annotated)
    u5, u3 = _dna(rng, 20), _dna(rng, 20)
    ex1 = _make_orf(rng, 16, include_stop=False)  # 48 nt
    intron = _dna(rng, 18)
    ex2 = _make_orf(rng, 24, include_stop=True)  # 72 nt
    b_tail = _make_orf(rng, 16, include_stop=True) + "A"  # 49 nt -> 49 + 47 = 96 nt

    def _make_miss_a_rec(rid: str, include_a: bool, a_name: str, b_name: str, mut: bool) -> ViralRecord:
        e1 = ex1 if not mut else _mutate_synonymous(rng, ex1, 0.15)
        e2_head = ex2[:24] if not mut else _mutate_synonymous(rng, ex2[:24], 0.15)
        e2_ov = ex2[24:48]
        e2_end = ex2[48:] if not mut else _mutate_synonymous(rng, ex2[48:], 0.15)
        rc_e2 = reverse_complement(e2_head + e2_ov + e2_end)
        rc_e1 = reverse_complement(e1)
        rc_b_tail = reverse_complement(b_tail if not mut else (_mutate_synonymous(rng, b_tail[:-1], 0.15) + "A"))
        p_e2 = len(u5) + len(rc_b_tail)
        p_e1 = p_e2 + len(rc_e2) + len(intron)
        b_s = len(u5)
        b_e = p_e2 + 47
        feats = []
        if include_a:
            feats.append(
                FeatureSpan(
                    "CDS",
                    p_e2,
                    p_e1 + len(rc_e1),
                    strand=-1,
                    sub_locations=[(p_e2, p_e2 + len(rc_e2)), (p_e1, p_e1 + len(rc_e1))],
                    qualifiers={"gene": [a_name]},
                )
            )
        feats.append(FeatureSpan("CDS", b_s, b_e, strand=-1, qualifiers={"gene": [b_name]}))
        return ViralRecord(id=rid, seq=u5 + rc_b_tail + rc_e2 + intron + rc_e1 + u3, features=feats)

    recs_miss = [
        _make_miss_a_rec("n1", True, "GeneA", "GeneB", mut=False),
        _make_miss_a_rec("n2", True, "syn_A", "syn_B", mut=True),
        _make_miss_a_rec("n3_missA", False, "GeneA", "GeneB", mut=True),
    ]
    d1 = tmp_path / "missA"
    d1.mkdir()
    raw1_fa = d1 / "raw.fasta"
    raw1_gff = d1 / "raw.gff3"
    write_fasta(recs_miss, raw1_fa)
    write_gff3(recs_miss, raw1_gff)
    out1 = d1 / "out"
    tsv1 = d1 / "blocks.tsv"
    bed1 = d1 / "blocks.bed"
    man1 = d1 / "man.json"
    align_file(
        raw1_fa,
        gff_file=raw1_gff,
        output_prefix=out1,
        overlap_mode="primary",
        priority_genes=["GeneA"],
        blocks_tsv=tsv1,
        blocks_bed=bed1,
        manifest=man1,
        mafft_bin=find_mafft(),
        threads=2,
    )
    assert cli_main(["validate", f"{out1}.geneious", "--raw", str(raw1_fa), "--gff", str(raw1_gff)]) == 0
    assert cli_main(["validate", f"{out1}.gbk"]) == 0
    assert cli_main(["validate", f"{out1}.fasta", "--raw", str(raw1_fa), "--gff", str(raw1_gff), "--blocks-tsv", str(tsv1)]) == 0
    assert cli_main(["validate", f"{out1}.fasta", "--raw", str(raw1_fa), "--gff", str(raw1_gff), "--blocks-bed", str(bed1)]) == 0
    assert cli_main(["validate", f"{out1}.fasta", "--raw", str(raw1_fa), "--gff", str(raw1_gff), "--manifest", str(man1)]) == 0
    assert cli_main(["validate", f"{out1}.fasta", "--raw", str(raw1_fa), "--gff", str(raw1_gff), "--priority-genes", "GeneA"]) == 0

    # Corruption inside OVERLAP_GeneA_GeneB in BOTH n1 and n3_missA MUST FAIL
    rows1 = [ln.split("\t") for ln in tsv1.read_text(encoding="utf-8").splitlines()[1:] if ln.strip()]
    ov_row1 = next(r for r in rows1 if r[1] == "CDS_OVERLAP")
    ov1_mid = int(ov_row1[6]) + 12
    aln1 = parse_fasta(f"{out1}.fasta")
    for bad_rid in ("n1", "n3_missA"):
        bad_recs = []
        for r in aln1:
            sl = list(r.seq)
            sl = sl[:ov1_mid] + ["-", "-", "-"] + sl[ov1_mid:]
            if r.id == bad_rid:
                sl[ov1_mid + 2], sl[ov1_mid + 3] = sl[ov1_mid + 3], sl[ov1_mid + 2]
            bad_recs.append(ViralRecord(id=r.id, seq="".join(sl)))
        bad_fa = d1 / f"bad_{bad_rid}.fasta"
        write_fasta(bad_recs, bad_fa)
        assert cli_main(["validate", str(bad_fa), "--raw", str(raw1_fa), "--gff", str(raw1_gff), "--blocks-bed", str(bed1)]) == 1
        assert cli_main(["validate", str(bad_fa), "--raw", str(raw1_fa), "--gff", str(raw1_gff), "--priority-genes", "GeneA"]) == 1

    # 2. Reviewer 2 Minor Finding 1: Embedded internal ORF (G2 24 nt inside G1 90 nt, different frame)
    # where qry_no_g2 lacks G2 annotation (only G1 annotated)
    g1_90 = _make_orf(rng, 30, include_stop=True)  # 90 nt
    # Embed 24-nt G2 at offset +31 inside G1 (frame +1 relative to G1; keeps G1 codons stop-free):
    # Frame 0: AAT GGC AGC CAC CGC AGC AGC ATA AGC (9 sense codons)
    # Frame +1 [1:25]: ATG GCA GCC ACC GCA GCA GCA TAA (24 nt, starts ATG, ends TAA)
    dual_span = "AATGGCAGCCACCGCAGCAGCATAAGC"
    g1_full = g1_90[:30] + dual_span + g1_90[57:]
    g2_s = len(u5) + 31
    g2_e = g2_s + 24

    recs_emb = [
        ViralRecord(
            "ref_both",
            seq=u5 + g1_full + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(g1_full), strand=1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", g2_s, g2_e, strand=1, qualifiers={"gene": ["G2"]}),
            ],
        ),
        ViralRecord(
            "iso_both",
            seq=u5 + _mutate_synonymous(rng, g1_full[:30], 0.15) + dual_span + _mutate_synonymous(rng, g1_full[57:], 0.15) + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(g1_full), strand=1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", g2_s, g2_e, strand=1, qualifiers={"gene": ["G2"]}),
            ],
        ),
        ViralRecord(
            "qry_no_g2",
            seq=u5 + _mutate_synonymous(rng, g1_full[:30], 0.15) + dual_span + _mutate_synonymous(rng, g1_full[57:], 0.15) + u3,
            features=[
                FeatureSpan("CDS", len(u5), len(u5) + len(g1_full), strand=1, qualifiers={"gene": ["G1"]}),
            ],
        ),
    ]
    d2 = tmp_path / "embedded_orf"
    d2.mkdir()
    raw2_fa = d2 / "raw.fasta"
    raw2_gff = d2 / "raw.gff3"
    write_fasta(recs_emb, raw2_fa)
    write_gff3(recs_emb, raw2_gff)
    out2 = d2 / "out"
    tsv2 = d2 / "blocks.tsv"
    bed2 = d2 / "blocks.bed"
    man2 = d2 / "man.json"
    align_file(
        raw2_fa,
        gff_file=raw2_gff,
        output_prefix=out2,
        overlap_mode="primary",
        priority_genes=["G2"],
        blocks_tsv=tsv2,
        blocks_bed=bed2,
        manifest=man2,
        mafft_bin=find_mafft(),
        threads=2,
    )
    assert cli_main(["validate", f"{out2}.geneious", "--raw", str(raw2_fa), "--gff", str(raw2_gff)]) == 0
    assert cli_main(["validate", f"{out2}.gbk"]) == 0
    assert cli_main(["validate", f"{out2}.fasta", "--raw", str(raw2_fa), "--gff", str(raw2_gff), "--blocks-tsv", str(tsv2)]) == 0
    assert cli_main(["validate", f"{out2}.fasta", "--raw", str(raw2_fa), "--gff", str(raw2_gff), "--blocks-bed", str(bed2)]) == 0
    assert cli_main(["validate", f"{out2}.fasta", "--raw", str(raw2_fa), "--gff", str(raw2_gff), "--manifest", str(man2)]) == 0

    # Corrupt embedded overlap block -> MUST FAIL
    rows2 = [ln.split("\t") for ln in tsv2.read_text(encoding="utf-8").splitlines()[1:] if ln.strip()]
    ov_row2 = next(r for r in rows2 if r[1] == "CDS_OVERLAP")
    ov2_mid = int(ov_row2[6]) + 6
    aln2 = parse_fasta(f"{out2}.fasta")
    bad2_recs = []
    for r in aln2:
        sl = list(r.seq)
        sl = sl[:ov2_mid] + ["-", "-", "-"] + sl[ov2_mid:]
        if r.id == "ref_both":
            sl[ov2_mid + 2], sl[ov2_mid + 3] = sl[ov2_mid + 3], sl[ov2_mid + 2]
        bad2_recs.append(ViralRecord(id=r.id, seq="".join(sl)))
    bad2_fa = d2 / "bad2.fasta"
    write_fasta(bad2_recs, bad2_fa)
    assert cli_main(["validate", str(bad2_fa), "--raw", str(raw2_fa), "--gff", str(raw2_gff), "--blocks-bed", str(bed2)]) == 1


@pytest.mark.skipif(not _mafft_available(), reason="MAFFT binary required")
def test_validate_case4_partial_end_degraded_ref_and_gff3_roundtrip(tmp_path: Path) -> None:
    from smart_align.io import parse_gff3, write_genbank, write_gff3

    rng = random.Random(41616)
    orf60 = _make_orf(rng, 20, include_stop=True)  # 60 nt
    part59 = orf60[:59]
    deg60 = part59[:24] + ("N" * 33) + part59[57:58] + "T" + part59[58:]  # 60 nt >= 50% N + 1-nt insertion at pos 58

    for strand, ref_mode in ((1, "deg"), (1, "intact"), (-1, "deg"), (-1, "intact")):
        sub = tmp_path / f"c4_{strand}_{ref_mode}"
        sub.mkdir()
        if strand == 1:
            recs = [
                ViralRecord("r1", seq=part59, features=[FeatureSpan("CDS", 0, 59, strand=1, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
                ViralRecord("r2", seq=_mutate_synonymous(rng, orf60[:57], 0.1) + part59[57:], features=[FeatureSpan("CDS", 0, 59, strand=1, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
                ViralRecord("r3_deg", seq=deg60, features=[FeatureSpan("CDS", 0, 60, strand=1, is_partial_end=True, qualifiers={"gene": ["G1"]})]),
            ]
        else:
            recs = [
                ViralRecord("r1", seq=reverse_complement(part59), features=[FeatureSpan("CDS", 0, 59, strand=-1, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
                ViralRecord("r2", seq=reverse_complement(_mutate_synonymous(rng, orf60[:57], 0.1) + part59[57:]), features=[FeatureSpan("CDS", 0, 59, strand=-1, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
                ViralRecord("r3_deg", seq=reverse_complement(deg60), features=[FeatureSpan("CDS", 0, 60, strand=-1, is_partial_start=True, qualifiers={"gene": ["G1"]})]),
            ]

        raw_gb = sub / "raw.gbk"
        raw_fa = sub / "raw.fasta"
        raw_gff = sub / "raw.gff3"
        write_genbank(recs, raw_gb)
        write_fasta(recs, raw_fa)
        write_gff3(recs, raw_gff)

        # Verify write_gff3 -> parse_gff3 preserves partiality flags
        reparsed_gff = parse_gff3(raw_gff, seq_lengths={r.id: len(r.seq) for r in recs})
        if strand == 1:
            assert reparsed_gff["r1"][0].is_partial_end is True
            assert reparsed_gff["r1"][0].is_partial_start is False
        else:
            assert reparsed_gff["r1"][0].is_partial_start is True
            assert reparsed_gff["r1"][0].is_partial_end is False

        ref_id = "r3_deg" if ref_mode == "deg" else "r1"
        out_p = sub / "out"
        tsv_p = sub / "b.tsv"
        bed_p = sub / "b.bed"
        man_p = sub / "man.json"
        qc_p = sub / "qc.tsv"
        align_file(
            raw_gb,
            output_prefix=out_p,
            reference_id=ref_id,
            blocks_tsv=tsv_p,
            blocks_bed=bed_p,
            manifest=man_p,
            qc_tsv=qc_p,
            mafft_bin=find_mafft(),
            threads=1,
        )

        # ALL validation modes (with & without --qc-tsv, plus gff3+bed and gff3 alone) MUST PASS
        assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_gb), "--blocks-tsv", str(tsv_p), "--qc-tsv", str(qc_p)]) == 0
        assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_gb), "--blocks-bed", str(bed_p), "--qc-tsv", str(qc_p)]) == 0
        assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_gb), "--blocks-bed", str(bed_p)]) == 0
        assert cli_main(["validate", f"{out_p}.gbk", "--blocks-bed", str(bed_p), "--qc-tsv", str(qc_p)]) == 0
        assert cli_main(["validate", f"{out_p}.gbk"]) == 0
        assert cli_main(["validate", f"{out_p}.fasta", "--gff", f"{out_p}.gff3", "--blocks-bed", str(bed_p), "--qc-tsv", str(qc_p)]) == 0
        assert cli_main(["validate", f"{out_p}.fasta", "--gff", f"{out_p}.gff3", "--blocks-bed", str(bed_p)]) == 0
        assert cli_main(["validate", f"{out_p}.fasta", "--gff", f"{out_p}.gff3", "--qc-tsv", str(qc_p)]) == 0
        assert cli_main(["validate", f"{out_p}.fasta", "--gff", f"{out_p}.gff3"]) == 0
        assert cli_main(["validate", f"{out_p}.geneious", "--raw", str(raw_gb), "--qc-tsv", str(qc_p)]) == 0
        assert cli_main(["validate", f"{out_p}.fasta", "--raw", str(raw_gb), "--manifest", str(man_p), "--qc-tsv", str(qc_p)]) == 0

    # Negative control: non-partial 59-nt CDS in GFF3 MUST FAIL (coding width 59 % 3 != 0)
    neg_d = tmp_path / "nonpartial_59_fail"
    neg_d.mkdir()
    neg_recs = [
        ViralRecord("r1", seq=part59, features=[FeatureSpan("CDS", 0, 59, strand=1, is_partial_end=False, qualifiers={"gene": ["G1"]})]),
        ViralRecord("r2", seq=part59, features=[FeatureSpan("CDS", 0, 59, strand=1, is_partial_end=False, qualifiers={"gene": ["G1"]})]),
    ]
    neg_fa = neg_d / "aln.fasta"
    neg_gff = neg_d / "aln.gff3"
    write_fasta(neg_recs, neg_fa)
    write_gff3(neg_recs, neg_gff)
    assert cli_main(["validate", str(neg_fa), "--gff", str(neg_gff)]) == 1


