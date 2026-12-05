"""
Unit and regression tests for Smart-Align v0.2.0 Milestone 4 (Preprocess, Liftover,
Per-Gene Direct Extraction, and Memory Release optimizations).
"""
from __future__ import annotations

import random
import shutil
from pathlib import Path
from typing import Dict, List
from unittest.mock import patch

import pytest

from smart_align import align_genomes, write_per_gene_msas
from smart_align.aligner import align_codon_block as real_align_codon_block
from smart_align.codon import reverse_complement, translate_dna
from smart_align.io import parse_genbank
from smart_align.liftover import PairwiseLiftover
from smart_align.models import AlignedBlock, AlignmentResult, FeatureSpan, ViralRecord, resolve_executable
from smart_align.partitioner import GenomePartitioner
from smart_align.preprocess import assign_segments, auto_orient_records

_REPO_ROOT = Path(__file__).resolve().parents[1]
_ORTHO_GB = _REPO_ROOT / "benchmarks" / "workspace" / "raw" / "orthomyxoviridae.gb"
_ARENA_GB = _REPO_ROOT / "benchmarks" / "workspace" / "raw" / "arenaviridae.gb"
_CIRCO_GB = _REPO_ROOT / "benchmarks" / "workspace" / "raw" / "circoviridae.gb"
_WPDV_GB = _REPO_ROOT / "examples" / "public" / "WPDV.gb"
_NOBEKO_GB = _REPO_ROOT / "examples" / "public" / "Nobeco.gb"

_STOP_CODONS = {"TAA", "TAG", "TGA"}


def _mafft() -> str:
    exe = resolve_executable("mafft") or shutil.which("mafft")
    if not exe:
        pytest.skip("mafft binary required")
    return exe


def _dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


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


def _mutate_synonymous(rng: random.Random, dna: str, rate: float = 0.15) -> str:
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
        cod = dna[i : i + 3]
        if cod in _STOP_CODONS:
            out.append(cod)
            continue
        alts = by_aa.get(translate_dna(cod), [cod])
        if rng.random() < rate and len(alts) > 1:
            out.append(rng.choice([c for c in alts if c != cod]))
        else:
            out.append(cod)
    rem = len(dna) % 3
    if rem:
        out.append(dna[-rem:])
    return "".join(out)


def _read_fasta_map(path: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur = ""
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cur = ln[1:].strip().split()[0]
            seqs[cur] = ""
        elif cur:
            seqs[cur] += ln.strip()
    return seqs


def test_auto_orient_fast_13mer_voting_and_fallback_equivalence() -> None:
    mafft = _mafft()
    rng = random.Random(40401)
    # 1. Clear >= 400 nt forward & RC sequences must skip MAFFT completely
    ref_seq = _dna(rng, 100) + _make_orf(rng, 200) + _dna(rng, 100)  # 800 nt
    q_fwd = ref_seq[:400] + _dna(rng, 20) + ref_seq[420:]
    q_rc = reverse_complement(q_fwd)
    # 2. Ambiguous / short (< 400 nt) divergent sequence must fall back cleanly
    short_ref = _dna(rng, 180)
    short_q = reverse_complement(short_ref)

    ref_rec = ViralRecord("ref", seq=ref_seq)
    q1 = ViralRecord("q_fwd", seq=q_fwd)
    q2 = ViralRecord("q_rc", seq=q_rc)

    with patch("smart_align.preprocess._should_flip_mafft", side_effect=AssertionError("MAFFT should be skipped")):
        oriented, fmap = auto_orient_records([ref_rec, q1, q2], reference=ref_rec, mafft_bin=mafft, threads=2)
    assert fmap == {"ref": False, "q_fwd": False, "q_rc": True}
    assert oriented[2].seq == q_fwd

    # Short/divergent ambiguous sequence triggers fallback cleanly
    s_ref = ViralRecord("sref", seq=short_ref)
    s_q = ViralRecord("sq", seq=short_q)
    s_ori, s_map = auto_orient_records([s_ref, s_q], reference=s_ref, mafft_bin=mafft, threads=2)
    assert s_map == {"sref": False, "sq": True}
    assert s_ori[1].seq == short_ref


def test_auto_orient_real_cohorts_parity() -> None:
    mafft = _mafft()
    if _CIRCO_GB.is_file():
        circo_recs = parse_genbank(_CIRCO_GB)
        _, circo_map = auto_orient_records(circo_recs, circular=True, mafft_bin=mafft, threads=2)
        assert sorted(k for k, v in circo_map.items() if v) == ["KJ094606", "PX068375"]

    if _ARENA_GB.is_file():
        arena_recs = parse_genbank(_ARENA_GB)
        segs = assign_segments(arena_recs, mafft_bin=mafft, threads=4)
        assert len(segs) == 2
        s_recs = next(g for _, g, _ in segs if len(g[0].seq) < 5000)
        _, s_map = auto_orient_records(s_recs, mafft_bin=mafft, threads=4)
        # All 8 NP(+)/GPC(-) S-segment records flip to match the GPC(+)/NP(-) reference
        assert sorted(k for k, v in s_map.items() if v) == [
            "NC_004296",
            "OL774861",
            "PX115266",
            "PX115278",
            "PX115287",
            "PX115292",
            "PX115296",
            "PX115302",
        ]

    for pub_path in (_WPDV_GB, _NOBEKO_GB):
        if pub_path.is_file():
            recs = parse_genbank(pub_path)
            _, fmap = auto_orient_records(recs, mafft_bin=mafft, threads=2)
            assert not any(fmap.values())


def test_pairwise_liftover_release_alignments_and_lazy_realign() -> None:
    mafft = _mafft()
    ref = "ATGGCCAAATTGACTGA"
    qry = "ATGGCCGGGAAATTGACTGA"
    lo = PairwiseLiftover(ref, qry, mafft_bin=mafft)
    span_before = lo.map_ref_span(8, 17)
    ident_before = lo.compute_span_identity(0, len(ref))
    assert lo._aligned is True
    assert len(lo._ref_aln) > 0
    assert len(lo._ref_to_col) == len(ref) + 1
    assert len(lo._col_to_ref) == len(lo._ref_aln) + 1

    lo.release_alignments()
    assert lo._aligned is False
    assert lo._ref_aln == ""
    assert lo._query_aln == ""
    assert lo._ref_to_col == []
    assert lo._col_to_ref == []
    assert lo._query_to_col == []
    assert lo._col_to_query == []
    assert lo.ref_seq == ref
    assert lo.query_seq == qry

    # Accessing again lazily re-aligns with identical results
    assert lo.map_ref_span(8, 17) == span_before
    assert lo.compute_span_identity(0, len(ref)) == ident_before
    assert lo._aligned is True


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("strip_stops", [True, False])
def test_per_gene_single_block_direct_extraction_parity(
    tmp_path: Path, strand: int, strip_stops: bool
) -> None:
    mafft = _mafft()
    rng = random.Random(40402 + strand * 10 + (1 if strip_stops else 0))
    u5, u3 = _dna(rng, 25), _dna(rng, 25)
    orf = _make_orf(rng, 35, include_stop=True)  # 105 nt
    orf_syn = _mutate_synonymous(rng, orf[:-3], 0.18) + "TAG"
    # Include a 1-codon deletion in r3 and a frameshift defective record r_fs
    orf_del = orf[:36] + orf[39:]
    orf_fs = orf[:45] + orf[46:]

    def _wrap(body: str) -> str:
        return u5 + (reverse_complement(body) if strand == -1 else body) + u3

    def _feat(body_len: int, gene: str, phase: int = 0) -> FeatureSpan:
        return FeatureSpan(
            "CDS",
            25,
            25 + body_len,
            strand,
            phase=phase,
            is_partial_start=(phase > 0 and strand == 1),
            is_partial_end=(phase > 0 and strand == -1),
            qualifiers={"gene": [gene]},
        )

    # Include a 5'-partial record (2 leading partial bases -> phase=2) like arenaviridae S/L
    orf_p5 = "TG" + _mutate_synonymous(rng, orf[3:-3], 0.15) + "TAA"

    recs = [
        ViralRecord("r_ref", seq=_wrap(orf), features=[_feat(len(orf), "TestG")]),
        ViralRecord("r_syn", seq=_wrap(orf_syn), features=[_feat(len(orf_syn), "TestG")]),
        ViralRecord("r_del", seq=_wrap(orf_del), features=[_feat(len(orf_del), "TestG")]),
        ViralRecord("r_p5", seq=_wrap(orf_p5), features=[_feat(len(orf_p5), "TestG", phase=2)]),
        ViralRecord("r_fs", seq=_wrap(orf_fs), features=[_feat(len(orf_fs), "TestG")]),
    ]
    res = align_genomes(recs, reference=recs[0], mafft_bin=mafft, threads=2)

    # 1. Run with direct extraction (assert align_codon_block is NOT invoked)
    dir_fast = tmp_path / "pg_fast"
    with patch("smart_align.aligner.align_codon_block", side_effect=AssertionError("Should not re-align")) as spy_acb:
        written_fast = write_per_gene_msas(res, dir_fast, strip_stops=strip_stops, mafft_bin=mafft, threads=2)
        assert spy_acb.call_count == 0
    assert "TestG.fasta" in written_fast
    assert "TestG.aa.fasta" in written_fast

    # 2. Run forced legacy path by temporarily flagging block as codon_fallback=False?
    # Better: compare against direct align_codon_block by setting a non-matching dummy metric flag?
    # Instead, wrap _interval_overlap_total or copy blocks with reading_frame tweak? No: compare against
    # calling align_codon_block via a 1-nt dummy non-coding overlap block or inspect exact outputs.
    # Actually we can force fallback cleanly by cloning result with a 0-nt-shifted metadata tag? No,
    # clone result with a tiny split block_type check? Even simpler: build a copy with a second dummy
    # 0-length? No, test exact bit parity by testing against align_codon_block on a cloned result
    # where `is_overlapping_cluster` is triggered via a copy of the block having `priority_gene=""`?
    # Wait: `priority_gene` mismatch triggers `is_overlapping_cluster`! Let's clone with `metrics` copy
    # having `ov_genes`? Actually `ov_genes` triggers `newly_absent` check only on unannotated, and here
    # all records have features. Even simpler: clone `res` with `b.metrics["codon_fallback"] = True`? No,
    # `codon_fallback` is only checked in `_try_direct_extract_single_block`, not in `align_codon_block`!
    blk_copy = AlignedBlock(
        name=res.blocks[1].name,
        block_type=res.blocks[1].block_type,
        aligned_seqs=dict(res.blocks[1].aligned_seqs),
        aligned_length=res.blocks[1].aligned_length,
        protein_seqs=res.blocks[1].protein_seqs,
        metrics={**res.blocks[1].metrics, "codon_fallback": "force_realign_test"},
        ref_start=res.blocks[1].ref_start,
        ref_end=res.blocks[1].ref_end,
        strand=res.blocks[1].strand,
        reading_frame=res.blocks[1].reading_frame,
    )
    res_legacy = AlignmentResult(
        records=res.records,
        blocks=[res.blocks[0], blk_copy, res.blocks[2]],
        alignment_length=res.alignment_length,
        summary_report=dict(res.summary_report),
        qc_records=res.qc_records,
    )
    dir_slow = tmp_path / "pg_slow"
    calls = []

    def _counting_acb(*args, **kwargs):
        calls.append(1)
        return real_align_codon_block(*args, **kwargs)

    with patch("smart_align.aligner.align_codon_block", side_effect=_counting_acb):
        write_per_gene_msas(res_legacy, dir_slow, strip_stops=strip_stops, mafft_bin=mafft, threads=2)
    assert len(calls) == 1

    assert _read_fasta_map(dir_fast / "TestG.fasta") == _read_fasta_map(dir_slow / "TestG.fasta")
    assert _read_fasta_map(dir_fast / "TestG.aa.fasta") == _read_fasta_map(dir_slow / "TestG.aa.fasta")
    assert res.summary_report["per_gene_excluded"] == res_legacy.summary_report["per_gene_excluded"]


def test_per_gene_upfront_all_defective_skips_align_codon_block(tmp_path: Path) -> None:
    rng = random.Random(40403)
    orf = _make_orf(rng, 25, include_stop=True)
    bad = orf[:18] + "TAA" + orf[21:]
    blk = AlignedBlock(
        name="CDS_AllBad",
        block_type="CDS",
        aligned_seqs={"a": bad, "b": bad},
        aligned_length=len(bad),
        ref_start=0,
        ref_end=len(bad),
        strand=1,
        reading_frame=0,
        metrics={
            "gene_name": "AllBad",
            "stop_cols": [len(bad) - 3, len(bad) - 2, len(bad) - 1],
            "qc_per_seq": {
                "a": {"classification": "PREMATURE_STOP", "internal_stops": 1},
                "b": {"classification": "PREMATURE_STOP", "internal_stops": 1},
            },
        },
    )
    recs = [
        ViralRecord("a", seq=bad, features=[FeatureSpan("CDS", 0, len(bad), 1, qualifiers={"gene": ["AllBad"]})]),
        ViralRecord("b", seq=bad, features=[FeatureSpan("CDS", 0, len(bad), 1, qualifiers={"gene": ["AllBad"]})]),
    ]
    res = AlignmentResult(records=recs, blocks=[blk], alignment_length=len(bad), summary_report={"reference_id": "a"})
    with patch("smart_align.aligner.align_codon_block", side_effect=AssertionError("Should skip all-defective")):
        written = write_per_gene_msas(res, tmp_path / "pg_bad", strip_stops=True)
    assert "AllBad.fasta" not in written
    assert len(res.summary_report["per_gene_excluded"]) == 2


def test_assign_segments_multithread_determinism_and_frozen_cohorts() -> None:
    mafft = _mafft()
    rng = random.Random(40404)
    u = _dna(rng, 40)
    o1 = _make_orf(rng, 180)
    o2 = _make_orf(rng, 180)
    recs = [
        ViralRecord("s1a", seq=u + o1 + u, features=[FeatureSpan("CDS", 40, 40 + len(o1), qualifiers={"gene": ["A"]})]),
        ViralRecord("s1b", seq=u + _mutate_synonymous(rng, o1, 0.20) + u, features=[FeatureSpan("CDS", 40, 40 + len(o1), qualifiers={"gene": ["A"]})]),
        ViralRecord("s2a", seq=u + o2 + u, features=[FeatureSpan("CDS", 40, 40 + len(o2), qualifiers={"gene": ["B"]})]),
        ViralRecord("s2b", seq=u + _mutate_synonymous(rng, o2, 0.20) + u, features=[FeatureSpan("CDS", 40, 40 + len(o2), qualifiers={"gene": ["B"]})]),
    ]
    g1 = assign_segments(recs, mafft_bin=mafft, threads=1)
    g4 = assign_segments(recs, mafft_bin=mafft, threads=4)
    assert [(tag, [r.id for r in grp]) for tag, grp, _ in g1] == [
        (tag, [r.id for r in grp]) for tag, grp, _ in g4
    ]

    if _ARENA_GB.is_file():
        arena_recs = parse_genbank(_ARENA_GB)
        segs_a = assign_segments(arena_recs, mafft_bin=mafft, threads=4)
        assert len(segs_a) == 2

    if _ORTHO_GB.is_file():
        ortho_recs = parse_genbank(_ORTHO_GB)
        segs_o = assign_segments(ortho_recs, mafft_bin=mafft, threads=4)
        assert len(segs_o) == 8


def test_align_single_cohort_releases_partitioner_caches() -> None:
    mafft = _mafft()
    rng = random.Random(40405)
    u = _dna(rng, 25)
    orf = _make_orf(rng, 30)
    recs = [
        ViralRecord("r1", seq=u + orf + u, features=[FeatureSpan("CDS", 25, 25 + len(orf), qualifiers={"gene": ["G"]})]),
        ViralRecord("r2", seq=u + _mutate_synonymous(rng, orf, 0.1) + u, features=[]),
    ]
    released = []

    def _fake_release(self_part):
        released.append(len(self_part.liftovers))
        for lo in self_part.liftovers.values():
            lo.release_alignments()
        self_part.liftovers.clear()

    with patch.object(GenomePartitioner, "release_caches", _fake_release, create=True):
        res = align_genomes(recs, reference=recs[0], mafft_bin=mafft, threads=1)
    assert len(released) == 1 and released[0] >= 1
    assert res.records[0].seq.replace("-", "") == recs[0].seq


def test_per_gene_trunc_ok_requires_35pct_seed_overlap(tmp_path: Path) -> None:
    """
    A short (<35% of seed_len) overlapping gene (like WPDV glycoprotein_4 vs GP4 at 30.3%)
    must stay in its own per-gene cluster rather than merging and getting quarantined as DEGRADED.
    """
    rng = random.Random(40406)
    long_orf = _make_orf(rng, 100, include_stop=True)  # 300 nt
    short_orf = _make_orf(rng, 30, include_stop=True)  # 90 nt = 30.0% (< 35%) of long_orf
    # Insert 2-nt gap inside ref at col 88..90 so ref slice [0:90] is non-mod-3 (88 nt), mirroring WPDV
    ref_aln_seq = long_orf[:88] + "--" + long_orf[88:]
    short_aln_seq = short_orf + ("-" * (len(ref_aln_seq) - len(short_orf)))
    blk = AlignedBlock(
        name="CDS_GP4",
        block_type="CDS",
        aligned_seqs={"ref": ref_aln_seq, "short_rec": short_aln_seq},
        aligned_length=len(ref_aln_seq),
        ref_start=0,
        ref_end=len(long_orf),
        strand=1,
        reading_frame=0,
        metrics={
            "gene_name": "GP4",
            "stop_cols": [len(ref_aln_seq) - 3, len(ref_aln_seq) - 2, len(ref_aln_seq) - 1],
            "qc_per_seq": {
                "ref": {"classification": "INTACT", "internal_stops": 0, "boundary_source": "REFERENCE"},
                "short_rec": {
                    "classification": "DEGRADED",
                    "internal_stops": 0,
                    "boundary_source": "OWN_CDS_SPLIT",
                },
            },
        },
    )
    recs = [
        ViralRecord(
            "ref",
            seq=ref_aln_seq,
            features=[
                FeatureSpan(
                    "CDS",
                    0,
                    len(ref_aln_seq),
                    1,
                    qualifiers={"gene": ["GP4"], "product": ["glycoprotein 4"]},
                )
            ],
        ),
        ViralRecord(
            "short_rec",
            seq=short_aln_seq,
            features=[
                FeatureSpan(
                    "CDS",
                    0,
                    len(short_orf),
                    1,
                    qualifiers={"note": ["GP4"], "product": ["glycoprotein 4"]},
                )
            ],
        ),
    ]
    res = AlignmentResult(
        records=recs,
        blocks=[blk],
        alignment_length=len(ref_aln_seq),
        summary_report={"reference_id": "ref"},
    )
    pg_dir = tmp_path / "pg_trunc"
    written = write_per_gene_msas(res, pg_dir, strip_stops=True)
    assert "GP4.fasta" in written
    assert "glycoprotein_4.fasta" in written
    gp4_nt = _read_fasta_map(pg_dir / "GP4.fasta")
    g4_nt = _read_fasta_map(pg_dir / "glycoprotein_4.fasta")
    assert gp4_nt["ref"].replace("-", "") != ""
    assert set(gp4_nt["short_rec"]) == {"-"}
    assert g4_nt["short_rec"].replace("-", "") == short_orf[:-3]
    assert set(g4_nt["ref"]) == {"-"}
