"""
Permanent unit and regression tests for Smart-Align v0.2.0 Milestone 3 (R-06):
- Pass-3 cluster-to-cluster connected-component segment merging in assign_segments()
- Frozen cohort verification on orthomyxoviridae.gb (372 -> 8 segments) and arenaviridae.gb (72 -> 2 segments)
- Synthetic divergent-subtype merges (with and without /segment qualifiers), transitive connected components,
  explicit-reference preservation, negative controls, orphan rejection, and no-MAFFT fallback.
"""
from __future__ import annotations

import random
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import pytest

from smart_align.codon import STANDARD_GENETIC_CODE
from smart_align.io import parse_genbank
from smart_align.models import FeatureSpan, ViralRecord, resolve_executable
from smart_align.preprocess import assign_segments

_REPO_ROOT = Path(__file__).resolve().parents[1]
_ORTHO_GB = _REPO_ROOT / "benchmarks" / "workspace" / "raw" / "orthomyxoviridae.gb"
_ARENA_GB = _REPO_ROOT / "benchmarks" / "workspace" / "raw" / "arenaviridae.gb"

_SENSE_CODONS: List[str] = [c for c, aa in STANDARD_GENETIC_CODE.items() if aa != "*"]
_SYN_BY_AA: Dict[str, List[str]] = {}
for _cod, _aa in STANDARD_GENETIC_CODE.items():
    if _aa != "*":
        _SYN_BY_AA.setdefault(_aa, []).append(_cod)


def _mafft() -> str:
    exe = resolve_executable("mafft")
    if not exe:
        pytest.skip("mafft binary required")
    return exe


def _rand_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def _make_orf(rng: random.Random, n_codons: int) -> str:
    body = "".join(rng.choice(_SENSE_CODONS) for _ in range(max(1, n_codons - 2)))
    return "ATG" + body + "TAA"


def _mutate_div_cds(
    rng: random.Random,
    cds: str,
    syn_rate: float = 0.75,
    nonsyn_rate: float = 0.15,
    conserved_slice: Optional[Tuple[int, int]] = None,
) -> str:
    out: List[str] = []
    for pos_nt in range(0, len(cds) - 2, 3):
        cod = cds[pos_nt : pos_nt + 3]
        if pos_nt == 0 or STANDARD_GENETIC_CODE.get(cod) == "*":
            out.append(cod)
            continue
        if conserved_slice is not None and conserved_slice[0] <= pos_nt < conserved_slice[1]:
            if rng.random() < 0.08:
                aa = STANDARD_GENETIC_CODE.get(cod, "X")
                syns = [c for c in _SYN_BY_AA.get(aa, []) if c != cod]
                out.append(rng.choice(syns) if syns else cod)
            else:
                out.append(cod)
            continue
        aa = STANDARD_GENETIC_CODE.get(cod, "X")
        syns = [c for c in _SYN_BY_AA.get(aa, []) if c != cod]
        r = rng.random()
        if r < nonsyn_rate:
            cand_cod = "".join(
                rng.choice([b for b in "ACGT" if b != ch]) if idx == 0 else ch
                for idx, ch in enumerate(cod)
            )
            if STANDARD_GENETIC_CODE.get(cand_cod, "*") != "*":
                out.append(cand_cod)
            else:
                out.append(cod)
        elif syns and r < nonsyn_rate + syn_rate:
            out.append(rng.choice(syns))
        else:
            out.append(cod)
    return "".join(out)


def _mutate_close(rng: random.Random, seq: str, rate: float = 0.02) -> str:
    return "".join(
        rng.choice([b for b in "ACGT" if b != ch]) if rng.random() < rate else ch
        for ch in seq
    )


def _expected_segment_groups(records: List[ViralRecord]) -> Dict[str, Set[str]]:
    by_seg: Dict[str, Set[str]] = {}
    for rec in records:
        segs = {
            val.strip().upper()
            for feat in rec.features
            for val in feat.qualifiers.get("segment", [])
            if val.strip()
        }
        assert len(segs) == 1, f"Expected single /segment qualifier on {rec.id}, got {segs}"
        seg_name = next(iter(segs))
        by_seg.setdefault(seg_name, set()).add(rec.id)
    return by_seg


def test_r06_frozen_orthomyxoviridae_cohort_merges_to_exact_8_segments() -> None:
    """Frozen orthomyxoviridae.gb (372 records) merges 18 subtype/clade clusters into exact 8 segments with 0 false merges."""
    if not _ORTHO_GB.is_file():
        pytest.skip(f"Frozen cohort not present: {_ORTHO_GB}")
    mafft = _mafft()
    records = parse_genbank(_ORTHO_GB)
    assert len(records) == 372

    expected = _expected_segment_groups(records)
    assert len(expected) == 8

    groups = assign_segments(records, mafft_bin=mafft)
    assert len(groups) == 8, f"Expected 8 Influenza A segments, got {len(groups)}"

    got_sets = {frozenset(r.id for r in grp) for _, grp, _ in groups}
    expected_sets = {frozenset(ids) for ids in expected.values()}
    assert got_sets == expected_sets


def test_r06_frozen_arenaviridae_cohort_merges_to_exact_2_segments() -> None:
    """Frozen arenaviridae.gb (72 records) merges 11 Lassa clusters into exact 2 segments (L & S) with 0 false merges."""
    if not _ARENA_GB.is_file():
        pytest.skip(f"Frozen cohort not present: {_ARENA_GB}")
    mafft = _mafft()
    records = parse_genbank(_ARENA_GB)
    assert len(records) == 72

    expected: Dict[str, Set[str]] = {"L": set(), "S": set()}
    for rec in records:
        segs = {
            val.strip().upper()
            for feat in rec.features
            for val in feat.qualifiers.get("segment", [])
            if val.strip()
        }
        if segs:
            assert len(segs) == 1, (rec.id, segs)
            seg_lbl = next(iter(segs))
        else:
            seg_lbl = "L" if len(rec.seq) >= 5000 else "S"
        expected[seg_lbl].add(rec.id)
    assert len(expected["L"]) == 36 and len(expected["S"]) == 36

    groups = assign_segments(records, mafft_bin=mafft)
    assert len(groups) == 2, f"Expected 2 Lassa segments (L, S), got {len(groups)}"

    got_sets = {frozenset(r.id for r in grp) for _, grp, _ in groups}
    expected_sets = {frozenset(ids) for ids in expected.values()}
    assert got_sets == expected_sets


def test_r06_divergent_subtypes_merge_with_and_without_segment_qualifiers() -> None:
    """Divergent subtype multi-member clusters merge cleanly both with /segment ties and without /segment qualifiers."""
    mafft = _mafft()
    rng = random.Random(20260601)

    u1, u2 = _rand_dna(rng, 45), _rand_dna(rng, 45)
    orf_a1 = _make_orf(rng, 450)  # 1350 nt
    # Divergent subtype (~58-63% NT identity, conserved core domain -> >=8 shared 11-mers & strong AA 5-mers)
    orf_a2 = _mutate_div_cds(rng, orf_a1, syn_rate=0.70, nonsyn_rate=0.22, conserved_slice=(450, 750))

    # Distinct unrelated second segment of identical length
    orf_b1 = _make_orf(rng, 450)

    def _build_cohort(with_segment: bool) -> List[ViralRecord]:
        def _feats(seg_lbl: str, start: int, end: int) -> List[FeatureSpan]:
            quals = {"segment": [seg_lbl]} if with_segment else {}
            src = FeatureSpan("source", 0, end + 45, 1, qualifiers=dict(quals))
            cds = FeatureSpan("CDS", start, end, 1, qualifiers={"gene": [f"G_{seg_lbl}"]})
            return [src, cds] if with_segment else [cds]

        a1_s = u1 + orf_a1 + u2
        a2_s = _rand_dna(rng, 45) + orf_a2 + _rand_dna(rng, 45)
        b1_s = _rand_dna(rng, 45) + orf_b1 + _rand_dna(rng, 45)
        return [
            ViralRecord("sub1_a", seq=a1_s, features=_feats("RNA-1", 45, 45 + len(orf_a1))),
            ViralRecord("sub1_b", seq=_mutate_close(rng, a1_s, 0.015), features=_feats("Segment 1", 45, 45 + len(orf_a1))),
            ViralRecord("sub2_a", seq=a2_s, features=_feats("seg 1", 45, 45 + len(orf_a2))),
            ViralRecord("sub2_b", seq=_mutate_close(rng, a2_s, 0.015), features=_feats("1", 45, 45 + len(orf_a2))),
            ViralRecord("other_a", seq=b1_s, features=_feats("2", 45, 45 + len(orf_b1))),
            ViralRecord("other_b", seq=_mutate_close(rng, b1_s, 0.015), features=_feats("Segment 2", 45, 45 + len(orf_b1))),
        ]

    for with_seg in (True, False):
        recs = _build_cohort(with_segment=with_seg)
        groups = assign_segments(recs, mafft_bin=mafft)
        got = {frozenset(r.id for r in grp) for _, grp, _ in groups}
        assert got == {
            frozenset({"sub1_a", "sub1_b", "sub2_a", "sub2_b"}),
            frozenset({"other_a", "other_b"}),
        }, (with_seg, got)


def test_r06_transitive_connected_component_and_explicit_ref_isolation() -> None:
    """Pass 3 merges transitive A-B-C components via union-find while never merging two explicit_references."""
    mafft = _mafft()
    rng = random.Random(20260602)

    u1, u2 = _rand_dna(rng, 40), _rand_dna(rng, 40)
    orf_a = _make_orf(rng, 420)  # 1260 nt
    # Divergent B (~65% NT from A, k13 < 0.06) and C (~65% NT from B, ~40% NT from A, k13 < 0.06)
    orf_b = _mutate_div_cds(rng, orf_a, syn_rate=0.72, nonsyn_rate=0.22, conserved_slice=(300, 420))
    orf_c = _mutate_div_cds(rng, orf_b, syn_rate=0.72, nonsyn_rate=0.22, conserved_slice=(750, 870))

    sa = u1 + orf_a + u2
    sb = _rand_dna(rng, 40) + orf_b + _rand_dna(rng, 40)
    sc = _rand_dna(rng, 40) + orf_c + _rand_dna(rng, 40)

    recs = [
        ViralRecord("clA_1", seq=sa, features=[FeatureSpan("source", 0, len(sa), 1, qualifiers={"segment": ["S"]})]),
        ViralRecord("clA_2", seq=_mutate_close(rng, sa, 0.015)),
        ViralRecord("clB_1", seq=sb, features=[FeatureSpan("source", 0, len(sb), 1, qualifiers={"segment": ["S"]})]),
        ViralRecord("clB_2", seq=_mutate_close(rng, sb, 0.015)),
        ViralRecord("clC_1", seq=sc, features=[FeatureSpan("source", 0, len(sc), 1, qualifiers={"segment": ["S"]})]),
        ViralRecord("clC_2", seq=_mutate_close(rng, sc, 0.015)),
    ]

    # Without explicit refs -> all 3 clusters merge transitively into 1
    merged = assign_segments(recs, mafft_bin=mafft)
    assert len(merged) == 1
    assert {r.id for r in merged[0][1]} == {"clA_1", "clA_2", "clB_1", "clB_2", "clC_1", "clC_2"}

    # With two distinct explicit_references (clA_1 and clC_1) -> NEVER merge both explicit refs (even transitively via B)!
    split_explicit = assign_segments(recs, explicit_references=[recs[0], recs[4]], mafft_bin=mafft)
    assert len(split_explicit) == 2
    exp_ids = {exp.id if exp else None for _, _, exp in split_explicit}
    assert exp_ids == {"clA_1", "clC_1"}


def test_r06_negative_controls_and_orphan_rejection() -> None:
    """Non-homologous segments (matching lengths, misleading /segment, length mismatch, contradictory /segment) never merge; orphans still raise."""
    mafft = _mafft()
    rng = random.Random(20260603)

    # 1. Matching lengths (1520 nt each) + MISLEADING identical /segment="4" on completely non-homologous ORFs -> must NOT merge
    u = _rand_dna(rng, 40)
    orf_x = _make_orf(rng, 480)
    orf_y = _make_orf(rng, 480)
    sx = u + orf_x + u
    sy = _rand_dna(rng, 40) + orf_y + _rand_dna(rng, 40)
    misleading_recs = [
        ViralRecord("x1", seq=sx, features=[FeatureSpan("source", 0, len(sx), 1, qualifiers={"segment": ["4"]})]),
        ViralRecord("x2", seq=_mutate_close(rng, sx, 0.01), features=[FeatureSpan("source", 0, len(sx), 1, qualifiers={"segment": ["4"]})]),
        ViralRecord("y1", seq=sy, features=[FeatureSpan("source", 0, len(sy), 1, qualifiers={"segment": ["4"]})]),
        ViralRecord("y2", seq=_mutate_close(rng, sy, 0.01), features=[FeatureSpan("source", 0, len(sy), 1, qualifiers={"segment": ["4"]})]),
    ]
    groups_mis = assign_segments(misleading_recs, mafft_bin=mafft)
    assert len(groups_mis) == 2
    assert {frozenset(r.id for r in grp) for _, grp, _ in groups_mis} == {
        frozenset({"x1", "x2"}),
        frozenset({"y1", "y2"}),
    }

    # 2. Length-incompatible (< 0.45) divergent cluster (~510 nt vs 1520 nt, ratio ~0.34 < 0.45) with matching /segment -> Pass 3 must NOT merge
    div_short_orf = _mutate_div_cds(rng, orf_x[:450], syn_rate=0.80, nonsyn_rate=0.15, conserved_slice=None)
    short_s = _rand_dna(rng, 30) + div_short_orf + _rand_dna(rng, 30)
    len_bad = [
        ViralRecord("long1", seq=sx, features=[FeatureSpan("source", 0, len(sx), 1, qualifiers={"segment": ["1"]})]),
        ViralRecord("long2", seq=_mutate_close(rng, sx, 0.01)),
        ViralRecord("short1", seq=short_s, features=[FeatureSpan("source", 0, len(short_s), 1, qualifiers={"segment": ["1"]})]),
        ViralRecord("short2", seq=_mutate_close(rng, short_s, 0.01)),
    ]
    groups_len = assign_segments(len_bad, mafft_bin=mafft)
    assert len(groups_len) == 2

    # 3. Contradictory /segment qualifiers with weak AA similarity (< 0.08) -> Pass 3 vetoes merge
    weak_div_orf = _mutate_div_cds(rng, orf_x, syn_rate=0.75, nonsyn_rate=0.45, conserved_slice=(400, 445))
    s_weak = _rand_dna(rng, 40) + weak_div_orf + _rand_dna(rng, 40)
    contra_recs = [
        ViralRecord("c1_a", seq=sx, features=[FeatureSpan("source", 0, len(sx), 1, qualifiers={"segment": ["1"]})]),
        ViralRecord("c1_b", seq=_mutate_close(rng, sx, 0.01)),
        ViralRecord("c2_a", seq=s_weak, features=[FeatureSpan("source", 0, len(s_weak), 1, qualifiers={"segment": ["2"]})]),
        ViralRecord("c2_b", seq=_mutate_close(rng, s_weak, 0.01)),
    ]
    groups_contra = assign_segments(contra_recs, mafft_bin=mafft)
    assert len(groups_contra) == 2

    # 4. Orphan singleton (even with matching /segment!) must still raise ValueError
    orphan = ViralRecord(
        "orphan_seg4",
        seq=_rand_dna(rng, 40) + _make_orf(rng, 480) + _rand_dna(rng, 40),
        features=[FeatureSpan("source", 0, 1520, 1, qualifiers={"segment": ["4"]})],
    )
    with pytest.raises(ValueError, match="orphan"):
        assign_segments(misleading_recs + [orphan], mafft_bin=mafft)


def test_r06_no_mafft_fallback_merges_strong_aa5_k11_and_separates_non_homologous() -> None:
    """When mafft_resolved is None, Pass 3 merges strong AA5/k11 homologs cleanly and never false-merges unrelated clusters."""
    rng = random.Random(20260604)
    u1, u2 = _rand_dna(rng, 40), _rand_dna(rng, 40)
    orf_a = _make_orf(rng, 450)
    # ~74% NT, >0.04 AA5 containment, >=8 shared 11-mers
    orf_a_div = _mutate_div_cds(rng, orf_a, syn_rate=0.55, nonsyn_rate=0.06, conserved_slice=(300, 650))
    orf_b = _make_orf(rng, 450)

    sa = u1 + orf_a + u2
    sa_div = _rand_dna(rng, 40) + orf_a_div + _rand_dna(rng, 40)
    sb = _rand_dna(rng, 40) + orf_b + _rand_dna(rng, 40)

    recs = [
        ViralRecord("a1", seq=sa),
        ViralRecord("a2", seq=_mutate_close(rng, sa, 0.01)),
        ViralRecord("ad1", seq=sa_div),
        ViralRecord("ad2", seq=_mutate_close(rng, sa_div, 0.01)),
        ViralRecord("b1", seq=sb),
        ViralRecord("b2", seq=_mutate_close(rng, sb, 0.01)),
    ]
    groups = assign_segments(recs, mafft_bin="/nonexistent_mafft_r06_fallback")
    assert {frozenset(r.id for r in grp) for _, grp, _ in groups} == {
        frozenset({"a1", "a2", "ad1", "ad2"}),
        frozenset({"b1", "b2"}),
    }
