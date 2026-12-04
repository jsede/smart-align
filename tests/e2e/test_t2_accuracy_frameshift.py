"""Tier 2 opaque-box boundary, error & corner-case E2E tests for Milestone 2 (F6-F8: 15 tests)."""
from __future__ import annotations

import random
import shutil
from pathlib import Path
from typing import Dict, Sequence

import pytest
from tests.e2e.conftest import build_path_without
from tests.e2e.helpers import (
    SAFE_3FRAME_CODONS,
    ParsedFeature,
    ParsedRecord,
    audit_codon_consistency,
    generate_dna,
    generate_four_case_frameshift_panel,
    generate_random_orf,
    generate_shifted_boundary_panel,
    mutate_orf_synonymous,
    parse_fasta_independent,
    verify_geneious_zip,
    verify_lossless_fasta,
    verify_qc_tsv,
    write_genbank_file,
)

pytestmark = pytest.mark.m2


def _isolated_path_without(excluded_tools: Sequence[str], work_dir: Path) -> str:
    """Wrap build_path_without and add POSIX utilities required by Homebrew mafft."""
    iso_bin = build_path_without(excluded_tools, work_dir, include_real_mafft=True)
    excluded = set(excluded_tools)
    for extra in (
        "dirname",
        "basename",
        "grep",
        "expr",
        "head",
        "tail",
        "cut",
        "wc",
        "sort",
        "uniq",
        "mv",
        "cp",
        "mkdir",
        "printf",
    ):
        if extra in excluded:
            continue
        found = shutil.which(extra)
        if found and not (iso_bin / extra).exists():
            (iso_bin / extra).symlink_to(found)
    return str(iso_bin)


def _qc_status_map(qc_rows: Dict[tuple, Dict[str, str]]) -> Dict[tuple, str]:
    return {(rid, bname): row["status"] for (rid, bname), row in qc_rows.items()}


# ------------------------------------------------------------------------------
# F6 (Feature #7): 3-Tier Boundary Anchoring & --refine-boundaries Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f07_01_miniprot_missing_from_path_fails_loudly(tmp_path: Path, run_smart_align) -> None:
    """T2-F07-01: Explicit --boundary-engine miniprot fails loudly when miniprot is absent from PATH."""
    rng = random.Random(2701)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    orf = generate_random_orf(rng, 30)
    recs = [
        ParsedRecord("ref", "ref", "ref", u5 + orf + u3, [ParsedFeature("CDS", 30, 120, qualifiers={"gene": ["G1"]})]),
        ParsedRecord("q1", "q1", "q1", u5 + mutate_orf_synonymous(rng, orf, mut_rate=0.2) + u3, []),
    ]
    in_gb = write_genbank_file(tmp_path / "mini.gb", recs)
    iso_path = _isolated_path_without(["miniprot"], tmp_path)
    assert shutil.which("miniprot", path=iso_path) is None

    proc = run_smart_align(
        [str(in_gb), "-o", str(tmp_path / "out_mini"), "--boundary-engine", "miniprot"],
        env_overrides={"PATH": iso_path},
    )
    assert proc.returncode != 0
    assert "miniprot" in (proc.stderr + proc.stdout).lower()


def test_t2_f07_02_boundary_engine_auto_falls_back_without_miniprot(tmp_path: Path, run_smart_align) -> None:
    """T2-F07-02: --boundary-engine auto silently falls back to Tier 1 / Tier 3 when miniprot is absent."""
    panel, _meta = generate_shifted_boundary_panel(random.Random(2702))
    subset = panel[:3]  # ref, q_tier1, q_tier3_3p
    in_gb = write_genbank_file(tmp_path / "auto_fb.gb", subset)
    out_p = tmp_path / "out_auto"
    qc_p = tmp_path / "qc.tsv"
    iso_path = _isolated_path_without(["miniprot"], tmp_path)
    assert shutil.which("miniprot", path=iso_path) is None

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--boundary-engine", "auto", "--qc-tsv", str(qc_p)],
        env_overrides={"PATH": iso_path},
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in subset}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "q_tier1", "q_tier3_3p"})
    audits = audit_codon_consistency(subset, aln, Path(f"{out_p}.geneious"), qc_statuses=_qc_status_map(qc_rows))
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f07_03_abutting_cds_monotonic_clamping_on_5p_overlap_shift(tmp_path: Path, run_smart_align) -> None:
    """T2-F07-03: Abutting CDSs with 5' shift into previous CDS maintain monotonic lossless coordinates."""
    rng = random.Random(2703)
    u5 = generate_dna(rng, 30)
    u3 = generate_dna(rng, 30)
    orf1 = generate_random_orf(rng, 40, stop_codon="TAA")  # 120 bp
    orf2 = generate_random_orf(rng, 40, stop_codon="TAG")  # 120 bp
    # Create q_shift where Gene1 stays [30, 150) ending TAA, but Gene2 starts 10 nt earlier at 140
    q_orf1_prefix = mutate_orf_synonymous(rng, orf1[:-12], mut_rate=0.15)
    # 108 bp + "CCATGG" (6 bp: ATG at index +2 -> pos 140) + 6 bp safe + "TAA" => 123 bp?
    # Keep Gene1 = [30, 150) (120 bp) with "CCATGG" at [138, 144) so ATG starts at 140 = 150 - 10
    q_orf1 = q_orf1_prefix + "CCATGG" + "GCC" + "TAA"
    assert len(q_orf1) == 120
    q_orf2 = "ATG" + "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(42)) + "TAG"  # 132 bp: [140, 272)

    recs = [
        ParsedRecord(
            "ref",
            "ref",
            "ref",
            u5 + orf1 + orf2 + u3,
            [
                ParsedFeature("CDS", 30, 150, qualifiers={"gene": ["Gene1"]}),
                ParsedFeature("CDS", 150, 270, qualifiers={"gene": ["Gene2"]}),
            ],
        ),
        ParsedRecord(
            "q_shift",
            "q_shift",
            "q_shift",
            u5 + q_orf1 + q_orf2[10:] + u3,
            [
                ParsedFeature("CDS", 30, 150, qualifiers={"gene": ["Gene1"]}),
                ParsedFeature("CDS", 140, 272, qualifiers={"gene": ["Gene2"]}),
            ],
        ),
    ]
    in_gb = write_genbank_file(tmp_path / "abut_shift.gb", recs)
    out_p = tmp_path / "out_abut"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-r", "ref", "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    verify_qc_tsv(qc_p, expected_records={"ref", "q_shift"})
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert any("Gene1" in k for k in audits)
    for bname, au in audits.items():
        if "Gene1" in bname:
            assert au.consistent_pct == 100.0


def test_t2_f07_04_bounded_snap_window_when_no_start_or_stop_near(tmp_path: Path, run_smart_align) -> None:
    """T2-F07-04: Unannotated query with no start/stop near boundary stays bounded (no runaway UTR snap)."""
    rng = random.Random(2704)
    u5 = "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(17))[:50].replace("ATG", "ACG")
    u3 = "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(17))[:50]  # stop-free across all 3 frames
    orf = generate_random_orf(rng, 45, stop_codon="TAA")  # 135 bp
    q_body = mutate_orf_synonymous(rng, orf[3:-3], mut_rate=0.15, avoid_codons={"ATG"})
    q_no_snap_seq = u5 + "TTG" + q_body + "CAA" + u3
    q_ctrl_seq = u5 + mutate_orf_synonymous(rng, orf, mut_rate=0.15) + u3

    recs = [
        ParsedRecord("ref", "ref", "ref", u5 + orf + u3, [ParsedFeature("CDS", 50, 185, qualifiers={"gene": ["Bnd"]})]),
        ParsedRecord("q_ctrl", "q_ctrl", "q_ctrl", q_ctrl_seq, [ParsedFeature("CDS", 50, 185, qualifiers={"gene": ["Bnd"]})]),
        ParsedRecord("q_no_snap", "q_no_snap", "q_no_snap", q_no_snap_seq, []),
    ]
    in_gb = write_genbank_file(tmp_path / "bounded.gb", recs)
    out_p = tmp_path / "out_bnd"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    verify_qc_tsv(qc_p, expected_records={"ref", "q_ctrl", "q_no_snap"})
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    cds_b = next(b for b in ga.consensus_blocks if "Codon" in b["type"])
    q_slice_len = len(aln["q_no_snap"][cds_b["min"] - 1 : cds_b["max"]].replace("-", ""))
    assert 125 <= q_slice_len <= 145, f"Runaway boundary snap detected: len={q_slice_len}"


def test_t2_f07_05_refine_boundaries_idempotent_when_already_aligned(tmp_path: Path, run_smart_align) -> None:
    """T2-F07-05: --refine-boundaries is idempotent when initial boundaries already align stop columns."""
    rng = random.Random(2705)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    orf = generate_random_orf(rng, 50, stop_codon="TAA")
    recs = [
        ParsedRecord(
            f"r{i+1}",
            f"r{i+1}",
            f"r{i+1}",
            u5 + (orf if i == 0 else mutate_orf_synonymous(rng, orf, mut_rate=0.15)) + u3,
            [ParsedFeature("CDS", 30, 180, qualifiers={"gene": ["Idem"]})],
        )
        for i in range(3)
    ]
    in_gb = write_genbank_file(tmp_path / "idem.gb", recs)
    out_std = tmp_path / "out_std"
    out_ref = tmp_path / "out_ref"
    qc_p = tmp_path / "qc.tsv"

    p_std = run_smart_align([str(in_gb), "-o", str(out_std)])
    p_ref = run_smart_align([str(in_gb), "-o", str(out_ref), "--refine-boundaries", "--qc-tsv", str(qc_p)])
    assert p_std.returncode == 0, p_std.stderr
    assert p_ref.returncode == 0, p_ref.stderr

    aln_std = parse_fasta_independent(Path(f"{out_std}.fasta"))
    aln_ref = parse_fasta_independent(Path(f"{out_ref}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln_ref)
    assert aln_std == aln_ref
    audits = audit_codon_consistency(recs, aln_ref, Path(f"{out_ref}.geneious"), check_stop_column=True)
    assert audits and all(au.consistent_pct == 100.0 and au.stop_column_ok for au in audits.values())


# ------------------------------------------------------------------------------
# F7 (Feature #8): Terminal Stop Column Enforcement Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f08_01_internal_premature_stop_and_terminal_stop(tmp_path: Path, run_smart_align) -> None:
    """T2-F08-01: Internal premature stop remains interior while terminal stop occupies forced final column."""
    rng = random.Random(2801)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    orf = generate_random_orf(rng, 50, stop_codon="TAA")
    prem_orf = orf[:60] + "TAG" + orf[63:]
    recs = [
        ParsedRecord("ref", "ref", "ref", u5 + orf + u3, [ParsedFeature("CDS", 30, 180, qualifiers={"gene": ["PStop"]})]),
        ParsedRecord(
            "intact",
            "intact",
            "intact",
            u5 + mutate_orf_synonymous(rng, orf, mut_rate=0.15) + u3,
            [ParsedFeature("CDS", 30, 180, qualifiers={"gene": ["PStop"]})],
        ),
        ParsedRecord(
            "prem_term",
            "prem_term",
            "prem_term",
            u5 + prem_orf + u3,
            [ParsedFeature("CDS", 30, 180, qualifiers={"gene": ["PStop"]})],
        ),
    ]
    in_gb = write_genbank_file(tmp_path / "prem_term.gb", recs)
    out_p = tmp_path / "out_pt"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "prem_term"})
    prem_row = next(r for (rid, _b), r in qc_rows.items() if rid == "prem_term" and r["status"] != "NON_CODING")
    assert prem_row["status"] == "PREMATURE_STOP"
    assert int(prem_row["internal_stops"]) == 1
    audits = audit_codon_consistency(
        recs, aln, Path(f"{out_p}.geneious"), qc_statuses=_qc_status_map(qc_rows), check_stop_column=True
    )
    assert audits and all(au.consistent_pct == 100.0 and au.stop_column_ok for au in audits.values())


def test_t2_f08_02_no_terminal_stop_in_any_sequence_no_dummy_col(tmp_path: Path, run_smart_align) -> None:
    """T2-F08-02: CDS block where no sequence has a terminal stop emits no dummy trailing stop column."""
    rng = random.Random(2802)
    u5 = generate_dna(rng, 30)
    u3 = "GGT" + generate_dna(rng, 27)  # non-stop codon immediately after partial CDS
    orf = generate_random_orf(rng, 40, include_stop=False)  # 120 bp
    recs = [
        ParsedRecord(
            f"nostop_{i+1}",
            f"nostop_{i+1}",
            f"nostop_{i+1}",
            u5 + (orf if i == 0 else mutate_orf_synonymous(rng, orf, mut_rate=0.15)) + u3,
            [ParsedFeature("CDS", 30, 150, is_partial_end=True, qualifiers={"gene": ["PartCDS"]})],
        )
        for i in range(3)
    ]
    in_gb = write_genbank_file(tmp_path / "nostop.gb", recs)
    out_p = tmp_path / "out_ns"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    cds_b = next(b for b in ga.consensus_blocks if "Codon" in b["type"])
    assert (cds_b["max"] - cds_b["min"] + 1) == 120
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=False)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f08_03_single_stop_codon_only_cds(tmp_path: Path, run_smart_align) -> None:
    """T2-F08-03: Single-stop-codon CDS (3 nt) aligns cleanly without empty-protein MAFFT crash."""
    rng = random.Random(2803)
    u5 = generate_dna(rng, 30)
    igr = generate_dna(rng, 57)
    u3 = generate_dna(rng, 30)
    orf2 = generate_random_orf(rng, 25, stop_codon="TAA")
    recs = [
        ParsedRecord(
            "s1",
            "s1",
            "s1",
            u5 + "TAA" + igr + orf2 + u3,
            [
                ParsedFeature("CDS", 30, 33, qualifiers={"gene": ["TinyStop"]}),
                ParsedFeature("CDS", 90, 165, qualifiers={"gene": ["Main2"]}),
            ],
        ),
        ParsedRecord(
            "s2",
            "s2",
            "s2",
            u5 + "TAG" + igr + mutate_orf_synonymous(rng, orf2, mut_rate=0.15) + u3,
            [
                ParsedFeature("CDS", 30, 33, qualifiers={"gene": ["TinyStop"]}),
                ParsedFeature("CDS", 90, 165, qualifiers={"gene": ["Main2"]}),
            ],
        ),
    ]
    in_gb = write_genbank_file(tmp_path / "tinystop.gb", recs)
    out_p = tmp_path / "out_ts"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    assert "TAA" in aln["s1"].replace("-", "") and "TAG" in aln["s2"].replace("-", "")
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    assert any("Codon" in b["type"] for b in ga.consensus_blocks)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    main2_audits = [au for bname, au in audits.items() if "Main2" in bname]
    assert main2_audits and all(au.consistent_pct == 100.0 and au.stop_column_ok is True for au in main2_audits)
    assert all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f08_04_ambiguous_tar_terminal_stop_codon(tmp_path: Path, run_smart_align) -> None:
    """T2-F08-04: Ambiguous TAR terminal stop aligns into final forced stop column alongside TAA/TAG."""
    rng = random.Random(2804)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    base = generate_random_orf(rng, 25, include_stop=False)
    orf1 = base + "TAA"
    orf2 = mutate_orf_synonymous(rng, base, mut_rate=0.12) + "GCTGCT" + "TAG"
    orf3 = mutate_orf_synonymous(rng, base, mut_rate=0.12) + "GCT" + "TAR"
    recs = [
        ParsedRecord("s1", "s1", "s1", u5 + orf1 + u3, [ParsedFeature("CDS", 30, 30 + len(orf1), qualifiers={"gene": ["TarStop"]})]),
        ParsedRecord("s2", "s2", "s2", u5 + orf2 + u3, [ParsedFeature("CDS", 30, 30 + len(orf2), qualifiers={"gene": ["TarStop"]})]),
        ParsedRecord("s3_tar", "s3_tar", "s3_tar", u5 + orf3 + u3, [ParsedFeature("CDS", 30, 30 + len(orf3), qualifiers={"gene": ["TarStop"]})]),
    ]
    in_gb = write_genbank_file(tmp_path / "tar.gb", recs)
    out_p = tmp_path / "out_tar"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    cds_b = next(b for b in ga.consensus_blocks if "Codon" in b["type"])
    s0, s1 = cds_b["min"] - 1, cds_b["max"]
    assert aln["s1"][s1 - 3 : s1].upper() == "TAA"
    assert aln["s2"][s1 - 3 : s1].upper() == "TAG"
    assert aln["s3_tar"][s1 - 3 : s1].upper() == "TAR"
    assert (s1 - s0) % 3 == 0
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=False)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f08_05_trailing_non_triplet_bases_after_terminal_stop(tmp_path: Path, run_smart_align) -> None:
    """T2-F08-05: Trailing non-triplet bases after terminal stop inside oversized CDS slice remain lossless."""
    rng = random.Random(2805)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    base = generate_random_orf(rng, 30, include_stop=False)
    orf1 = base + "TAA" + "AC"
    orf2 = mutate_orf_synonymous(rng, base, mut_rate=0.12) + "GCT" + "TAG" + "G"
    recs = [
        ParsedRecord("s1", "s1", "s1", u5 + orf1 + u3, [ParsedFeature("CDS", 30, 30 + len(orf1), qualifiers={"gene": ["TailCDS"]})]),
        ParsedRecord("s2", "s2", "s2", u5 + orf2 + u3, [ParsedFeature("CDS", 30, 30 + len(orf2), qualifiers={"gene": ["TailCDS"]})]),
    ]
    in_gb = write_genbank_file(tmp_path / "tail_sfx.gb", recs)
    out_p = tmp_path / "out_sfx"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    assert audits and all(au.consistent_pct == 100.0 and au.stop_column_ok for au in audits.values())


# ------------------------------------------------------------------------------
# F8 (Feature #9): 4-Case Frameshift Engine & QC TSV Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f09_01_macse_missing_from_path_fails_loudly(tmp_path: Path, run_smart_align) -> None:
    """T2-F09-01: Explicit --frameshift-backend macse fails loudly when macse is absent from PATH."""
    panel = generate_four_case_frameshift_panel(random.Random(2901))
    subset = [panel[0], panel[1], panel[4]]  # ref, intact, case3_indel
    in_gb = write_genbank_file(tmp_path / "macse.gb", subset)
    iso_path = _isolated_path_without(["macse"], tmp_path)
    assert shutil.which("macse", path=iso_path) is None

    proc = run_smart_align(
        [str(in_gb), "-o", str(tmp_path / "out_macse"), "--frameshift-backend", "macse"],
        env_overrides={"PATH": iso_path},
    )
    assert proc.returncode != 0
    assert "macse" in (proc.stderr + proc.stdout).lower()


def test_t2_f09_02_short_18bp_cds_overrun_does_not_jump_to_wrong_frame(tmp_path: Path, run_smart_align) -> None:
    """T2-F09-02: Short 18-bp CDS with 3' overrun does not jump into stop-free wrong reading frames."""
    rng = random.Random(2902)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    # 18 bp (6 codons): ATG GCT TGC AAG TTC TAA
    # Overrun variant: ATG GCT TGC AAG TGA GCT (frame 0 has TGA at codon 4 + 3nt GCT; frames +1/+2 are stop-free!)
    ref_orf = "ATGGCTTGCAAGTTCTAA"
    q_overrun = "ATGGCTTGCAAGTGAGCT"
    recs = [
        ParsedRecord("ref", "ref", "ref", u5 + ref_orf + u3, [ParsedFeature("CDS", 30, 48, qualifiers={"gene": ["Short18"]})]),
        ParsedRecord("intact", "intact", "intact", u5 + "ATGGCATGTAAATTTTAA" + u3, [ParsedFeature("CDS", 30, 48, qualifiers={"gene": ["Short18"]})]),
        ParsedRecord("q_overrun", "q_overrun", "q_overrun", u5 + q_overrun + u3, []),
    ]
    in_gb = write_genbank_file(tmp_path / "short18.gb", recs)
    out_p = tmp_path / "out_s18"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "q_overrun"})
    q_row = next(r for (rid, _b), r in qc_rows.items() if rid == "q_overrun" and r["status"] != "NON_CODING")
    assert q_row["status"] in ("OVERRUN_TRIMMED", "INTACT")
    assert int(q_row["frameshift_count"]) == 0
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    cds_blocks = [b for b in ga.consensus_blocks if "Codon" in b["type"]]
    assert cds_blocks
    cds_b = next(
        (b for b in cds_blocks if "Short18" in b["qualifiers"].get("block_name", "") or "Short18" in b["description"]),
        cds_blocks[0],
    )
    s, e = cds_b["min"] - 1, cds_b["max"]
    if q_row["status"] == "INTACT":
        assert aln["q_overrun"][s:e].replace("-", "").upper() == "ATGGCTTGCAAGTGA"
        coding_end = e
    else:
        assert aln["q_overrun"][s:e].replace("-", "").upper() == "ATGGCTTGCAAGTGAGCT"
        assert aln["q_overrun"][e - 3 : e].upper() == "GCT"
        assert aln["ref"][e - 3 : e] == "---"
        assert aln["q_overrun"][s : e - 3].replace("-", "").upper() == "ATGGCTTGCAAGTGA"
        coding_end = e - 3
    assert (coding_end - s) % 3 == 0
    ref_first_cols = [i for i in range(s, coding_end) if aln["ref"][i] != "-"][:3]
    q_first_cols = [i for i in range(s, coding_end) if aln["q_overrun"][i] != "-"][:3]
    assert len(q_first_cols) == 3 and q_first_cols == ref_first_cols
    assert "".join(aln["q_overrun"][i] for i in q_first_cols).upper() == "ATG"
    assert all(
        aln["q_overrun"][i : i + 3] == "---" or "-" not in aln["q_overrun"][i : i + 3]
        for i in range(s, coding_end, 3)
    )
    audits = audit_codon_consistency(
        recs[:2],
        {k: v for k, v in aln.items() if k in ("ref", "intact")},
        Path(f"{out_p}.geneious"),
        exclude_statuses=frozenset({"ABSENT", "DEGRADED"}),
    )
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f09_03_50pct_n_with_stops_flagged_degraded_and_high_n(tmp_path: Path, run_smart_align) -> None:
    """T2-F09-03: 50% N sequence with stops is flagged DEGRADED and outlier_flags in QC TSV."""
    panel = generate_four_case_frameshift_panel(random.Random(2903))
    ref_rec, intact_rec = panel[0], panel[1]
    base_orf = ref_rec.seq[45:-45]
    n_chars = list(base_orf)
    for k in range(30, 150):  # 120 / 240 = 50.0% N
        n_chars[k] = "N"
    n_chars[180:183] = list("TAA")
    q_50n = ParsedRecord(
        "q_50n",
        "q_50n",
        "50% N sequence",
        ref_rec.seq[:45] + "".join(n_chars) + ref_rec.seq[-45:],
        [ParsedFeature("CDS", 45, 45 + len(base_orf), qualifiers={"gene": ["TestCDS"]})],
    )
    recs = [ref_rec, intact_rec, q_50n]
    in_gb = write_genbank_file(tmp_path / "high_n50.gb", recs)
    out_p = tmp_path / "out_n50"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "q_50n"})
    n_row = next(r for (rid, _b), r in qc_rows.items() if rid == "q_50n" and r["status"] != "NON_CODING")
    assert n_row["status"] == "DEGRADED"
    assert float(n_row["pct_n"]) >= 45.0
    assert n_row["outlier_flags"].strip() not in ("", "NONE", "none")
    audits = audit_codon_consistency(
        recs,
        aln,
        Path(f"{out_p}.geneious"),
        qc_statuses=_qc_status_map(qc_rows),
        exclude_statuses=frozenset({"ABSENT", "DEGRADED"}),
    )
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f09_04_double_frameshift_ins_and_del_in_same_sequence(tmp_path: Path, run_smart_align) -> None:
    """T2-F09-04: Sequence with both +1 insertion and -1 deletion (net 0 length) is repaired cleanly."""
    rng = random.Random(2904)
    u5, u3 = generate_dna(rng, 45), generate_dna(rng, 45)
    orf = generate_random_orf(rng, 90, include_stop=True)  # 270 bp
    # Inject AAAAAA at codon 25 [75:81] and TTTTTC at codon 55 [165:171]
    orf = orf[:75] + "AAAAAA" + orf[81:165] + "TTTTTC" + orf[171:]
    fs_orf = orf[:75] + "AAAAAAA" + orf[81:165] + "TTTTC" + orf[171:]
    assert len(fs_orf) == len(orf)

    recs = [
        ParsedRecord("ref", "ref", "ref", u5 + orf + u3, [ParsedFeature("CDS", 45, 45 + len(orf), qualifiers={"gene": ["DoubleFS"]})]),
        ParsedRecord(
            "intact",
            "intact",
            "intact",
            u5 + mutate_orf_synonymous(rng, orf, mut_rate=0.12) + u3,
            [ParsedFeature("CDS", 45, 45 + len(orf), qualifiers={"gene": ["DoubleFS"]})],
        ),
        ParsedRecord("fs_double", "fs_double", "fs_double", u5 + fs_orf + u3, []),
    ]
    in_gb = write_genbank_file(tmp_path / "double_fs.gb", recs)
    out_p = tmp_path / "out_dfs"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--frameshift-backend", "builtin", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "fs_double"})
    fs_row = next(r for (rid, _b), r in qc_rows.items() if rid == "fs_double" and r["status"] != "NON_CODING")
    assert fs_row["status"] == "FRAMESHIFT"
    assert int(fs_row["frameshift_count"]) >= 2
    audits = audit_codon_consistency(
        recs,
        aln,
        Path(f"{out_p}.geneious"),
        qc_statuses=_qc_status_map(qc_rows),
        exclude_statuses=frozenset({"ABSENT", "DEGRADED", "FRAMESHIFT"}),
    )
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f09_05_empty_slice_absent_accessory_gene(tmp_path: Path, run_smart_align) -> None:
    """T2-F09-05: Query lacking accessory ORF yields empty gap slice and ABSENT status in QC TSV."""
    rng = random.Random(2905)
    u5, sp1, sp2, u3 = generate_dna(rng, 30), generate_dna(rng, 30), generate_dna(rng, 30), generate_dna(rng, 30)
    core1 = generate_random_orf(rng, 40)
    acc = generate_random_orf(rng, 45)
    core2 = generate_random_orf(rng, 40)

    def _make_full(rid: str, mutate: bool) -> ParsedRecord:
        c1 = mutate_orf_synonymous(rng, core1, 0.12) if mutate else core1
        ac = mutate_orf_synonymous(rng, acc, 0.12) if mutate else acc
        c2 = mutate_orf_synonymous(rng, core2, 0.12) if mutate else core2
        p1 = len(u5)
        pa = p1 + len(c1) + len(sp1)
        p2 = pa + len(ac) + len(sp2)
        return ParsedRecord(
            rid,
            rid,
            rid,
            u5 + c1 + sp1 + ac + sp2 + c2 + u3,
            [
                ParsedFeature("CDS", p1, p1 + len(c1), qualifiers={"gene": ["Core1"]}),
                ParsedFeature("CDS", pa, pa + len(ac), qualifiers={"gene": ["Accessory"]}),
                ParsedFeature("CDS", p2, p2 + len(c2), qualifiers={"gene": ["Core2"]}),
            ],
        )

    ref_rec = _make_full("ref", False)
    iso2_rec = _make_full("iso2", True)
    q_del = ParsedRecord(
        "q_deleted",
        "q_deleted",
        "q_deleted",
        u5 + mutate_orf_synonymous(rng, core1, 0.12) + generate_dna(rng, 10) + mutate_orf_synonymous(rng, core2, 0.12) + u3,
        [],
    )
    recs = [ref_rec, iso2_rec, q_del]
    in_gb = write_genbank_file(tmp_path / "absent_acc.gb", recs)
    out_p = tmp_path / "out_abs"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "iso2", "q_deleted"})
    abs_row = next(r for (rid, _b), r in qc_rows.items() if rid == "q_deleted" and "Accessory" in r["gene"])
    assert abs_row["status"] == "ABSENT"
    assert float(abs_row["completeness_pct"]) == 0.0

    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    acc_blk = next(b for b in ga.consensus_blocks if "Accessory" in b["qualifiers"].get("block_name", ""))
    assert set(aln["q_deleted"][acc_blk["min"] - 1 : acc_blk["max"]]) == {"-"}
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), qc_statuses=_qc_status_map(qc_rows))
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())
