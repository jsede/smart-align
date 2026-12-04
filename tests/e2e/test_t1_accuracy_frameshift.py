"""Tier 1 opaque-box E2E tests for Milestone 2 features (F6-F8: 15 tests)."""
from __future__ import annotations

import json
import random
from pathlib import Path
from typing import Dict

import pytest
from tests.e2e.helpers import (
    ParsedFeature,
    ParsedRecord,
    audit_codon_consistency,
    generate_dna,
    generate_four_case_frameshift_panel,
    generate_random_orf,
    generate_shifted_boundary_panel,
    generate_terminal_stop_panel,
    mutate_orf_synonymous,
    parse_fasta_independent,
    verify_geneious_zip,
    verify_lossless_fasta,
    verify_qc_tsv,
    write_fasta_file,
    write_genbank_file,
    write_gff3_file,
)

pytestmark = pytest.mark.m2


def _qc_status_map(qc_rows: Dict[tuple, Dict[str, str]]) -> Dict[tuple, str]:
    return {(rid, bname): row["status"] for (rid, bname), row in qc_rows.items()}


# ------------------------------------------------------------------------------
# F6 (Feature #7): 3-Tier Boundary Anchoring & --refine-boundaries (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f07_01_tier1_coordinate_overlap_across_differing_gene_names(tmp_path: Path, run_smart_align) -> None:
    """T1-F07-01: Tier 1 anchors own CDS by coordinate overlap despite differing gene names (S vs spike glycoprotein CDS)."""
    recs, _meta = generate_shifted_boundary_panel(random.Random(701))
    subset = recs[:2]  # ref ('S') + q_tier1 ('spike glycoprotein CDS', 12nt 5' + 6nt 3' shift)
    in_fa = write_fasta_file(tmp_path / "diff_names.fasta", [(r.id, r.seq) for r in subset])
    in_gff = write_gff3_file(
        tmp_path / "diff.gff3",
        {r.id: len(r.seq) for r in subset},
        {r.id: r.features for r in subset},
    )
    out_p = tmp_path / "out_tier1"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in subset}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "q_tier1"})
    cds_rows = [row for (rid, _b), row in qc_rows.items() if rid == "q_tier1" and row["status"] != "NON_CODING"]
    assert cds_rows and all(r["status"] == "INTACT" and int(r["internal_stops"]) == 0 for r in cds_rows)
    audits = audit_codon_consistency(subset, aln, Path(f"{out_p}.geneious"))
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f07_02_tier3_codon_snapped_3p_stop_jitter(tmp_path: Path, run_smart_align) -> None:
    """T1-F07-02: Tier 3 codon-snapped nt liftover snaps 3' boundary jitter on unannotated query."""
    recs, _meta = generate_shifted_boundary_panel(random.Random(702))
    subset = [recs[0], recs[2]]  # ref + q_tier3_3p (+4 nt jitter after stop)
    in_gb = write_genbank_file(tmp_path / "unann_q.gb", subset)
    out_p = tmp_path / "out_t3_3p"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in subset}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "q_tier3_3p"})
    q_cds = [row for (rid, _b), row in qc_rows.items() if rid == "q_tier3_3p" and row["status"] != "NON_CODING"]
    assert q_cds
    assert all(r["status"] in ("INTACT", "OVERRUN_TRIMMED") and int(r["frameshift_count"]) == 0 for r in q_cds)


def test_t1_f07_03_tier3_5p_start_codon_snap(tmp_path: Path, run_smart_align) -> None:
    """T1-F07-03: Tier 3 snaps shifted 5' start boundary cleanly onto in-frame ATG."""
    rng = random.Random(703)
    u5 = generate_dna(rng, 45)
    u3 = generate_dna(rng, 45)
    orf = generate_random_orf(rng, 50)
    # Query lacks 3 nt in 5' UTR right before ATG (shifting local liftover around start)
    q_orf = mutate_orf_synonymous(rng, orf, mut_rate=0.15)
    recs = [
        ParsedRecord("ref", "ref", "ref", u5 + orf + u3, [ParsedFeature("CDS", len(u5), len(u5) + len(orf), qualifiers={"gene": ["StartSnap"]})]),
        ParsedRecord("q_shift", "q_shift", "q_shift", u5[:-3] + "ATG" + q_orf[3:] + u3, []),
    ]
    in_gb = write_genbank_file(tmp_path / "start_shift.gb", recs)
    out_p = tmp_path / "out_start"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    cds_b = next(b for b in ga.consensus_blocks if "Codon" in b["type"])
    q_slice = aln["q_shift"][cds_b["min"] - 1 : cds_b["max"]].replace("-", "")
    assert q_slice.startswith("ATG"), f"Expected CDS slice to snap to ATG, got {q_slice[:12]}"


def test_t1_f07_04_refine_boundaries_second_pass_trims_overrun(tmp_path: Path, run_smart_align) -> None:
    """T1-F07-04: --refine-boundaries re-derives 3' end from aligned stop column and moves overrun to 3' UTR."""
    rng = random.Random(704)
    u5 = generate_dna(rng, 40)
    u3 = generate_dna(rng, 40)
    orf = generate_random_orf(rng, 50, stop_codon="TAA")
    # Unannotated query ends 2 codons (6 nt) earlier, so raw liftover overshoots stop by 6 nt
    q_orf = mutate_orf_synonymous(rng, orf[:-9], mut_rate=0.12) + "TAG" + "GACTCT"
    recs = [
        ParsedRecord("ref", "ref", "ref", u5 + orf + u3, [ParsedFeature("CDS", len(u5), len(u5) + len(orf), qualifiers={"gene": ["Refined"]})]),
        ParsedRecord("q_over", "q_over", "q_over", u5 + q_orf + u3, []),
    ]
    in_gb = write_genbank_file(tmp_path / "refine.gb", recs)
    out_p = tmp_path / "out_ref"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--refine-boundaries", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    for au in audits.values():
        assert au.consistent_pct == 100.0
        assert au.stop_column_ok is True


def test_t1_f07_05_miniprot_boundary_engine_on_divergent_query(
    tmp_path: Path, run_smart_align, ensure_tool
) -> None:
    """T1-F07-05: --boundary-engine miniprot transfers boundaries for 58%-nt / 100%-AA divergent query."""
    tool_info = ensure_tool("miniprot")
    recs, _meta = generate_shifted_boundary_panel(random.Random(705))
    subset = [recs[0], recs[3]]  # ref + q_divergent (450 bp, ~58% nt identity, 100% AA identity)
    in_fa = write_fasta_file(tmp_path / "div_cohort.fasta", [(r.id, r.seq) for r in subset])
    in_gff = write_gff3_file(
        tmp_path / "ref.gff3",
        {"ref": len(subset[0].seq)},
        {"ref": subset[0].features},
    )
    out_p = tmp_path / "out_mp"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align(
        [str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--boundary-engine", "miniprot", "--qc-tsv", str(qc_p)],
        prepend_path=tool_info["bin_dir"],
        env_overrides={"SMART_ALIGN_TOOL_SPY_LOG": str(tool_info["log_file"])},
    )
    assert proc.returncode == 0, proc.stderr

    calls = [json.loads(ln) for ln in tool_info["log_file"].read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert any(c["tool"] == "miniprot" for c in calls), "Expected miniprot binary to be invoked"

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in subset}, aln)
    audits = audit_codon_consistency(subset, aln, Path(f"{out_p}.geneious"))
    for au in audits.values():
        assert au.consistent_pct == 100.0
        assert au.unannotated_frame_ok is not False


# ------------------------------------------------------------------------------
# F7 (Feature #8): Terminal Stop Column Enforcement (H4) (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f08_01_variable_cterm_stops_aligned_in_final_column(tmp_path: Path, run_smart_align) -> None:
    """T1-F08-01: Variable C-terminal CDSs place TAA, TAG, TGA strictly in final dedicated stop column."""
    recs = generate_terminal_stop_panel(random.Random(801), genetic_code=1)[:3]
    in_gb = write_genbank_file(tmp_path / "var_cterm.gb", recs)
    out_p = tmp_path / "out_stops"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    for au in audits.values():
        assert au.consistent_pct == 100.0
        assert au.stop_column_ok is True


def test_t1_f08_02_mixed_stops_with_3p_partial_stopless_cds(tmp_path: Path, run_smart_align) -> None:
    """T1-F08-02: Complete sequences align stops in final column while 3'-partial gets --- in that column."""
    recs = generate_terminal_stop_panel(random.Random(802), genetic_code=1)  # includes seq4_partial
    in_gb = write_genbank_file(tmp_path / "partial_stop.gb", recs)
    out_p = tmp_path / "out_pstop"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    ga = verify_geneious_zip(Path(f"{out_p}.geneious"))
    cds_b = next(b for b in ga.consensus_blocks if "Codon" in b["type"])
    stop_col_start = cds_b["max"] - 3
    for rid in ("seq1", "seq2", "seq3"):
        assert aln[rid][stop_col_start : cds_b["max"]] in ("TAA", "TAG", "TGA")
    assert aln["seq4_partial"][stop_col_start : cds_b["max"]] == "---"


def test_t1_f08_03_low_complexity_repeat_does_not_drift_stop(tmp_path: Path, run_smart_align) -> None:
    """T1-F08-03: C-terminal Gly/Ser low-complexity repeat keeps terminal stop strictly in final column."""
    rng = random.Random(803)
    u5 = generate_dna(rng, 30)
    u3 = generate_dna(rng, 30)
    base = generate_random_orf(rng, 25, include_stop=False)
    repeat_unit = "GGTGGTTCTGGT"  # GGSG
    recs = []
    for idx, (rep_n, stp) in enumerate(((2, "TAA"), (5, "TAG"), (3, "TGA"))):
        orf = mutate_orf_synonymous(rng, base, mut_rate=0.1) + (repeat_unit * rep_n) + stp
        recs.append(
            ParsedRecord(
                f"rep_{idx+1}",
                f"rep_{idx+1}",
                "repeat",
                u5 + orf + u3,
                [ParsedFeature("CDS", len(u5), len(u5) + len(orf), qualifiers={"gene": ["RepStop"]})],
            )
        )
    in_gb = write_genbank_file(tmp_path / "repeat_stop.gb", recs)
    out_p = tmp_path / "out_repstop"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    for au in audits.values():
        assert au.consistent_pct == 100.0
        assert au.stop_column_ok is True


def test_t1_f08_04_terminal_stop_with_1nt_non_triplet_suffix(tmp_path: Path, run_smart_align) -> None:
    """T1-F08-04: Terminal stop plus 1-nt trailing suffix preserves stop column and lossless invariant."""
    rng = random.Random(804)
    u5 = generate_dna(rng, 25)
    u3 = generate_dna(rng, 25)
    base = generate_random_orf(rng, 25, include_stop=False)
    recs = [
        ParsedRecord("s1", "s1", "s1", u5 + base + "TAA" + "A" + u3, [ParsedFeature("CDS", len(u5), len(u5) + len(base) + 4, qualifiers={"gene": ["SfxStop"]})]),
        ParsedRecord("s2", "s2", "s2", u5 + mutate_orf_synonymous(rng, base, 0.15) + "GGATAG" + "C" + u3, [ParsedFeature("CDS", len(u5), len(u5) + len(base) + 7, qualifiers={"gene": ["SfxStop"]})]),
    ]
    in_gb = write_genbank_file(tmp_path / "stop_sfx.gb", recs)
    out_p = tmp_path / "out_sfx"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    assert audits
    for au in audits.values():
        assert au.consistent_pct == 100.0
        assert au.stop_column_ok is True


def test_t1_f08_05_genetic_code_4_tga_is_tryptophan(tmp_path: Path, run_smart_align) -> None:
    """T1-F08-05: -g 4 treats internal TGA as W (not stop) while aligning TAA/TAG terminal stops."""
    recs = generate_terminal_stop_panel(random.Random(805), genetic_code=4)[:3]
    in_gb = write_genbank_file(tmp_path / "tgacode.gb", recs)
    out_p = tmp_path / "out_g4"
    qc_p = tmp_path / "qc_g4.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "-g", "4", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"seq1", "seq2", "seq3"})
    for (rid, _b), row in qc_rows.items():
        if row["status"] != "NON_CODING":
            assert int(row["internal_stops"]) == 0, f"False internal stop under -g 4 for {rid}: {row}"
            assert row["status"] == "INTACT"
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), genetic_code=4, check_stop_column=True)
    for au in audits.values():
        assert au.consistent_pct == 100.0
        assert au.stop_column_ok is True


# ------------------------------------------------------------------------------
# F8 (Feature #9): 4-Case Frameshift Engine & QC TSV (H1, R4) (5 cases)
# ------------------------------------------------------------------------------


def test_t1_f09_01_case1_boundary_overrun_trimmed(tmp_path: Path, run_smart_align) -> None:
    """T1-F09-01: Case 1 boundary overrun trims at true stop without false frameshift rescue."""
    panel = generate_four_case_frameshift_panel(random.Random(901))
    subset = [panel[0], panel[1], panel[2]]  # ref, intact, case1_overrun
    in_gb = write_genbank_file(tmp_path / "overrun.gb", subset)
    out_p = tmp_path / "out_c1"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in subset}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "case1_overrun"})
    c1_rows = [row for (rid, _b), row in qc_rows.items() if rid == "case1_overrun" and row["status"] != "NON_CODING"]
    assert c1_rows
    assert all(r["status"] in ("OVERRUN_TRIMMED", "INTACT") and int(r["frameshift_count"]) == 0 for r in c1_rows)
    audits = audit_codon_consistency(subset, aln, Path(f"{out_p}.geneious"))
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f09_02_case2_premature_stop_kept_codon_aligned(tmp_path: Path, run_smart_align) -> None:
    """T1-F09-02: Case 2 genuine premature stop stays codon-aligned and reports PREMATURE_STOP."""
    panel = generate_four_case_frameshift_panel(random.Random(902))
    subset = [panel[0], panel[1], panel[3]]  # ref, intact, case2_premature
    in_gb = write_genbank_file(tmp_path / "premature.gb", subset)
    out_p = tmp_path / "out_c2"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in subset}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "case2_premature"})
    c2_rows = [row for (rid, _b), row in qc_rows.items() if rid == "case2_premature" and row["status"] != "NON_CODING"]
    assert c2_rows and any(r["status"] == "PREMATURE_STOP" and int(r["internal_stops"]) >= 1 for r in c2_rows)
    audits = audit_codon_consistency(subset, aln, Path(f"{out_p}.geneious"))
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f09_03_case3_homopolymer_indel_builtin_repair(tmp_path: Path, run_smart_align) -> None:
    """T1-F09-03: Case 3 true 1-bp deletion repaired cleanly by builtin frameshift engine."""
    panel = generate_four_case_frameshift_panel(random.Random(903))
    subset = [panel[0], panel[1], panel[4]]  # ref, intact, case3_indel
    in_gb = write_genbank_file(tmp_path / "fs_indel.gb", subset)
    out_p = tmp_path / "out_c3"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--frameshift-backend", "builtin", "--qc-tsv", str(qc_p)]
    )
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in subset}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "case3_indel"})
    c3_rows = [row for (rid, _b), row in qc_rows.items() if rid == "case3_indel" and row["status"] != "NON_CODING"]
    assert c3_rows and any(r["status"] == "FRAMESHIFT" and int(r["frameshift_count"]) >= 1 for r in c3_rows)

    audits = audit_codon_consistency(
        subset,
        aln,
        Path(f"{out_p}.geneious"),
        qc_statuses=_qc_status_map(qc_rows),
        exclude_statuses=frozenset({"ABSENT", "DEGRADED", "FRAMESHIFT"}),
    )
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f09_04_case4_absent_or_degraded_locus(tmp_path: Path, run_smart_align) -> None:
    """T1-F09-04: Case 4 deleted/non-coding locus flagged ABSENT/DEGRADED without corrupting intact records."""
    panel = generate_four_case_frameshift_panel(random.Random(904))
    subset = [panel[0], panel[1], panel[5]]  # ref, intact, case4_absent
    in_gb = write_genbank_file(tmp_path / "absent_orf.gb", subset)
    out_p = tmp_path / "out_c4"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in subset}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "case4_absent"})
    c4_rows = [row for (rid, _b), row in qc_rows.items() if rid == "case4_absent" and row["status"] != "NON_CODING"]
    assert c4_rows and any(r["status"] in ("ABSENT", "DEGRADED") for r in c4_rows)

    audits = audit_codon_consistency(
        subset,
        aln,
        Path(f"{out_p}.geneious"),
        qc_statuses=_qc_status_map(qc_rows),
        exclude_statuses=frozenset({"ABSENT", "DEGRADED"}),
    )
    for au in audits.values():
        assert au.consistent_pct == 100.0


def test_t1_f09_05_macse_backend_and_qc_tsv_schema_high_n(
    tmp_path: Path, run_smart_align, ensure_tool
) -> None:
    """T1-F09-05: --frameshift-backend macse invokes macse and emits full --qc-tsv with HIGH_N flag."""
    tool_info = ensure_tool("macse")
    panel = generate_four_case_frameshift_panel(random.Random(905))
    subset = [panel[0], panel[1], panel[4], panel[6]]  # ref, intact, case3_indel, case_high_n
    in_gb = write_genbank_file(tmp_path / "macse_in.gb", subset)
    out_p = tmp_path / "out_macse"
    qc_p = tmp_path / "qc_full.tsv"

    proc = run_smart_align(
        [str(in_gb), "-o", str(out_p), "--frameshift-backend", "macse", "--qc-tsv", str(qc_p)],
        prepend_path=tool_info["bin_dir"],
        env_overrides={"SMART_ALIGN_TOOL_SPY_LOG": str(tool_info["log_file"])},
    )
    assert proc.returncode == 0, proc.stderr

    calls = [json.loads(ln) for ln in tool_info["log_file"].read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert any(c["tool"] == "macse" for c in calls), "Expected macse binary to be invoked"

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in subset}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "case3_indel", "case_high_n"})
    high_n_rows = [row for (rid, _b), row in qc_rows.items() if rid == "case_high_n" and row["status"] != "NON_CODING"]
    assert high_n_rows
    assert any(float(r["pct_n"]) >= 20.0 and r["outlier_flags"].strip() not in ("", "NONE") for r in high_n_rows)
