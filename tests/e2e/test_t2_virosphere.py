"""Tier 2 opaque-box boundary, error & corner-case E2E tests for Milestone 3 (F9-F12: 20 tests)."""
from __future__ import annotations

import json
import random
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Set, Tuple

import pytest
from tests.e2e.helpers import (
    ParsedFeature,
    ParsedRecord,
    audit_codon_consistency,
    generate_ambisense_segmented_panel,
    generate_circular_bidirectional_panel,
    generate_dna,
    generate_minus_strand_panel,
    generate_random_orf,
    generate_spliced_gff3_panel,
    mutate_orf_synonymous,
    parse_fasta_independent,
    parse_genbank_independent,
    parse_gff3_independent,
    revcomp,
    transform_record_rc,
    verify_blocks_bed_and_tsv,
    verify_geneious_zip,
    verify_gff3_and_gbk,
    verify_lossless_fasta,
    verify_manifest_json,
    verify_qc_tsv,
    write_fasta_file,
    write_genbank_file,
    write_gff3_file,
)

pytestmark = pytest.mark.m3


def _transforms_from_qc(qc_rows: Dict[tuple, Dict[str, str]]) -> Dict[str, Dict[str, object]]:
    out: Dict[str, Dict[str, object]] = {}
    for (rid, _bname), row in qc_rows.items():
        if rid not in out:
            flipped = row["flipped"].strip().lower() in ("true", "1", "yes")
            rot = int(row["rotation_offset"])
            out[rid] = {"flipped": flipped, "rotation_offset": rot}
    return out


def _qc_status_map(qc_rows: Dict[tuple, Dict[str, str]]) -> Dict[tuple, str]:
    return {(rid, bname): row["status"] for (rid, bname), row in qc_rows.items()}


def _bio_order_circular_segs(
    segs: Sequence[Tuple[int, int, int, int]],
    strand: int,
    seq_len: Optional[int],
    is_circular_hint: bool = True,
) -> List[Tuple[int, int, int, int]]:
    """Order GFF3 CDS segments [(s0, e0, strand, phase), ...] in true 5'->3' coding order."""
    asc = sorted(segs, key=lambda x: (x[0], x[1]))
    if len(asc) <= 1:
        return asc
    is_wrapped = bool(is_circular_hint and seq_len and seq_len > 0 and asc[0][0] == 0 and asc[-1][1] == seq_len)
    if is_wrapped:
        max_gap_idx = max(range(len(asc) - 1), key=lambda i: asc[i + 1][0] - asc[i][1])
        plus_wrap = asc[max_gap_idx + 1 :] + asc[: max_gap_idx + 1]
        return list(reversed(plus_wrap)) if strand == -1 else plus_wrap
    return list(reversed(asc)) if strand == -1 else asc


def verify_gff3_and_gbk_circular_aware(
    gff3_path: Path,
    ungapped_gff3_path: Path,
    gbk_path: Path,
    aligned_seqs: Optional[Mapping[str, str]] = None,
    raw_seqs: Optional[Mapping[str, str]] = None,
    forbid_date: str = "28-OCT-2026",
    circular_seqids: Optional[Set[str]] = None,
) -> List[ParsedRecord]:
    """Circular-aware counterpart to helpers.verify_gff3_and_gbk handling unrotated origin-wrapped GFF3 rows."""
    for check_p, seq_map in ((gff3_path, aligned_seqs), (ungapped_gff3_path, raw_seqs)):
        lines = check_p.read_text(encoding="utf-8").splitlines()
        assert lines and lines[0].strip() == "##gff-version 3"
        regions: Dict[str, int] = {}
        seg_groups: Dict[Tuple[str, str], List[Tuple[int, int, int, int]]] = defaultdict(list)
        for line in lines:
            if not line.strip():
                continue
            if line.startswith("##FASTA"):
                break
            if line.startswith("##sequence-region"):
                toks = line.split()
                if len(toks) >= 4:
                    regions[toks[1]] = int(toks[3])
                continue
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            rid, s0, e0, strand_s, ph_s, attrs = cols[0], int(cols[3]) - 1, int(cols[4]), cols[6], cols[7], cols[8]
            if seq_map and rid in seq_map:
                assert 0 <= s0 < e0 <= len(seq_map[rid]), f"Out-of-bounds GFF3 [{s0},{e0}) for {rid}"
            elif rid in regions:
                assert 0 <= s0 < e0 <= regions[rid], f"Out-of-bounds GFF3 [{s0},{e0}) vs region {regions[rid]} for {rid}"
            if cols[2] != "CDS":
                continue
            assert ph_s in ("0", "1", "2"), f"Invalid CDS phase '{ph_s}' in {check_p.name}"
            strand = -1 if strand_s == "-" else 1
            id_m = re.search(r"(?:^|;)ID=([^;]+)", attrs)
            par_m = re.search(r"(?:^|;)Parent=([^;]+)", attrs)
            gkey = f"ID:{id_m.group(1)}" if id_m else (f"Parent:{par_m.group(1)}" if par_m else "")
            if gkey:
                seg_groups[(rid, gkey)].append((s0, e0, strand, int(ph_s)))

        if seq_map:
            for rid, rseq in seq_map.items():
                if rid in regions:
                    assert regions[rid] == len(rseq), f"Region length mismatch for {rid}"

        for (rid, fid), segs in seg_groups.items():
            if len(segs) <= 1:
                continue
            seq_len = regions.get(rid) or (len(seq_map[rid]) if seq_map and rid in seq_map else None)
            circ_hint = True if circular_seqids is None else (rid in circular_seqids)
            ordered = _bio_order_circular_segs(segs, segs[0][2], seq_len, is_circular_hint=circ_hint)
            expected_ph = ordered[0][3]
            for idx, (s0, e0, _st, ph) in enumerate(ordered):
                assert ph == expected_ph, (
                    f"Cumulative phase mismatch in {check_p.name} ({rid} {fid} seg {idx}): "
                    f"got {ph}, expected {expected_ph}"
                )
                seg_nt_len = len(seq_map[rid][s0:e0].replace("-", "")) if (seq_map and rid in seq_map) else (e0 - s0)
                expected_ph = (3 - ((seg_nt_len - expected_ph) % 3)) % 3

    gbk_text = gbk_path.read_text(encoding="utf-8")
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
                assert len(line) <= 80, f"GenBank FEATURES line >80 chars: {line}"

    gbk_recs = parse_genbank_independent(gbk_path)
    assert gbk_recs
    for rec in gbk_recs:
        ldate = rec.metadata.get("locus_date", "")
        assert re.match(r"^\d{2}-[A-Z]{3}-\d{4}$", ldate) and ldate != forbid_date
        for bad_hdr in ("ORGANISM", "AUTHORS", "TITLE", "JOURNAL"):
            assert bad_hdr not in rec.description
        if aligned_seqs and rec.id in aligned_seqs:
            assert rec.seq.upper() == aligned_seqs[rec.id].upper()
    return gbk_recs


# ------------------------------------------------------------------------------
# F9 (Feature #10): Minus-Strand CDS Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f10_01_minus_strand_1bp_deletion_frameshift(tmp_path: Path, run_smart_align) -> None:
    """T2-F10-01: Minus-strand CDS with 1-bp deletion frameshift is repaired in RC frame and RC'd back losslessly."""
    rng = random.Random(21001)
    u5, u3 = generate_dna(rng, 40), generate_dna(rng, 40)
    rev_orf = generate_random_orf(rng, 70)
    rev_orf = rev_orf[:75] + "AAAAAA" + rev_orf[81:]
    fs_orf = rev_orf[:75] + "AAAAA" + rev_orf[81:]

    recs = [
        ParsedRecord(
            "ref",
            "ref",
            "ref",
            u5 + revcomp(rev_orf) + u3,
            [ParsedFeature("CDS", 40, 40 + len(rev_orf), strand=-1, qualifiers={"gene": ["RevFS"]})],
        ),
        ParsedRecord(
            "intact",
            "intact",
            "intact",
            u5 + revcomp(mutate_orf_synonymous(rng, rev_orf, mut_rate=0.15)) + u3,
            [ParsedFeature("CDS", 40, 40 + len(rev_orf), strand=-1, qualifiers={"gene": ["RevFS"]})],
        ),
        ParsedRecord("rev_fs", "rev_fs", "rev_fs", u5 + revcomp(fs_orf) + u3, []),
    ]
    in_gb = write_genbank_file(tmp_path / "rev_fs.gb", recs)
    out_p = tmp_path / "out_rfs"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "rev_fs"})
    fs_row = next(r for (rid, _b), r in qc_rows.items() if rid == "rev_fs" and r["status"] != "NON_CODING")
    assert fs_row["status"] == "FRAMESHIFT"
    assert int(fs_row["frameshift_count"]) >= 1
    audits = audit_codon_consistency(
        recs,
        aln,
        Path(f"{out_p}.geneious"),
        qc_statuses=_qc_status_map(qc_rows),
        exclude_statuses=frozenset({"ABSENT", "DEGRADED", "FRAMESHIFT"}),
    )
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f10_02_minus_strand_premature_stop(tmp_path: Path, run_smart_align) -> None:
    """T2-F10-02: Minus-strand CDS with genuine premature stop stays codon-aligned in RC frame."""
    rng = random.Random(21002)
    u5, u3 = generate_dna(rng, 40), generate_dna(rng, 40)
    rev_orf = generate_random_orf(rng, 60)
    prem_orf = rev_orf[:60] + "TAG" + rev_orf[63:]
    recs = [
        ParsedRecord(
            "ref",
            "ref",
            "ref",
            u5 + revcomp(rev_orf) + u3,
            [ParsedFeature("CDS", 40, 40 + len(rev_orf), strand=-1, qualifiers={"gene": ["RevPrem"]})],
        ),
        ParsedRecord(
            "intact",
            "intact",
            "intact",
            u5 + revcomp(mutate_orf_synonymous(rng, rev_orf, mut_rate=0.15)) + u3,
            [ParsedFeature("CDS", 40, 40 + len(rev_orf), strand=-1, qualifiers={"gene": ["RevPrem"]})],
        ),
        ParsedRecord(
            "rev_prem",
            "rev_prem",
            "rev_prem",
            u5 + revcomp(prem_orf) + u3,
            [ParsedFeature("CDS", 40, 40 + len(prem_orf), strand=-1, qualifiers={"gene": ["RevPrem"]})],
        ),
    ]
    in_gb = write_genbank_file(tmp_path / "rev_prem.gb", recs)
    out_p = tmp_path / "out_rp"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "intact", "rev_prem"})
    prem_row = next(r for (rid, _b), r in qc_rows.items() if rid == "rev_prem" and r["status"] != "NON_CODING")
    assert prem_row["status"] == "PREMATURE_STOP"
    assert int(prem_row["internal_stops"]) >= 1
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), qc_statuses=_qc_status_map(qc_rows))
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f10_03_minus_strand_abutting_plus_strand_zero_gap(tmp_path: Path, run_smart_align) -> None:
    """T2-F10-03: Tail-to-tail abutting + and - strand CDSs (0-nt gap) align cleanly without off-by-1 errors."""
    rng = random.Random(21003)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    fwd_orf = generate_random_orf(rng, 40)
    rev_orf = generate_random_orf(rng, 40)
    recs: List[ParsedRecord] = []
    for i in range(3):
        f_seq = fwd_orf if i == 0 else mutate_orf_synonymous(rng, fwd_orf, mut_rate=0.18)
        r_seq = rev_orf if i == 0 else mutate_orf_synonymous(rng, rev_orf, mut_rate=0.18)
        seq = u5 + f_seq + revcomp(r_seq) + u3
        recs.append(
            ParsedRecord(
                f"abut_{i+1}",
                f"abut_{i+1}",
                f"abut_{i+1}",
                seq,
                [
                    ParsedFeature("CDS", 30, 150, strand=1, qualifiers={"gene": ["FwdTail"]}),
                    ParsedFeature("CDS", 150, 270, strand=-1, qualifiers={"gene": ["RevTail"]}),
                ],
            )
        )
    in_gb = write_genbank_file(tmp_path / "abut_opp.gb", recs)
    out_p = tmp_path / "out_ao"
    tsv_p = tmp_path / "b.tsv"
    bed_p = tmp_path / "b.bed"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--blocks-tsv", str(tsv_p), "--blocks-bed", str(bed_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    verify_geneious_zip(Path(f"{out_p}.geneious"), expected_minus_genes={"RevTail"})
    verify_blocks_bed_and_tsv(bed_p, tsv_p, len(next(iter(aln.values()))))
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert len(audits) == 2 and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f10_04_minus_strand_5p_partial_at_3p_genomic_boundary(tmp_path: Path, run_smart_align) -> None:
    """T2-F10-04: Minus-strand 5'-partial CDS (phase=1, < on end) aligns in RC frame cleanly."""
    rng = random.Random(21004)
    u5 = generate_dna(rng, 30)
    u3 = generate_dna(rng, 30)
    base_body = generate_random_orf(rng, 35, include_stop=True)[3:]  # 33 sense codons + TAA = 102 nt
    recs: List[ParsedRecord] = []
    for i in range(3):
        body = base_body if i == 0 else mutate_orf_synonymous(rng, base_body, mut_rate=0.15)
        coding_rc = revcomp("C" + body)  # 103 nt ("C" + 33*3 + "TAA"); RC starts with 1 partial base ("C", phase=1)
        recs.append(
            ParsedRecord(
                f"mpart_{i+1}",
                f"mpart_{i+1}",
                f"mpart_{i+1}",
                u5 + coding_rc + u3,
                [
                    ParsedFeature(
                        "CDS",
                        30,
                        30 + len(coding_rc),
                        strand=-1,
                        phase=1,
                        is_partial_end=True,
                        qualifiers={"gene": ["RevPart5"], "codon_start": ["2"]},
                    )
                ],
            )
        )
    in_gb = write_genbank_file(tmp_path / "rev_part.gb", recs)
    out_p = tmp_path / "out_rpart"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta(raw_seqs, aln)
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), check_stop_column=True)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f10_05_minus_strand_iupac_ambiguous_bases(tmp_path: Path, run_smart_align) -> None:
    """T2-F10-05: Minus-strand CDS with IUPAC ambiguous wobble bases complements and RC's back identically."""
    rng = random.Random(21005)
    u5, u3 = generate_dna(rng, 30), generate_dna(rng, 30)
    rev_orf = generate_random_orf(rng, 45)
    wobbles = ["GCR", "GGY", "CCS", "ACW", "CTM", "GTK", "TCN"]
    recs: List[ParsedRecord] = [
        ParsedRecord(
            "m_ref",
            "m_ref",
            "m_ref",
            u5 + revcomp(rev_orf) + u3,
            [ParsedFeature("CDS", 30, 30 + len(rev_orf), strand=-1, qualifiers={"gene": ["RevIUPAC"]})],
        )
    ]
    for i in (1, 2):
        mut = list(mutate_orf_synonymous(rng, rev_orf, mut_rate=0.15))
        for idx, wob in enumerate(wobbles):
            pos = 15 + idx * 6
            mut[pos : pos + 3] = list(wob)
        recs.append(
            ParsedRecord(
                f"m_iupac_{i}",
                f"m_iupac_{i}",
                f"m_iupac_{i}",
                u5 + revcomp("".join(mut)) + u3,
                [ParsedFeature("CDS", 30, 30 + len(rev_orf), strand=-1, qualifiers={"gene": ["RevIUPAC"]})],
            )
        )
    in_gb = write_genbank_file(tmp_path / "rev_iupac.gb", recs)
    out_p = tmp_path / "out_riup"

    proc = run_smart_align([str(in_gb), "-o", str(out_p)])
    assert proc.returncode == 0, proc.stderr

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"))
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


# ------------------------------------------------------------------------------
# F10 (Feature #11): Auto-Orientation Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f11_01_auto_orient_minus_strand_only_reference(tmp_path: Path, run_smart_align) -> None:
    """T2-F11-01: Reference with only - strand CDS still keeps ref unflipped and flips RC query contig."""
    recs = generate_minus_strand_panel(random.Random(21101), bidirectional=False, n_seqs=3)
    recs[2] = ParsedRecord(recs[2].id, recs[2].name, recs[2].description, revcomp(recs[2].seq), [])
    in_gb = write_genbank_file(tmp_path / "ao_minus_ref.gb", recs)
    out_p = tmp_path / "out_aom"
    qc_p = tmp_path / "qc.tsv"
    man_p = tmp_path / "m.json"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p), "--manifest", str(man_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    tf = _transforms_from_qc(qc_rows)
    assert tf["m_iso1"]["flipped"] is False
    assert tf["m_iso3"]["flipped"] is True
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    verify_manifest_json(man_p, expected_reference="m_iso1")
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f11_02_auto_orient_short_partial_rc_contig(tmp_path: Path, run_smart_align) -> None:
    """T2-F11-02: Short 35%-length partial contig in RC orientation is still detected and flipped."""
    rng = random.Random(21102)
    u5, igr, u3 = generate_dna(rng, 50), generate_dna(rng, 100), generate_dna(rng, 150)
    orf1 = generate_random_orf(rng, 200)  # 600 bp
    orf2 = generate_random_orf(rng, 200)  # 600 bp
    ref_seq = u5 + orf1 + igr + orf2 + u3  # 1500 bp
    q_fwd = u5 + mutate_orf_synonymous(rng, orf1, 0.12) + igr + mutate_orf_synonymous(rng, orf2, 0.12) + u3
    partial_fwd = (u5 + mutate_orf_synonymous(rng, orf1, 0.12) + igr + mutate_orf_synonymous(rng, orf2, 0.12) + u3)[50:575]
    recs = [
        ParsedRecord(
            "ref",
            "ref",
            "ref",
            ref_seq,
            [
                ParsedFeature("CDS", 50, 650, qualifiers={"gene": ["ORF1"]}),
                ParsedFeature("CDS", 750, 1350, qualifiers={"gene": ["ORF2"]}),
            ],
        ),
        ParsedRecord("q_fwd", "q_fwd", "q_fwd", q_fwd, []),
        ParsedRecord("q_partial_rc", "q_partial_rc", "q_partial_rc", revcomp(partial_fwd), []),
    ]
    in_gb = write_genbank_file(tmp_path / "partial_rc.gb", recs)
    out_p = tmp_path / "out_prc"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "q_fwd", "q_partial_rc"})
    tf = _transforms_from_qc(qc_rows)
    assert tf["ref"]["flipped"] is False
    assert tf["q_fwd"]["flipped"] is False
    assert tf["q_partial_rc"]["flipped"] is True
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)


def test_t2_f11_03_auto_orient_palindromic_repeat_and_30pct_n_rc(tmp_path: Path, run_smart_align) -> None:
    """T2-F11-03: Contig with 16-bp palindrome and ~30% N bases in RC orientation resolves cleanly."""
    rng = random.Random(21103)
    u5, u3 = generate_dna(rng, 40), generate_dna(rng, 40)
    orf = generate_random_orf(rng, 150)  # 450 bp -> total 530 bp
    pal = "ACGTACGTACGTACGT"
    q_mut = list(mutate_orf_synonymous(rng, orf, mut_rate=0.12))
    q_mut[20:36] = list(pal)
    for k in range(100, 260):  # 160 / 530 = 30.2% N
        q_mut[k] = "N"
    q_rc_seq = revcomp(u5 + "".join(q_mut) + u3)

    recs = [
        ParsedRecord("ref", "ref", "ref", u5 + orf + u3, [ParsedFeature("CDS", 40, 490, qualifiers={"gene": ["PalORF"]})]),
        ParsedRecord("q_fwd", "q_fwd", "q_fwd", u5 + mutate_orf_synonymous(rng, orf, 0.12) + u3, []),
        ParsedRecord("q_n_rc", "q_n_rc", "q_n_rc", q_rc_seq, []),
    ]
    in_gb = write_genbank_file(tmp_path / "pal_n.gb", recs)
    out_p = tmp_path / "out_pn"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "q_fwd", "q_n_rc"})
    tf = _transforms_from_qc(qc_rows)
    assert tf["q_n_rc"]["flipped"] is True
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)


def test_t2_f11_04_auto_orient_rc_genbank_with_join_complement(tmp_path: Path, run_smart_align) -> None:
    """T2-F11-04: RC GenBank record with join(complement(...),complement(...)) flips coords and strand to +1."""
    rng = random.Random(21104)
    _lens, fasta_seqs, gff_txt = generate_spliced_gff3_panel(
        rng,
        exon_lengths=(42, 48),
        initial_phase=0,
        strand=1,
        n_seqs=3,
    )
    gff_map = parse_gff3_independent(gff_txt)
    recs = [ParsedRecord(rid, rid, rid, seq, gff_map[rid]) for rid, seq in fasta_seqs]
    rc_rec = transform_record_rc(recs[2])
    rc_segs = sorted(rc_rec.features[0].sub_locations)
    rc_rec.features[0].raw_location = (
        f"join(complement({rc_segs[1][0]+1}..{rc_segs[1][1]}),"
        f"complement({rc_segs[0][0]+1}..{rc_segs[0][1]}))"
    )
    recs[2] = rc_rec

    in_gb = write_genbank_file(tmp_path / "rc_join_comp.gb", recs)
    out_p = tmp_path / "out_rjc"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    tf = _transforms_from_qc(qc_rows)
    assert tf["seq_3"]["flipped"] is True
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())

    out_gbk = parse_genbank_independent(Path(f"{out_p}.gbk"))
    out_seq3 = next(r for r in out_gbk if r.id == "seq_3")
    s3_cds = next(f for f in out_seq3.features if f.feature_type == "CDS")
    assert s3_cds.strand == 1 and len(s3_cds.sub_locations) == 2


def test_t2_f11_05_auto_orient_identical_sequences_one_exact_rc(tmp_path: Path, run_smart_align) -> None:
    """T2-F11-05: Identical sequences where one is exact RC produce gapless identical alignment after flip."""
    rng = random.Random(21105)
    u5, u3 = generate_dna(rng, 40), generate_dna(rng, 40)
    orf = generate_random_orf(rng, 50)
    ref_seq = u5 + orf + u3
    recs = [
        ParsedRecord("ref", "ref", "ref", ref_seq, [ParsedFeature("CDS", 40, 190, qualifiers={"gene": ["IdORF"]})]),
        ParsedRecord("q_ident", "q_ident", "q_ident", ref_seq, []),
        ParsedRecord("q_rc", "q_rc", "q_rc", revcomp(ref_seq), []),
    ]
    in_gb = write_genbank_file(tmp_path / "ident_rc.gb", recs)
    out_p = tmp_path / "out_irc"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--auto-orient", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={"ref", "q_ident", "q_rc"})
    tf = _transforms_from_qc(qc_rows)
    assert tf["ref"]["flipped"] is False
    assert tf["q_rc"]["flipped"] is True
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    assert aln["q_rc"] == aln["ref"]
    assert "-" not in aln["ref"]


# ------------------------------------------------------------------------------
# F11 (Feature #12): Circular Genome Rotation Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f12_01_circular_nonref_origin_wrapped_join_1000bp(tmp_path: Path, run_smart_align) -> None:
    """T2-F12-01: Non-reference record with origin-wrapped join(981..1000,1..52) rotates cleanly to ref."""
    rng = random.Random(21201)
    pad_a = generate_dna(rng, 100)
    orf_a = generate_random_orf(rng, 100)  # 300 bp
    pad_b = generate_dna(rng, 400)
    orf_wrap = generate_random_orf(rng, 24)  # 72 bp
    pad_c = generate_dna(rng, 128)
    # Canonical: [0..100) pad_a, [100..400) orf_a, [400..800) pad_b, [800..872) orf_wrap, [872..1000) pad_c

    def _make_circ(rid: str, off: int, mutate: bool) -> ParsedRecord:
        oa = mutate_orf_synonymous(rng, orf_a, 0.12) if mutate else orf_a
        ow = mutate_orf_synonymous(rng, orf_wrap, 0.12) if mutate else orf_wrap
        canon = pad_a + oa + pad_b + ow + pad_c
        length = len(canon)
        assert length == 1000
        rot_seq = canon[off:] + canon[:off] if off else canon
        feats: List[ParsedFeature] = []
        for gname, s0, e0 in (("ORF_A", 100, 400), ("ORF_Wrap", 800, 872)):
            ns = (s0 - off) % length
            ne_inc = (e0 - 1 - off) % length
            if ns <= ne_inc:
                feats.append(ParsedFeature("CDS", ns, ne_inc + 1, strand=1, qualifiers={"gene": [gname]}))
            else:
                feats.append(
                    ParsedFeature(
                        "CDS",
                        0,
                        length,
                        strand=1,
                        sub_locations=[(ns, length), (0, ne_inc + 1)],
                        qualifiers={"gene": [gname]},
                        origin_wrapped=True,
                    )
                )
        return ParsedRecord(rid, rid, rid, rot_seq, feats)

    recs = [_make_circ("circ_1", 0, False), _make_circ("circ_2", 820, True), _make_circ("circ_3", 400, True)]
    in_gb = write_genbank_file(tmp_path / "circ1000.gb", recs)
    out_p = tmp_path / "out_c1000"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={"circ_1", "circ_2", "circ_3"})
    tf = _transforms_from_qc(qc_rows)
    assert tf["circ_2"]["rotation_offset"] != 0
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())
    verify_gff3_and_gbk_circular_aware(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        circular_seqids=set(),
    )


def test_t2_f12_02_circular_rotation_offset_L_minus_1_edge(tmp_path: Path, run_smart_align) -> None:
    """T2-F12-02: Circular rotation offsets at L-1 (1799) and 1 handle modulo boundaries without OOB."""
    recs = generate_circular_bidirectional_panel(
        random.Random(21202),
        rotation_offsets=(0, 1799, 1),
        genome_len=1800,
    )
    in_gb = write_genbank_file(tmp_path / "circ_edge.gb", recs)
    out_p = tmp_path / "out_cedge"
    qc_p = tmp_path / "qc.tsv"
    man_p = tmp_path / "m.json"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p), "--manifest", str(man_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    tf = _transforms_from_qc(qc_rows)
    assert 0 < int(tf["circ_2"]["rotation_offset"]) < 1800
    assert 0 < int(tf["circ_3"]["rotation_offset"]) < 1800
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    verify_manifest_json(man_p, expected_reference="circ_1")
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f12_03_circular_gff3_origin_split_with_nonzero_phase(tmp_path: Path, run_smart_align) -> None:
    """T2-F12-03: Circular GFF3 origin-split CDS with phase=2 maintains exact phase and coords after rotation."""
    rng = random.Random(21203)
    pad_a = generate_dna(rng, 100)
    orf1 = generate_random_orf(rng, 100)  # 300 bp [100, 400)
    pad_b = generate_dna(rng, 300)
    orf2 = generate_random_orf(rng, 60)   # 180 bp
    pad_c = generate_dna(rng, 318)        # total = 1200 bp (2 + 180 = 182 bp phase=2 CDS at [700, 882))

    def _make_rec(rid: str, off: int, mutate: bool) -> ParsedRecord:
        o1 = mutate_orf_synonymous(rng, orf1, 0.12) if mutate else orf1
        p2 = "CT" + (mutate_orf_synonymous(rng, orf2, 0.12) if mutate else orf2)
        canon = pad_a + o1 + pad_b + p2 + pad_c
        length = len(canon)
        assert length == 1200
        rot_seq = canon[off:] + canon[:off] if off else canon
        feats: List[ParsedFeature] = []
        for gname, s0, e0, ph in (("ORF1", 100, 400, 0), ("Ph2CDS", 700, 882, 2)):
            ns = (s0 - off) % length
            ne_inc = (e0 - 1 - off) % length
            if ns <= ne_inc:
                feats.append(ParsedFeature("CDS", ns, ne_inc + 1, strand=1, phase=ph, qualifiers={"gene": [gname]}))
            else:
                feats.append(
                    ParsedFeature(
                        "CDS",
                        0,
                        length,
                        strand=1,
                        phase=ph,
                        sub_locations=[(ns, length), (0, ne_inc + 1)],
                        qualifiers={"gene": [gname]},
                        origin_wrapped=True,
                    )
                )
        return ParsedRecord(rid, rid, rid, rot_seq, feats)

    recs = [_make_rec("circ_1", 0, False), _make_rec("circ_2", 749, True), _make_rec("circ_3", 300, True)]
    in_fa = write_fasta_file(tmp_path / "circ_ph2.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "circ_ph2.gff3",
        {r.id: len(r.seq) for r in recs},
        {r.id: r.features for r in recs},
    )
    out_p = tmp_path / "out_cph2"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_fa), "--gff", str(in_gff), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={"circ_1", "circ_2", "circ_3"})
    tf = _transforms_from_qc(qc_rows)
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())
    verify_gff3_and_gbk_circular_aware(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        circular_seqids=set(),
    )


def test_t2_f12_04_circular_divergent_origin_conserved_internal_rdrp(tmp_path: Path, run_smart_align) -> None:
    """T2-F12-04: Circular genomes with unrelated origin flanks find rotation via conserved internal RdRp."""
    rng = random.Random(21204)
    rdrp = generate_random_orf(rng, 200)  # 600 bp

    def _build(rid: str, off: int, mutate: bool) -> ParsedRecord:
        d1 = generate_dna(rng, 200)
        d2 = generate_dna(rng, 600)
        d3 = generate_dna(rng, 200)
        rp = mutate_orf_synonymous(rng, rdrp, 0.08) if mutate else rdrp
        canon = d1 + rp + d2 + d3  # 1600 bp, RdRp at [200, 800)
        rot_seq = canon[off:] + canon[:off] if off else canon
        ns = (200 - off) % 1600
        ne_inc = (799 - off) % 1600
        feats: List[ParsedFeature] = []
        if not mutate:
            feats = [ParsedFeature("CDS", 200, 800, strand=1, qualifiers={"gene": ["RdRp"]})]
        elif ns <= ne_inc:
            feats = [ParsedFeature("CDS", ns, ne_inc + 1, strand=1, qualifiers={"gene": ["RdRp"]})]
        else:
            feats = [
                ParsedFeature(
                    "CDS",
                    0,
                    1600,
                    strand=1,
                    sub_locations=[(ns, 1600), (0, ne_inc + 1)],
                    qualifiers={"gene": ["RdRp"]},
                    origin_wrapped=True,
                )
            ]
        return ParsedRecord(rid, rid, rid, rot_seq, feats)

    recs = [_build("circ_1", 0, False), _build("circ_2", 650, True), _build("circ_3", 1050, True)]
    in_gb = write_genbank_file(tmp_path / "circ_div.gb", recs)
    out_p = tmp_path / "out_cdiv"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={"circ_1", "circ_2", "circ_3"})
    tf = _transforms_from_qc(qc_rows)
    assert tf["circ_2"]["rotation_offset"] != 0
    assert tf["circ_3"]["rotation_offset"] != 0
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f12_05_circular_200bp_minicircle_satellite(tmp_path: Path, run_smart_align) -> None:
    """T2-F12-05: Short 200-bp circular satellite genome rotates and aligns without k-mer OOB errors."""
    rng = random.Random(21205)
    pad_a, pad_b = generate_dna(rng, 20), generate_dna(rng, 60)
    mini_orf = generate_random_orf(rng, 40)  # 120 bp -> total 200 bp

    recs: List[ParsedRecord] = []
    for idx, off in enumerate((0, 70, 145)):
        mo = mini_orf if idx == 0 else mutate_orf_synonymous(rng, mini_orf, 0.12)
        canon = pad_a + mo + pad_b
        rot_seq = canon[off:] + canon[:off] if off else canon
        ns = (20 - off) % 200
        ne_inc = (139 - off) % 200
        if ns <= ne_inc:
            feats = [ParsedFeature("CDS", ns, ne_inc + 1, strand=1, qualifiers={"gene": ["MiniORF"]})]
        else:
            feats = [
                ParsedFeature(
                    "CDS",
                    0,
                    200,
                    strand=1,
                    sub_locations=[(ns, 200), (0, ne_inc + 1)],
                    qualifiers={"gene": ["MiniORF"]},
                    origin_wrapped=True,
                )
            ]
        recs.append(ParsedRecord(f"mini_{idx+1}", f"mini_{idx+1}", f"mini_{idx+1}", rot_seq, feats))

    in_gb = write_genbank_file(tmp_path / "mini200.gb", recs)
    out_p = tmp_path / "out_mini200"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--circular", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    qc_rows = verify_qc_tsv(qc_p, expected_records={r.id for r in recs})
    tf = _transforms_from_qc(qc_rows)
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    verify_lossless_fasta({r.id: r.seq for r in recs}, aln, transforms=tf)
    audits = audit_codon_consistency(recs, aln, Path(f"{out_p}.geneious"), transforms=tf)
    assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


# ------------------------------------------------------------------------------
# F12 (Feature #13): Segmented Genomes Edge Cases (5)
# ------------------------------------------------------------------------------


def test_t2_f13_01_segmented_unrelated_orphan_contig_not_silently_merged(tmp_path: Path, run_smart_align) -> None:
    """T2-F13-01: Unannotated random orphan contig in --segmented is quarantined/warned, not silently merged."""
    recs = generate_ambisense_segmented_panel(random.Random(21301), n_seg_a=2, n_seg_b=2)
    rogue = ParsedRecord("rogue_contig", "rogue_contig", "unrelated", generate_dna(random.Random(99999), 1500), [])
    recs.append(rogue)
    in_gb = write_genbank_file(tmp_path / "seg_rogue.gb", recs)
    out_p = tmp_path / "out_seg_rogue"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--segmented"])
    combined = proc.stderr + proc.stdout
    if proc.returncode != 0:
        assert any(tok in combined.lower() for tok in ("rogue_contig", "orphan", "segment", "unassign", "similarity"))
    else:
        seg_fastas = sorted(tmp_path.glob("out_seg_rogue*.fasta"))
        assert seg_fastas
        seg_a_b_ids = set()
        for fp in seg_fastas:
            ids = set(parse_fasta_independent(fp).keys())
            if "sample1_ctgA" in ids or "sample1_ctgB" in ids:
                seg_a_b_ids.update(ids)
        if "rogue_contig" in seg_a_b_ids:
            assert any(w in combined.lower() for w in ("rogue_contig", "warn", "low", "orphan"))


def test_t2_f13_02_segmented_one_segment_zero_annotations(tmp_path: Path, run_smart_align) -> None:
    """T2-F13-02: Segmented input where 1 segment has zero annotations errors clearly or warns without false codon MSA."""
    recs = generate_ambisense_segmented_panel(random.Random(21302), n_seg_a=2, n_seg_b=2)
    for rec in recs:
        if "ctgB" in rec.id:
            rec.features = []
    in_gb = write_genbank_file(tmp_path / "seg_noann.gb", recs)
    out_p = tmp_path / "out_sno"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--segmented"])
    combined = proc.stderr + proc.stdout
    if proc.returncode != 0:
        assert any(tok in combined.lower() for tok in ("annotation", "annotated", "cds", "segment", "ctgb"))
    else:
        seg_b_gen = [
            fp.with_suffix(".geneious")
            for fp in sorted(tmp_path.glob("out_sno*.fasta"))
            if "sample1_ctgB" in parse_fasta_independent(fp)
        ]
        assert seg_b_gen, f"Expected sample1_ctgB .geneious output, found {list(tmp_path.glob('out_sno*'))}"
        ga = verify_geneious_zip(seg_b_gen[0])
        assert not any("Codon" in b["type"] for b in ga.consensus_blocks)


def test_t2_f13_03_segmented_75pct_homologous_segments_clustered_cleanly(tmp_path: Path, run_smart_align) -> None:
    """T2-F13-03: Two ~75%-identical homologous segments with arbitrary IDs cluster without cross-assignment."""
    rng = random.Random(21303)
    u5, u3 = generate_dna(rng, 60), generate_dna(rng, 60)
    orf1 = generate_random_orf(rng, 360)  # 1080 bp -> total 1200 bp
    # Create seg2_base ~75% identical to seg1_base via heavy synonymous + UTR divergence
    u5_2 = "".join(b if rng.random() > 0.35 else rng.choice("ACGT") for b in u5)
    u3_2 = "".join(b if rng.random() > 0.35 else rng.choice("ACGT") for b in u3)
    orf2 = mutate_orf_synonymous(rng, orf1, mut_rate=0.75)

    recs: List[ParsedRecord] = []
    for idx in range(3):
        g1 = orf1 if idx == 0 else mutate_orf_synonymous(rng, orf1, mut_rate=0.06)
        recs.append(
            ParsedRecord(
                f"iso{idx+1}_a",
                f"iso{idx+1}_a",
                f"SegA {idx+1}",
                u5 + g1 + u3,
                [ParsedFeature("CDS", 60, 60 + len(g1), strand=1, qualifiers={"gene": ["SegGene"]})],
            )
        )
    for idx in range(3):
        g2 = orf2 if idx == 0 else mutate_orf_synonymous(rng, orf2, mut_rate=0.06)
        recs.append(
            ParsedRecord(
                f"iso{idx+1}_b",
                f"iso{idx+1}_b",
                f"SegB {idx+1}",
                u5_2 + g2 + u3_2,
                [ParsedFeature("CDS", 60, 60 + len(g2), strand=1, qualifiers={"gene": ["SegGene"]})],
            )
        )

    in_gb = write_genbank_file(tmp_path / "seg75.gb", recs)
    out_p = tmp_path / "out_s75"
    qc_p = tmp_path / "qc.tsv"

    proc = run_smart_align([str(in_gb), "-o", str(out_p), "--segmented", "--qc-tsv", str(qc_p)])
    assert proc.returncode == 0, proc.stderr

    seg_fastas = sorted(tmp_path.glob("out_s75_*.fasta"))
    assert len(seg_fastas) == 2, f"Expected 2 segment FASTAs, got {seg_fastas}"
    id_sets = [set(parse_fasta_independent(fp).keys()) for fp in seg_fastas]
    assert {"iso1_a", "iso2_a", "iso3_a"} in id_sets
    assert {"iso1_b", "iso2_b", "iso3_b"} in id_sets

    raw_by_id = {r.id: r.seq for r in recs}
    recs_by_id = {r.id: r for r in recs}
    for fp in seg_fastas:
        aln = parse_fasta_independent(fp)
        verify_lossless_fasta({rid: raw_by_id[rid] for rid in aln}, aln)
        gen_path = fp.with_suffix(".geneious")
        audits = audit_codon_consistency([recs_by_id[rid] for rid in aln], aln, gen_path)
        assert audits and all(au.consistent_pct == 100.0 for au in audits.values())


def test_t2_f13_04_segmented_nested_output_dir_and_invalid_reference(tmp_path: Path, run_smart_align) -> None:
    """T2-F13-04: --segmented creates nested -o parent directories cleanly and rejects invalid -r ID."""
    recs = generate_ambisense_segmented_panel(random.Random(21304), n_seg_a=2, n_seg_b=2)
    in_gb = write_genbank_file(tmp_path / "seg_nested.gb", recs)
    nested_out = tmp_path / "nested" / "deep" / "out_seg"
    man_p = tmp_path / "nested" / "deep" / "m.json"

    proc_ok = run_smart_align([str(in_gb), "-o", str(nested_out), "--segmented", "--manifest", str(man_p)])
    assert proc_ok.returncode == 0, proc_ok.stderr
    seg_fastas = sorted((tmp_path / "nested" / "deep").glob("out_seg_*.fasta"))
    assert len(seg_fastas) == 2
    man_data = json.loads(man_p.read_text(encoding="utf-8"))
    assert isinstance(man_data, dict) and "smart_align_version" in man_data

    proc_bad = run_smart_align([str(in_gb), "-o", str(tmp_path / "bad_ref"), "--segmented", "-r", "nonexistent_ref_id"])
    assert proc_bad.returncode != 0
    assert "nonexistent_ref_id" in (proc_bad.stderr + proc_bad.stdout)


def test_t2_f13_05_segmented_duplicate_id_rejected_distinct_ids_succeed(tmp_path: Path, run_smart_align) -> None:
    """T2-F13-05: Duplicate IDs across segments fail validation while distinct _S/_L IDs succeed."""
    recs = generate_ambisense_segmented_panel(random.Random(21305), n_seg_a=2, n_seg_b=2)

    dup_recs = [
        ParsedRecord("Isolate1", "Isolate1", recs[0].description, recs[0].seq, recs[0].features),
        ParsedRecord("Isolate2", "Isolate2", recs[1].description, recs[1].seq, recs[1].features),
        ParsedRecord("Isolate1", "Isolate1", recs[2].description, recs[2].seq, recs[2].features),
        ParsedRecord("Isolate2_L", "Isolate2_L", recs[3].description, recs[3].seq, recs[3].features),
    ]
    dup_gb = write_genbank_file(tmp_path / "seg_dup.gb", dup_recs)
    proc_dup = run_smart_align([str(dup_gb), "-o", str(tmp_path / "out_dup"), "--segmented"])
    assert proc_dup.returncode != 0
    combined = (proc_dup.stderr + proc_dup.stdout).lower()
    assert "duplicate" in combined or "isolate1" in combined

    distinct_recs = [
        ParsedRecord("Isolate1_S", "Isolate1_S", recs[0].description, recs[0].seq, recs[0].features),
        ParsedRecord("Isolate2_S", "Isolate2_S", recs[1].description, recs[1].seq, recs[1].features),
        ParsedRecord("Isolate1_L", "Isolate1_L", recs[2].description, recs[2].seq, recs[2].features),
        ParsedRecord("Isolate2_L", "Isolate2_L", recs[3].description, recs[3].seq, recs[3].features),
    ]
    ok_gb = write_genbank_file(tmp_path / "seg_ok.gb", distinct_recs)
    proc_ok = run_smart_align([str(ok_gb), "-o", str(tmp_path / "out_ok"), "--segmented"])
    assert proc_ok.returncode == 0, proc_ok.stderr
    seg_fastas = sorted(tmp_path.glob("out_ok_*.fasta"))
    assert len(seg_fastas) == 2
    raw_by_id = {r.id: r.seq for r in distinct_recs}
    for fp in seg_fastas:
        aln = parse_fasta_independent(fp)
        verify_lossless_fasta({rid: raw_by_id[rid] for rid in aln}, aln)
