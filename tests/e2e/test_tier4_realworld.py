"""Tier 4 opaque-box E2E tests for real-world datasets and application scenarios (T4-01 to T4-09)."""
from __future__ import annotations

import csv
import random
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, List, Mapping, Set, Tuple

import pytest
from tests.e2e.helpers import (
    _SAFE_4FOLD_FAMILIES,
    _SENSE_BY_AA,
    GENETIC_CODES,
    SAFE_3FRAME_CODONS,
    STOP_CODONS,
    ParsedFeature,
    ParsedRecord,
    _transform_record_for_audit,
    audit_codon_consistency,
    generate_dna,
    generate_random_orf,
    mutate_orf_synonymous,
    parse_fasta_independent,
    parse_genbank_independent,
    parse_gff3_independent,
    parse_nexus_sets_and_verify,
    revcomp,
    transform_record_rc,
    translate_dna_independent,
    verify_blocks_bed_and_tsv,
    verify_geneious_zip,
    verify_gff3_and_gbk,
    verify_lossless_fasta,
    verify_manifest_json,
    verify_per_gene_dir,
    verify_qc_tsv,
    write_fasta_file,
    write_genbank_file,
    write_gff3_file,
)

_REPO_ROOT = Path(__file__).resolve().parents[2]
PRIVATE_COV_FASTA = _REPO_ROOT / "examples" / "private" / "AUS.CoV.Genomes.20261017.fasta"
PRIVATE_COV_GFF = _REPO_ROOT / "examples" / "private" / "AUS.CoV.Genomes.20261017.gff"


def _transforms_from_qc(qc_rows: Mapping[Tuple[str, str], Mapping[str, str]]) -> Dict[str, Dict[str, Any]]:
    out: Dict[str, Dict[str, Any]] = {}
    for (rid, _bname), row in qc_rows.items():
        if rid not in out:
            flipped = row["flipped"].strip().lower() in ("true", "1", "yes")
            rot = int(row["rotation_offset"])
            out[rid] = {"flipped": flipped, "rotation_offset": rot}
    return out


def _qc_status_map(qc_rows: Mapping[Tuple[str, str], Mapping[str, str]]) -> Dict[Tuple[str, str], str]:
    return {(rid, bname): row["status"] for (rid, bname), row in qc_rows.items()}


def _discover_segment_fastas(out_prefix: Path) -> List[Path]:
    return sorted(
        p
        for p in out_prefix.parent.glob(f"{out_prefix.name}_*.fasta")
        if not p.name.endswith(".aa.fasta")
    )


def _assert_valid_intact_orf(orf: str, label: str) -> None:
    assert len(orf) >= 6 and len(orf) % 3 == 0, f"{label}: invalid ORF length {len(orf)}"
    assert orf[:3].upper() == "ATG", f"{label}: expected ATG start, got {orf[:3]}"
    assert orf[-3:].upper() in STOP_CODONS[1], f"{label}: expected stop codon, got {orf[-3:]}"
    aa = translate_dna_independent(orf, genetic_code=1, allow_partial=False)
    assert "*" not in aa[:-1], f"{label}: unexpected internal stop in {aa}"


# ------------------------------------------------------------------------------
# Local Deterministic Synthetic Generators for Tier 4 (T4-04 .. T4-09)
# ------------------------------------------------------------------------------


def _generate_lassa_ambisense_panel(
    rng: random.Random,
) -> Tuple[List[ParsedRecord], Dict[str, Set[str]]]:
    """T4-04: 6-isolate Lassa-like ambisense S (~3.4 kb) & L (~7.2 kb) panel w/ hairpin IGR & mixed annotations."""
    s_u5 = generate_dna(rng, 80)
    s_u3 = generate_dna(rng, 70)
    gpc_base = generate_random_orf(rng, 491)  # 1,473 bp
    np_base = generate_random_orf(rng, 569)   # 1,707 bp
    s_flank_l = generate_dna(rng, 10)
    s_stem = generate_dna(rng, 22)
    s_loop_base = generate_dna(rng, 8)
    s_flank_r = generate_dna(rng, 10)

    l_u5 = generate_dna(rng, 80)
    l_u3 = generate_dna(rng, 82)
    z_base = generate_random_orf(rng, 99)     # 297 bp
    l_base = generate_random_orf(rng, 2222)   # 6,666 bp
    l_flank_l = generate_dna(rng, 11)
    l_stem = generate_dna(rng, 22)
    l_loop_base = generate_dna(rng, 9)
    l_flank_r = generate_dna(rng, 11)

    records: List[ParsedRecord] = []
    s_ids: Set[str] = set()
    l_ids: Set[str] = set()

    for idx in range(6):
        iso_num = idx + 1
        annotated = idx < 3  # iso1..iso3 annotated; iso4..iso6 unannotated

        # Segment S: u5 + GPC(+) + 72-bp hairpin IGR + NP(-) + u3
        gpc = gpc_base if idx == 0 else mutate_orf_synonymous(rng, gpc_base, mut_rate=0.14)
        np_ = np_base if idx == 0 else mutate_orf_synonymous(rng, np_base, mut_rate=0.14)
        if iso_num == 3:
            gpc = gpc[:360] + gpc[363:]  # 1-codon deletion at codon 120 of GPC
        if iso_num == 5:
            np_ = np_[:600] + np_[603:]  # 1-codon deletion at codon 200 of NP
        _assert_valid_intact_orf(gpc, f"S_iso{iso_num}_GPC")
        _assert_valid_intact_orf(np_, f"S_iso{iso_num}_NP")

        s_loop_chars = list(s_loop_base)
        if idx > 0:
            p = idx % len(s_loop_chars)
            s_loop_chars[p] = rng.choice([b for b in "ACGT" if b != s_loop_chars[p]])
        s_igr = s_flank_l + s_stem + "".join(s_loop_chars) + revcomp(s_stem) + s_flank_r
        s_seq = s_u5 + gpc + s_igr + revcomp(np_) + s_u3
        s_id = f"iso{iso_num}_contigA"
        s_ids.add(s_id)
        s_feats: List[ParsedFeature] = []
        if annotated:
            gpc_s = len(s_u5)
            gpc_e = gpc_s + len(gpc)
            np_s = gpc_e + len(s_igr)
            np_e = np_s + len(np_)
            s_feats = [
                ParsedFeature("CDS", gpc_s, gpc_e, strand=1, qualifiers={"gene": ["GPC"]}),
                ParsedFeature("CDS", np_s, np_e, strand=-1, qualifiers={"gene": ["NP"]}),
            ]
        records.append(ParsedRecord(s_id, s_id, f"Lassa-like SegS isolate {iso_num}", s_seq, s_feats))

        # Segment L: u5 + Z(+) + 75-bp hairpin IGR + L(-) + u3
        z_ = z_base if idx == 0 else mutate_orf_synonymous(rng, z_base, mut_rate=0.14)
        l_ = l_base if idx == 0 else mutate_orf_synonymous(rng, l_base, mut_rate=0.14)
        if iso_num == 4:
            l_ = l_[:1500] + l_[1503:]  # 1-codon deletion at codon 500 of L
        _assert_valid_intact_orf(z_, f"L_iso{iso_num}_Z")
        _assert_valid_intact_orf(l_, f"L_iso{iso_num}_L")

        l_loop_chars = list(l_loop_base)
        if idx > 0:
            p = idx % len(l_loop_chars)
            l_loop_chars[p] = rng.choice([b for b in "ACGT" if b != l_loop_chars[p]])
        l_igr = l_flank_l + l_stem + "".join(l_loop_chars) + revcomp(l_stem) + l_flank_r
        l_seq = l_u5 + z_ + l_igr + revcomp(l_) + l_u3
        l_id = f"iso{iso_num}_contigB"
        l_ids.add(l_id)
        l_feats: List[ParsedFeature] = []
        if annotated:
            z_s = len(l_u5)
            z_e = z_s + len(z_)
            l_s = z_e + len(l_igr)
            l_e = l_s + len(l_)
            l_feats = [
                ParsedFeature("CDS", z_s, z_e, strand=1, qualifiers={"gene": ["Z"]}),
                ParsedFeature("CDS", l_s, l_e, strand=-1, qualifiers={"gene": ["L"]}),
            ]
        records.append(ParsedRecord(l_id, l_id, f"Lassa-like SegL isolate {iso_num}", l_seq, l_feats))

    return records, {"S": s_ids, "L": l_ids}


def _generate_circovirus_panel(rng: random.Random) -> List[ParsedRecord]:
    """T4-05: 8 circular Circovirus-like genomes (~2.0 kb, +Rep, -Cap) with rotated origin-spanning ORFs."""
    pad1 = generate_dna(rng, 100)
    rep_base = generate_random_orf(rng, 300)  # 900 bp -> [100, 1000)
    pad2 = generate_dna(rng, 200)
    cap_base = generate_random_orf(rng, 230)  # 690 bp -> [1200, 1890)
    pad3 = generate_dna(rng, 110)

    rotation_offsets = (0, 0, 0, 0, 350, 620, 1100, 1450)
    recs: List[ParsedRecord] = []
    for idx, off in enumerate(rotation_offsets):
        rep = rep_base if idx == 0 else mutate_orf_synonymous(rng, rep_base, mut_rate=0.12)
        cap = cap_base if idx == 0 else mutate_orf_synonymous(rng, cap_base, mut_rate=0.12)
        _assert_valid_intact_orf(rep, f"circ_{idx + 1}_Rep")
        _assert_valid_intact_orf(cap, f"circ_{idx + 1}_Cap")

        canonical = pad1 + rep + pad2 + revcomp(cap) + pad3
        assert len(canonical) == 2000
        feats = [
            ParsedFeature("CDS", 100, 1000, strand=1, qualifiers={"gene": ["Rep"]}),
            ParsedFeature("CDS", 1200, 1890, strand=-1, qualifiers={"gene": ["Cap"]}),
        ]
        canon_rec = ParsedRecord(f"circ_{idx + 1}", f"circ_{idx + 1}", f"Circovirus {idx + 1}", canonical, feats)
        recs.append(_transform_record_for_audit(canon_rec, flipped=False, rotation_offset=off))
    return recs


def _generate_mixed_rc_panel(
    rng: random.Random,
) -> Tuple[List[ParsedRecord], Dict[str, List[ParsedFeature]]]:
    """T4-06: 10-genome panel (4 forward annotated, 3 RC GFF3-annotated, 3 RC unannotated)."""
    u5 = generate_dna(rng, 45)
    igr = generate_dna(rng, 50)
    u3 = generate_dna(rng, 45)
    g1_base = generate_random_orf(rng, 60)  # 180 bp
    g2_base = generate_random_orf(rng, 70)  # 210 bp

    specs = [
        ("fwd_ann_1", False, True, False),
        ("fwd_ann_2", False, True, False),
        ("fwd_ann_3", False, True, True),
        ("fwd_ann_4", False, True, False),
        ("rc_ann_1", True, True, False),
        ("rc_ann_2", True, True, True),
        ("rc_ann_3", True, True, False),
        ("rc_unann_1", True, False, False),
        ("rc_unann_2", True, False, False),
        ("rc_unann_3", True, False, False),
    ]

    recs: List[ParsedRecord] = []
    gff_feats: Dict[str, List[ParsedFeature]] = {}
    for idx, (rid, is_rc, is_ann, has_del) in enumerate(specs):
        g1 = g1_base if idx == 0 else mutate_orf_synonymous(rng, g1_base, mut_rate=0.16)
        g2 = g2_base if idx == 0 else mutate_orf_synonymous(rng, g2_base, mut_rate=0.16)
        if has_del:
            g1 = g1[:60] + g1[63:]  # 1-codon deletion in Gene1
        _assert_valid_intact_orf(g1, f"{rid}_Gene1")
        _assert_valid_intact_orf(g2, f"{rid}_Gene2")

        seq = u5 + g1 + igr + revcomp(g2) + u3
        c1_s, c1_e = len(u5), len(u5) + len(g1)
        c2_s, c2_e = c1_e + len(igr), c1_e + len(igr) + len(g2)
        feats = [
            ParsedFeature("CDS", c1_s, c1_e, strand=1, qualifiers={"gene": ["Gene1"]}),
            ParsedFeature("CDS", c2_s, c2_e, strand=-1, qualifiers={"gene": ["Gene2"]}),
        ]
        fwd_rec = ParsedRecord(rid, rid, f"Mixed RC {rid}", seq, feats if is_ann else [])
        if is_rc:
            if is_ann:
                rec = transform_record_rc(fwd_rec)
            else:
                rec = ParsedRecord(rid, rid, f"Mixed RC {rid}", revcomp(seq), [])
        else:
            rec = fwd_rec
        recs.append(rec)
        if is_ann:
            gff_feats[rid] = rec.features
    return recs, gff_feats


def _generate_500x15kb_benchmark_panel(rng: random.Random) -> List[ParsedRecord]:
    """T4-07: Fast (< 2.0s) 500-genome x ~15 kb viral panel with 5 CDSs, UTRs/IGRs, SNPs & codon/spacer indels."""
    n_seqs = 500
    n_cds = 5
    cds_codons = 714  # 2,142 bp * 5 = 10,710 bp
    spacer_len = 715  # 715 bp * 6 = 4,290 bp -> total 15,000 bp

    template_orfs = [generate_random_orf(rng, cds_codons) for _ in range(n_cds)]
    template_codons = [[orf[j : j + 3] for j in range(0, len(orf), 3)] for orf in template_orfs]
    spacers = [generate_dna(rng, spacer_len) for _ in range(n_cds + 1)]

    by_aa = _SENSE_BY_AA[1]
    tbl = GENETIC_CODES[1]
    alt_table = {c: [a for a in by_aa[aa] if a != c] for c, aa in tbl.items() if aa != "*"}
    snp_flip = {"A": "C", "C": "G", "G": "T", "T": "A"}

    records: List[ParsedRecord] = []
    for i in range(n_seqs):
        parts: List[str] = []
        feats: List[ParsedFeature] = []
        pos = 0
        annotate = i < 10
        for g_idx in range(n_cds):
            sp = spacers[g_idx]
            if i > 0:
                sp_chars = list(sp)
                for _ in range(3):
                    mp = rng.randrange(len(sp_chars))
                    sp_chars[mp] = snp_flip[sp_chars[mp]]
                if g_idx == 2 and i % 8 == 3:
                    del sp_chars[100:102]  # 2-nt intergenic indel
                sp = "".join(sp_chars)
            parts.append(sp)
            pos += len(sp)

            if i == 0:
                g_orf = template_orfs[g_idx]
            else:
                cods = list(template_codons[g_idx])
                n_cods = len(cods)
                for _ in range(30):
                    ci = rng.randrange(1, n_cods - 1)
                    alts = alt_table.get(cods[ci])
                    if alts:
                        cods[ci] = rng.choice(alts)
                if g_idx == 1 and i % 6 == 1:
                    del cods[200]  # 3-nt codon deletion in Gene2
                elif g_idx == 3 and i % 6 == 2:
                    del cods[350]  # 3-nt codon deletion in Gene4
                g_orf = "".join(cods)
            parts.append(g_orf)
            if annotate:
                feats.append(
                    ParsedFeature("CDS", pos, pos + len(g_orf), strand=1, qualifiers={"gene": [f"Gene{g_idx + 1}"]})
                )
            pos += len(g_orf)

        sp_last = spacers[-1]
        if i > 0:
            sp_chars = list(sp_last)
            for _ in range(2):
                mp = rng.randrange(len(sp_chars))
                sp_chars[mp] = snp_flip[sp_chars[mp]]
            sp_last = "".join(sp_chars)
        parts.append(sp_last)
        records.append(
            ParsedRecord(f"scale_{i + 1:04d}", f"scale_{i + 1:04d}", f"Scale {i + 1}", "".join(parts), feats)
        )
    return records


def _generate_phylo_multi_gene_panel(rng: random.Random, n_seqs: int = 5) -> List[ParsedRecord]:
    """T4-08: Multi-gene panel with UTRs, CDS_OVERLAP (Gene1/Gene2), +Gene3, -Gene4, and codon indels."""
    utr5 = generate_dna(rng, 45)
    igr1 = generate_dna(rng, 50)
    igr2 = generate_dna(rng, 45)
    utr3 = generate_dna(rng, 45)

    g1_up = generate_random_orf(rng, 60, include_stop=False)
    shared_codons = ["GAT", "GCC"] + [rng.choice(SAFE_3FRAME_CODONS) for _ in range(57)]
    g1_stop = "TAA"
    g2_tail = "C" + "".join(rng.choice(SAFE_3FRAME_CODONS) for _ in range(4)) + "TAA"  # 16 bp past Gene1 stop
    g3_base = generate_random_orf(rng, 55)
    g4_base = generate_random_orf(rng, 70)

    fam_lookup = {c: fam for fam in _SAFE_4FOLD_FAMILIES for c in fam}
    records: List[ParsedRecord] = []
    for idx in range(n_seqs):
        iso = idx + 1
        up1 = g1_up if idx == 0 else mutate_orf_synonymous(rng, g1_up, mut_rate=0.15)
        sh = list(shared_codons)
        if idx > 0:
            for ci in range(2, len(sh)):
                if sh[ci] in fam_lookup and rng.random() < 0.25:
                    sh[ci] = rng.choice([c for c in fam_lookup[sh[ci]] if c != sh[ci]])
        if iso == 4:
            del sh[20]  # 1-codon deletion in Gene1/Gene2 overlap
        shared_seq = "".join(sh)

        g3 = g3_base if idx == 0 else mutate_orf_synonymous(rng, g3_base, mut_rate=0.15)
        g4 = g4_base if idx == 0 else mutate_orf_synonymous(rng, g4_base, mut_rate=0.15)
        if iso == 3:
            g3 = g3[:45] + g3[48:]
        if iso == 5:
            g4 = g4[:60] + g4[63:]

        g1_seq = up1 + shared_seq + g1_stop
        g2_seq = (shared_seq + g1_stop + g2_tail)[1:]
        _assert_valid_intact_orf(g1_seq, f"iso_{iso}_Gene1")
        _assert_valid_intact_orf(g2_seq, f"iso_{iso}_Gene2")
        _assert_valid_intact_orf(g3, f"iso_{iso}_Gene3")
        _assert_valid_intact_orf(g4, f"iso_{iso}_Gene4")

        g1_s = len(utr5)
        g1_e = g1_s + len(g1_seq)
        g2_s = g1_s + len(up1) + 1
        g2_e = g1_e + len(g2_tail)
        g3_s = g2_e + len(igr1)
        g3_e = g3_s + len(g3)
        g4_s = g3_e + len(igr2)
        g4_e = g4_s + len(g4)

        full_seq = utr5 + g1_seq + g2_tail + igr1 + g3 + igr2 + revcomp(g4) + utr3
        feats = [
            ParsedFeature("CDS", g1_s, g1_e, strand=1, qualifiers={"gene": ["Gene1"]}),
            ParsedFeature("CDS", g2_s, g2_e, strand=1, qualifiers={"gene": ["Gene2"]}),
            ParsedFeature("CDS", g3_s, g3_e, strand=1, qualifiers={"gene": ["Gene3"]}),
            ParsedFeature("CDS", g4_s, g4_e, strand=-1, qualifiers={"gene": ["Gene4"]}),
        ]
        records.append(ParsedRecord(f"iso_{iso}", f"iso_{iso}", f"Phylo isolate {iso}", full_seq, feats))
    return records


def _generate_overlap_and_spliced_panel(
    rng: random.Random,
    n_seqs: int = 4,
) -> Tuple[Dict[str, int], List[Tuple[str, str]], Dict[str, List[ParsedFeature]], List[ParsedRecord]]:
    """T4-09: Overlap-dense Pol (frame 0) + PreS_S (+1) + ORF_X (+2) and HIV-like spliced tat/rev (71+145 bp)."""
    utr5 = generate_dna(rng, 45)
    igr1 = generate_dna(rng, 60)
    intron_tat = generate_dna(rng, 80)
    igr2 = generate_dna(rng, 60)
    intron_rev = generate_dna(rng, 80)
    utr3 = generate_dna(rng, 45)

    # Pol (250 codons = 750 bp):
    # - prefix: 30 codons (90 bp, includes ATG)
    # - PreS_S region (+1 frame at [91, 301), 210 bp = 70 codons): 71 codons (213 bp)
    # - middle: 39 sense codons (117 bp)
    # - ORF_X region (+2 frame at [422, 632), 210 bp = 70 codons): 71 codons (213 bp)
    # - suffix: 38 sense codons + TAA (117 bp)
    sense_pool = list(_SENSE_BY_AA[1].values())
    sense_flat = [c for alts in sense_pool for c in alts]

    pol_pref = generate_random_orf(rng, 30, include_stop=False)
    pres_codons = ["GAT", "GCC"] + [rng.choice(SAFE_3FRAME_CODONS) for _ in range(67)] + ["GTA", "AAC"]
    pol_mid = "".join(rng.choice(sense_flat) for _ in range(39))
    orfx_codons = ["CTA", "TGG"] + [rng.choice(SAFE_3FRAME_CODONS) for _ in range(67)] + ["GCT", "AAC"]
    pol_suf = "".join(rng.choice(sense_flat) for _ in range(38)) + "TAA"

    tat_base = generate_random_orf(rng, 72)  # 216 bp = 71 bp exon1 + 145 bp exon2
    rev_base = generate_random_orf(rng, 72)  # 216 bp = 71 bp exon1 + 145 bp exon2

    fam_lookup = {c: fam for fam in _SAFE_4FOLD_FAMILIES for c in fam}
    seq_lengths: Dict[str, int] = {}
    fasta_entries: List[Tuple[str, str]] = []
    feats_by_seq: Dict[str, List[ParsedFeature]] = {}
    records: List[ParsedRecord] = []

    for idx in range(n_seqs):
        iso = idx + 1
        rid = f"ovspl_{iso}"
        p_pref = pol_pref if idx == 0 else mutate_orf_synonymous(rng, pol_pref, mut_rate=0.15)
        p_mid = pol_mid if idx == 0 else mutate_orf_synonymous(rng, pol_mid, mut_rate=0.15, preserve_start=False)
        p_suf = pol_suf if idx == 0 else mutate_orf_synonymous(rng, pol_suf, mut_rate=0.15, preserve_start=False)

        pres_c = list(pres_codons)
        orfx_c = list(orfx_codons)
        if idx > 0:
            for ci in range(2, len(pres_c) - 2):
                if pres_c[ci] in fam_lookup and rng.random() < 0.25:
                    pres_c[ci] = rng.choice([c for c in fam_lookup[pres_c[ci]] if c != pres_c[ci]])
            for ci in range(2, len(orfx_c) - 2):
                if orfx_c[ci] in fam_lookup and rng.random() < 0.25:
                    orfx_c[ci] = rng.choice([c for c in fam_lookup[orfx_c[ci]] if c != orfx_c[ci]])
        if iso == 4:
            del pres_c[20]  # 1-codon (3-nt) deletion inside PreS_S / Pol overlap

        pres_block = "".join(pres_c)
        orfx_block = "".join(orfx_c)
        pol_seq = p_pref + pres_block + p_mid + orfx_block + p_suf
        pres_seq = pres_block[1:-2]
        orfx_seq = orfx_block[2:-1]

        _assert_valid_intact_orf(pol_seq, f"{rid}_Pol")
        _assert_valid_intact_orf(pres_seq, f"{rid}_PreS_S")
        _assert_valid_intact_orf(orfx_seq, f"{rid}_ORF_X")

        tat = tat_base if idx == 0 else mutate_orf_synonymous(rng, tat_base, mut_rate=0.16)
        rev = rev_base if idx == 0 else mutate_orf_synonymous(rng, rev_base, mut_rate=0.16)
        if iso == 3:
            tat = tat[:102] + tat[105:]  # 1-codon deletion in tat exon 2
        _assert_valid_intact_orf(tat, f"{rid}_tat")
        _assert_valid_intact_orf(rev, f"{rid}_rev")

        tat_e1, tat_e2 = tat[:71], tat[71:]
        rev_e1, rev_e2 = rev[:71], rev[71:]

        pol_s = len(utr5)
        pol_e = pol_s + len(pol_seq)
        pres_s = pol_s + len(p_pref) + 1
        pres_e = pol_s + len(p_pref) + len(pres_block) - 2
        orfx_s = pol_s + len(p_pref) + len(pres_block) + len(p_mid) + 2
        orfx_e = pol_s + len(p_pref) + len(pres_block) + len(p_mid) + len(orfx_block) - 1

        tat_e1_s = pol_e + len(igr1)
        tat_e1_e = tat_e1_s + len(tat_e1)
        tat_e2_s = tat_e1_e + len(intron_tat)
        tat_e2_e = tat_e2_s + len(tat_e2)

        rev_e1_s = tat_e2_e + len(igr2)
        rev_e1_e = rev_e1_s + len(rev_e1)
        rev_e2_s = rev_e1_e + len(intron_rev)
        rev_e2_e = rev_e2_s + len(rev_e2)

        full_seq = (
            utr5 + pol_seq + igr1 + tat_e1 + intron_tat + tat_e2 + igr2 + rev_e1 + intron_rev + rev_e2 + utr3
        )
        feats = [
            ParsedFeature("CDS", pol_s, pol_e, strand=1, qualifiers={"ID": [f"cds_{rid}_Pol"], "gene": ["Pol"]}),
            ParsedFeature(
                "CDS", pres_s, pres_e, strand=1, qualifiers={"ID": [f"cds_{rid}_PreS_S"], "gene": ["PreS_S"]}
            ),
            ParsedFeature("CDS", orfx_s, orfx_e, strand=1, qualifiers={"ID": [f"cds_{rid}_ORF_X"], "gene": ["ORF_X"]}),
            ParsedFeature(
                "CDS",
                tat_e1_s,
                tat_e2_e,
                strand=1,
                phase=0,
                sub_locations=[(tat_e1_s, tat_e1_e), (tat_e2_s, tat_e2_e)],
                qualifiers={"ID": [f"cds_{rid}_tat"], "gene": ["tat"]},
            ),
            ParsedFeature(
                "CDS",
                rev_e1_s,
                rev_e2_e,
                strand=1,
                phase=0,
                sub_locations=[(rev_e1_s, rev_e1_e), (rev_e2_s, rev_e2_e)],
                qualifiers={"ID": [f"cds_{rid}_rev"], "gene": ["rev"]},
            ),
        ]
        seq_lengths[rid] = len(full_seq)
        fasta_entries.append((rid, full_seq))
        feats_by_seq[rid] = feats
        records.append(ParsedRecord(rid, rid, f"Overlap+Spliced {rid}", full_seq, feats))

    return seq_lengths, fasta_entries, feats_by_seq, records


# ------------------------------------------------------------------------------
# Tier 4 Real-World & Application Scenarios (T4-01 .. T4-09)
# ------------------------------------------------------------------------------


@pytest.mark.m4
def test_t4_01_wpdv_realworld_audit(tmp_path: Path, run_smart_align, wpdv_gb_path: Path) -> None:
    """T4-01: WPDV.gb real-world audit (11 genomes, -1 PRF 1ab, MN635448 phase=2, GP4/GP5/GP5a) + validate."""
    out_p = tmp_path / "wpdv_out"
    qc_p = tmp_path / "wpdv_qc.tsv"
    tsv_p = tmp_path / "wpdv_blocks.tsv"
    man_p = tmp_path / "wpdv_manifest.json"

    proc = run_smart_align(
        [
            str(wpdv_gb_path),
            "-o",
            str(out_p),
            "--report",
            "--qc-tsv",
            str(qc_p),
            "--blocks-tsv",
            str(tsv_p),
            "--manifest",
            str(man_p),
        ],
        timeout=300,
    )
    assert proc.returncode == 0, f"WPDV align failed:\n{proc.stdout}\n{proc.stderr}"

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--raw",
            str(wpdv_gb_path),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
        ],
        timeout=120,
    )
    assert val.returncode == 0, f"WPDV validate failed:\n{val.stdout}\n{val.stderr}"

    raw_recs = parse_genbank_independent(wpdv_gb_path)
    assert len(raw_recs) == 11
    raw_seqs = {r.id: r.seq for r in raw_recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert len(aln) == 11
    aln_len = len(next(iter(aln.values())))
    verify_lossless_fasta(raw_seqs, aln)

    # Zero false frameshift rescues across all WPDV CDS blocks
    assert "FSRepaired:" not in proc.stdout and "Frameshift rescue:" not in proc.stdout

    qc_rows = verify_qc_tsv(qc_p, expected_records=set(raw_seqs))
    mn_1ab_rows = [
        row
        for (rid, bname), row in qc_rows.items()
        if rid == "MN635448" and "1ab" in bname.lower() and "part1" in bname.lower()
    ]
    assert mn_1ab_rows, "Missing MN635448 RdRp1ab_part1 QC row"
    assert mn_1ab_rows[0]["status"] == "INTACT"
    assert int(mn_1ab_rows[0]["internal_stops"]) == 0
    assert int(mn_1ab_rows[0]["frameshift_count"]) == 0

    for rid in ("NC_026811", "JN116253"):
        gp4_rows = [
            row
            for (r, bname), row in qc_rows.items()
            if r == rid and ("gp4" in bname.lower() or "gp4" in row["gene"].lower())
        ]
        assert gp4_rows, f"Missing GP4 QC row for {rid}"
        for gp4_row in gp4_rows:
            assert gp4_row["status"] in {"INTACT", "OVERRUN_TRIMMED", "PREMATURE_STOP", "ABSENT", "DEGRADED"}
            assert int(gp4_row["frameshift_count"]) == 0

    for (_rid, _b), row in qc_rows.items():
        if row["status"] == "INTACT":
            assert int(row["frameshift_count"]) == 0

    qc_map = _qc_status_map(qc_rows)
    audits = audit_codon_consistency(
        raw_recs,
        aln,
        tsv_p,
        qc_statuses=qc_map,
        exclude_statuses=frozenset({"ABSENT", "DEGRADED"}),
        min_consistency_pct=100.0,
        check_stop_column=False,
    )
    assert len(audits) == 7
    assert all(
        au.consistent_pct == 100.0 and not au.discordant_records and au.stop_column_ok is not False
        for au in audits.values()
    )

    verify_geneious_zip(
        Path(f"{out_p}.geneious"),
        expect_seq_tracks=False,
        expected_seq_ids=list(raw_seqs),
        expected_aln_len=aln_len,
    )
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )
    verify_manifest_json(
        man_p,
        input_paths=[wpdv_gb_path],
        output_paths=[
            Path(f"{out_p}.fasta"),
            Path(f"{out_p}.gbk"),
            Path(f"{out_p}.gff3"),
            Path(f"{out_p}.geneious"),
        ],
        expected_reference="MN508192",
        expected_block_mode="reference",
    )

    # Confirm MN635448 polyprotein 1ab retains phase=2 in ungapped.gff3
    mn_phases: List[str] = []
    for ln in Path(f"{out_p}.ungapped.gff3").read_text(encoding="utf-8").splitlines():
        if ln and not ln.startswith("#"):
            cols = ln.split("\t")
            if cols[0] == "MN635448" and cols[2] == "CDS" and "1ab" in cols[8].lower():
                mn_phases.append(cols[7])
    assert "2" in mn_phases, f"Expected phase=2 for MN635448 1ab in ungapped.gff3, got {mn_phases}"


@pytest.mark.m4
@pytest.mark.m5
def test_t4_01b_public_nobeco_and_wpdv_fasta_gff_full_audit(
    tmp_path: Path,
    run_smart_align,
    wpdv_fasta_path: Path,
    wpdv_gff_path: Path,
    nobeco_gb_path: Path,
    nobeco_fasta_path: Path,
    nobeco_gff_path: Path,
) -> None:
    """Public real-data audit across Nobeco (.gb, .fasta+.gff, --block-mode union) and WPDV (.fasta+.gff)."""
    # 1. Nobeco FASTA+GFF default reference (PV683359) + strict 100% validation
    nb_out = tmp_path / "nobeco_ref"
    nb_qc = tmp_path / "nobeco_qc.tsv"
    nb_tsv = tmp_path / "nobeco_blocks.tsv"
    nb_man = tmp_path / "nobeco_manifest.json"
    p_nb = run_smart_align(
        [
            str(nobeco_fasta_path),
            "--gff",
            str(nobeco_gff_path),
            "-o",
            str(nb_out),
            "--report",
            "--qc-tsv",
            str(nb_qc),
            "--blocks-tsv",
            str(nb_tsv),
            "--manifest",
            str(nb_man),
        ],
        timeout=300,
    )
    assert p_nb.returncode == 0, f"Nobeco align failed:\n{p_nb.stdout}\n{p_nb.stderr}"
    v_nb = run_smart_align(
        [
            "validate",
            str(f"{nb_out}.fasta"),
            "--raw",
            str(nobeco_fasta_path),
            "--gff",
            str(nobeco_gff_path),
            "--manifest",
            str(nb_man),
            "--qc-tsv",
            str(nb_qc),
            "--min-codon-consistency",
            "100",
        ],
        timeout=120,
    )
    assert v_nb.returncode == 0, f"Nobeco validate failed:\n{v_nb.stdout}\n{v_nb.stderr}"
    raw_nb = parse_fasta_independent(nobeco_fasta_path)
    aln_nb = parse_fasta_independent(Path(f"{nb_out}.fasta"))
    assert len(aln_nb) == 10
    verify_lossless_fasta(raw_nb, aln_nb)

    # 2. Nobeco --block-mode union with OK067319 ref (lacks ORFx) recovers hypothetical protein (ORFx)
    nb_u_out = tmp_path / "nobeco_union"
    nb_u_qc = tmp_path / "nobeco_u_qc.tsv"
    nb_u_tsv = tmp_path / "nobeco_u_blocks.tsv"
    nb_u_man = tmp_path / "nobeco_u_manifest.json"
    p_u = run_smart_align(
        [
            str(nobeco_fasta_path),
            "--gff",
            str(nobeco_gff_path),
            "-r",
            "OK067319",
            "--block-mode",
            "union",
            "-o",
            str(nb_u_out),
            "--qc-tsv",
            str(nb_u_qc),
            "--blocks-tsv",
            str(nb_u_tsv),
            "--manifest",
            str(nb_u_man),
        ],
        timeout=300,
    )
    assert p_u.returncode == 0, f"Nobeco union align failed:\n{p_u.stdout}\n{p_u.stderr}"
    v_u = run_smart_align(
        [
            "validate",
            str(f"{nb_u_out}.fasta"),
            "--raw",
            str(nobeco_fasta_path),
            "--gff",
            str(nobeco_gff_path),
            "--manifest",
            str(nb_u_man),
            "--qc-tsv",
            str(nb_u_qc),
            "--min-codon-consistency",
            "100",
        ],
        timeout=120,
    )
    assert v_u.returncode == 0, f"Nobeco union validate failed:\n{v_u.stdout}\n{v_u.stderr}"
    with nb_u_tsv.open("r", encoding="utf-8") as fh:
        u_cds = [r for r in csv.DictReader(fh, delimiter="\t") if r["block_type"] == "CDS"]
    assert any(
        int(r["ref_start"]) == int(r["ref_end"]) and int(r["aln_length"]) >= 570
        for r in u_cds
    ), f"Expected zero-length-anchor ORFx/NS7b accessory CDS (>=570 bp) recovered in Nobeco union mode: {u_cds}"

    # 3. Nobeco.gb and WPDV.fasta+WPDV.gff pairs align and validate at 100%
    for label, cmd_in, val_in in [
        ("nobeco_gb", [str(nobeco_gb_path)], ["--raw", str(nobeco_gb_path)]),
        (
            "wpdv_fa_gff",
            [str(wpdv_fasta_path), "--gff", str(wpdv_gff_path)],
            ["--raw", str(wpdv_fasta_path), "--gff", str(wpdv_gff_path)],
        ),
    ]:
        out_p = tmp_path / label
        qc_p = tmp_path / f"{label}_qc.tsv"
        man_p = tmp_path / f"{label}_manifest.json"
        pr = run_smart_align(
            [*cmd_in, "-o", str(out_p), "--qc-tsv", str(qc_p), "--manifest", str(man_p)],
            timeout=300,
        )
        assert pr.returncode == 0, f"{label} align failed:\n{pr.stdout}\n{pr.stderr}"
        vr = run_smart_align(
            [
                "validate",
                str(f"{out_p}.fasta"),
                *val_in,
                "--manifest",
                str(man_p),
                "--qc-tsv",
                str(qc_p),
                "--min-codon-consistency",
                "100",
            ],
            timeout=120,
        )
        assert vr.returncode == 0, f"{label} validate failed:\n{vr.stdout}\n{vr.stderr}"


@pytest.mark.m4
@pytest.mark.skipif(
    not PRIVATE_COV_FASTA.exists() or not PRIVATE_COV_GFF.exists(),
    reason="Private AUS.CoV dataset not present in examples/private/",
)
def test_t4_02_aus_cov_realworld_audit(
    tmp_path: Path,
    run_smart_align,
    aus_cov_fasta_path: Path,
    aus_cov_gff_path: Path,
) -> None:
    """T4-02: AUS CoV audit (25 genomes, 0 false rescues on M & ORFx, PV683364 ABSENT, ~100% ORFx consistency)."""
    out_p = tmp_path / "cov_out"
    qc_p = tmp_path / "cov_qc.tsv"
    tsv_p = tmp_path / "cov_blocks.tsv"
    man_p = tmp_path / "cov_manifest.json"

    proc = run_smart_align(
        [
            str(aus_cov_fasta_path),
            "--gff",
            str(aus_cov_gff_path),
            "-o",
            str(out_p),
            "--report",
            "--qc-tsv",
            str(qc_p),
            "--blocks-tsv",
            str(tsv_p),
            "--manifest",
            str(man_p),
        ],
        timeout=600,
    )
    assert proc.returncode == 0, f"AUS CoV align failed:\n{proc.stdout}\n{proc.stderr}"

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--gff",
            str(aus_cov_gff_path),
            "--raw",
            str(aus_cov_fasta_path),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
        ],
        timeout=120,
    )
    assert val.returncode == 0, f"AUS CoV validate failed:\n{val.stdout}\n{val.stderr}"

    raw_fa = parse_fasta_independent(aus_cov_fasta_path)
    assert len(raw_fa) == 25
    gff_map = parse_gff3_independent(aus_cov_gff_path)
    assert len(gff_map) == 25
    raw_recs = [ParsedRecord(rid, rid, rid, seq, gff_map.get(rid, [])) for rid, seq in raw_fa.items()]

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert len(aln) == 25
    aln_len = len(next(iter(aln.values())))
    verify_lossless_fasta(raw_fa, aln)

    # Zero false frameshift rescues on CoV M & ORFx
    assert "FSRepaired:" not in proc.stdout and "Frameshift rescue:" not in proc.stdout

    qc_rows = verify_qc_tsv(qc_p, expected_records=set(raw_fa))

    # M gene intact with 0 frameshift rescues
    m_rows = {
        rid: row
        for (rid, bname), row in qc_rows.items()
        if "membrane glycoprotein" in bname.lower() or row["gene"].lower() in ("m", "membrane glycoprotein cds")
    }
    assert m_rows, "No M (membrane glycoprotein) QC rows found"
    for target_substr in ("PV683364", "OK067319", "ARRED041_23"):
        matched_rids = [rid for rid in m_rows if target_substr in rid]
        assert matched_rids, f"Missing {target_substr} in M QC rows"
        for rid in matched_rids:
            assert m_rows[rid]["status"] == "INTACT"
            assert int(m_rows[rid]["frameshift_count"]) == 0
            assert int(m_rows[rid]["internal_stops"]) == 0

    # ORFx / hypothetical protein CDS: 14 carrying records INTACT, 11 lacking records ABSENT
    orfx_carrying_ids = {
        rid
        for rid, feats in gff_map.items()
        if any(
            f.feature_type == "CDS"
            and ("orfx" in f.gene_name.lower() or "hypothetical protein" in f.gene_name.lower())
            for f in feats
        )
    }
    orfx_lacking_ids = set(raw_fa.keys()) - orfx_carrying_ids
    assert len(orfx_carrying_ids) == 14 and len(orfx_lacking_ids) == 11

    orfx_rows = {
        rid: row
        for (rid, bname), row in qc_rows.items()
        if "hypothetical protein" in bname.lower()
        or "orfx" in bname.lower()
        or row["gene"].lower() in ("orfx", "hypothetical protein cds")
    }
    assert len(orfx_rows) == 25
    for rid in orfx_carrying_ids:
        assert orfx_rows[rid]["status"] == "INTACT", f"Expected INTACT for carrying {rid}: {orfx_rows[rid]}"
        assert int(orfx_rows[rid]["frameshift_count"]) == 0
        assert int(orfx_rows[rid]["internal_stops"]) == 0
    for rid in orfx_lacking_ids:
        assert orfx_rows[rid]["status"] == "ABSENT", f"Expected ABSENT for lacking {rid}: {orfx_rows[rid]}"

    # ORF1b phase=2 records INTACT and retain phase=2 in ungapped.gff3
    orf1b_annotated_ids = {
        rid
        for rid, feats in gff_map.items()
        if any(f.feature_type == "CDS" and "1b" in f.gene_name.lower() and f.phase == 2 for f in feats)
    }
    assert len(orf1b_annotated_ids) == 16
    part2_rows = {
        rid: row
        for (rid, bname), row in qc_rows.items()
        if "1ab" in bname.lower() and "part2" in bname.lower()
    }
    for rid in orf1b_annotated_ids:
        assert part2_rows[rid]["status"] == "INTACT"
        assert int(part2_rows[rid]["frameshift_count"]) == 0

    ugff_orf1b_phases: Dict[str, List[str]] = {}
    for ln in Path(f"{out_p}.ungapped.gff3").read_text(encoding="utf-8").splitlines():
        if ln and not ln.startswith("#"):
            cols = ln.split("\t")
            if cols[2] == "CDS" and "1b" in cols[8].lower():
                ugff_orf1b_phases.setdefault(cols[0], []).append(cols[7])
    for rid in orf1b_annotated_ids:
        assert "2" in ugff_orf1b_phases.get(rid, []), f"Expected phase=2 on ORF1b for {rid}"

    qc_map = _qc_status_map(qc_rows)
    audits = audit_codon_consistency(
        raw_recs,
        aln,
        tsv_p,
        qc_statuses=qc_map,
        exclude_statuses=frozenset({"ABSENT", "DEGRADED"}),
        min_consistency_pct=99.9,
        check_stop_column=False,
    )
    assert len(audits) == 10
    orfx_audits = [au for k, au in audits.items() if "orfx" in k.lower() or "hypothetical protein" in k.lower()]
    assert len(orfx_audits) == 1 and orfx_audits[0].consistent_pct >= 99.9

    verify_geneious_zip(
        Path(f"{out_p}.geneious"),
        expect_seq_tracks=False,
        expected_seq_ids=list(raw_fa),
        expected_aln_len=aln_len,
    )
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_fa,
    )
    verify_manifest_json(
        man_p,
        input_paths=[aus_cov_fasta_path, aus_cov_gff_path],
        output_paths=[
            Path(f"{out_p}.fasta"),
            Path(f"{out_p}.gbk"),
            Path(f"{out_p}.gff3"),
            Path(f"{out_p}.geneious"),
        ],
        expected_reference="CoV_2d-iii_ACRED002_7_PV683359",
        expected_block_mode="reference",
    )


@pytest.mark.m5
@pytest.mark.skipif(
    not PRIVATE_COV_FASTA.exists() or not PRIVATE_COV_GFF.exists(),
    reason="Private AUS.CoV dataset not present in examples/private/",
)
def test_t4_03_aus_cov_union_architecture_pv683364_ref(
    tmp_path: Path,
    run_smart_align,
    aus_cov_fasta_path: Path,
    aus_cov_gff_path: Path,
) -> None:
    """T4-03: AUS CoV --block-mode union w/ PV683364 ref recovers ORFx across 14 carriers & gaps PV683364."""
    ref_id = "CoV_2d-vi_ARRED001_51-16-57_PV683364"
    out_p = tmp_path / "cov_union"
    qc_p = tmp_path / "cov_union_qc.tsv"
    tsv_p = tmp_path / "cov_union_blocks.tsv"
    man_p = tmp_path / "cov_union_manifest.json"

    proc = run_smart_align(
        [
            str(aus_cov_fasta_path),
            "--gff",
            str(aus_cov_gff_path),
            "-r",
            ref_id,
            "--block-mode",
            "union",
            "-o",
            str(out_p),
            "--qc-tsv",
            str(qc_p),
            "--blocks-tsv",
            str(tsv_p),
            "--manifest",
            str(man_p),
        ],
        timeout=600,
    )
    assert proc.returncode == 0, f"AUS CoV union align failed:\n{proc.stdout}\n{proc.stderr}"

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--gff",
            str(aus_cov_gff_path),
            "--raw",
            str(aus_cov_fasta_path),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
        ],
        timeout=120,
    )
    assert val.returncode == 0, f"AUS CoV union validate failed:\n{val.stdout}\n{val.stderr}"

    raw_fa = parse_fasta_independent(aus_cov_fasta_path)
    gff_map = parse_gff3_independent(aus_cov_gff_path)
    raw_recs = [ParsedRecord(rid, rid, rid, seq, gff_map.get(rid, [])) for rid, seq in raw_fa.items()]
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert len(aln) == 25
    verify_lossless_fasta(raw_fa, aln)

    with tsv_p.open("r", encoding="utf-8") as fh:
        b_rows = list(csv.DictReader(fh, delimiter="\t"))
    cds_rows = [r for r in b_rows if r["block_type"] == "CDS"]

    orfx_idx = next(
        (
            i
            for i, r in enumerate(cds_rows)
            if "orfx" in r["block_name"].lower() or "hypothetical" in r["block_name"].lower()
        ),
        None,
    )
    assert orfx_idx is not None, f"ORFx/hypothetical CDS block not recovered in union blocks: {cds_rows}"
    idx_7a = next(i for i, r in enumerate(cds_rows) if "7a" in r["block_name"].lower())
    idx_7b = next(i for i, r in enumerate(cds_rows) if "7b" in r["block_name"].lower())
    assert idx_7a < orfx_idx < idx_7b, f"ORFx block not placed syntenically between 7a and 7b: {cds_rows}"

    orfx_block = cds_rows[orfx_idx]
    orfx_name = orfx_block["block_name"]
    a0, a1 = int(orfx_block["aln_start"]), int(orfx_block["aln_end"])
    assert int(orfx_block["aln_length"]) >= 570
    assert set(aln[ref_id][a0:a1]) == {"-"}, "Expected PV683364 to be 100% gaps in ORFx union block"

    orfx_carrying_ids = {
        rid
        for rid, feats in gff_map.items()
        if any(
            f.feature_type == "CDS"
            and ("orfx" in f.gene_name.lower() or "hypothetical protein" in f.gene_name.lower())
            for f in feats
        )
    }
    orfx_lacking_ids = set(raw_fa.keys()) - orfx_carrying_ids
    assert len(orfx_carrying_ids) == 14 and len(orfx_lacking_ids) == 11

    qc_rows = verify_qc_tsv(qc_p, expected_records=set(raw_fa))
    for rid in orfx_carrying_ids:
        ungapped_slice = aln[rid][a0:a1].replace("-", "")
        assert len(ungapped_slice) >= 570, f"Truncated ORFx for {rid}: {len(ungapped_slice)}"
        assert qc_rows[(rid, orfx_name)]["status"] == "INTACT"
        assert int(qc_rows[(rid, orfx_name)]["frameshift_count"]) == 0
    for rid in orfx_lacking_ids:
        assert qc_rows[(rid, orfx_name)]["status"] == "ABSENT"

    qc_map = _qc_status_map(qc_rows)
    audits = audit_codon_consistency(
        raw_recs,
        aln,
        tsv_p,
        qc_statuses=qc_map,
        exclude_statuses=frozenset({"ABSENT", "DEGRADED"}),
        min_consistency_pct=100.0,
        check_stop_column=False,
    )
    assert orfx_name in audits and audits[orfx_name].consistent_pct == 100.0
    assert all(au.consistent_pct == 100.0 for au in audits.values())

    verify_manifest_json(
        man_p,
        input_paths=[aus_cov_fasta_path, aus_cov_gff_path],
        output_paths=[
            Path(f"{out_p}.fasta"),
            Path(f"{out_p}.gbk"),
            Path(f"{out_p}.gff3"),
            Path(f"{out_p}.geneious"),
        ],
        expected_reference=ref_id,
        expected_block_mode="union",
    )


@pytest.mark.m4
def test_t4_04_ambisense_segmented_virus_lassa_sl(tmp_path: Path, run_smart_align) -> None:
    """T4-04: Ambisense segmented virus (S ~3.4 kb +GPC/-NP & L ~7.2 kb +Z/-L, hairpin IGR, mixed annotations)."""
    recs, expected_groups = _generate_lassa_ambisense_panel(random.Random(404))
    in_gb = write_genbank_file(tmp_path / "lassa_sl.gb", recs)
    out_p = tmp_path / "lassa_out"
    qc_p = tmp_path / "lassa_qc.tsv"
    man_p = tmp_path / "lassa_manifest.json"

    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--segmented",
            "--qc-tsv",
            str(qc_p),
            "--manifest",
            str(man_p),
        ],
        timeout=300,
    )
    assert proc.returncode == 0, f"Segmented Lassa align failed:\n{proc.stdout}\n{proc.stderr}"

    seg_fastas = _discover_segment_fastas(out_p)
    assert len(seg_fastas) == 2, f"Expected 2 per-segment FASTAs, got {seg_fastas}"

    raw_map = {r.id: r.seq for r in recs}
    clustered_groups: List[Set[str]] = []
    for sf in seg_fastas:
        aln = parse_fasta_independent(sf)
        assert len(aln) == 6
        seg_ids = set(aln.keys())
        clustered_groups.append(seg_ids)
        verify_lossless_fasta({k: raw_map[k] for k in seg_ids}, aln)

        stem = sf.with_suffix("")
        expected_minus = {"NP"} if seg_ids == expected_groups["S"] else {"L"}
        ga = verify_geneious_zip(
            Path(f"{stem}.geneious"),
            expected_seq_ids=list(seg_ids),
            expected_aln_len=len(next(iter(aln.values()))),
            expected_minus_genes=expected_minus,
        )
        # Hairpin IGR and UTRs must stay Nucleotide MSA blocks
        nt_blocks = [b for b in ga.consensus_blocks if b["type"] == "Smart-Align: Nucleotide MSA"]
        assert len(nt_blocks) >= 3, f"Expected 5'UTR, hairpin IGR, 3'UTR non-coding blocks in {ga.consensus_blocks}"

        audits = audit_codon_consistency(
            recs,
            aln,
            Path(f"{stem}.geneious"),
            min_consistency_pct=100.0,
            check_unannotated=True,
        )
        assert len(audits) == 2
        assert {au.strand for au in audits.values()} == {1, -1}
        assert all(au.consistent_pct == 100.0 and au.unannotated_frame_ok is True for au in audits.values())

        val = run_smart_align(
            ["validate", str(Path(f"{stem}.geneious")), "--min-codon-consistency", "100"],
            timeout=120,
        )
        assert val.returncode == 0, f"Per-segment validate failed for {sf.name}:\n{val.stdout}\n{val.stderr}"

    assert set(map(frozenset, clustered_groups)) == {
        frozenset(expected_groups["S"]),
        frozenset(expected_groups["L"]),
    }

    verify_qc_tsv(qc_p, expected_records=set(raw_map))
    verify_manifest_json(man_p, input_paths=[in_gb], output_paths=seg_fastas)


@pytest.mark.m4
def test_t4_05_circular_bidirectional_dna_virus(tmp_path: Path, run_smart_align) -> None:
    """T4-05: 8 circular Circovirus-like genomes (~2.0 kb, +Rep, -Cap) with rotated origin-spanning ORFs."""
    recs = _generate_circovirus_panel(random.Random(405))
    in_gb = write_genbank_file(tmp_path / "circo8.gb", recs)
    gb_text = in_gb.read_text(encoding="utf-8")
    assert "join(" in gb_text and "complement(join(" in gb_text

    out_p = tmp_path / "circo_out"
    qc_p = tmp_path / "circo_qc.tsv"
    man_p = tmp_path / "circo_manifest.json"
    tsv_p = tmp_path / "circo_blocks.tsv"

    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--circular",
            "--qc-tsv",
            str(qc_p),
            "--manifest",
            str(man_p),
            "--blocks-tsv",
            str(tsv_p),
        ],
        timeout=180,
    )
    assert proc.returncode == 0, f"Circular align failed:\n{proc.stdout}\n{proc.stderr}"

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--raw",
            str(in_gb),
            "--blocks-tsv",
            str(tsv_p),
            "--manifest",
            str(man_p),
            "--min-codon-consistency",
            "100",
        ],
        timeout=120,
    )
    assert val.returncode == 0, f"Circular validate failed:\n{val.stdout}\n{val.stderr}"

    raw_seqs = {r.id: r.seq for r in recs}
    qc_rows = verify_qc_tsv(qc_p, expected_records=set(raw_seqs))
    qc_tf = _transforms_from_qc(qc_rows)
    man = verify_manifest_json(
        man_p,
        input_paths=[in_gb],
        output_paths=[
            Path(f"{out_p}.fasta"),
            Path(f"{out_p}.gbk"),
            Path(f"{out_p}.gff3"),
            Path(f"{out_p}.geneious"),
        ],
        expected_reference="circ_1",
        expected_block_mode="reference",
    )
    tf = man["transforms"]
    for rid in ("circ_1", "circ_2", "circ_3", "circ_4"):
        assert tf[rid]["rotation_offset"] == 0 and qc_tf[rid]["rotation_offset"] == 0
        assert tf[rid]["flipped"] is False
    for rid in ("circ_5", "circ_6", "circ_7", "circ_8"):
        assert tf[rid]["rotation_offset"] > 0 and qc_tf[rid]["rotation_offset"] == tf[rid]["rotation_offset"]
        assert tf[rid]["flipped"] is False

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert len(aln) == 8
    aln_len = len(next(iter(aln.values())))
    assert aln_len < 2060, f"Expected no wraparound duplication, got aln_len={aln_len}"
    verify_lossless_fasta(raw_seqs, aln, transforms=tf)

    verify_geneious_zip(
        Path(f"{out_p}.geneious"),
        expected_seq_ids=list(raw_seqs),
        expected_aln_len=aln_len,
        expected_minus_genes={"Cap"},
    )
    audits = audit_codon_consistency(
        recs,
        aln,
        tsv_p,
        transforms=tf,
        min_consistency_pct=100.0,
    )
    assert len(audits) == 2
    assert {au.strand for au in audits.values()} == {1, -1}
    assert all(au.consistent_pct == 100.0 for au in audits.values())


@pytest.mark.m4
def test_t4_06_mixed_forward_and_rc_contig_panel(tmp_path: Path, run_smart_align) -> None:
    """T4-06: 10-genome panel (4 fwd annotated, 3 RC GFF3-annotated, 3 RC unannotated) w/ --auto-orient."""
    recs, gff_feats = _generate_mixed_rc_panel(random.Random(406))
    in_fa = write_fasta_file(tmp_path / "mixed_rc10.fasta", [(r.id, r.seq) for r in recs])
    in_gff = write_gff3_file(
        tmp_path / "mixed_rc10.gff3",
        {rid: len(next(r.seq for r in recs if r.id == rid)) for rid in gff_feats},
        gff_feats,
    )
    out_p = tmp_path / "rc10_out"
    qc_p = tmp_path / "rc10_qc.tsv"
    man_p = tmp_path / "rc10_manifest.json"
    tsv_p = tmp_path / "rc10_blocks.tsv"

    proc = run_smart_align(
        [
            str(in_fa),
            "--gff",
            str(in_gff),
            "-o",
            str(out_p),
            "--auto-orient",
            "--qc-tsv",
            str(qc_p),
            "--manifest",
            str(man_p),
            "--blocks-tsv",
            str(tsv_p),
        ],
        timeout=180,
    )
    assert proc.returncode == 0, f"Mixed RC align failed:\n{proc.stdout}\n{proc.stderr}"

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--gff",
            str(in_gff),
            "--raw",
            str(in_fa),
            "--blocks-tsv",
            str(tsv_p),
            "--manifest",
            str(man_p),
            "--min-codon-consistency",
            "100",
        ],
        timeout=120,
    )
    assert val.returncode == 0, f"Mixed RC validate failed:\n{val.stdout}\n{val.stderr}"

    raw_seqs = {r.id: r.seq for r in recs}
    qc_rows = verify_qc_tsv(qc_p, expected_records=set(raw_seqs))
    qc_tf = _transforms_from_qc(qc_rows)
    man = verify_manifest_json(
        man_p,
        input_paths=[in_fa, in_gff],
        output_paths=[
            Path(f"{out_p}.fasta"),
            Path(f"{out_p}.gbk"),
            Path(f"{out_p}.gff3"),
            Path(f"{out_p}.geneious"),
        ],
    )
    tf = man["transforms"]
    for i in range(1, 5):
        rid = f"fwd_ann_{i}"
        assert tf[rid]["flipped"] is False and qc_tf[rid]["flipped"] is False
    for rid in ("rc_ann_1", "rc_ann_2", "rc_ann_3", "rc_unann_1", "rc_unann_2", "rc_unann_3"):
        assert tf[rid]["flipped"] is True and qc_tf[rid]["flipped"] is True

    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert len(aln) == 10
    verify_lossless_fasta(raw_seqs, aln, transforms=tf)

    oriented_raw_seqs = {
        rid: revcomp(seq) if tf[rid]["flipped"] else seq
        for rid, seq in raw_seqs.items()
    }
    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=oriented_raw_seqs,
    )

    audits = audit_codon_consistency(
        recs,
        aln,
        tsv_p,
        transforms=tf,
        min_consistency_pct=100.0,
        check_unannotated=True,
    )
    assert len(audits) == 2
    assert all(au.consistent_pct == 100.0 and au.unannotated_frame_ok is True for au in audits.values())


@pytest.mark.slow
@pytest.mark.m4
def test_t4_07_500_genome_15kb_viral_panel_benchmark(tmp_path: Path, run_smart_align) -> None:
    """T4-07: 500-genome x 15 kb benchmark w/ --scale-mode --core-size 50 --accuracy fast --report -t 4."""
    t0 = time.perf_counter()
    recs = _generate_500x15kb_benchmark_panel(random.Random(407))
    gen_elapsed = time.perf_counter() - t0
    assert gen_elapsed < 2.0, f"500x15kb synthetic generator took {gen_elapsed:.2f}s (>= 2.0s)"
    assert len(recs) == 500

    in_gb = write_genbank_file(tmp_path / "panel_500x15kb.gb", recs)
    out_p = tmp_path / "scale500_out"
    man_p = tmp_path / "scale500_manifest.json"
    tsv_p = tmp_path / "scale500_blocks.tsv"

    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--scale-mode",
            "--core-size",
            "50",
            "--accuracy",
            "fast",
            "--report",
            "--manifest",
            str(man_p),
            "--blocks-tsv",
            str(tsv_p),
            "-t",
            "4",
        ],
        timeout=300,
    )
    assert proc.returncode == 0, f"500x15kb scale align failed:\n{proc.stdout}\n{proc.stderr}"

    for g_idx in range(1, 6):
        assert f"Gene{g_idx}" in proc.stdout, f"Missing Gene{g_idx} in --report stdout"
    assert "NT Id%" in proc.stdout or "NON_CODING" in proc.stdout

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--raw",
            str(in_gb),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
        ],
        timeout=180,
    )
    assert val.returncode == 0, f"500x15kb validate failed:\n{val.stdout}\n{val.stderr}"

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    assert len(aln) == 500
    verify_lossless_fasta(raw_seqs, aln)
    verify_manifest_json(man_p, input_paths=[in_gb], expected_reference="scale_0001", expected_block_mode="reference")

    audits = audit_codon_consistency(
        recs,
        aln,
        tsv_p,
        min_consistency_pct=100.0,
        check_unannotated=True,
    )
    assert len(audits) == 5
    assert all(au.consistent_pct == 100.0 and au.unannotated_frame_ok is True for au in audits.values())


@pytest.mark.m4
def test_t4_08_downstream_phylogenetics_nexus_and_hyphy(tmp_path: Path, run_smart_align) -> None:
    """T4-08: Downstream phylogenetics (--overlap-mode primary --partitions --per-gene-dir --strip-stops BED/TSV)."""
    recs = _generate_phylo_multi_gene_panel(random.Random(408), n_seqs=5)
    in_gb = write_genbank_file(tmp_path / "phylo5.gb", recs)
    out_p = tmp_path / "phylo_out"
    nex_p = tmp_path / "phylo_parts.nex"
    pg_dir = tmp_path / "phylo_genes"
    bed_p = tmp_path / "phylo_blocks.bed"
    tsv_p = tmp_path / "phylo_blocks.tsv"

    proc = run_smart_align(
        [
            str(in_gb),
            "-o",
            str(out_p),
            "--overlap-mode",
            "primary",
            "--priority-genes",
            "Gene1",
            "--partitions",
            str(nex_p),
            "--per-gene-dir",
            str(pg_dir),
            "--strip-stops",
            "--blocks-bed",
            str(bed_p),
            "--blocks-tsv",
            str(tsv_p),
        ],
        timeout=180,
    )
    assert proc.returncode == 0, f"Phylo align failed:\n{proc.stdout}\n{proc.stderr}"

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--raw",
            str(in_gb),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
        ],
        timeout=120,
    )
    assert val.returncode == 0, f"Phylo validate failed:\n{val.stdout}\n{val.stderr}"

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    aln_len = len(next(iter(aln.values())))
    verify_lossless_fasta(raw_seqs, aln)

    b_rows = verify_blocks_bed_and_tsv(bed_p, tsv_p, aln_len)
    assert any(r["block_type"] == "CDS_OVERLAP" for r in b_rows)
    assert any(r["block_type"] == "CDS" and int(r["strand"]) == -1 for r in b_rows)
    assert any(r["block_type"] == "NON_CODING" for r in b_rows)

    parse_nexus_sets_and_verify(nex_p, aln_len, expected_blocks=b_rows)
    pg_parsed = verify_per_gene_dir(
        pg_dir,
        expected_genes=["Gene1", "Gene2", "Gene3", "Gene4"],
        strip_stops=True,
    )
    assert len(pg_parsed) >= 4

    audits = audit_codon_consistency(recs, aln, tsv_p, allow_overlap=True, min_consistency_pct=100.0)
    assert audits
    assert all(au.consistent_pct == 100.0 for au in audits.values())

    # Conditional dry-runs when IQ-TREE / HyPhy are installed on PATH
    iqtree_bin = shutil.which("iqtree3") or shutil.which("iqtree2")
    if iqtree_bin:
        iq_proc = subprocess.run(
            [
                iqtree_bin,
                "-s",
                str(f"{out_p}.fasta"),
                "-p",
                str(nex_p),
                "-m",
                "GTR",
                "-n",
                "0",
                "-redo",
                "-pre",
                str(tmp_path / "iqtree_dry"),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert iq_proc.returncode == 0, f"IQ-TREE dry-run failed:\n{iq_proc.stdout}\n{iq_proc.stderr}"

    hyphy_bin = shutil.which("hyphy")
    if hyphy_bin:
        tree_nwk = tmp_path / "phylo.nwk"
        tree_nwk.write_text("(iso_1,iso_2,(iso_3,(iso_4,iso_5)));\n", encoding="utf-8")
        gene3_fa = next(p for p in pg_dir.glob("*Gene3*.fasta") if not p.name.endswith(".aa.fasta"))
        hy_proc = subprocess.run(
            [hyphy_bin, "CPU=1", "fel", "--alignment", str(gene3_fa), "--tree", str(tree_nwk), "--code", "Universal"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert hy_proc.returncode == 0, f"HyPhy FEL dry-run failed:\n{hy_proc.stdout}\n{hy_proc.stderr}"


@pytest.mark.m4
def test_t4_09_overlap_dense_and_non_triplet_spliced_exons(tmp_path: Path, run_smart_align) -> None:
    """T4-09: Overlap-dense Pol (+PreS_S frame +1, +ORF_X frame +2) & HIV-like spliced tat/rev (71+145 bp)."""
    seq_lengths, fasta_entries, feats_by_seq, recs = _generate_overlap_and_spliced_panel(random.Random(409), n_seqs=4)
    in_fa = write_fasta_file(tmp_path / "ov_spliced.fasta", fasta_entries)
    in_gff = write_gff3_file(tmp_path / "ov_spliced.gff3", seq_lengths, feats_by_seq)
    out_p = tmp_path / "ovspl_out"
    tsv_p = tmp_path / "ovspl_blocks.tsv"
    bed_p = tmp_path / "ovspl_blocks.bed"
    nex_p = tmp_path / "ovspl_parts.nex"
    pg_dir = tmp_path / "ovspl_genes"

    proc = run_smart_align(
        [
            str(in_fa),
            "--gff",
            str(in_gff),
            "-o",
            str(out_p),
            "--overlap-mode",
            "primary",
            "--priority-genes",
            "Pol",
            "--blocks-tsv",
            str(tsv_p),
            "--blocks-bed",
            str(bed_p),
            "--partitions",
            str(nex_p),
            "--per-gene-dir",
            str(pg_dir),
            "--strip-stops",
        ],
        timeout=180,
    )
    assert proc.returncode == 0, f"Overlap+spliced align failed:\n{proc.stdout}\n{proc.stderr}"

    val = run_smart_align(
        [
            "validate",
            str(f"{out_p}.fasta"),
            "--gff",
            str(in_gff),
            "--raw",
            str(in_fa),
            "--blocks-tsv",
            str(tsv_p),
            "--min-codon-consistency",
            "100",
        ],
        timeout=120,
    )
    assert val.returncode == 0, f"Overlap+spliced validate failed:\n{val.stdout}\n{val.stderr}"

    raw_seqs = {r.id: r.seq for r in recs}
    aln = parse_fasta_independent(Path(f"{out_p}.fasta"))
    aln_len = len(next(iter(aln.values())))
    verify_lossless_fasta(raw_seqs, aln)

    b_rows = verify_blocks_bed_and_tsv(bed_p, tsv_p, aln_len)
    ov_rows = [r for r in b_rows if r["block_type"] == "CDS_OVERLAP"]
    assert len(ov_rows) >= 2, f"Expected >= 2 CDS_OVERLAP blocks (Pol+PreS_S, Pol+ORF_X), got {b_rows}"
    if any("priority_gene" in r for r in ov_rows):
        assert all(r.get("priority_gene") == "Pol" for r in ov_rows)

    g_audit = verify_geneious_zip(
        Path(f"{out_p}.geneious"),
        expect_seq_tracks=False,
        expected_seq_ids=list(raw_seqs),
        expected_aln_len=aln_len,
    )
    ov_blocks = [
        b
        for b in g_audit.consensus_blocks
        if b["type"] == "Smart-Align: Codon MSA"
        and (
            "OVERLAP" in b["description"].upper()
            or "OVERLAP" in b["qualifiers"].get("block_name", "").upper()
        )
    ]
    assert len(ov_blocks) >= 2, f"Expected >= 2 overlap Codon MSA consensus blocks, got {g_audit.consensus_blocks}"
    assert all(b["qualifiers"].get("priority_gene") == "Pol" for b in ov_blocks)

    for gene_lbl in ("tat", "rev"):
        p2_rows = [r for r in b_rows if gene_lbl in r["block_name"].lower() and "part2" in r["block_name"].lower()]
        assert p2_rows, f"Missing {gene_lbl} exon-2 block in {b_rows}"
        assert p2_rows[0]["prefix_cols"] == "1"
        assert p2_rows[0]["reading_frame"] == "2"

    verify_gff3_and_gbk(
        Path(f"{out_p}.gff3"),
        Path(f"{out_p}.ungapped.gff3"),
        Path(f"{out_p}.gbk"),
        aligned_seqs=aln,
        raw_seqs=raw_seqs,
    )

    audits = audit_codon_consistency(recs, aln, tsv_p, allow_overlap=True, min_consistency_pct=100.0)
    assert audits
    assert all(au.consistent_pct == 100.0 for au in audits.values())

    parse_nexus_sets_and_verify(nex_p, aln_len, expected_blocks=b_rows)
    verify_per_gene_dir(
        pg_dir,
        expected_genes=["Pol", "PreS_S", "ORF_X", "tat", "rev"],
        strip_stops=True,
    )
