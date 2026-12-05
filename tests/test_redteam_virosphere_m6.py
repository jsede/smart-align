"""
M6 Pre-Release Red-Team Hardening Regression Suite.
Covers all defects diagnosed and fixed across Virosphere F1-F15:
  - F15 WPDV ref+nuc & union+pri per-gene MSAs (glycoprotein_5a, envelope_protein, glycoprotein_4)
  - F3p Nested non-carrier reference per-gene MSA internal-stop filtering
  - F4b Non-mod-3 per-gene MSA codon length & split-codon hygiene
  - F1d GFF3 origin-wrap ordering without --circular (+ and - strands)
  - F2b/F12 Divergent (~66-68% NT) --segmented clustering + orphan rejection
  - F9 Dense-IUPAC circular rotation (0 exact ACGT 7-mers)
  - F5 Non-collinear/rearrangement QC flagging (NON_COLLINEAR) & validator failure vs collinear deletion
  - F6 Truncated metagenomic contigs (<30 nt fragments, 1-2 nt 3'-UTR spillover, lifted GFF3 phase & OOB)
  - F8 Compensating non-mod-3 N runs <7 AA apart
  - F13/F14 GFF3 Col 1 escaping, .ungapped.gff3 lifted features, validate --raw --gff, GenBank LOCUS col-29
"""
from __future__ import annotations

import csv
import json
import random
import re
import warnings
from pathlib import Path
from typing import Dict

import pytest

from smart_align import align_file, align_genomes, write_alignment_outputs
from smart_align.codon import is_stop_codon, reverse_complement, translate_dna
from smart_align.io import parse_genbank, parse_gff3, write_fasta, write_gff3
from smart_align.models import FeatureSpan, ViralRecord, resolve_executable
from smart_align.preprocess import assign_segments, find_circular_rotation, rotate_record
from smart_align.validator import validate_alignment

_CODONS_NO_STOP = (
    "GCT", "GCC", "GCA", "GCG", "CGT", "CGC", "CGA", "CGG", "AGA", "AGG",
    "AAT", "AAC", "GAT", "GAC", "TGT", "TGC", "CAA", "CAG", "GAA", "GAG",
    "GGT", "GGC", "GGA", "GGG", "CAT", "CAC", "ATT", "ATC", "ATA", "TTA",
    "TTG", "CTT", "CTC", "CTA", "CTG", "AAA", "AAG", "ATG", "TTT", "TTC",
    "CCT", "CCC", "CCA", "CCG", "TCT", "TCC", "TCA", "TCG", "AGT", "AGC",
    "ACT", "ACC", "ACA", "ACG", "TGG", "TAT", "TAC", "GTT", "GTC", "GTA", "GTG",
)


def _mafft() -> str:
    exe = resolve_executable("mafft")
    if not exe:
        pytest.skip("mafft binary required")
    return exe


def _rand_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def _make_orf(rng: random.Random, n_codons: int, include_stop: bool = True) -> str:
    body = "".join(rng.choice(_CODONS_NO_STOP) for _ in range(max(1, n_codons - (2 if include_stop else 1))))
    return "ATG" + body + ("TAA" if include_stop else "")


def _mutate_synonymous(rng: random.Random, cds: str, rate: float = 0.12) -> str:
    from smart_align.codon import STANDARD_GENETIC_CODE

    out = []
    for i in range(0, len(cds) - 2, 3):
        cod = cds[i : i + 3]
        aa = STANDARD_GENETIC_CODE.get(cod, "X")
        if i == 0 or aa == "*" or rng.random() >= rate:
            out.append(cod)
            continue
        syns = [c for c, a in STANDARD_GENETIC_CODE.items() if a == aa and c != cod]
        out.append(rng.choice(syns) if syns else cod)
    rem = len(cds) % 3
    if rem:
        out.append(cds[-rem:])
    return "".join(out)


def _mutate_div_cds(rng: random.Random, cds: str, target_nt_id: float = 0.67) -> str:
    """Mutates a CDS to roughly target NT identity using mostly synonymous + conservative AA swaps."""
    from smart_align.codon import STANDARD_GENETIC_CODE

    out = []
    for i in range(0, len(cds) - 2, 3):
        cod = cds[i : i + 3]
        if i == 0 or STANDARD_GENETIC_CODE.get(cod) == "*":
            out.append(cod)
            continue
        aa = STANDARD_GENETIC_CODE[cod]
        syns = [c for c, a in STANDARD_GENETIC_CODE.items() if a == aa and c != cod]
        if syns and rng.random() < 0.70:
            out.append(rng.choice(syns))
        elif rng.random() > target_nt_id:
            nc = list(cod)
            pos = rng.randrange(3)
            nc[pos] = rng.choice([b for b in "ACGT" if b != nc[pos]])
            cand = "".join(nc)
            out.append(cand if not is_stop_codon(cand, 1, False) else cod)
        else:
            out.append(cod)
    return "".join(out)


def _read_raw_fasta(path: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            cur = line[1:].strip().split()[0]
            seqs[cur] = ""
        elif cur is not None:
            seqs[cur] += line.strip()
    return seqs


def test_f15_wpdv_per_gene_ref_nuc_and_union_pri(tmp_path: Path) -> None:
    """WPDV ref+nuc and union+pri must retain only NC_026811 & JN116253 in GP5a, E, and GP4 with 0 stops."""
    mafft = _mafft()
    wpdv_gb = Path(__file__).resolve().parents[1] / "examples" / "public" / "WPDV.gb"
    records = parse_genbank(wpdv_gb)

    for tag, bm, om, pg in [
        ("ref_nuc", "reference", "nucleotide", None),
        ("union_pri", "union", "primary", ["E"]),
    ]:
        sub = tmp_path / tag
        res = align_genomes(
            records,
            block_mode=bm,
            overlap_mode=om,
            priority_genes=pg,
            mafft_bin=mafft,
            threads=2,
        )
        outs = write_alignment_outputs(
            res,
            records,
            sub / "wpdv",
            per_gene_dir=sub / "pg",
            strip_stops=True,
            qc_tsv=sub / "qc.tsv",
            manifest=sub / "man.json",
            mafft_bin=mafft,
            threads=2,
        )
        for gene in ("glycoprotein_5a", "envelope_protein", "glycoprotein_4"):
            aa = _read_raw_fasta(sub / "pg" / f"{gene}.aa.fasta")
            nt = _read_raw_fasta(sub / "pg" / f"{gene}.fasta")
            carriers = {rid for rid, seq in aa.items() if seq.replace("-", "")}
            assert carriers == {"NC_026811", "JN116253"}, f"{tag} {gene}: {carriers}"
            assert all(seq.count("*") == 0 for seq in aa.values()), f"{tag} {gene} has stops"
            assert len(next(iter(nt.values()))) % 3 == 0

        # GenBank LOCUS column-29 space check (+ Biopython if installed)
        gbk_lines = outs["gbk"].read_text(encoding="utf-8").splitlines()
        locus_lines = [ln for ln in gbk_lines if ln.startswith("LOCUS")]
        assert len(locus_lines) == 11
        for ln in locus_lines:
            assert ln[28] == " ", f"Missing col-29 space in LOCUS: {ln!r}"
        try:
            from Bio import SeqIO

            with warnings.catch_warnings(record=True) as w_list:
                warnings.simplefilter("always")
                bp_recs = list(SeqIO.parse(str(outs["gbk"]), "genbank"))
                assert len(bp_recs) == 11
                locus_warns = [w for w in w_list if "locus" in str(w.message).lower()]
                assert not locus_warns, [str(w.message) for w in locus_warns]
        except ImportError:
            pass


def test_f3p_nested_non_carrier_ref_per_gene_msa(tmp_path: Path) -> None:
    """When reference lacks nested alt-frame ORFs in ref+nuc mode, per-gene MSAs still gap non-carriers."""
    mafft = _mafft()
    rng = random.Random(6003)
    # Construct a host frame-0 ORF where codons allow stop-free +1/+2 alt ORFs in carrier,
    # and insert explicit stops in +1/+2 frames in non-carrier p_non without hurting frame 0.
    host_codons = ["ATG"] + ["GCT" if i % 2 == 0 else "ACC" for i in range(45)] + ["TAA"]
    host_seq = "".join(host_codons)
    # In carrier, frame +1 starts at 31..121 (len=90) and frame +2 starts at 32..122 (len=90)
    # Check alt frames of GCTACC... have no stop codons: CTA, CCG, TAC, GCT -> L, P, Y, A (0 stops!)
    # In p_non, use frame-0 codons that create stops in +1 (TTAGCT -> TAG) and +2 (GGTAAA -> TAA)
    non_codons = list(host_codons)
    non_codons[15] = "TTA"
    non_codons[16] = "GCT"  # TTAGCT -> +1 has TAG!
    non_codons[20] = "GGT"
    non_codons[21] = "AAA"  # GGTAAA -> +2 has TAA!
    non_seq = "".join(non_codons)

    u = _rand_dna(rng, 20)
    recs = [
        ViralRecord(
            "p_non",
            seq=u + non_seq + u,
            features=[FeatureSpan("CDS", 20, 20 + len(non_seq), 1, qualifiers={"gene": ["Tri0"]})],
        ),
        ViralRecord(
            "p_car1",
            seq=u + host_seq + u,
            features=[
                FeatureSpan("CDS", 20, 20 + len(host_seq), 1, qualifiers={"gene": ["Tri0"]}),
                FeatureSpan("CDS", 20 + 31, 20 + 121, 1, qualifiers={"gene": ["Tri1"]}),
                FeatureSpan("CDS", 20 + 32, 20 + 122, 1, qualifiers={"gene": ["Tri2"]}),
            ],
        ),
        ViralRecord(
            "p_car2",
            seq=u + host_seq + u,
            features=[
                FeatureSpan("CDS", 20, 20 + len(host_seq), 1, qualifiers={"gene": ["Tri0"]}),
                FeatureSpan("CDS", 20 + 31, 20 + 121, 1, qualifiers={"gene": ["Tri1"]}),
                FeatureSpan("CDS", 20 + 32, 20 + 122, 1, qualifiers={"gene": ["Tri2"]}),
            ],
        ),
    ]
    res = align_genomes(recs, reference=recs[0], block_mode="reference", overlap_mode="nucleotide", mafft_bin=mafft)
    write_alignment_outputs(res, recs, tmp_path / "aln", per_gene_dir=tmp_path / "pg", strip_stops=True, mafft_bin=mafft)

    for g in ("Tri1", "Tri2"):
        aa = _read_raw_fasta(tmp_path / "pg" / f"{g}.aa.fasta")
        assert set(aa["p_non"]) == {"-"}
        assert aa["p_car1"].count("*") == 0 and aa["p_car2"].count("*") == 0


def test_f4b_non_mod3_per_gene_msa_clean_codons(tmp_path: Path) -> None:
    """Unsplit non-mod-3 CDS (e.g. RNA editing) emits clean mod-3 per-gene MSA without split-codon gaps."""
    mafft = _mafft()
    rng = random.Random(6004)
    part1 = _make_orf(rng, 25, include_stop=False)  # 75 nt
    part2 = _make_orf(rng, 25, include_stop=True)   # 75 nt
    # Insert 1 extra G at junction -> 151 nt (% 3 == 1), non-mod-3 genomic CDS
    edited_ref = part1 + "G" + part2
    edited_del = part1[:-6] + "G" + part2
    u = _rand_dna(rng, 20)
    recs = [
        ViralRecord("e_ref", seq=u + edited_ref + u, features=[FeatureSpan("CDS", 20, 20 + len(edited_ref), 1, qualifiers={"gene": ["P_edited"]})]),
        ViralRecord("e_del", seq=u + edited_del + u, features=[FeatureSpan("CDS", 20, 20 + len(edited_del), 1, qualifiers={"gene": ["P_edited"]})]),
    ]
    res = align_genomes(recs, reference=recs[0], mafft_bin=mafft)
    write_alignment_outputs(
        res,
        recs,
        tmp_path / "aln",
        per_gene_dir=tmp_path / "pg",
        strip_stops=True,
        include_defective_per_gene=True,
        mafft_bin=mafft,
    )

    nt = _read_raw_fasta(tmp_path / "pg" / "P_edited.fasta")
    aa = _read_raw_fasta(tmp_path / "pg" / "P_edited.aa.fasta")
    aln_len = len(nt["e_ref"])
    assert aln_len > 0 and aln_len % 3 == 0
    assert aln_len == 3 * len(aa["e_ref"])
    for rid, s in nt.items():
        for i in range(0, aln_len, 3):
            cod = s[i : i + 3]
            assert not ("-" in cod and cod != "---"), f"Split-codon gap in {rid}: {cod}"


def test_f1d_gff3_origin_wrap_without_circular_both_strands(tmp_path: Path) -> None:
    """GFF3 origin-wrapped CDS (+ and - strands) without origin_wrapped=true or --circular keeps wrap order."""
    mafft = _mafft()
    rng = random.Random(6001)
    orf_p = _make_orf(rng, 60, include_stop=True)  # 180 nt
    orf_m = _make_orf(rng, 60, include_stop=True)  # 180 nt
    g1 = _make_orf(rng, 40, include_stop=True)     # 120 nt

    # + strand wrap: 80 nt at end [920, 1000) + 100 nt at start [0, 100)
    seq_p = orf_p[80:] + _rand_dna(rng, 200) + g1 + _rand_dna(rng, 500) + orf_p[:80]
    assert len(seq_p) == 1000
    assert seq_p[920:1000] + seq_p[0:100] == orf_p
    fa_p = tmp_path / "plus.fasta"
    gff_p = tmp_path / "plus.gff3"
    recs_p = [
        ViralRecord("p_ref", seq=seq_p),
        ViralRecord("p_q1", seq=_mutate_synonymous(rng, orf_p, 0.1)[80:] + seq_p[100:300] + _mutate_synonymous(rng, g1, 0.1) + seq_p[420:920] + _mutate_synonymous(rng, orf_p, 0.1)[:80]),
    ]
    # Use identical mutated orf_p for p_q1
    w1 = _mutate_synonymous(rng, orf_p, 0.1)
    recs_p[1] = ViralRecord("p_q1", seq=w1[80:] + seq_p[100:300] + _mutate_synonymous(rng, g1, 0.1) + seq_p[420:920] + w1[:80])
    write_fasta(recs_p, fa_p)
    gff_p.write_text(
        "##gff-version 3\n"
        + "\n".join(
            f"{r.id}\tsrc\tCDS\t921\t1000\t.\t+\t0\tID={r.id}_w;gene=WrapP\n"
            f"{r.id}\tsrc\tCDS\t1\t100\t.\t+\t0\tID={r.id}_w;gene=WrapP\n"
            f"{r.id}\tsrc\tCDS\t301\t420\t.\t+\t0\tID={r.id}_g1;gene=G1"
            for r in recs_p
        )
        + "\n",
        encoding="utf-8",
    )
    res_p = align_file(fa_p, gff_file=gff_p, output_prefix=tmp_path / "out_p", per_gene_dir=tmp_path / "pg_p", strip_stops=True, circular=False, mafft_bin=mafft)
    assert all(r["internal_stops"] == 0 for r in res_p.qc_records)
    aa_p = _read_raw_fasta(tmp_path / "pg_p" / "WrapP.aa.fasta")
    assert all(s.count("*") == 0 for s in aa_p.values())
    rep_p = validate_alignment(tmp_path / "out_p.fasta", raw_path=fa_p, gff_path=gff_p, circular=False)
    assert rep_p["passed"] is True and rep_p["overall_consistency_pct"] == 100.0

    # - strand wrap: [0, 100) (5' bio) + [920, 1000) (3' bio)
    rc_m = reverse_complement(orf_m)
    seq_m = rc_m[80:] + seq_p[100:920] + rc_m[:80]
    w2 = _mutate_synonymous(rng, orf_m, 0.1)
    rc_w2 = reverse_complement(w2)
    recs_m = [
        ViralRecord("m_ref", seq=seq_m),
        ViralRecord("m_q1", seq=rc_w2[80:] + seq_p[100:920] + rc_w2[:80]),
    ]
    fa_m = tmp_path / "minus.fasta"
    gff_m = tmp_path / "minus.gff3"
    write_fasta(recs_m, fa_m)
    gff_m.write_text(
        "##gff-version 3\n"
        + "\n".join(
            f"{r.id}\tsrc\tCDS\t1\t100\t.\t-\t0\tID={r.id}_wm;gene=WrapM\n"
            f"{r.id}\tsrc\tCDS\t921\t1000\t.\t-\t0\tID={r.id}_wm;gene=WrapM\n"
            f"{r.id}\tsrc\tCDS\t301\t420\t.\t+\t0\tID={r.id}_g1;gene=G1"
            for r in recs_m
        )
        + "\n",
        encoding="utf-8",
    )
    res_m = align_file(fa_m, gff_file=gff_m, output_prefix=tmp_path / "out_m", per_gene_dir=tmp_path / "pg_m", strip_stops=True, circular=False, mafft_bin=mafft)
    assert all(r["internal_stops"] == 0 for r in res_m.qc_records)
    aa_m = _read_raw_fasta(tmp_path / "pg_m" / "WrapM.aa.fasta")
    assert all(s.count("*") == 0 for s in aa_m.values())
    rep_m = validate_alignment(tmp_path / "out_m.fasta", raw_path=fa_m, gff_path=gff_m, circular=False)
    assert rep_m["passed"] is True and rep_m["overall_consistency_pct"] == 100.0


def test_f2b_f12_divergent_segmented_clustering(tmp_path: Path) -> None:
    """~66-68% NT divergent multi-segment cohort clusters cleanly; unrelated orphan still raises ValueError."""
    mafft = _mafft()
    rng = random.Random(6002)
    l_orf = _make_orf(rng, 160, include_stop=True)  # 480 nt
    s_orf = _make_orf(rng, 120, include_stop=True)  # 360 nt
    ul1, ul2 = _rand_dna(rng, 60), _rand_dna(rng, 60)
    us1, us2 = _rand_dna(rng, 50), _rand_dna(rng, 50)

    def _div_igr(s: str, mut_rate: float = 0.35) -> str:
        return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < mut_rate else c for c in s)

    recs = [
        ViralRecord("segL_ref", seq=ul1 + l_orf + ul2, features=[FeatureSpan("CDS", 60, 60 + len(l_orf), 1, qualifiers={"gene": ["L"]})]),
        ViralRecord("segS_ref", seq=us1 + s_orf + us2, features=[FeatureSpan("CDS", 50, 50 + len(s_orf), 1, qualifiers={"gene": ["S"]})]),
        ViralRecord("segL_div67", seq=_div_igr(ul1) + _mutate_div_cds(rng, l_orf, 0.65) + _div_igr(ul2)),
        ViralRecord("segS_div67", seq=_div_igr(us1) + _mutate_div_cds(rng, s_orf, 0.65) + _div_igr(us2)),
    ]
    groups = assign_segments(recs, mafft_bin=mafft)
    assert len(groups) == 2
    seg_sets = {frozenset(r.id for r in grp[1]) for grp in groups}
    assert seg_sets == {frozenset({"segL_ref", "segL_div67"}), frozenset({"segS_ref", "segS_div67"})}

    res = align_genomes(recs, segmented=True, mafft_bin=mafft)
    assert len(res.segment_results) == 2

    rogue = ViralRecord("rogue_orphan", seq=_rand_dna(rng, 450))
    with pytest.raises(ValueError, match="orphan"):
        assign_segments(recs + [rogue], mafft_bin=mafft)


def test_f9_dense_iupac_circular_rotation() -> None:
    """Dense IUPAC ambiguities (zero exact ACGT 7-mers) still resolve circular rotation accurately."""
    mafft = _mafft()
    rng = random.Random(6009)
    orf = _make_orf(rng, 80, include_stop=True)  # 240 nt
    seq_ref = _rand_dna(rng, 80) + orf + _rand_dna(rng, 80)  # 400 nt
    amb_map = {"A": "R", "G": "R", "C": "Y", "T": "Y"}
    # Replace every 5th base with IUPAC ambiguity -> zero exact ACGT 7-mers
    dense_seq = "".join(amb_map[ch] if i % 5 == 0 else ch for i, ch in enumerate(seq_ref))
    r_ref = ViralRecord("ref", seq=seq_ref, features=[FeatureSpan("CDS", 80, 320, 1, qualifiers={"gene": ["G1"]})])
    r_q_rot = rotate_record(ViralRecord("q_dense", seq=dense_seq), 140)
    off = find_circular_rotation(r_ref.seq, r_q_rot.seq, mafft_bin=mafft)
    assert off == 260

    res = align_genomes([r_ref, r_q_rot], circular=True, auto_orient=True, mafft_bin=mafft)
    assert res.transforms["q_dense"].rotation_offset == 260
    assert res.transforms["q_dense"].flipped is False


def test_f5_non_collinear_detection_and_collinear_deletion_allowed(tmp_path: Path) -> None:
    """Inversions & translocations flag NON_COLLINEAR and fail validate; collinear multi-gene deletion passes."""
    mafft = _mafft()
    rng = random.Random(6005)
    ga = _make_orf(rng, 40, include_stop=True)  # 120 nt
    gb = _make_orf(rng, 40, include_stop=True)  # 120 nt
    gc = _make_orf(rng, 40, include_stop=True)  # 120 nt
    u0, u1, u2, u3 = (_rand_dna(rng, 30) for _ in range(4))
    ref_rec = ViralRecord(
        "ref",
        seq=u0 + ga + u1 + gb + u2 + gc + u3,
        features=[
            FeatureSpan("CDS", 30, 150, 1, qualifiers={"gene": ["GeneA"]}),
            FeatureSpan("CDS", 180, 300, 1, qualifiers={"gene": ["GeneB"]}),
            FeatureSpan("CDS", 330, 450, 1, qualifiers={"gene": ["GeneC"]}),
        ],
    )
    inv_unann = ViralRecord("inv_unann", seq=u0 + ga + u1 + reverse_complement(gb) + u2 + gc + u3)
    inv_ann = ViralRecord(
        "inv_ann",
        seq=u0 + ga + u1 + reverse_complement(gb) + u2 + gc + u3,
        features=[
            FeatureSpan("CDS", 30, 150, 1, qualifiers={"gene": ["GeneA"]}),
            FeatureSpan("CDS", 180, 300, -1, qualifiers={"gene": ["GeneB"]}),
            FeatureSpan("CDS", 330, 450, 1, qualifiers={"gene": ["GeneC"]}),
        ],
    )
    trans_unann = ViralRecord("trans_unann", seq=u0 + ga + u1 + gc + u2 + gb + u3)
    trans_ann = ViralRecord(
        "trans_ann",
        seq=u0 + ga + u1 + gc + u2 + gb + u3,
        features=[
            FeatureSpan("CDS", 30, 150, 1, qualifiers={"gene": ["GeneA"]}),
            FeatureSpan("CDS", 180, 300, 1, qualifiers={"gene": ["GeneC"]}),
            FeatureSpan("CDS", 330, 450, 1, qualifiers={"gene": ["GeneB"]}),
        ],
    )
    del_collinear = ViralRecord("del_collinear", seq=u0 + ga[:60] + gb[60:] + u2 + gc + u3)

    for tag, q_rec, expect_nc in [
        ("inv", inv_unann, True),
        ("inv_ann", inv_ann, True),
        ("trans", trans_unann, True),
        ("trans_ann", trans_ann, True),
        ("collinear_del", del_collinear, False),
    ]:
        sub = tmp_path / tag
        raw_fa = sub / "raw.fasta"
        raw_gff = sub / "raw.gff3"
        write_fasta([ref_rec, q_rec], raw_fa)
        write_gff3([ref_rec, q_rec], raw_gff)
        with warnings.catch_warnings(record=True) as w_list:
            warnings.simplefilter("always")
            res = align_genomes([ref_rec, q_rec], reference=ref_rec, mafft_bin=mafft)
            nc_warns = [w for w in w_list if "NON_COLLINEAR" in str(w.message)]
        outs = write_alignment_outputs(
            res,
            [ref_rec, q_rec],
            sub / "aln",
            qc_tsv=sub / "qc.tsv",
            manifest=sub / "man.json",
            mafft_bin=mafft,
        )
        man = json.loads(outs["manifest"].read_text(encoding="utf-8"))
        qc_rows = list(csv.DictReader(outs["qc_tsv"].open(encoding="utf-8"), delimiter="\t"))
        has_nc_flag = any("NON_COLLINEAR" in r["outlier_flags"].split(",") for r in qc_rows)
        val_with_qc = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], manifest_path=outs["manifest"])
        val_raw_only = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff)

        if expect_nc:
            assert has_nc_flag is True
            assert q_rec.id in res.summary_report["rearranged_records"]
            assert q_rec.id in man["qc_summary"]["rearranged_records"]
            assert nc_warns, f"{tag} expected UserWarning"
            assert val_with_qc["passed"] is False
            assert val_raw_only["passed"] is False
        else:
            assert has_nc_flag is False
            assert res.summary_report["rearranged_records"] == []
            assert man["qc_summary"]["rearranged_records"] == []
            assert not nc_warns
            assert val_with_qc["passed"] is True
            assert val_raw_only["passed"] is True


def test_f6_truncated_fragments_near_3p_utr_and_lifted_gff3_phase_oob(tmp_path: Path) -> None:
    """Short <30nt fragments, 1-2nt 3'-UTR spillover, lifted GFF3 phase, OOB skip, and validate --raw --gff aln.gff3."""
    mafft = _mafft()
    rng = random.Random(6006)
    u5 = _rand_dna(rng, 40)
    cds1 = _make_orf(rng, 60, include_stop=True)  # 180 nt (40..220)
    igr = _rand_dna(rng, 30)
    cds2 = _make_orf(rng, 40, include_stop=True)  # 120 nt (250..370)
    u3 = _rand_dna(rng, 30)
    ref_seq = u5 + cds1 + igr + cds2 + u3

    recs = [
        ViralRecord(
            "ref_full",
            seq=ref_seq,
            features=[
                FeatureSpan("CDS", 40, 220, 1, qualifiers={"gene": ["gene1"]}),
                FeatureSpan("CDS", 250, 370, 1, qualifiers={"gene": ["gene2"]}),
            ],
        ),
        ViralRecord("q_partial_both", seq=ref_seq[101:192]),            # 91 nt: phase=2 at 5', 1nt at 3'
        ViralRecord("q_lt30_inframe", seq=ref_seq[70:94]),              # 24 nt in-frame
        ViralRecord("q_lt30_shift", seq=ref_seq[71:95]),                # 24 nt shifted (+2 partial at 5')
        ViralRecord("q_delstop_2utr", seq=ref_seq[70:215] + igr[:2]),   # truncated before stop + 2 nt UTR
    ]
    raw_fa = tmp_path / "f6.fasta"
    raw_gff = tmp_path / "f6.gff3"
    write_fasta(recs, raw_fa)
    write_gff3(recs, raw_gff)

    res = align_file(
        raw_fa,
        gff_file=raw_gff,
        output_prefix=tmp_path / "aln",
        qc_tsv=tmp_path / "qc.tsv",
        manifest=tmp_path / "man.json",
        mafft_bin=mafft,
    )
    qc = {(r["record_id"], r["gene_name"]): r["classification"] for r in res.qc_records}
    for rid in ("q_partial_both", "q_lt30_inframe", "q_lt30_shift", "q_delstop_2utr"):
        assert qc[(rid, "gene1")] == "INTACT", (rid, qc[(rid, "gene1")])

    # Verify lifted GFF3 has no OOB features and correct 5' phase
    aln_seqs = _read_raw_fasta(tmp_path / "aln.fasta")
    gapped_feats = parse_gff3(tmp_path / "aln.gff3", seq_lengths={k: len(v) for k, v in aln_seqs.items()})
    for rid, fl in gapped_feats.items():
        for f in fl:
            assert 0 <= f.start < f.end <= len(aln_seqs[rid]), (rid, f)
    p_feat = next(f for f in gapped_feats["q_partial_both"] if f.gene_name == "gene1")
    assert p_feat.phase == 2

    # Both validate --gff aln.gff3 and --raw raw.fasta --gff aln.gff3 must pass at 100%
    rep1 = validate_alignment(tmp_path / "aln.fasta", gff_path=tmp_path / "aln.gff3", qc_tsv_path=tmp_path / "qc.tsv", manifest_path=tmp_path / "man.json")
    rep2 = validate_alignment(tmp_path / "aln.fasta", raw_path=raw_fa, gff_path=tmp_path / "aln.gff3", qc_tsv_path=tmp_path / "qc.tsv", manifest_path=tmp_path / "man.json")
    assert rep1["passed"] is True and rep1["overall_consistency_pct"] == 100.0
    assert rep2["passed"] is True and rep2["overall_consistency_pct"] == 100.0


def test_f8_compensating_non_mod3_n_runs_short_island(tmp_path: Path) -> None:
    """Two compensating non-mod-3 N runs flanking a 4-AA island trigger 3-frame DP repair."""
    mafft = _mafft()
    rng = random.Random(6008)
    cds = _make_orf(rng, 45, include_stop=True)  # 135 nt
    # Replace [45:55] (10 Ns) + keep [55:67] (12 nt = 4 AA) + replace [67:78] (11 Ns)
    # Wait: cds[54:66] is 4 codons; shift island boundaries so [45:55] = 10 Ns, [55:67] = 12 nt shifted!
    # Wait: in genome coords, [45:55] (10 Ns) + cds[55:67] (12 nt, starting at frame +1!) + [67:78] (11 Ns)
    # In frame 0, [55:67] has frame +1 (pos 1 of codon 18)! To shift it cleanly, DP puts N-- and NN-.
    island_nt = cds[54:66]
    comp_cds = cds[:45] + ("N" * 10) + island_nt + ("N" * 11) + cds[78:]
    assert len(comp_cds) == len(cds)
    expected_island_aa = translate_dna(island_nt, allow_partial=False)

    u = _rand_dna(rng, 20)
    recs = [
        ViralRecord("ref", seq=u + cds + u, features=[FeatureSpan("CDS", 20, 20 + len(cds), 1, qualifiers={"gene": ["G1"]})]),
        ViralRecord("n_comp_4aa", seq=u + comp_cds + u),
    ]
    raw_fa = tmp_path / "f8.fasta"
    raw_gff = tmp_path / "f8.gff3"
    write_fasta(recs, raw_fa)
    write_gff3(recs, raw_gff)

    res = align_file(
        raw_fa,
        gff_file=raw_gff,
        output_prefix=tmp_path / "aln",
        per_gene_dir=tmp_path / "pg",
        strip_stops=True,
        include_defective_per_gene=True,
        qc_tsv=tmp_path / "qc.tsv",
        manifest=tmp_path / "man.json",
        mafft_bin=mafft,
    )
    qc_map = {r["record_id"]: r for r in res.qc_records}
    assert qc_map["n_comp_4aa"]["classification"] == "FRAMESHIFT_REPAIRED"
    assert qc_map["n_comp_4aa"]["frameshift_count"] >= 2

    aa = _read_raw_fasta(tmp_path / "pg" / "G1.aa.fasta")
    assert expected_island_aa in aa["n_comp_4aa"] or expected_island_aa[1:] in aa["n_comp_4aa"]

    rep = validate_alignment(tmp_path / "aln.fasta", raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=tmp_path / "qc.tsv", manifest_path=tmp_path / "man.json")
    assert rep["passed"] is True and rep["overall_consistency_pct"] == 100.0


def test_f14_gff3_col1_escaping_ungapped_gff3_and_genbank_locus(tmp_path: Path) -> None:
    """GFF3 Col 1 escapes ;=, but keeps |; .ungapped.gff3 includes lifted features; LOCUS has col-29 space."""
    mafft = _mafft()
    rng = random.Random(6014)
    u = _rand_dna(rng, 20)
    cds1 = _make_orf(rng, 30, include_stop=True)
    cds2 = _make_orf(rng, 30, include_stop=True)
    seq_base = u + cds1 + u + cds2 + u

    id_pipe = "gi|123|ref|NC_001.1|"
    id_semi = "seq:2;a=b,c=1"
    recs = [
        ViralRecord(
            id_pipe,
            seq=seq_base,
            features=[
                FeatureSpan("CDS", 20, 20 + len(cds1), 1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", 40 + len(cds1), 40 + len(cds1) + len(cds2), 1, qualifiers={"gene": ["G2"]}),
            ],
        ),
        ViralRecord(id_semi, seq=u + _mutate_synonymous(rng, cds1, 0.1) + u + _mutate_synonymous(rng, cds2, 0.1) + u),
    ]
    res = align_genomes(recs, reference=recs[0], mafft_bin=mafft)
    outs = write_alignment_outputs(res, recs, tmp_path / "aln", ungapped_genbank=True, mafft_bin=mafft)

    gff_txt = outs["gff3"].read_text(encoding="utf-8")
    ung_txt = outs["ungapped_gff3"].read_text(encoding="utf-8")
    assert f"##sequence-region {id_pipe} 1 " in gff_txt
    assert f"{id_pipe}\tsmart-align\tCDS\t" in gff_txt
    assert "##sequence-region seq:2%3Ba%3Db%2Cc%3D1 1 " in gff_txt
    assert "seq:2%3Ba%3Db%2Cc%3D1\tsmart-align\tCDS\t" in gff_txt

    ung_feat_lines = [ln for ln in ung_txt.splitlines() if ln and not ln.startswith("#")]
    gff_feat_lines = [ln for ln in gff_txt.splitlines() if ln and not ln.startswith("#")]
    assert len(ung_feat_lines) == len(gff_feat_lines) == 4

    parsed_ung = parse_gff3(outs["ungapped_gff3"])
    assert set(parsed_ung.keys()) == {id_pipe, id_semi}
    assert len(parsed_ung[id_semi]) == 2

    gbk_txt = outs["gbk"].read_text(encoding="utf-8")
    for ln in gbk_txt.splitlines():
        if ln.startswith("LOCUS"):
            assert re.match(r"^LOCUS       .{16} \s*\d+ bp", ln), ln
    try:
        from Bio import SeqIO

        with warnings.catch_warnings(record=True) as w_list:
            warnings.simplefilter("always")
            bp_recs = list(SeqIO.parse(str(outs["gbk"]), "genbank"))
            assert len(bp_recs) == 2
            locus_warns = [w for w in w_list if "locus" in str(w.message).lower()]
            assert not locus_warns, [str(w.message) for w in locus_warns]
    except ImportError:
        pass


def test_f2b_f12_at_biased_unrelated_orphan_and_segments() -> None:
    """60-62% AT unrelated orphan contigs and distinct segments must never false-merge."""
    mafft = _mafft()

    def _rand_at(rng: random.Random, length: int, at: float) -> str:
        p_at = at / 2.0
        p_gc = (1.0 - at) / 2.0
        return "".join(rng.choices(["A", "T", "G", "C"], weights=[p_at, p_at, p_gc, p_gc], k=length))

    for seed in (42, 123, 6012):
        rng = random.Random(seed)
        for trial in range(10):
            c_seq = _rand_at(rng, 3200, 0.62)
            orphan_seq = _rand_at(rng, 450, 0.60 if trial % 2 == 0 else 0.62)
            recs = [
                ViralRecord("c1", seq=c_seq, features=[FeatureSpan("CDS", 100, 2900, 1, qualifiers={"gene": ["G1"]})]),
                ViralRecord("c2", seq=c_seq),
                ViralRecord("rogue_at", seq=orphan_seq),
            ]
            with pytest.raises(ValueError, match="orphan"):
                assign_segments(recs, mafft_bin=mafft)

            u1 = _rand_at(rng, 2500, 0.62)
            u2 = _rand_at(rng, 1500, 0.60 if trial % 2 == 0 else 0.62)
            seg_groups = assign_segments(
                [
                    ViralRecord("u1a", seq=u1),
                    ViralRecord("u1b", seq=u1),
                    ViralRecord("u2a", seq=u2),
                    ViralRecord("u2b", seq=u2),
                ],
                mafft_bin=mafft,
            )
            assert len(seg_groups) == 2
            assert {frozenset(r.id for r in grp[1]) for grp in seg_groups} == {
                frozenset({"u1a", "u1b"}),
                frozenset({"u2a", "u2b"}),
            }


def test_f5_partial_gene_and_short_lt60_inversions(tmp_path: Path) -> None:
    """Partial-gene inversions (unannotated/annotated) and <60 nt inversions trigger NON_COLLINEAR and fail validate."""
    mafft = _mafft()
    rng = random.Random(6105)
    g1 = _make_orf(rng, 120, include_stop=True)   # 360 nt
    g2 = _make_orf(rng, 120, include_stop=True)   # 360 nt
    g3 = _make_orf(rng, 120, include_stop=True)   # 360 nt
    gs = _make_orf(rng, 18, include_stop=True)    # 54 nt (<60 nt)
    nc0, nc1, nc2, nc3, nc4 = (_rand_dna(rng, 40) for _ in range(5))

    ref_rec = ViralRecord(
        "ref",
        seq=nc0 + g1 + nc1 + g2 + nc2 + g3 + nc3 + gs + nc4,
        features=[
            FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["G1"]}),
            FeatureSpan("CDS", 440, 800, 1, qualifiers={"gene": ["G2"]}),
            FeatureSpan("CDS", 840, 1200, 1, qualifiers={"gene": ["G3"]}),
            FeatureSpan("CDS", 1240, 1294, 1, qualifiers={"gene": ["GS"]}),
        ],
    )
    cases = [
        ("part35_mid", nc0 + g1 + nc1 + g2[:117] + reverse_complement(g2[117:243]) + g2[243:] + nc2 + g3 + nc3 + gs + nc4, [], True),
        ("part50_mid", nc0 + g1 + nc1 + g2[:90] + reverse_complement(g2[90:270]) + g2[270:] + nc2 + g3 + nc3 + gs + nc4, [], True),
        ("part50_5p", nc0 + g1 + nc1 + reverse_complement(g2[:180]) + g2[180:] + nc2 + g3 + nc3 + gs + nc4, [], True),
        ("part50_3p", nc0 + g1 + nc1 + g2[:180] + reverse_complement(g2[180:]) + nc2 + g3 + nc3 + gs + nc4, [], True),
        ("part75_mid", nc0 + g1 + nc1 + g2[:45] + reverse_complement(g2[45:315]) + g2[315:] + nc2 + g3 + nc3 + gs + nc4, [], True),
        ("part60_ann", nc0 + g1 + nc1 + g2[:72] + reverse_complement(g2[72:288]) + g2[288:] + nc2 + g3 + nc3 + gs + nc4, [f.copy() for f in ref_rec.features], True),
        ("short54_inv", nc0 + g1 + nc1 + g2 + nc2 + g3 + nc3 + reverse_complement(gs) + nc4, [], True),
        ("collinear_del", nc0 + g1 + nc1 + g2[:180] + g3[180:] + nc3 + gs + nc4, [], False),
    ]

    for tag, qseq, qfeats, expect_nc in cases:
        sub = tmp_path / tag
        sub.mkdir(parents=True, exist_ok=True)
        qrec = ViralRecord("qry", seq=qseq, features=qfeats)
        raw_fa = sub / "raw.fasta"
        raw_gff = sub / "raw.gff3"
        write_fasta([ref_rec, qrec], raw_fa)
        write_gff3([ref_rec, qrec], raw_gff)
        with warnings.catch_warnings(record=True) as w_list:
            warnings.simplefilter("always")
            res = align_genomes([ref_rec, qrec], reference=ref_rec, mafft_bin=mafft)
            nc_warns = [w for w in w_list if "NON_COLLINEAR" in str(w.message)]
        outs = write_alignment_outputs(
            res,
            [ref_rec, qrec],
            sub / "aln",
            qc_tsv=sub / "qc.tsv",
            manifest=sub / "man.json",
            mafft_bin=mafft,
        )
        man = json.loads(outs["manifest"].read_text(encoding="utf-8"))
        qc_rows = list(csv.DictReader(outs["qc_tsv"].open(encoding="utf-8"), delimiter="\t"))
        has_nc_flag = any("NON_COLLINEAR" in r["outlier_flags"].split(",") for r in qc_rows)
        val_with_qc = validate_alignment(
            outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], manifest_path=outs["manifest"]
        )
        val_raw_only = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff)

        if expect_nc:
            assert has_nc_flag is True, tag
            assert res.summary_report["rearranged_records"] == ["qry"], tag
            assert man["qc_summary"]["rearranged_records"] == ["qry"], tag
            assert nc_warns, tag
            assert val_with_qc["passed"] is False and "qry" in val_with_qc["rearranged_records"], tag
            assert val_raw_only["passed"] is False and "qry" in val_raw_only["rearranged_records"], tag
        else:
            assert has_nc_flag is False, tag
            assert res.summary_report["rearranged_records"] == [], tag
            assert man["qc_summary"]["rearranged_records"] == [], tag
            assert not nc_warns, tag
            assert val_with_qc["passed"] is True, tag
            assert val_raw_only["passed"] is True, tag


def test_f1d_utr_flanked_origin_wrap_and_linear_minus_0utr_control(tmp_path: Path) -> None:
    """UTR-flanked + and - origin wraps without --circular/origin_wrapped=true are detected; linear - 0-UTR mod-3 stays linear."""
    mafft = _mafft()
    rng = random.Random(6101)

    # 1. Parser checks: + 2-exon & 3-exon UTR wraps, - 3-exon UTR wrap, and linear - 0-UTR mod-3 control
    gff_p2 = tmp_path / "utr_p2.gff3"
    gff_p2.write_text(
        "##gff-version 3\n"
        "u2\tsrc\tCDS\t821\t980\t.\t+\t0\tID=u2_cds;gene=Wp2\n"
        "u2\tsrc\tCDS\t21\t160\t.\t+\t2\tID=u2_cds;gene=Wp2\n",
        encoding="utf-8",
    )
    fp2 = parse_gff3(gff_p2, circular=False, seq_lengths={"u2": 1000})["u2"][0]
    assert fp2.origin_wrapped is True and fp2.sub_locations == [(820, 980), (20, 160)]

    gff_p3 = tmp_path / "utr_p3.gff3"
    gff_p3.write_text(
        "##gff-version 3\n"
        "u3\tsrc\tCDS\t821\t880\t.\t+\t0\tID=u3_cds;gene=Wp3\n"
        "u3\tsrc\tCDS\t921\t980\t.\t+\t0\tID=u3_cds;gene=Wp3\n"
        "u3\tsrc\tCDS\t21\t200\t.\t+\t0\tID=u3_cds;gene=Wp3\n",
        encoding="utf-8",
    )
    fp3 = parse_gff3(gff_p3, circular=False, seq_lengths={"u3": 1000})["u3"][0]
    assert fp3.origin_wrapped is True and fp3.sub_locations == [(820, 880), (920, 980), (20, 200)]

    gff_m3 = tmp_path / "utr_m3.gff3"
    gff_m3.write_text(
        "##gff-version 3\n"
        "m3\tsrc\tCDS\t21\t120\t.\t-\t0\tID=m3_cds;gene=Wm3\n"
        "m3\tsrc\tCDS\t801\t852\t.\t-\t1\tID=m3_cds;gene=Wm3\n"
        "m3\tsrc\tCDS\t901\t970\t.\t-\t2\tID=m3_cds;gene=Wm3\n",
        encoding="utf-8",
    )
    fm3 = parse_gff3(gff_m3, circular=False, seq_lengths={"m3": 1000})["m3"][0]
    assert fm3.origin_wrapped is True and fm3.phase == 0

    gff_lin_m = tmp_path / "lin_m_0utr_mod3.gff3"
    gff_lin_m.write_text(
        "##gff-version 3\n"
        "lm\tsrc\tCDS\t1\t90\t.\t-\t0\tID=lm_cds;gene=Lm\n"
        "lm\tsrc\tCDS\t201\t290\t.\t-\t0\tID=lm_cds;gene=Lm\n",
        encoding="utf-8",
    )
    flm = parse_gff3(gff_lin_m, circular=False, seq_lengths={"lm": 290})["lm"][0]
    assert flm.origin_wrapped is False

    # 2. End-to-end align_file + validate_alignment (circular=False) on UTR-flanked + and - origin wraps
    orf_p = _make_orf(rng, 100, include_stop=True)  # 300 nt
    seq_p = _rand_dna(rng, 20) + orf_p[160:] + _rand_dna(rng, 660) + orf_p[:160] + _rand_dna(rng, 20)
    fa_p = tmp_path / "e2e_utr_p.fa"
    gff_ep = tmp_path / "e2e_utr_p.gff3"
    write_fasta([ViralRecord("p_ref", seq=seq_p), ViralRecord("p_q", seq=seq_p)], fa_p)
    gff_ep.write_text(
        "##gff-version 3\n"
        "p_ref\tsrc\tCDS\t821\t980\t.\t+\t0\tID=p_ref_w;gene=WrapUtrP\n"
        "p_ref\tsrc\tCDS\t21\t160\t.\t+\t2\tID=p_ref_w;gene=WrapUtrP\n"
        "p_q\tsrc\tCDS\t821\t980\t.\t+\t0\tID=p_q_w;gene=WrapUtrP\n"
        "p_q\tsrc\tCDS\t21\t160\t.\t+\t2\tID=p_q_w;gene=WrapUtrP\n",
        encoding="utf-8",
    )
    res_p = align_file(fa_p, gff_file=gff_ep, output_prefix=tmp_path / "out_utr_p", circular=False, mafft_bin=mafft)
    assert all(r["internal_stops"] == 0 for r in res_p.qc_records)
    rep_p = validate_alignment(tmp_path / "out_utr_p.fasta", raw_path=fa_p, gff_path=gff_ep, circular=False)
    assert rep_p["passed"] is True and rep_p["overall_consistency_pct"] == 100.0

    orf_m = _make_orf(rng, 74, include_stop=True)  # 222 nt
    rc_m = reverse_complement(orf_m)
    seq_m = _rand_dna(rng, 20) + rc_m[122:222] + _rand_dna(rng, 680) + rc_m[0:52] + _rand_dna(rng, 48) + rc_m[52:122] + _rand_dna(rng, 30)
    assert len(seq_m) == 1000
    assert reverse_complement(seq_m[20:120]) + reverse_complement(seq_m[900:970]) + reverse_complement(seq_m[800:852]) == orf_m
    fa_m = tmp_path / "e2e_utr_m.fa"
    gff_em = tmp_path / "e2e_utr_m.gff3"
    write_fasta([ViralRecord("m_ref", seq=seq_m), ViralRecord("m_q", seq=seq_m)], fa_m)
    gff_em.write_text(
        "##gff-version 3\n"
        "m_ref\tsrc\tCDS\t21\t120\t.\t-\t0\tID=m_ref_w;gene=WrapUtrM\n"
        "m_ref\tsrc\tCDS\t801\t852\t.\t-\t1\tID=m_ref_w;gene=WrapUtrM\n"
        "m_ref\tsrc\tCDS\t901\t970\t.\t-\t2\tID=m_ref_w;gene=WrapUtrM\n"
        "m_q\tsrc\tCDS\t21\t120\t.\t-\t0\tID=m_q_w;gene=WrapUtrM\n"
        "m_q\tsrc\tCDS\t801\t852\t.\t-\t1\tID=m_q_w;gene=WrapUtrM\n"
        "m_q\tsrc\tCDS\t901\t970\t.\t-\t2\tID=m_q_w;gene=WrapUtrM\n",
        encoding="utf-8",
    )
    res_m = align_file(fa_m, gff_file=gff_em, output_prefix=tmp_path / "out_utr_m", circular=False, mafft_bin=mafft)
    assert all(r["internal_stops"] == 0 for r in res_m.qc_records)
    rep_m = validate_alignment(tmp_path / "out_utr_m.fasta", raw_path=fa_m, gff_path=gff_em, circular=False)
    assert rep_m["passed"] is True and rep_m["overall_consistency_pct"] == 100.0


def test_f2b_f12_codon_biased_k11_and_missing_mafft_fallback() -> None:
    """Unrelated codon-biased segments must not false-merge via k11/aa5 when mafft is available; missing mafft falls back cleanly."""
    mafft = _mafft()

    def _mutate_codons(rng: random.Random, seq: str, flank_l: int, flank_r: int) -> str:
        out = list(seq)
        for i in range(flank_l, len(seq) - flank_r - 3, 3):
            for pos, prob in ((0, 0.20), (1, 0.15), (2, 0.75)):
                if rng.random() < prob:
                    out[i + pos] = rng.choice([b for b in "ACGT" if b != out[i + pos]])
        return "".join(out)

    for pool_sz, seed in ((22, 1), (12, 2)):
        rng = random.Random(1000 * pool_sz + seed)
        pool = rng.sample(_CODONS_NO_STOP, pool_sz)
        s1a = ("A" * 20) + "".join(rng.choices(pool, k=400)) + "TAA" + ("C" * 20)
        s1b = ("G" * 20) + "".join(rng.choices(pool, k=250)) + "TAA" + ("T" * 20)
        recs = [
            ViralRecord("iso1_A", seq=s1a),
            ViralRecord("iso1_B", seq=s1b),
            ViralRecord("iso2_A", seq=_mutate_codons(rng, s1a, 20, 20)),
            ViralRecord("iso3_A", seq=_mutate_codons(rng, s1a, 20, 20)),
            ViralRecord("iso2_B", seq=_mutate_codons(rng, s1b, 20, 20)),
        ]
        groups = assign_segments(recs, mafft_bin=mafft)
        assert {frozenset(r.id for r in grp[1]) for grp in groups} == {
            frozenset({"iso1_A", "iso2_A", "iso3_A"}),
            frozenset({"iso1_B", "iso2_B"}),
        }

    # Missing mafft binary fallback must still cluster divergent homologous segments without crashing
    rng_fb = random.Random(6202)
    u1, u2 = _rand_dna(rng_fb, 30), _rand_dna(rng_fb, 30)
    u3, u4 = _rand_dna(rng_fb, 30), _rand_dna(rng_fb, 30)
    orf_a = _make_orf(rng_fb, 200, include_stop=True)
    orf_b = _make_orf(rng_fb, 150, include_stop=True)
    groups_fb = assign_segments(
        [
            ViralRecord("a1", seq=u1 + orf_a + u2),
            ViralRecord("a2", seq=u1 + _mutate_synonymous(rng_fb, orf_a, 0.70) + u2),
            ViralRecord("b1", seq=u3 + orf_b + u4),
            ViralRecord("b2", seq=u3 + _mutate_synonymous(rng_fb, orf_b, 0.70) + u4),
        ],
        mafft_bin="/nonexistent_mafft_bin_xyz",
    )
    assert {frozenset(r.id for r in grp[1]) for grp in groups_fb} == {
        frozenset({"a1", "a2"}),
        frozenset({"b1", "b2"}),
    }


def test_f5_short_lt60_nw_inflated_clipped_trimmed_partial_and_raw_validate(tmp_path: Path) -> None:
    """Short (<60 nt) NW-inflated, clipped 24nt, trimmed 27nt, partial 36/54nt inversions fail both smart-align and raw validate."""
    from smart_align.partitioner import _nw_nt_identity

    mafft = _mafft()
    rng = random.Random(777)
    g1 = _make_orf(rng, 120, include_stop=True)
    g3 = _make_orf(rng, 120, include_stop=True)
    nc0, nc1, nc2, nc3 = (_rand_dna(rng, 40) for _ in range(4))

    s54_nw60 = None
    for s in range(1, 200):
        cand = _make_orf(random.Random(s), 18, include_stop=True)
        if _nw_nt_identity(cand, reverse_complement(cand)) >= 0.60:
            s54_nw60 = cand
            break
    assert s54_nw60 is not None

    gs36 = _make_orf(rng, 12, include_stop=True)
    gs27 = _make_orf(rng, 9, include_stop=True)
    gs24 = "AAGGTTATTTGTTGGGTAGCGTAA"
    gs54 = _make_orf(rng, 18, include_stop=True)

    # Seed 15 reproduces leading ref-gap columns in validate --raw --gff without --blocks-tsv
    r15 = random.Random(15)
    cods15 = [
        "ATG", "GCT", "GCC", "GTT", "GTC", "CTT", "CTC", "ATT", "ATC", "ACT", "ACC",
        "CCT", "CCC", "GGT", "GGC", "AAA", "AAG", "GAT", "GAC", "GAA", "GAG", "TTT", "TTC",
    ]
    g1_15 = "ATG" + "".join(r15.choices(cods15, k=118)) + "TAA"
    g3_15 = "ATG" + "".join(r15.choices(cods15, k=118)) + "TAA"
    gs_15 = "ATG" + "".join(r15.choices(cods15, k=16)) + "TAA"
    nc15 = ["".join(r15.choices("ACGT", k=40)) for _ in range(4)]

    # Hostile FP controls: 36 nt palindrome + SNPs and 24N inside 54 nt gene
    half18 = _rand_dna(rng, 18)
    pal36 = half18 + reverse_complement(half18)
    pal36_snp = pal36[:6] + ("C" if pal36[6] != "C" else "A") + pal36[7:24] + ("G" if pal36[24] != "G" else "T") + pal36[25:]
    nrun54 = gs54[:15] + ("N" * 24) + gs54[39:]

    cases = [
        ("nw60_54nt", nc0 + g1 + nc1, s54_nw60, nc2 + g3 + nc3, reverse_complement(s54_nw60), False, True),
        ("seed15_54nt_rawgap", nc15[0] + g1_15 + nc15[1], gs_15, nc15[2] + g3_15 + nc15[3], reverse_complement(gs_15), False, True),
        ("annot_36nt_rawgap", nc0 + g1 + nc1, gs36, nc2 + g3 + nc3, reverse_complement(gs36), True, True),
        ("unannot_27nt", nc0 + g1 + nc1, gs27, nc2 + g3 + nc3, reverse_complement(gs27), False, True),
        ("clipped_24nt", nc0 + g1 + nc1, gs24, nc2 + g3 + nc3, reverse_complement(gs24), False, True),
        ("partial_36of54nt", nc0 + g1 + nc1, gs54, nc2 + g3 + nc3, gs54[:9] + reverse_complement(gs54[9:45]) + gs54[45:], False, True),
        ("fp_pal36_snp", nc0 + g1 + nc1, pal36, nc2 + g3 + nc3, pal36_snp, False, False),
        ("fp_nrun54", nc0 + g1 + nc1, gs54, nc2 + g3 + nc3, nrun54, False, False),
    ]

    for tag, pfx, gs, sfx, q_gs, ann, expect_nc in cases:
        sub = tmp_path / tag
        sub.mkdir(parents=True, exist_ok=True)
        ref = ViralRecord(
            "ref",
            seq=pfx + gs + sfx,
            features=[
                FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", 440, 440 + len(gs), 1, qualifiers={"gene": ["GS"]}),
                FeatureSpan("CDS", 480 + len(gs), 840 + len(gs), 1, qualifiers={"gene": ["G3"]}),
            ],
        )
        qry = ViralRecord("qry", seq=pfx + q_gs + sfx, features=[f.copy() for f in ref.features] if ann else [])
        raw_fa = sub / "raw.fasta"
        raw_gff = sub / "raw.gff3"
        write_fasta([ref, qry], raw_fa)
        write_gff3([ref, qry], raw_gff)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = align_genomes([ref, qry], reference=ref, mafft_bin=mafft)
        outs = write_alignment_outputs(
            res, [ref, qry], sub / "aln", qc_tsv=sub / "qc.tsv", manifest=sub / "man.json", mafft_bin=mafft
        )
        qc_rows = list(csv.DictReader(outs["qc_tsv"].open(encoding="utf-8"), delimiter="\t"))
        has_nc_flag = any("NON_COLLINEAR" in r["outlier_flags"].split(",") for r in qc_rows)
        val_raw = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff)
        val_qc = validate_alignment(
            outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], manifest_path=outs["manifest"]
        )
        if expect_nc:
            assert has_nc_flag is True, tag
            assert res.summary_report["rearranged_records"] == ["qry"], tag
            assert val_qc["passed"] is False and "qry" in val_qc["rearranged_records"], tag
            assert val_raw["passed"] is False and "qry" in val_raw["rearranged_records"], tag
        else:
            assert has_nc_flag is False, tag
            assert res.summary_report["rearranged_records"] == [], tag
            assert val_qc["rearranged_records"] == [] and val_raw["rearranged_records"] == [], tag
            if tag == "fp_pal36_snp":
                assert val_qc["passed"] is True and val_raw["passed"] is True, tag


def test_f5_divergent_4500nt_3p_partial_inversion_and_control(tmp_path: Path) -> None:
    """Divergent (~60.6% NT) 4500 nt gene with 3' partial inversion [3900:4200] triggers NON_COLLINEAR; non-inverted control passes."""
    mafft = _mafft()
    rng = random.Random(4500)
    cds45 = _make_orf(rng, 1500, include_stop=True)
    q_list = list(cds45)
    for i in range(3, len(cds45) - 3, 3):
        for pos, prob in ((0, 0.25), (1, 0.15), (2, 0.78)):
            if rng.random() < prob:
                q_list[i + pos] = rng.choice([b for b in "ACGT" if b != q_list[i + pos]])
    q_div = "".join(q_list)
    q_inv = q_div[:3900] + reverse_complement(q_div[3900:4200]) + q_div[4200:]
    nc_a, nc_b = _rand_dna(rng, 40), _rand_dna(rng, 40)
    ref45 = ViralRecord(
        "ref",
        seq=nc_a + cds45 + nc_b,
        features=[FeatureSpan("CDS", 40, 4540, 1, qualifiers={"gene": ["Pol"]})],
    )

    for tag, q_seq, q_feats, expect_nc in (
        ("inv_unannot", nc_a + q_inv + nc_b, [], True),
        ("inv_annot", nc_a + q_inv + nc_b, [FeatureSpan("CDS", 40, 4540, 1, qualifiers={"gene": ["Pol"]})], True),
        ("div_ctrl_annot", nc_a + q_div + nc_b, [FeatureSpan("CDS", 40, 4540, 1, qualifiers={"gene": ["Pol"]})], False),
    ):
        sub = tmp_path / tag
        sub.mkdir(parents=True, exist_ok=True)
        q45 = ViralRecord("qry", seq=q_seq, features=q_feats)
        raw_fa = sub / "raw.fasta"
        raw_gff = sub / "raw.gff3"
        write_fasta([ref45, q45], raw_fa)
        write_gff3([ref45, q45], raw_gff)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = align_genomes([ref45, q45], reference=ref45, mafft_bin=mafft)
        outs = write_alignment_outputs(
            res, [ref45, q45], sub / "aln", qc_tsv=sub / "qc.tsv", manifest=sub / "man.json", mafft_bin=mafft
        )
        val_raw = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff)
        val_qc = validate_alignment(
            outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], manifest_path=outs["manifest"]
        )
        if expect_nc:
            assert res.summary_report["rearranged_records"] == ["qry"], tag
            assert val_qc["passed"] is False and "qry" in val_qc["rearranged_records"], tag
            assert val_raw["passed"] is False and "qry" in val_raw["rearranged_records"], tag
        else:
            assert res.summary_report["rearranged_records"] == [], tag
            assert val_qc["passed"] is True and val_raw["passed"] is True, tag


def test_f5_lt60_partial_unannotated_shifted_and_30of48(tmp_path: Path) -> None:
    """Unannotated 24of48 (3' & off13 shifted) and 30of48 partial inversions fail smart-align and validate; palindrome/div controls pass."""
    mafft = _mafft()
    rng = random.Random(777)
    g1 = _make_orf(rng, 120, include_stop=True)
    g3 = _make_orf(rng, 120, include_stop=True)
    nc = [_rand_dna(rng, 40) for _ in range(4)]
    gs48 = _make_orf(rng, 16, include_stop=True)
    gs48_3 = _make_orf(random.Random(9002), 16, include_stop=True)

    half24 = _rand_dna(rng, 24)
    pal48 = half24 + reverse_complement(half24)
    pal48_snp = pal48[:10] + ("C" if pal48[10] != "C" else "A") + pal48[11:36] + ("G" if pal48[36] != "G" else "T") + pal48[37:]
    gs48_div = _mutate_div_cds(rng, gs48, 0.78)

    cases = [
        ("part_24of48_3p_unann", gs48, gs48[:24] + reverse_complement(gs48[24:]), True),
        ("part_24of48_off13_unann", gs48, gs48[:13] + reverse_complement(gs48[13:37]) + gs48[37:], True),
        ("partial_30of48", gs48_3, gs48_3[:9] + reverse_complement(gs48_3[9:39]) + gs48_3[39:], True),
        ("fp_pal48_snp", pal48, pal48_snp, False),
        ("fp_div48_ctrl", gs48, gs48_div, False),
    ]
    for tag, r_gs, q_gs, expect_nc in cases:
        sub = tmp_path / tag
        sub.mkdir(parents=True, exist_ok=True)
        ref = ViralRecord(
            "ref",
            seq=nc[0] + g1 + nc[1] + r_gs + nc[2] + g3 + nc[3],
            features=[
                FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["G1"]}),
                FeatureSpan("CDS", 440, 488, 1, qualifiers={"gene": ["GS"]}),
                FeatureSpan("CDS", 528, 888, 1, qualifiers={"gene": ["G3"]}),
            ],
        )
        qry = ViralRecord("qry", seq=nc[0] + g1 + nc[1] + q_gs + nc[2] + g3 + nc[3])
        raw_fa = sub / "raw.fasta"
        raw_gff = sub / "raw.gff3"
        write_fasta([ref, qry], raw_fa)
        write_gff3([ref, qry], raw_gff)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = align_genomes([ref, qry], reference=ref, mafft_bin=mafft)
        outs = write_alignment_outputs(
            res, [ref, qry], sub / "aln", qc_tsv=sub / "qc.tsv", manifest=sub / "man.json", mafft_bin=mafft
        )
        val_qc = validate_alignment(
            outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], manifest_path=outs["manifest"]
        )
        val_raw = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff)
        if expect_nc:
            assert res.summary_report["rearranged_records"] == ["qry"], tag
            assert val_qc["passed"] is False and "qry" in val_qc["rearranged_records"], tag
            assert val_raw["passed"] is False and "qry" in val_raw["rearranged_records"], tag
        else:
            assert res.summary_report["rearranged_records"] == [], tag
            assert val_qc["passed"] is True and val_raw["passed"] is True, tag


def test_f5_boundary_trimmed_raw_validate_and_long_fallback(tmp_path: Path) -> None:
    """BOUNDARY_TRIMMED prefix_cols/suffix_cols on div3000 & div5400 fail validate --raw --gff; pure-Python fallback works without mafft."""
    from smart_align.partitioner import _detect_partial_or_short_inversion

    mafft = _mafft()

    def _div_cds_rate(rng: random.Random, cds: str) -> str:
        lst = list(cds)
        for i in range(3, len(cds) - 3, 3):
            for pos, prob in ((0, 0.25), (1, 0.15), (2, 0.78)):
                if rng.random() < prob:
                    lst[i + pos] = rng.choice([b for b in "ACGT" if b != lst[i + pos]])
        return "".join(lst)

    for tag, seed, sz, inv_s, inv_e in (
        ("div3000_3p", 3000, 3000, 2500, 2850),
        ("div3000_5p", 3005, 3000, 150, 500),
        ("div5400_3p", 5400, 5400, 4800, 5100),
    ):
        rng = random.Random(seed)
        cds = _make_orf(rng, sz // 3, include_stop=True)
        q_div = _div_cds_rate(rng, cds)
        q_inv = q_div[:inv_s] + reverse_complement(q_div[inv_s:inv_e]) + q_div[inv_e:]
        u1, u2 = _rand_dna(rng, 40), _rand_dna(rng, 40)
        ref = ViralRecord("ref", seq=u1 + cds + u2, features=[FeatureSpan("CDS", 40, 40 + sz, 1, qualifiers={"gene": ["Pol"]})])

        sub = tmp_path / tag
        sub.mkdir(parents=True, exist_ok=True)
        q_rec = ViralRecord("qry", seq=u1 + q_inv + u2)
        raw_fa = sub / "raw.fasta"
        raw_gff = sub / "raw.gff3"
        write_fasta([ref, q_rec], raw_fa)
        write_gff3([ref, q_rec], raw_gff)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = align_genomes([ref, q_rec], reference=ref, mafft_bin=mafft)
        outs = write_alignment_outputs(
            res, [ref, q_rec], sub / "aln", qc_tsv=sub / "qc.tsv", manifest=sub / "man.json", mafft_bin=mafft
        )
        val_raw = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff)
        assert res.summary_report["rearranged_records"] == ["qry"], tag
        assert val_raw["passed"] is False and "qry" in val_raw["rearranged_records"], tag

        hit_no_mafft, _ = _detect_partial_or_short_inversion(cds, q_inv, mafft_bin="/nonexistent_mafft_bin")
        ctrl_no_mafft, _ = _detect_partial_or_short_inversion(cds, q_div, mafft_bin="/nonexistent_mafft_bin")
        assert hit_no_mafft is True and ctrl_no_mafft is False, tag


def test_f5_div4500_75nt_minus_3p_and_union_extra_5400(tmp_path: Path) -> None:
    """Covers div4500 75nt partial inversion, minus-strand asymmetric 3' inversion, and >5000nt union_extra inversion."""
    mafft = _mafft()

    def _div_cds_rate(rng: random.Random, cds: str) -> str:
        lst = list(cds)
        for i in range(3, len(cds) - 3, 3):
            for pos, prob in ((0, 0.25), (1, 0.15), (2, 0.78)):
                if rng.random() < prob:
                    lst[i + pos] = rng.choice([b for b in "ACGT" if b != lst[i + pos]])
        return "".join(lst)

    # 1. div4500_3p_75
    r45 = random.Random(4500)
    c45 = _make_orf(r45, 1500, include_stop=True)
    qd45 = _div_cds_rate(r45, c45)
    u1, u2 = _rand_dna(r45, 40), _rand_dna(r45, 40)
    rf45 = ViralRecord("ref", seq=u1 + c45 + u2, features=[FeatureSpan("CDS", 40, 4540, 1, qualifiers={"gene": ["Pol"]})])
    qr45 = ViralRecord("qry", seq=u1 + qd45[:4050] + reverse_complement(qd45[4050:4125]) + qd45[4125:] + u2)

    # 2. minus_full3p_div3000_ann
    rm = random.Random(3077)
    polm_bio = _make_orf(rm, 1000, include_stop=True)
    polm_div = _div_cds_rate(rm, polm_bio)
    polm_inv = polm_div[:2500] + reverse_complement(polm_div[2500:])
    um1, um2 = _rand_dna(rm, 40), _rand_dna(rm, 40)
    rf_m = ViralRecord("ref", seq=um1 + reverse_complement(polm_bio) + um2, features=[FeatureSpan("CDS", 40, 3040, -1, qualifiers={"gene": ["PolM"]})])
    qr_m = ViralRecord("qry", seq=um1 + reverse_complement(polm_inv) + um2, features=[FeatureSpan("CDS", 40, 3040, -1, qualifiers={"gene": ["PolM"]})])

    for tag, recs, bm, om, qid in (
        ("div4500_3p_75", [rf45, qr45], "reference", "nucleotide", "qry"),
        ("minus_full3p_div3000_ann", [rf_m, qr_m], "reference", "nucleotide", "qry"),
    ):
        sub = tmp_path / tag
        sub.mkdir(parents=True, exist_ok=True)
        raw_fa = sub / "raw.fasta"
        raw_gff = sub / "raw.gff3"
        write_fasta(recs, raw_fa)
        write_gff3(recs, raw_gff)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = align_genomes(recs, reference=recs[0], block_mode=bm, overlap_mode=om, mafft_bin=mafft)
        outs = write_alignment_outputs(
            res, recs, sub / "aln", qc_tsv=sub / "qc.tsv", manifest=sub / "man.json", mafft_bin=mafft
        )
        val_qc = validate_alignment(
            outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], manifest_path=outs["manifest"]
        )
        val_raw = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff)
        assert qid in res.summary_report["rearranged_records"], tag
        assert val_qc["passed"] is False and qid in val_qc["rearranged_records"], tag
        assert val_raw["passed"] is False and qid in val_raw["rearranged_records"], tag

    # 3. union_extra_5400_inv
    ru = random.Random(5454)
    core = _make_orf(ru, 120, include_stop=True)
    acc54 = _make_orf(ru, 1800, include_stop=True)
    acc54_div = _div_cds_rate(ru, acc54)
    acc54_inv = acc54_div[:4800] + reverse_complement(acc54_div[4800:5100]) + acc54_div[5100:]
    uu1, uu2, uu3 = _rand_dna(ru, 40), _rand_dna(ru, 40), _rand_dna(ru, 40)
    recs_u = [
        ViralRecord("ref", seq=uu1 + core + uu3, features=[FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["Core"]})]),
        ViralRecord(
            "car1",
            seq=uu1 + core + uu2 + acc54 + uu3,
            features=[
                FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["Core"]}),
                FeatureSpan("CDS", 440, 5840, 1, qualifiers={"gene": ["Acc5400"]}),
            ],
        ),
        ViralRecord(
            "car2",
            seq=uu1 + core + uu2 + acc54_inv + uu3,
            features=[
                FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["Core"]}),
                FeatureSpan("CDS", 440, 5840, 1, qualifiers={"gene": ["Acc5400"]}),
            ],
        ),
    ]
    sub_u = tmp_path / "union_extra_5400_inv"
    sub_u.mkdir(parents=True, exist_ok=True)
    write_fasta(recs_u, sub_u / "raw.fasta")
    write_gff3(recs_u, sub_u / "raw.gff3")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res_u = align_genomes(recs_u, reference=recs_u[0], block_mode="union", overlap_mode="nucleotide", mafft_bin=mafft)
    outs_u = write_alignment_outputs(
        res_u, recs_u, sub_u / "aln", qc_tsv=sub_u / "qc.tsv", manifest=sub_u / "man.json", mafft_bin=mafft
    )
    val_u_qc = validate_alignment(
        outs_u["fasta"], raw_path=sub_u / "raw.fasta", gff_path=sub_u / "raw.gff3", qc_tsv_path=outs_u["qc_tsv"], manifest_path=outs_u["manifest"]
    )
    val_u_raw = validate_alignment(outs_u["fasta"], raw_path=sub_u / "raw.fasta", gff_path=sub_u / "raw.gff3")
    assert "car2" in res_u.summary_report["rearranged_records"]
    assert val_u_qc["passed"] is False and "car2" in val_u_qc["rearranged_records"]
    assert val_u_raw["passed"] is False and "car2" in val_u_raw["rearranged_records"]


def test_f2b_f12_over_30kb_codon_biased_rejection_and_contig_clustering() -> None:
    """>30,000 nt codon-biased unrelated segments reject false merges; divergent homologs and 800 nt internal contigs cluster cleanly."""
    mafft = _mafft()
    rb = random.Random(22001)
    pool22 = rb.sample(_CODONS_NO_STOP, 22)
    big1_a = ("A" * 40) + "".join(rb.choices(pool22, k=10040)) + "TAA" + ("C" * 37)
    big1_b = ("G" * 40) + "".join(rb.choices(pool22, k=10020)) + "TAA" + ("T" * 37)

    def _div(cds: str) -> str:
        lst = list(cds)
        for i in range(3, len(cds) - 3, 3):
            for pos, prob in ((0, 0.22), (1, 0.15), (2, 0.70)):
                if rb.random() < prob:
                    lst[i + pos] = rb.choice([b for b in "ACGT" if b != lst[i + pos]])
        return "".join(lst)

    big2_a = ("A" * 40) + _div(big1_a[40:-37]) + ("C" * 37)
    big2_b = ("G" * 40) + _div(big1_b[40:-37]) + ("T" * 37)
    assert len(big1_a) > 30000 and len(big1_b) > 30000

    groups = assign_segments(
        [
            ViralRecord("big1_A", seq=big1_a),
            ViralRecord("big1_B", seq=big1_b),
            ViralRecord("big2_A", seq=big2_a),
            ViralRecord("big2_B", seq=big2_b),
            ViralRecord("big2_A_800", seq=big2_a[15000:15800]),
            ViralRecord("big2_A_800rc", seq=reverse_complement(big2_a[15000:15800])),
        ],
        mafft_bin=mafft,
    )
    assert {frozenset(r.id for r in grp[1]) for grp in groups} == {
        frozenset({"big1_A", "big2_A", "big2_A_800", "big2_A_800rc"}),
        frozenset({"big1_B", "big2_B"}),
    }

    with pytest.raises(ValueError, match="orphan"):
        assign_segments(
            [
                ViralRecord("big1_A", seq=big1_a),
                ViralRecord("big2_A", seq=big2_a),
                ViralRecord("big1_B", seq=big1_b),
            ],
            mafft_bin=mafft,
        )


def test_f8_f11_f13_mixed_case_crlf_identical_ref_only_gff_and_single_n_runs(tmp_path: Path) -> None:
    """Mixed-case FASTA + CRLF + 100% identical + ref-only GFF + 150N/149N assembly gaps align and validate cleanly."""
    mafft = _mafft()
    rng = random.Random(6113)
    cds = _make_orf(rng, 200, include_stop=True)  # 600 nt
    u = _rand_dna(rng, 30)
    full = u + cds + u
    mixed_full = "".join(ch.lower() if i % 2 == 0 else ch for i, ch in enumerate(full))
    q_150n = u + cds[:180] + ("N" * 150) + cds[330:] + u
    q_149n = u + cds[:180] + ("N" * 149) + cds[330:] + u

    fa_path = tmp_path / "crlf_mixed.fasta"
    fa_content = (
        f">ref_seq\r\n{full}\r\n"
        f">ident_mixed\r\n{mixed_full}\r\n"
        f">q_150n\r\n{q_150n}\r\n"
        f">q_149n\r\n{q_149n}\r\n"
    )
    fa_path.write_bytes(fa_content.encode("utf-8"))

    gff_path = tmp_path / "ref_only.gff3"
    gff_path.write_text(
        "##gff-version 3\r\n"
        f"ref_seq\tsrc\tCDS\t31\t{30 + len(cds)}\t.\t+\t0\tID=ref_cds;gene=G1\r\n",
        encoding="utf-8",
    )

    res = align_file(
        fa_path,
        gff_file=gff_path,
        output_prefix=tmp_path / "aln",
        qc_tsv=tmp_path / "qc.tsv",
        manifest=tmp_path / "man.json",
        mafft_bin=mafft,
    )
    qc_map = {r["record_id"]: r for r in res.qc_records}
    assert qc_map["ident_mixed"]["classification"] == "INTACT"
    assert qc_map["q_150n"]["classification"] == "INTACT"
    assert "HIGH_N_CONTENT" in qc_map["q_150n"]["outlier_flags"]
    assert qc_map["q_149n"]["classification"] == "FRAMESHIFT_REPAIRED"
    assert qc_map["q_149n"]["frameshift_count"] >= 1
    assert "HIGH_N_CONTENT" in qc_map["q_149n"]["outlier_flags"]

    rep_qc = validate_alignment(
        tmp_path / "aln.fasta",
        raw_path=fa_path,
        gff_path=gff_path,
        qc_tsv_path=tmp_path / "qc.tsv",
        manifest_path=tmp_path / "man.json",
    )
    assert rep_qc["passed"] is True and rep_qc["overall_consistency_pct"] == 100.0


def test_f5_div4500_multiseed_60_75_and_palindrome_lowercase_controls(tmp_path: Path) -> None:
    """Multi-seed div4500 60/75nt inversions (incl. 4500/4502/4506/4509) pass recall; div4500 ctrl & pal24/pal60 lowercase/U have 0 FPs."""
    from smart_align.partitioner import _detect_partial_or_short_inversion, _multiscale_ungapped_rc_hit

    mafft = _mafft()

    def _div_cds_rate(rng: random.Random, cds: str) -> str:
        lst = list(cds)
        for i in range(3, len(cds) - 3, 3):
            for pos, prob in ((0, 0.25), (1, 0.15), (2, 0.78)):
                if rng.random() < prob:
                    lst[i + pos] = rng.choice([b for b in "ACGT" if b != lst[i + pos]])
        return "".join(lst)

    for w_inv, seeds, expect_nc in (
        (75, (4500, 4502, 4506, 4509), True),
        (60, (4502, 4505, 4506, 4509), True),
        (0, (4505, 4509), False),
    ):
        for sd in seeds:
            rng = random.Random(sd)
            cds = _make_orf(rng, 1500, include_stop=True)
            qd = _div_cds_rate(rng, cds)
            q_cds = (
                qd[:4050] + reverse_complement(qd[4050 : 4050 + w_inv]) + qd[4050 + w_inv :]
                if w_inv
                else qd
            )
            u1, u2 = _rand_dna(rng, 40), _rand_dna(rng, 40)
            ref = ViralRecord(
                "ref",
                seq=u1 + cds + u2,
                features=[FeatureSpan("CDS", 40, 4540, 1, qualifiers={"gene": ["Pol"]})],
            )
            qry = ViralRecord("qry", seq=u1 + q_cds + u2)
            sub = tmp_path / f"w{w_inv}_s{sd}"
            sub.mkdir(parents=True, exist_ok=True)
            raw_fa = sub / "raw.fasta"
            raw_gff = sub / "raw.gff3"
            write_fasta([ref, qry], raw_fa)
            write_gff3([ref, qry], raw_gff)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                res = align_genomes([ref, qry], reference=ref, mafft_bin=mafft)
            outs = write_alignment_outputs(
                res, [ref, qry], sub / "aln", qc_tsv=sub / "qc.tsv", manifest=sub / "man.json", mafft_bin=mafft
            )
            val_qc = validate_alignment(
                outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], manifest_path=outs["manifest"]
            )
            val_raw = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff)
            if expect_nc:
                assert "qry" in res.summary_report["rearranged_records"], (w_inv, sd)
                assert val_qc["passed"] is False and "qry" in val_qc["rearranged_records"], (w_inv, sd)
                assert val_raw["passed"] is False and "qry" in val_raw["rearranged_records"], (w_inv, sd)
            else:
                assert res.summary_report["rearranged_records"] == [], (w_inv, sd)
                assert val_qc["passed"] is True and val_raw["passed"] is True, (w_inv, sd)

    rng_p = random.Random(888)
    for plen in (24, 60):
        half = _rand_dna(rng_p, plen // 2)
        pal = half + reverse_complement(half)
        pal_snp = pal[: plen // 4] + ("C" if pal[plen // 4] != "C" else "A") + pal[plen // 4 + 1 :]
        fl1, fl2 = _rand_dna(rng_p, 120), _rand_dna(rng_p, 120)
        assert _multiscale_ungapped_rc_hit(
            (fl1 + pal + fl2).lower().replace("t", "u"),
            (fl1 + pal + fl2).lower().replace("t", "u"),
        ) is False
        assert _detect_partial_or_short_inversion(fl1 + pal + fl2, fl1 + pal_snp + fl2, mafft_bin=mafft)[0] is False


def test_f2b_f12_12codon_biased_20kb_and_30kb_rejection() -> None:
    """12-codon biased unrelated 20 kb and 30.1 kb segments must not false-merge in Pass 1 or orphan checks."""
    mafft = _mafft()
    for n_codons, sz_seed in ((6666, 31200), (10040, 31201)):
        rb = random.Random(sz_seed)
        pool12 = rb.sample(_CODONS_NO_STOP, 12)
        s1a = ("A" * 40) + "".join(rb.choices(pool12, k=n_codons)) + "TAA" + ("C" * 37)
        s1b = ("G" * 40) + "".join(rb.choices(pool12, k=n_codons - 20)) + "TAA" + ("T" * 37)

        def _div(cds: str, rng_d: random.Random = rb) -> str:
            lst = list(cds)
            for i in range(3, len(cds) - 3, 3):
                for pos, prob in ((0, 0.22), (1, 0.15), (2, 0.70)):
                    if rng_d.random() < prob:
                        lst[i + pos] = rng_d.choice([b for b in "ACGT" if b != lst[i + pos]])
            return "".join(lst)

        s2a = ("A" * 40) + _div(s1a[40:-37]) + ("C" * 37)
        s2b = ("G" * 40) + _div(s1b[40:-37]) + ("T" * 37)
        groups = assign_segments(
            [
                ViralRecord("1A", seq=s1a),
                ViralRecord("1B", seq=s1b),
                ViralRecord("2A", seq=s2a),
                ViralRecord("2B", seq=s2b),
            ],
            mafft_bin=mafft,
        )
        assert {frozenset(r.id for r in grp[1]) for grp in groups} == {
            frozenset({"1A", "2A"}),
            frozenset({"1B", "2B"}),
        }
        with pytest.raises(ValueError, match="orphan"):
            assign_segments(
                [ViralRecord("1A", seq=s1a), ViralRecord("2A", seq=s2a), ViralRecord("1B", seq=s1b)],
                mafft_bin=mafft,
            )


def test_f5_case_c_unann_5400_union_and_no_mafft_del200_inv75(tmp_path: Path) -> None:
    """Case C unannotated >5000 nt union accessory inversion flags NON_COLLINEAR; no-MAFFT fallback detects del200+inv75."""
    from smart_align.partitioner import _detect_partial_or_short_inversion

    mafft = _mafft()

    def _div_cds_rate(rng: random.Random, cds: str) -> str:
        lst = list(cds)
        for i in range(3, len(cds) - 3, 3):
            for pos, prob in ((0, 0.25), (1, 0.15), (2, 0.78)):
                if rng.random() < prob:
                    lst[i + pos] = rng.choice([b for b in "ACGT" if b != lst[i + pos]])
        return "".join(lst)

    ru = random.Random(5454)
    core1 = _make_orf(ru, 120, include_stop=True)
    core2 = _make_orf(ru, 120, include_stop=True)
    acc54 = _make_orf(ru, 1800, include_stop=True)
    acc54_div = _div_cds_rate(ru, acc54)
    acc54_inv = acc54_div[:4800] + reverse_complement(acc54_div[4800:5100]) + acc54_div[5100:]
    u1, u2, u3, u4 = _rand_dna(ru, 40), _rand_dna(ru, 40), _rand_dna(ru, 40), _rand_dna(ru, 40)

    recs_cc = [
        ViralRecord(
            "ref",
            seq=u1 + core1 + u3 + core2 + u4,
            features=[
                FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["Core"]}),
                FeatureSpan("CDS", 440, 800, 1, qualifiers={"gene": ["Core2"]}),
            ],
        ),
        ViralRecord(
            "car1",
            seq=u1 + core1 + u2 + acc54 + u3 + core2 + u4,
            features=[
                FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["Core"]}),
                FeatureSpan("CDS", 440, 5840, 1, qualifiers={"gene": ["Acc5400"]}),
                FeatureSpan("CDS", 5880, 6240, 1, qualifiers={"gene": ["Core2"]}),
            ],
        ),
        ViralRecord(
            "car2_unann_inv",
            seq=u1 + core1 + u2 + acc54_inv + u3 + core2 + u4,
            features=[
                FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["Core"]}),
                FeatureSpan("CDS", 5880, 6240, 1, qualifiers={"gene": ["Core2"]}),
            ],
        ),
        ViralRecord(
            "car3_unann_ctrl",
            seq=u1 + core1 + u2 + acc54_div + u3 + core2 + u4,
            features=[
                FeatureSpan("CDS", 40, 400, 1, qualifiers={"gene": ["Core"]}),
                FeatureSpan("CDS", 5880, 6240, 1, qualifiers={"gene": ["Core2"]}),
            ],
        ),
    ]
    sub_cc = tmp_path / "case_c_unann_5400"
    sub_cc.mkdir(parents=True, exist_ok=True)
    raw_fa = sub_cc / "raw.fasta"
    raw_gff = sub_cc / "raw.gff3"
    write_fasta(recs_cc, raw_fa)
    write_gff3(recs_cc, raw_gff)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res_cc = align_genomes(recs_cc, reference=recs_cc[0], block_mode="union", overlap_mode="nucleotide", mafft_bin=mafft)
    outs_cc = write_alignment_outputs(
        res_cc, recs_cc, sub_cc / "aln", qc_tsv=sub_cc / "qc.tsv", manifest=sub_cc / "man.json", mafft_bin=mafft
    )
    vq_cc = validate_alignment(
        outs_cc["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs_cc["qc_tsv"], manifest_path=outs_cc["manifest"]
    )
    vr_cc = validate_alignment(outs_cc["fasta"], raw_path=raw_fa, gff_path=raw_gff, block_mode="union")
    assert res_cc.summary_report["rearranged_records"] == ["car2_unann_inv"]
    assert vq_cc["passed"] is False and vq_cc["rearranged_records"] == ["car2_unann_inv"]
    assert vr_cc["passed"] is False and vr_cc["rearranged_records"] == ["car2_unann_inv"]

    # No-MAFFT fallback on 5400 nt CDS with 200 nt deletion + 75 nt inversion
    rd = random.Random(5402)
    cds54 = _make_orf(rd, 1800, include_stop=True)
    qd54 = _div_cds_rate(rd, cds54)
    q_del = qd54[:2500] + qd54[2700:]
    q_del_inv = q_del[:4600] + reverse_complement(q_del[4600:4675]) + q_del[4675:]
    assert _detect_partial_or_short_inversion(cds54, q_del_inv, mafft_bin="/nonexistent_mafft_bin") == (
        True,
        "partial_gene_inversion",
    )
    assert _detect_partial_or_short_inversion(cds54, q_del, mafft_bin="/nonexistent_mafft_bin")[0] is False


def test_liftover_aligned_query_span_identity_contracts() -> None:
    """PairwiseLiftover.aligned_query_span_identity measures embedded/peeled short queries accurately while rejecting chimeras and preserving map_query_span."""
    from smart_align.liftover import PairwiseLiftover

    mafft = _mafft()
    rng = random.Random(6201)

    def _sub_rate(seq: str, rate: float) -> str:
        out = list(seq)
        for idx, ch in enumerate(out):
            if rng.random() < rate:
                out[idx] = rng.choice([b for b in "ACGT" if b != ch])
        return "".join(out)

    ref_3k = _rand_dna(rng, 3000)

    # 1. Embedded short queries at 5', mid, and 3' must not stretch to len(ref)
    for label, pos, qlen in (("5p", 0, 300), ("mid", 1200, 400), ("3p", 2600, 400)):
        q_emb = _sub_rate(ref_3k[pos : pos + qlen], 0.17)
        lo = PairwiseLiftover(ref_3k, q_emb, mafft_bin=mafft, accuracy="fast")
        rs, re_, ident, cov_ratio = lo.aligned_query_span_identity()
        assert re_ - rs <= qlen + 80, (label, rs, re_)
        assert rs >= max(0, pos - 40) and re_ <= min(len(ref_3k), pos + qlen + 40), (label, rs, re_)
        assert ident >= 70.0 and cov_ratio >= 0.85, (label, ident, cov_ratio)

    # 2. Terminal gap-peeling case (1-5 outer bases placed at ref[0] across >=25-col gap)
    q_inner = _sub_rate(ref_3k[1400:1645], 0.18)
    q_peeled = ref_3k[:5] + q_inner
    lo_peel = PairwiseLiftover(ref_3k, q_peeled, mafft_bin=mafft, accuracy="fast")
    rs_p, re_p, ident_p, cov_p = lo_peel.aligned_query_span_identity()
    assert rs_p >= 1350 and re_p <= 1700, (rs_p, re_p)
    assert ident_p >= 70.0 and cov_p >= 0.85, (ident_p, cov_p)
    # Existing map_query_span and aligned_ref_coverage_for_query_span contracts stay unchanged
    assert lo_peel.map_query_span(0, len(q_peeled))[1] == len(ref_3k)
    cov_bases, _ = lo_peel.aligned_ref_coverage_for_query_span(0, len(q_peeled))
    assert cov_bases > 0

    # 3. Half-chimeric query (50% homologous + 50% unrelated overhang) must not pass >=52% & cov>=0.65
    q_chim = _sub_rate(ref_3k[1000:1400], 0.10) + _rand_dna(rng, 400)
    lo_chim = PairwiseLiftover(ref_3k, q_chim, mafft_bin=mafft, accuracy="fast")
    _rc, _rec, ident_c, cov_c = lo_chim.aligned_query_span_identity()
    assert not (ident_c >= 52.0 and cov_c >= 0.65), (ident_c, cov_c)

    # 4. Tiny query (<4 nt), identical, and empty boundary cases
    lo_tiny = PairwiseLiftover(ref_3k, ref_3k[100:103], mafft_bin=mafft, accuracy="fast")
    rs_t, re_t, ident_t, cov_t = lo_tiny.aligned_query_span_identity()
    assert re_t >= rs_t and 0.0 <= ident_t <= 100.0 and cov_t >= 0.0
    assert PairwiseLiftover(ref_3k, ref_3k, mafft_bin=mafft).aligned_query_span_identity() == (0, 3000, 100.0, 1.0)
    assert PairwiseLiftover(ref_3k, "", mafft_bin=mafft).aligned_query_span_identity() == (0, 0, 0.0, 0.0)


def test_f2b_f12_short_partial_contigs_segmented_and_biased_rejection(tmp_path: Path) -> None:
    """Partial 250-1400 nt contigs (74%-90% NT, fwd/RC, 5'/mid/3') cluster cleanly under --segmented across 3-30.6 kb while biased unrelated pairs reject."""
    import subprocess
    import sys

    mafft = _mafft()

    def _div_rates(rng: random.Random, cds: str, p0: float, p1: float, p2: float) -> str:
        lst = list(cds)
        for i in range(3, len(cds) - 3, 3):
            for pos, prob in ((0, p0), (1, p1), (2, p2)):
                if rng.random() < prob:
                    lst[i + pos] = rng.choice([b for b in "ACGT" if b != lst[i + pos]])
        return "".join(lst)

    def _make_biased_genome(rng: random.Random, pool: list, n_codons: int) -> str:
        return ("A" * 30) + "ATG" + "".join(rng.choices(pool, k=n_codons)) + "TAA" + ("C" * 30)

    # 1. assign_segments across 3 kb & 9.9 kb unbiased + 12 kb & 30.6 kb 22-codon biased
    cases = [
        ("3kb_unb", False, 1000, 6301, 800, "mid", (0.04, 0.03, 0.25), False),   # ~90% NT fwd
        ("3kb_74rc", False, 1000, 6302, 800, "mid", (0.14, 0.10, 0.55), True),   # ~74% NT RC
        ("9.9kb_unb", False, 3300, 6303, 400, "5p", (0.09, 0.06, 0.40), True),   # ~83% NT RC 5'
        ("12kb_22c", True, 4000, 6304, 800, "mid", (0.14, 0.10, 0.55), True),    # ~74% NT RC 22-codon
        ("12kb_250", True, 4000, 6305, 250, "3p", (0.09, 0.06, 0.40), False),    # 250 nt ~83% NT 3'
        ("12kb_1400", True, 4000, 6306, 1400, "mid", (0.04, 0.03, 0.25), True),  # 1400 nt ~90% NT RC
        ("30.6kb_22c", True, 10200, 6307, 800, "3p", (0.14, 0.10, 0.55), True),  # >30 kb ~74% NT RC 3'
    ]
    for label, biased, n_cod, seed, clen, loc, rates, rc_flag in cases:
        rng = random.Random(seed)
        if biased:
            pool = rng.sample(_CODONS_NO_STOP, 22)
            sa = _make_biased_genome(rng, pool, n_cod)
            sb = _make_biased_genome(rng, pool, n_cod - 15)
        else:
            sa = ("A" * 30) + _make_orf(rng, n_cod, include_stop=True) + ("C" * 30)
            sb = ("G" * 30) + _make_orf(rng, n_cod - 15, include_stop=True) + ("T" * 30)
        sa2 = ("A" * 30) + _div_rates(rng, sa[30:-30], 0.05, 0.03, 0.25) + ("C" * 30)
        sb2 = ("G" * 30) + _div_rates(rng, sb[30:-30], 0.05, 0.03, 0.25) + ("T" * 30)
        if loc == "5p":
            cs = 60
        elif loc == "3p":
            cs = len(sa) - 60 - clen
        else:
            cs = len(sa) // 2 - clen // 2
        c_seq = _div_rates(rng, sa[cs : cs + clen], *rates)
        if rc_flag:
            c_seq = reverse_complement(c_seq)
        recs = [
            ViralRecord("a1", seq=sa),
            ViralRecord("b1", seq=sb),
            ViralRecord("a2", seq=sa2),
            ViralRecord("b2", seq=sb2),
            ViralRecord("contig", seq=c_seq),
        ]
        groups = assign_segments(recs, mafft_bin=mafft)
        clustered = {frozenset(r.id for r in grp[1]) for grp in groups}
        assert clustered == {frozenset({"a1", "a2", "contig"}), frozenset({"b1", "b2"})}, (label, clustered)

    # 2. Live align_genomes(segmented=True, auto_orient=True) on 3 kb & 12 kb 22-codon RC 800 nt contigs
    for label, biased, n_cod, seed in (("3kb_e2e", False, 1000, 6310), ("12kb_22c_e2e", True, 4000, 6311)):
        rng = random.Random(seed)
        if biased:
            pool = rng.sample(_CODONS_NO_STOP, 22)
            sa = _make_biased_genome(rng, pool, n_cod)
            sb = _make_biased_genome(rng, pool, n_cod - 15)
        else:
            sa = ("A" * 30) + _make_orf(rng, n_cod, include_stop=True) + ("C" * 30)
            sb = ("G" * 30) + _make_orf(rng, n_cod - 15, include_stop=True) + ("T" * 30)
        sa2 = ("A" * 30) + _div_rates(rng, sa[30:-30], 0.05, 0.03, 0.25) + ("C" * 30)
        sb2 = ("G" * 30) + _div_rates(rng, sb[30:-30], 0.05, 0.03, 0.25) + ("T" * 30)
        c800 = reverse_complement(_div_rates(rng, sa[600:1400], 0.14, 0.10, 0.55))
        recs_e2e = [
            ViralRecord("a1", seq=sa, features=[FeatureSpan("CDS", 30, len(sa) - 30, 1, qualifiers={"gene": ["SegA"]})]),
            ViralRecord("b1", seq=sb, features=[FeatureSpan("CDS", 30, len(sb) - 30, 1, qualifiers={"gene": ["SegB"]})]),
            ViralRecord("a2", seq=sa2),
            ViralRecord("b2", seq=sb2),
            ViralRecord("c800", seq=c800),
        ]
        res_seg = align_genomes(recs_e2e, segmented=True, auto_orient=True, mafft_bin=mafft)
        assert res_seg.segment_results is not None and len(res_seg.segment_results) == 2, label
        seg_a_res = next(
            sr for sr in res_seg.segment_results.values() if any(r.id == "c800" for r in sr.records)
        )
        assert seg_a_res.transforms["c800"].flipped is True, label
        assert seg_a_res.summary_report.get("rearranged_records", []) == [], (label, seg_a_res.summary_report)
        c800_rec = next(r for r in seg_a_res.records if r.id == "c800")
        assert c800_rec.seq.replace("-", "") == reverse_complement(c800), label

    # 3. Live CLI --segmented --auto-orient on 3 kb 2-segment + 90% NT 800 nt contig
    rng_cli = random.Random(6312)
    s1_a = ("A" * 30) + _make_orf(rng_cli, 1000, include_stop=True) + ("C" * 30)
    s1_b = ("G" * 30) + _make_orf(rng_cli, 980, include_stop=True) + ("T" * 30)
    s2_a = ("A" * 30) + _div_rates(rng_cli, s1_a[30:-30], 0.04, 0.03, 0.20) + ("C" * 30)
    s2_b = ("G" * 30) + _div_rates(rng_cli, s1_b[30:-30], 0.04, 0.03, 0.20) + ("T" * 30)
    s1_c800 = _div_rates(rng_cli, s1_a[500:1300], 0.05, 0.02, 0.20)
    cli_recs = [
        ViralRecord("s1_a", seq=s1_a, features=[FeatureSpan("CDS", 30, len(s1_a) - 30, 1, qualifiers={"gene": ["SegA"]})]),
        ViralRecord("s1_b", seq=s1_b, features=[FeatureSpan("CDS", 30, len(s1_b) - 30, 1, qualifiers={"gene": ["SegB"]})]),
        ViralRecord("s2_a", seq=s2_a),
        ViralRecord("s2_b", seq=s2_b),
        ViralRecord("s1_c800", seq=s1_c800),
    ]
    cli_dir = tmp_path / "cli_seg"
    cli_dir.mkdir(parents=True, exist_ok=True)
    write_fasta(cli_recs, cli_dir / "in.fasta")
    write_gff3(cli_recs, cli_dir / "in.gff3")
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "smart_align.cli",
            str(cli_dir / "in.fasta"),
            "--gff",
            str(cli_dir / "in.gff3"),
            "--segmented",
            "--auto-orient",
            "-o",
            str(cli_dir / "out"),
            "--mafft",
            mafft,
        ],
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr

    # 4. 8/12/22-codon biased unrelated pairs (6 kb, 20 kb) + 800 nt orphan rejection
    for pool_sz, n_cod, sd_u in ((8, 2000, 6320), (12, 2000, 6321), (22, 6666, 6322)):
        ru = random.Random(sd_u)
        pool_u = ru.sample(_CODONS_NO_STOP, pool_sz)
        u1a = _make_biased_genome(ru, pool_u, n_cod)
        u1b = _make_biased_genome(ru, pool_u, n_cod - 20)
        u2a = ("A" * 30) + _div_rates(ru, u1a[30:-30], 0.14, 0.10, 0.55) + ("C" * 30)
        u_orphan_800 = _make_biased_genome(ru, pool_u, 260)[:800]
        with pytest.raises(ValueError, match="orphan"):
            assign_segments(
                [ViralRecord("u1a", seq=u1a), ViralRecord("u2a", seq=u2a), ViralRecord("u1b", seq=u1b)],
                mafft_bin=mafft,
            )
        with pytest.raises(ValueError, match="orphan"):
            assign_segments(
                [ViralRecord("u1a", seq=u1a), ViralRecord("u2a", seq=u2a), ViralRecord("orph800", seq=u_orphan_800)],
                mafft_bin=mafft,
            )


def test_f5_div89_60_and_degraded_ref_non_collinear_qry(tmp_path: Path) -> None:
    """~89% NT 4500 nt CDS with 60 nt inversion detects 5/5 previously missed seeds (0 FPs on controls), and DEGRADED ref + NON_COLLINEAR qry validates only ['qry']."""
    mafft = _mafft()

    def _div_89(rng: random.Random, cds: str) -> str:
        lst = list(cds)
        for i in range(3, len(cds) - 3, 3):
            for pos, prob in ((0, 0.05), (1, 0.03), (2, 0.25)):
                if rng.random() < prob:
                    lst[i + pos] = rng.choice([b for b in "ACGT" if b != lst[i + pos]])
        return "".join(lst)

    for sd, has_inv in ((7001, True), (7003, True), (7007, True), (7001, False)):
        rng = random.Random(sd)
        cds = _make_orf(rng, 1500, include_stop=True)
        qd = _div_89(rng, cds)
        q_cds = qd[:4050] + reverse_complement(qd[4050:4110]) + qd[4110:] if has_inv else qd
        u1, u2 = _rand_dna(rng, 40), _rand_dna(rng, 40)
        ref = ViralRecord("ref", seq=u1 + cds + u2, features=[FeatureSpan("CDS", 40, 4540, 1, qualifiers={"gene": ["Pol"]})])
        qry = ViralRecord("qry", seq=u1 + q_cds + u2)
        sub = tmp_path / f"d89_{sd}_{int(has_inv)}"
        sub.mkdir(parents=True, exist_ok=True)
        raw_fa, raw_gff = sub / "raw.fasta", sub / "raw.gff3"
        write_fasta([ref, qry], raw_fa)
        write_gff3([ref, qry], raw_gff)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = align_genomes([ref, qry], reference=ref, mafft_bin=mafft)
        outs = write_alignment_outputs(
            res, [ref, qry], sub / "aln", qc_tsv=sub / "qc.tsv", manifest=sub / "man.json", mafft_bin=mafft
        )
        val_qc = validate_alignment(
            outs["fasta"], raw_path=raw_fa, gff_path=raw_gff, qc_tsv_path=outs["qc_tsv"], manifest_path=outs["manifest"]
        )
        val_raw = validate_alignment(outs["fasta"], raw_path=raw_fa, gff_path=raw_gff)
        if has_inv:
            assert res.summary_report["rearranged_records"] == ["qry"], sd
            assert val_qc["passed"] is False and val_qc["rearranged_records"] == ["qry"], sd
            assert val_raw["passed"] is False and val_raw["rearranged_records"] == ["qry"], sd
        else:
            assert res.summary_report["rearranged_records"] == [], sd
            assert val_qc["passed"] is True and val_raw["passed"] is True, sd

    # DEGRADED reference (>15% internal stop codons -> DEGRADED) + NON_COLLINEAR query
    rng_d = random.Random(7099)
    cds_d = _make_orf(rng_d, 600, include_stop=True)
    cds_deg = "".join(
        ("TAA" if (3 <= idx < len(cds_d) - 3 and (idx // 3) % 4 == 1) else cds_d[idx : idx + 3])
        for idx in range(0, len(cds_d), 3)
    )
    q_inv_d = _div_89(rng_d, cds_d)
    q_inv_d = q_inv_d[:1200] + reverse_complement(q_inv_d[1200:1320]) + q_inv_d[1320:]
    u1_d, u2_d = _rand_dna(rng_d, 40), _rand_dna(rng_d, 40)
    ref_deg = ViralRecord(
        "ref",
        seq=u1_d + cds_deg + u2_d,
        features=[FeatureSpan("CDS", 40, 40 + len(cds_deg), 1, qualifiers={"gene": ["Pol"]})],
    )
    qry_nc = ViralRecord("qry", seq=u1_d + q_inv_d + u2_d)
    deg_dir = tmp_path / "deg_ref_nc_qry"
    deg_dir.mkdir(parents=True, exist_ok=True)
    raw_fa_d, raw_gff_d = deg_dir / "raw.fasta", deg_dir / "raw.gff3"
    write_fasta([ref_deg, qry_nc], raw_fa_d)
    write_gff3([ref_deg, qry_nc], raw_gff_d)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res_d = align_genomes([ref_deg, qry_nc], reference=ref_deg, mafft_bin=mafft)
    outs_d = write_alignment_outputs(
        res_d, [ref_deg, qry_nc], deg_dir / "aln", qc_tsv=deg_dir / "qc.tsv", manifest=deg_dir / "man.json", mafft_bin=mafft
    )
    val_d = validate_alignment(
        outs_d["fasta"],
        raw_path=raw_fa_d,
        gff_path=raw_gff_d,
        qc_tsv_path=outs_d["qc_tsv"],
        manifest_path=outs_d["manifest"],
    )
    qc_d = {r["record_id"]: r for r in res_d.qc_records}
    assert qc_d["ref"]["classification"] == "DEGRADED", qc_d["ref"]
    assert res_d.summary_report["rearranged_records"] == ["qry"]
    assert val_d["rearranged_records"] == ["qry"]
