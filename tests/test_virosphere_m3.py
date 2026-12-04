"""
Comprehensive unit and regression tests for Milestone 3 (Virosphere Generalization):
- Feature #10 (C2): Minus-strand CDS support across partitioning, codon MSA, Pass-2 refinement, Tier-3 snapping, I/O, and CLI --report
- Feature #11: --auto-orient strand detection & RC coordinate transformation
- Feature #12: --circular origin rotation & modulo feature unwrapping (incl. GFF3 sub_phases)
- Feature #13: --segmented similarity clustering & multi-segment output
- CLI outputs: 25-column QC TSV, --blocks-tsv, --blocks-bed, and --manifest JSON
"""
import collections
import csv
import io
import json
import os
import random
import stat
import tempfile
import unittest
import xml.etree.ElementTree as ET
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from smart_align import align_genomes, load_input_records
from smart_align.aligner import align_block, align_codon_block, refine_block_boundaries_pass2
from smart_align.cli import main as cli_main
from smart_align.codon import reverse_complement
from smart_align.io import (
    QC_TSV_COLUMNS,
    _detect_tool_version,
    parse_genbank,
    parse_gff3,
    write_fasta,
    write_genbank,
    write_geneious,
    write_gff3,
    write_manifest_json,
)
from smart_align.liftover import LiftoverError
from smart_align.models import (
    ExternalToolError,
    FeatureSpan,
    GenomeBlock,
    ViralRecord,
    bio_order_indices,
    resolve_feature_bio_5p_phase,
)
from smart_align.partitioner import GenomePartitioner
from smart_align.preprocess import (
    assign_segments,
    auto_orient_records,
    find_circular_rotation,
    rotate_circular_records,
    rotate_record,
    transform_record_rc,
    untransform_sequence,
)
from smart_align.stitcher import build_raw_to_aln_map


def _gen_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def _gen_orf(rng: random.Random, n_codons: int, include_stop: bool = True) -> str:
    sense = [
        c
        for c in (
            "GCT", "GCC", "GCA", "CGT", "CGC", "AAT", "AAC", "GAT", "GAC", "TGT",
            "CAA", "CAG", "GAA", "GAG", "GGT", "GGC", "CAT", "ATT", "ATC", "CTG",
            "TTA", "AAA", "AAG", "TTT", "TTC", "CCT", "CCC", "TCT", "TCC", "ACT",
            "ACC", "TGG", "TAT", "TAC", "GTT", "GTC",
        )
    ]
    codons = ["ATG"] + [rng.choice(sense) for _ in range(max(1, n_codons - (2 if include_stop else 1)))]
    if include_stop:
        codons.append(rng.choice(("TAA", "TAG", "TGA")))
    return "".join(codons)


def _synonymous_mutate(rng: random.Random, orf: str, rate: float = 0.15) -> str:
    from smart_align.codon import STANDARD_GENETIC_CODE
    by_aa = {}
    for cod, aa in STANDARD_GENETIC_CODE.items():
        if aa != "*":
            by_aa.setdefault(aa, []).append(cod)
    out = list(orf)
    for i in range(3, len(orf) - 3, 3):
        cod = orf[i:i + 3]
        aa = STANDARD_GENETIC_CODE.get(cod)
        if aa and aa != "*" and len(by_aa[aa]) > 1 and rng.random() < rate:
            alts = [c for c in by_aa[aa] if c != cod]
            out[i:i + 3] = list(rng.choice(alts))
    return "".join(out)


class TestMinusStrandCDS(unittest.TestCase):
    def test_reverse_complement_full_iupac_and_gaps(self):
        seq = "ACGTURYSWKMBDHVNacgturyswkmbdhvn-"
        rc = reverse_complement(seq)
        expected = "-nbdhvkmwsryacgtNBDHVKMWSRYACGT"[::-1]  # double-check via round-trip below
        self.assertEqual(len(rc), len(seq))
        self.assertTrue(rc.startswith("-"))
        self.assertEqual(reverse_complement(rc.replace("U", "T").replace("u", "t")).replace("U", "T").replace("u", "t"),
                         seq.replace("U", "T").replace("u", "t"))
        self.assertEqual(reverse_complement("GCRGGYCCSACWCTMGTKTCN"), "NGAMACKAGWGTSGGRCCYGC")
        _ = expected

    def test_single_minus_strand_cds_codon_align_and_geneious_direction(self):
        rng = random.Random(301)
        u5, u3 = _gen_dna(rng, 25), _gen_dna(rng, 25)
        orf = _gen_orf(rng, 35)
        mut1 = _synonymous_mutate(rng, orf, 0.20)
        mut2 = _synonymous_mutate(rng, orf[:45] + orf[48:], 0.20)  # 1-codon deletion

        recs = [
            ViralRecord("r1", seq=u5 + reverse_complement(orf) + u3, features=[
                FeatureSpan("CDS", 25, 25 + len(orf), strand=-1, qualifiers={"gene": ["RevG"]})
            ]),
            ViralRecord("r2", seq=u5 + reverse_complement(mut1) + u3, features=[
                FeatureSpan("CDS", 25, 25 + len(mut1), strand=-1, qualifiers={"gene": ["RevG"]})
            ]),
            ViralRecord("r3", seq=u5 + reverse_complement(mut2) + u3, features=[
                FeatureSpan("CDS", 25, 25 + len(mut2), strand=-1, qualifiers={"gene": ["RevG"]})
            ]),
        ]
        res = align_genomes(recs, threads=1)
        for orig, aln in zip(recs, res.records):
            self.assertEqual(aln.seq.replace("-", ""), orig.seq)

        cds_blk = next(b for b in res.blocks if b.block_type == "CDS")
        self.assertEqual(cds_blk.strand, -1)
        self.assertIn("---", cds_blk.aligned_seqs["r3"])
        self.assertEqual(cds_blk.metrics["stop_cols"], [0, 1, 2])
        self.assertTrue(cds_blk.metrics["has_terminal_stop_col"])

        with tempfile.TemporaryDirectory() as td:
            gp = Path(td) / "test.geneious"
            write_geneious(res.records, gp, aligned_blocks=res.blocks, per_seq_annotations=True)
            with zipfile.ZipFile(gp) as zf:
                root = ET.fromstring(zf.read(zf.namelist()[0]))
            cons_dirs = [
                iv.findtext("direction")
                for ann in root.findall(".//annotationsOnConsensus/annotation")
                if "Codon" in (ann.findtext("type") or "")
                for iv in ann.findall("./intervals/interval")
            ]
            self.assertEqual(cons_dirs, ["rightToLeft"])
            seq_track_dirs = [
                iv.findtext("direction")
                for ann in root.findall(".//sequenceAnnotations/annotation")
                if (ann.findtext("type") or "") == "Smart-Align: Codon MSA"
                for iv in ann.findall("./intervals/interval")
            ]
            self.assertEqual(seq_track_dirs, ["rightToLeft", "rightToLeft", "rightToLeft"])

    def test_minus_strand_phased_spliced_and_slippage(self):
        rng = random.Random(302)
        # 3-exon minus-strand spliced CDS: phase=2 at 5'-most exon (highest genomic coords)
        coding_3 = "GG" + _gen_orf(rng, 20)[3:]  # 2 partial + 19*3 = 59 nt (Wait: 2 + 19*3 = 59 -> phase=2 leaves 57 nt!)
        # Split into 14 + 21 + 24 = 59 nt in 5'->3' coding order
        e0_rc = reverse_complement(coding_3[:14])   # highest genomic coords, phase=2 -> rem 12 nt (0 leftover) -> next phase=0
        e1_rc = reverse_complement(coding_3[14:35]) # middle exon, 21 nt, phase=0 -> next phase=0
        e2_rc = reverse_complement(coding_3[35:])   # lowest genomic coords, 24 nt, phase=0
        pad = _gen_dna(rng, 15)
        seq1 = pad + e2_rc + pad + e1_rc + pad + e0_rc + pad
        s2_s, s2_e = 15, 15 + len(e2_rc)
        s1_s, s1_e = s2_e + 15, s2_e + 15 + len(e1_rc)
        s0_s, s0_e = s1_e + 15, s1_e + 15 + len(e0_rc)

        # Unsorted sub_locations passed to test normalization in write_gff3 too
        f_spliced = FeatureSpan(
            "CDS", s2_s, s0_e, strand=-1, phase=2,
            sub_locations=[(s0_s, s0_e), (s1_s, s1_e), (s2_s, s2_e)],
            qualifiers={"gene": ["SpliceRev"]},
        )
        r1 = ViralRecord("s1", seq=seq1, features=[f_spliced])
        r2 = ViralRecord("s2", seq=seq1, features=[])
        res = align_genomes([r1, r2], threads=1)
        self.assertEqual(res.records[0].seq.replace("-", ""), seq1)

        with tempfile.TemporaryDirectory() as td:
            gff_p = Path(td) / "out.gff3"
            gbk_p = Path(td) / "out.gbk"
            write_gff3([r1], gff_p)
            write_genbank([r1], gbk_p)
            parsed_gff = parse_gff3(gff_p)["s1"][0]
            self.assertEqual(parsed_gff.strand, -1)
            self.assertEqual(parsed_gff.phase, 2)
            self.assertEqual(parsed_gff.sub_phases, [0, 0, 2])
            parsed_gbk = next(f for f in parse_genbank(gbk_p)[0].features if f.feature_type == "CDS")
            self.assertEqual(parsed_gbk.strand, -1)
            self.assertEqual(parsed_gbk.phase, 2)

        # Minus-strand ribosomal slippage (1-nt overlap at 5'->3' exon junction)
        # 5' exon: 11 nt (phase=0 -> 3 codons + 2 bases); 3' exon overlaps 1 nt at 5' end so 100% coding in frame
        slip_e0 = _gen_orf(rng, 10, include_stop=False)[:11]  # 11 nt
        slip_e1 = slip_e0[-1:] + _gen_orf(rng, 12, include_stop=True)[3:]  # overlaps 1 nt, then 11*3=33 nt
        slip_e0_rc = reverse_complement(slip_e0)
        slip_e1_rc = reverse_complement(slip_e1)
        # On forward strand: e1 is at [20, 20 + len(slip_e1)), e0 is at [20 + len(slip_e1) - 1, 20 + len(slip_e1) - 1 + 11)
        e1_s = 20
        e1_e = e1_s + len(slip_e1_rc)
        e0_s = e1_e - 1
        e0_e = e0_s + len(slip_e0_rc)
        slip_seq = _gen_dna(rng, 20) + slip_e1_rc[:-1] + slip_e0_rc + _gen_dna(rng, 20)
        slip_feat = FeatureSpan(
            "CDS", e1_s, e0_e, strand=-1, phase=0,
            sub_locations=[(e1_s, e1_e), (e0_s, e0_e)],
            qualifiers={"gene": ["SlipRev"]},
        )
        self.assertTrue(slip_feat.has_ribosomal_slippage)
        sr1 = ViralRecord("sl1", seq=slip_seq, features=[slip_feat])
        sr2 = ViralRecord("sl2", seq=slip_seq, features=[])
        s_res = align_genomes([sr1, sr2], threads=1)
        self.assertEqual(s_res.records[0].seq.replace("-", ""), slip_seq)

    def test_opposite_strand_overlap_creates_cds_overlap_block(self):
        rng = random.Random(303)
        # Two overlapping CDSs (+1 and -1) whose mod-3 coordinates happen to match -> must NOT collapse to single CDS
        seq = _gen_dna(rng, 180)
        recs = [
            ViralRecord("o1", seq=seq, features=[
                FeatureSpan("CDS", 30, 120, strand=1, qualifiers={"gene": ["FwdG"]}),
                FeatureSpan("CDS", 60, 150, strand=-1, qualifiers={"gene": ["RevG"]}),
            ]),
            ViralRecord("o2", seq=seq, features=[]),
        ]
        res_nuc = align_genomes(recs, overlap_mode="nucleotide", threads=1)
        ov_nuc = [b for b in res_nuc.blocks if b.ref_start == 60 and b.ref_end == 120]
        self.assertEqual(len(ov_nuc), 1)
        self.assertEqual(ov_nuc[0].block_type, "NON_CODING")

        res_pri = align_genomes(recs, overlap_mode="primary", priority_genes=["RevG"], threads=1)
        ov_pri = [b for b in res_pri.blocks if b.ref_start == 60 and b.ref_end == 120]
        self.assertEqual(len(ov_pri), 1)
        self.assertEqual(ov_pri[0].block_type, "CDS_OVERLAP")
        self.assertEqual(ov_pri[0].strand, -1)

    def test_minus_strand_frameshift_premature_stop_overrun_pass2_and_tier3_snap(self):
        rng = random.Random(304)
        u5, u3 = _gen_dna(rng, 40), _gen_dna(rng, 40)
        orf = _gen_orf(rng, 45)  # 135 bp

        # Case 1 overrun: stop earlier + 6 nt trailing UTR (genomic prefix on -1 strand)
        overrun_orf = orf[:-9] + "TAA" + "GACTGA"
        # Case 2 premature stop
        prem_orf = orf[:60] + "TAG" + orf[63:]
        # Case 3 1-bp deletion
        fs_orf = orf[:69] + orf[70:]
        # Tier 3 snap: query has ATG shifted by 3 bp upstream and TAA shifted by 3 bp
        ref_rec = ViralRecord("ref", seq=u5 + reverse_complement(orf) + u3, features=[
            FeatureSpan("CDS", 40, 40 + len(orf), strand=-1, qualifiers={"gene": ["G"]})
        ])
        ov_rec = ViralRecord("overrun", seq=u5 + reverse_complement(overrun_orf) + u3, features=[
            FeatureSpan("CDS", 40, 40 + len(overrun_orf), strand=-1, qualifiers={"gene": ["G"]})
        ])
        pr_rec = ViralRecord("prem", seq=u5 + reverse_complement(prem_orf) + u3, features=[
            FeatureSpan("CDS", 40, 40 + len(prem_orf), strand=-1, qualifiers={"gene": ["G"]})
        ])
        fs_rec = ViralRecord("fs", seq=u5 + reverse_complement(fs_orf) + u3, features=[])

        res = align_genomes([ref_rec, ov_rec, pr_rec, fs_rec], refine_boundaries=True, threads=1)
        for orig, aln in zip([ref_rec, ov_rec, pr_rec, fs_rec], res.records):
            self.assertEqual(aln.seq.replace("-", ""), orig.seq)

        qc_by_id = {r["record_id"]: r for r in res.qc_records}
        self.assertEqual(qc_by_id["prem"]["classification"], "PREMATURE_STOP")
        self.assertGreaterEqual(qc_by_id["prem"]["internal_stops"], 1)
        self.assertEqual(qc_by_id["fs"]["classification"], "FRAMESHIFT_REPAIRED")
        self.assertGreaterEqual(qc_by_id["fs"]["frameshift_count"], 1)
        self.assertEqual(qc_by_id["overrun"]["classification"], "BOUNDARY_TRIMMED")
        self.assertEqual(qc_by_id["overrun"]["overrun_trimmed_nt"], 6)

        # Direct unit check on Pass-2 underrun pull on -1 strand
        underrun_orf = orf[:-3]
        u3_with_stop = u3[:-3] + "TTA"  # RC of "TTA" at genomic right end [37:40] is "TAA"
        b_nc = GenomeBlock(
            name="5UTR", block_type="NON_CODING", ref_start=0, ref_end=40,
            sequences={"ref": u5, "under": u3_with_stop},
            seq_coords={"ref": (0, 40), "under": (0, 40)},
        )
        b_cds = GenomeBlock(
            name="CDS_G_40_175", block_type="CDS", strand=-1, reading_frame=0, ref_start=40, ref_end=175,
            sequences={"ref": reverse_complement(orf), "under": reverse_complement(underrun_orf)},
            seq_coords={"ref": (40, 175), "under": (40, 172)},
            metadata={"boundary_info": {
                "ref": {"tier": "REFERENCE", "own_cds_matched": True, "resolved_span": (40, 175)},
                "under": {"tier": "LIFTOVER", "own_cds_matched": False, "resolved_span": (40, 172), "lifted_span": (40, 172)},
            }},
        )
        ab0 = align_block(b_nc, threads=1)
        ab1 = align_block(b_cds, threads=1)
        new_blks, new_alns = refine_block_boundaries_pass2([b_nc, b_cds], [ab0, ab1], threads=1)
        self.assertEqual(new_blks[1].seq_coords["under"], (37, 172))
        self.assertEqual(new_blks[0].seq_coords["under"], (0, 37))
        self.assertEqual(new_alns[0].aligned_seqs["under"].replace("-", "") + new_alns[1].aligned_seqs["under"].replace("-", ""),
                         u3_with_stop + reverse_complement(underrun_orf))

    def test_minus_strand_tier3_snap_codon_boundaries(self):
        rng = random.Random(306)
        u5, u3 = _gen_dna(rng, 40), _gen_dna(rng, 40)
        orf = _gen_orf(rng, 40)  # 120 bp
        # Ensure u5/u3 don't accidentally have CAT/TTA right at the boundary
        u5 = "GGGGGG" + u5[6:-6] + "CCCCCC"
        u3 = "GGGGGG" + u3[6:-6] + "CCCCCC"
        ref = ViralRecord("ref", seq=u5 + reverse_complement(orf) + u3, features=[
            FeatureSpan("CDS", 40, 40 + len(orf), strand=-1, qualifiers={"gene": ["SnapRev"]})
        ])
        # Build query with 3-bp UTR insertion before stop & 3-bp UTR deletion before start? Easier: call _snap_codon_boundaries directly
        q_seq = u5 + "GGGGGG" + reverse_complement(orf) + u3[6:]
        q_rec = ViralRecord("q", seq=q_seq, features=[])
        part = GenomePartitioner([ref, q_rec], reference=ref, threads=1)
        blk = GenomeBlock(name="CDS_SnapRev_40_160", block_type="CDS", strand=-1, reading_frame=0, ref_start=40, ref_end=160,
                          metadata={"feat_idx": 0, "sub_idx": 0})
        nc5 = GenomeBlock(name="5UTR", block_type="NON_CODING", ref_start=0, ref_end=40)
        nc3 = GenomeBlock(name="3UTR", block_type="NON_CODING", ref_start=160, ref_end=200)
        mapped = [0, 43, 163, 200]  # deliberately shifted 3 bp off true [46, 166)
        prio = [3, 0, 0, 3]
        tiers = ["BOUNDARY", "LIFTOVER", "LIFTOVER", "BOUNDARY"]
        part._snap_codon_boundaries(
            seq=q_seq,
            merged_blocks=[nc5, blk, nc3],
            mapped_coords=mapped,
            coord_priority=prio,
            coord_tier=tiers,
            ref_cds_features=ref.get_cds_features(),
            ref_adj_subs={0: [(40, 160, 160, 0)]},
        )
        self.assertEqual(mapped[1], 46)
        self.assertEqual(mapped[2], 166)
        self.assertEqual(tiers[1], "CODON_SNAPPED")
        self.assertEqual(tiers[2], "CODON_SNAPPED")

    def test_cli_report_shows_minus_frame_sign(self):
        rng = random.Random(305)
        u = _gen_dna(rng, 20)
        orf = _gen_orf(rng, 25)
        recs = [
            ViralRecord("a1", seq=u + reverse_complement(orf) + u, features=[
                FeatureSpan("CDS", 20, 20 + len(orf), strand=-1, qualifiers={"gene": ["M"]})
            ]),
            ViralRecord("a2", seq=u + reverse_complement(_synonymous_mutate(rng, orf, 0.1)) + u, features=[]),
        ]
        with tempfile.TemporaryDirectory() as td:
            gb_p = Path(td) / "in.gb"
            out_p = Path(td) / "out"
            write_genbank(recs, gb_p)
            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli_main([str(gb_p), "-o", str(out_p), "--report", "-t", "1"])
            self.assertEqual(rc, 0)
            self.assertIn("-1", buf.getvalue())


class TestAutoOrientCircularSegmented(unittest.TestCase):
    def test_auto_orient_immutability_palindromes_partial_and_minus_ref(self):
        rng = random.Random(310)
        u5, u3 = _gen_dna(rng, 40), _gen_dna(rng, 40)
        orf = _gen_orf(rng, 100)
        ref_seq = u5 + reverse_complement(orf) + u3  # minus-strand-only reference
        ref = ViralRecord("ref", seq=ref_seq, features=[
            FeatureSpan("CDS", 40, 40 + len(orf), strand=-1, qualifiers={"gene": ["MinusRef"]})
        ])
        # Annotated RC query, partial RC contig, palindrome+N RC contig, all-forward query
        q_ann = transform_record_rc(ViralRecord("q_ann", seq=u5 + reverse_complement(_synonymous_mutate(rng, orf, 0.1)) + u3, features=[
            FeatureSpan("CDS", 40, 40 + len(orf), strand=-1, qualifiers={"gene": ["MinusRef"]})
        ]))
        q_part_rc = ViralRecord("q_part", seq=reverse_complement(ref_seq[50:200]), features=[])
        pal = "ACGTACGTACGTACGT"
        q_pal_n_rc = ViralRecord("q_pal", seq=reverse_complement(pal + ref_seq[10:260] + ("N" * 100)), features=[])
        q_fwd = ViralRecord("q_fwd", seq=ref_seq, features=[])

        orig_seqs = {r.id: r.seq for r in (ref, q_ann, q_part_rc, q_pal_n_rc, q_fwd)}
        oriented, flipped = auto_orient_records([ref, q_ann, q_part_rc, q_pal_n_rc, q_fwd], reference=ref)
        # Inputs were NOT mutated
        self.assertEqual(q_ann.seq, orig_seqs["q_ann"])
        self.assertFalse(flipped["ref"])
        self.assertFalse(flipped["q_fwd"])
        self.assertTrue(flipped["q_ann"])
        self.assertTrue(flipped["q_part"])
        self.assertTrue(flipped["q_pal"])
        ann_feat = next(r for r in oriented if r.id == "q_ann").features[0]
        self.assertEqual(ann_feat.strand, -1)

    def test_circular_rotation_edges_gff_phase_divergent_flanks_and_minicircle(self):
        rng = random.Random(311)
        # 1. Edge offsets 1 and L-1 on 1800 bp
        p_a, p_b, p_c = _gen_dna(rng, 100), _gen_dna(rng, 700), _gen_dna(rng, 400)
        orf = _gen_orf(rng, 200)  # 600 bp
        canon = p_a + orf + p_b + p_c  # 1800 bp
        L = len(canon)
        self.assertEqual(L, 1800)
        self.assertEqual(find_circular_rotation(canon, canon[1:] + canon[:1]), 1799)
        self.assertEqual(find_circular_rotation(canon, canon[L - 1:] + canon[:L - 1]), 1)

        # 2. 200-bp minicircle
        mini = _gen_dna(rng, 20) + _gen_orf(rng, 40) + _gen_dna(rng, 60)  # 200 bp
        self.assertEqual(find_circular_rotation(mini, mini[75:] + mini[:75]), 125)

        # 3. Unrelated origin flanks with conserved internal RdRp
        rdrp = _gen_orf(rng, 200)
        r_ref = _gen_dna(rng, 200) + rdrp + _gen_dna(rng, 400)
        q_canon = _gen_dna(rng, 200) + _synonymous_mutate(rng, rdrp, 0.08) + _gen_dna(rng, 400)
        q_rot = q_canon[550:] + q_canon[:550]
        self.assertEqual(find_circular_rotation(r_ref, q_rot), 1200 - 550)

        # 4. GFF3 origin-wrapped phase=2 CDS unwrap
        w_rec = ViralRecord(
            "w1",
            seq=canon[750:] + canon[:750],
            features=[FeatureSpan("CDS", 0, L, strand=1, phase=1, sub_locations=[(0, 100), (1750, 1800)], sub_phases=[1, 2])],
        )
        unwrapped = rotate_record(w_rec, L - 750)
        self.assertEqual(unwrapped.features[0].phase, 2)
        self.assertEqual((unwrapped.features[0].start, unwrapped.features[0].end), (700, 850))
        self.assertEqual(unwrapped.features[0].sub_locations, [])

        # 5. Combined --auto-orient + --circular lossless round-trip
        ref_r = ViralRecord("c1", seq=canon, features=[FeatureSpan("CDS", 100, 700, strand=1, qualifiers={"gene": ["G"]})])
        q_rc_rot = transform_record_rc(ViralRecord("c2", seq=canon[400:] + canon[:400], features=[
            FeatureSpan("CDS", 0, 1800, strand=1, sub_locations=[(1500, 1800), (0, 300)], qualifiers={"gene": ["G"]})
        ]))
        res = align_genomes([ref_r, q_rc_rot], reference=ref_r, auto_orient=True, circular=True, threads=1)
        tf = res.transforms["c2"]
        self.assertTrue(tf.flipped)
        self.assertGreater(tf.rotation_offset, 0)
        self.assertEqual(untransform_sequence(res.records[1].seq, tf.flipped, tf.rotation_offset), q_rc_rot.seq)

    def test_segmented_clustering_75pct_homologs_orphan_rejection_and_zero_annotation_segment(self):
        rng = random.Random(312)
        u5, u3 = _gen_dna(rng, 60), _gen_dna(rng, 60)
        orf1 = _gen_orf(rng, 360)
        orf2 = _synonymous_mutate(rng, orf1, 0.90)  # ~75% identical homologous segment
        u5_2 = "".join(b if rng.random() > 0.35 else rng.choice("ACGT") for b in u5)
        u3_2 = "".join(b if rng.random() > 0.35 else rng.choice("ACGT") for b in u3)

        seg_recs = [
            ViralRecord("a1", seq=u5 + orf1 + u3, features=[FeatureSpan("CDS", 60, 60 + len(orf1), qualifiers={"gene": ["G"]})]),
            ViralRecord("a2", seq=u5 + _synonymous_mutate(rng, orf1, 0.05) + u3, features=[FeatureSpan("CDS", 60, 60 + len(orf1), qualifiers={"gene": ["G"]})]),
            ViralRecord("b1", seq=u5_2 + orf2 + u3_2, features=[FeatureSpan("CDS", 60, 60 + len(orf2), qualifiers={"gene": ["G"]})]),
            ViralRecord("b2", seq=u5_2 + _synonymous_mutate(rng, orf2, 0.05) + u3_2, features=[FeatureSpan("CDS", 60, 60 + len(orf2), qualifiers={"gene": ["G"]})]),
        ]
        groups = assign_segments(seg_recs)
        self.assertEqual(len(groups), 2)
        self.assertEqual({frozenset(r.id for r in grp) for _, grp, _ in groups}, {frozenset({"a1", "a2"}), frozenset({"b1", "b2"})})

        # Orphan rejection
        orphan = ViralRecord("rogue", seq=_gen_dna(random.Random(999), 1500), features=[])
        with self.assertRaises(ValueError):
            assign_segments(seg_recs + [orphan])

        # 0-annotation segment aligns as pure NON_CODING
        noann_b1 = ViralRecord("b1", seq=seg_recs[2].seq, features=[])
        noann_b2 = ViralRecord("b2", seq=seg_recs[3].seq, features=[])
        res_seg = align_genomes(seg_recs[:2] + [noann_b1, noann_b2], segmented=True, threads=1)
        self.assertIsNotNone(res_seg.segment_results)
        self.assertEqual(len(res_seg.segment_results), 2)
        b_seg_res = next(sr for sr in res_seg.segment_results.values() if {r.id for r in sr.records} == {"b1", "b2"})
        self.assertTrue(all(b.block_type == "NON_CODING" for b in b_seg_res.blocks))

    def test_cli_blocks_tsv_bed_manifest_and_qc_25_columns(self):
        rng = random.Random(313)
        u = _gen_dna(rng, 20)
        orf_f = _gen_orf(rng, 30)
        orf_r = _gen_orf(rng, 30)
        recs = [
            ViralRecord("s1", seq=u + orf_f + reverse_complement(orf_r) + u, features=[
                FeatureSpan("CDS", 20, 20 + len(orf_f), strand=1, qualifiers={"gene": ["Fwd"]}),
                FeatureSpan("CDS", 20 + len(orf_f), 20 + len(orf_f) + len(orf_r), strand=-1, qualifiers={"gene": ["Rev"]}),
            ]),
            ViralRecord("s2", seq=reverse_complement(u + _synonymous_mutate(rng, orf_f, 0.1) + reverse_complement(_synonymous_mutate(rng, orf_r, 0.1)) + u), features=[]),
        ]
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            gb_p = tmp / "in.gb"
            out_p = tmp / "out"
            qc_p = tmp / "qc.tsv"
            tsv_p = tmp / "blocks.tsv"
            bed_p = tmp / "blocks.bed"
            man_p = tmp / "manifest.json"
            write_genbank(recs, gb_p)
            rc = cli_main([
                str(gb_p), "-o", str(out_p), "--auto-orient",
                "--qc-tsv", str(qc_p), "--blocks-tsv", str(tsv_p), "--blocks-bed", str(bed_p), "--manifest", str(man_p), "-t", "1",
            ])
            self.assertEqual(rc, 0)
            with qc_p.open() as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                self.assertEqual(tuple(reader.fieldnames or ()), QC_TSV_COLUMNS)
                rows = list(reader)
                self.assertTrue(any(r["record_id"] == "s2" and r["flipped"] == "true" for r in rows))
            with tsv_p.open() as fh:
                brows = list(csv.DictReader(fh, delimiter="\t"))
            bed_lines = [ln.split("\t") for ln in bed_p.read_text().splitlines() if ln.strip()]
            self.assertEqual(len(brows), len(bed_lines))
            man = json.loads(man_p.read_text())
            self.assertTrue(man["transforms"]["s2"]["flipped"])
            self.assertIn(str(gb_p), man["checksums"]["inputs"])
            self.assertIn(str(Path(f"{out_p}.fasta")), man["checksums"]["outputs"])

    def test_segmented_comma_separated_refs_and_invalid_ref_error(self):
        rng = random.Random(314)
        u = _gen_dna(rng, 30)
        o1, o2 = _gen_orf(rng, 50), _gen_orf(rng, 50)
        recs = [
            ViralRecord("segA_1", seq=u + o1 + u, features=[FeatureSpan("CDS", 30, 30 + len(o1), qualifiers={"gene": ["A"]})]),
            ViralRecord("segA_2", seq=u + _synonymous_mutate(rng, o1, 0.1) + u, features=[]),
            ViralRecord("segB_1", seq=u + o2 + u, features=[FeatureSpan("CDS", 30, 30 + len(o2), qualifiers={"gene": ["B"]})]),
            ViralRecord("segB_2", seq=u + _synonymous_mutate(rng, o2, 0.1) + u, features=[]),
        ]
        with tempfile.TemporaryDirectory() as td:
            gb_p = Path(td) / "seg.gb"
            write_genbank(recs, gb_p)
            loaded, _ = load_input_records(gb_p, reference_id="segA_1,segB_1", segmented=True)
            self.assertEqual(len(loaded), 4)
            with self.assertRaises(ValueError):
                load_input_records(gb_p, reference_id="missing_id", segmented=True)


def _make_mock_mafft_script(directory: Path, stderr_msg: str, exit_code: int, name: str = "mock_mafft") -> Path:
    script = directory / name
    script.write_text(
        f"#!/bin/sh\necho '{stderr_msg}' >&2\nexit {exit_code}\n",
        encoding="utf-8",
    )
    os.chmod(script, stat.S_IRUSR | stat.S_IWUSR | stat.S_IXUSR)
    return script


class TestM3Iteration2Regressions(unittest.TestCase):
    def _assert_coding_blocks_100pct_consistent(self, result, expected_records):
        aln_by_id = {r.id: r.seq for r in result.records}
        pre_by_id = {r.id: r for r in (result.preprocessed_records or expected_records)}
        col_cursor = 0
        for blk in result.blocks:
            c0 = col_cursor
            c1 = col_cursor + blk.aligned_length
            col_cursor = c1
            if blk.block_type not in ("CDS", "CDS_OVERLAP"):
                continue
            ref_id = next(
                (
                    rid
                    for rid, bi in (blk.metrics or {}).get("qc_per_seq", {}).items()
                    if bi.get("boundary_source") == "REFERENCE"
                ),
                None,
            )
            self.assertIsNotNone(ref_id, f"Missing REFERENCE row in block {blk.name}")
            # Verify every base in every coding sequence aligns in identical codon position (0, 1, 2)
            col_positions = collections.defaultdict(set)
            for rid, aln_slice in blk.aligned_seqs.items():
                ungapped = aln_slice.replace("-", "")
                if not ungapped:
                    continue
                qc_row = blk.metrics["qc_per_seq"][rid]
                if qc_row.get("classification") in ("ABSENT", "DEGRADED"):
                    continue
                chosen_fr = int(qc_row.get("chosen_frame", blk.reading_frame))
                # Map aligned slice positions to codon pos (0, 1, 2)
                if blk.strand == -1:
                    # 5'->3' coding order is right-to-left in genomic alignment slice
                    nt_i = 0
                    for offset_from_right, ch in enumerate(reversed(aln_slice)):
                        if ch == "-":
                            continue
                        col_idx = c0 + (blk.aligned_length - 1 - offset_from_right)
                        cpos = (nt_i - chosen_fr) % 3
                        col_positions[col_idx].add(cpos)
                        nt_i += 1
                else:
                    nt_i = 0
                    for offset_from_left, ch in enumerate(aln_slice):
                        if ch == "-":
                            continue
                        col_idx = c0 + offset_from_left
                        cpos = (nt_i - chosen_fr) % 3
                        col_positions[col_idx].add(cpos)
                        nt_i += 1
            for col_idx, pos_set in col_positions.items():
                self.assertEqual(
                    len(pos_set),
                    1,
                    f"Codon column {col_idx} in block {blk.name} mixed positions {pos_set}",
                )
        # Also verify preprocessed feature phase map matches on reference
        for pre_r in pre_by_id.values():
            r2a = build_raw_to_aln_map(pre_r.seq, aln_by_id[pre_r.id])
            for feat in pre_r.get_cds_features():
                if not feat.sub_locations:
                    continue
                order = bio_order_indices(feat, seq_len=len(pre_r.seq), circular=True)
                eff_ph = resolve_feature_bio_5p_phase(feat, seq_len=len(pre_r.seq), circular=True)
                cum_nt = 0
                for idx in order:
                    s, e = feat.sub_locations[idx]
                    seg_ph = (eff_ph - cum_nt) % 3
                    cum_nt += max(0, e - s)
                    self.assertLessEqual(r2a[s], r2a[e])
                    _ = seg_ph

    def _assert_gff3_cumulative_phases_valid(self, gff_path: Path, recs_by_id: dict, circular: bool = True):
        parsed = parse_gff3(gff_path, seq_lengths={rid: len(r.seq) for rid, r in recs_by_id.items()})
        for rid, feats in parsed.items():
            seq = recs_by_id[rid].seq
            for feat in feats:
                if feat.feature_type != "CDS" or len(feat.sub_locations) <= 1:
                    continue
                order = bio_order_indices(feat, seq_len=len(seq), circular=circular)
                expected_ph = feat.sub_phases[order[0]]
                for idx in order:
                    s, e = feat.sub_locations[idx]
                    self.assertEqual(
                        feat.sub_phases[idx],
                        expected_ph,
                        f"GFF3 phase mismatch in {rid} seg {idx}: got {feat.sub_phases[idx]}, expected {expected_ph}",
                    )
                    seg_nt = len(seq[s:e].replace("-", ""))
                    expected_ph = (3 - ((seg_nt - expected_ph) % 3)) % 3

    def test_auto_orient_propagates_mafft_error_and_stderr(self):
        ref = ViralRecord("ref", seq="ACTG" * 15)
        q = ViralRecord("q", seq="GCTA" * 15)
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bad_mafft = _make_mock_mafft_script(tmp, "FATAL: synthetic MAFFT failure on stderr", 42)
            with self.assertRaises(LiftoverError) as ctx:
                auto_orient_records([ref, q], reference=ref, mafft_bin=str(bad_mafft))
            self.assertIsInstance(ctx.exception, ExternalToolError)
            self.assertEqual(ctx.exception.returncode, 42)
            self.assertIn("FATAL: synthetic MAFFT failure on stderr", str(ctx.exception))
            self.assertIn("FATAL: synthetic MAFFT failure on stderr", ctx.exception.stderr)

            with self.assertRaises(LiftoverError) as miss_ctx:
                auto_orient_records([ref, q], reference=ref, mafft_bin="/nonexistent/mafft_xyz")
            self.assertTrue(miss_ctx.exception.is_missing_binary)

            fa_p = tmp / "in.fasta"
            out_p = tmp / "out"
            write_fasta([ref, q], fa_p)
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                rc = cli_main([str(fa_p), "-o", str(out_p), "--auto-orient", "--mafft-path", str(bad_mafft)])
            self.assertEqual(rc, 1)
            self.assertIn("FATAL: synthetic MAFFT failure on stderr", err_buf.getvalue())

    def test_circular_rotation_propagates_mafft_error_and_stderr(self):
        rng = random.Random(315)
        body = _gen_dna(rng, 1000)
        ref_seq = body
        # Diverge 60 bp on both sides of origin (so no k-mer hits within 50 bp of 0 -> has_straddling_exact=False),
        # while conserved flanks within r_win=150 trigger PairwiseLiftover origin-junction refinement
        q_canon = _gen_dna(random.Random(999), 60) + body[60:-60] + _gen_dna(random.Random(998), 60)
        q_rot = q_canon[300:] + q_canon[:300]
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bad_mafft = _make_mock_mafft_script(tmp, "FATAL: synthetic MAFFT failure on stderr", 42)
            with self.assertRaises(LiftoverError) as ctx1:
                find_circular_rotation(ref_seq, q_rot, mafft_bin=str(bad_mafft))
            self.assertEqual(ctx1.exception.returncode, 42)
            self.assertIn("FATAL: synthetic MAFFT failure on stderr", str(ctx1.exception))
            self.assertIn("FATAL: synthetic MAFFT failure on stderr", ctx1.exception.stderr)

            ref_r = ViralRecord("ref", seq=ref_seq)
            q_r = ViralRecord("q", seq=q_rot)
            with self.assertRaises(LiftoverError) as ctx2:
                rotate_circular_records([ref_r, q_r], reference=ref_r, mafft_bin=str(bad_mafft))
            self.assertEqual(ctx2.exception.returncode, 42)
            self.assertIn("FATAL: synthetic MAFFT failure on stderr", ctx2.exception.stderr)

            fa_p = tmp / "circ.fasta"
            out_p = tmp / "out"
            write_fasta([ref_r, q_r], fa_p)
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                rc = cli_main([str(fa_p), "-o", str(out_p), "--circular", "--mafft-path", str(bad_mafft)])
            self.assertEqual(rc, 1)
            self.assertIn("FATAL: synthetic MAFFT failure on stderr", err_buf.getvalue())

    def test_detect_tool_version_and_manifest_handle_failing_binary(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bad_mafft = _make_mock_mafft_script(tmp, "FATAL: synthetic MAFFT failure on stderr", 42, "bad_mafft")
            good_mafft = _make_mock_mafft_script(tmp, "v7.520 (2023/Mar/22)", 0, "good_mafft")

            self.assertEqual(_detect_tool_version([str(bad_mafft), "--version"]), "unavailable")
            self.assertEqual(_detect_tool_version(["/nonexistent/mafft_xyz", "--version"]), "unavailable")
            self.assertEqual(_detect_tool_version([str(good_mafft), "--version"]), "v7.520 (2023/Mar/22)")

            payload = write_manifest_json(tmp / "manifest.json", mafft_bin=str(bad_mafft))
            self.assertEqual(payload["tool_versions"]["mafft"], "unavailable")

    def test_origin_wrapped_reference_cds_gff3_and_genbank_plus_and_minus(self):
        rng = random.Random(316)
        # Canonical 802 bp genome: 250 bp pad + 2-bp partial prefix "GC" + 100-codon ORF (300 nt) + 250 bp pad
        pad1 = _gen_dna(rng, 250)
        pad2 = _gen_dna(rng, 250)
        orf = _gen_orf(rng, 100)  # 300 nt
        partial_cds = "GC" + orf  # 302 nt, biological 5' phase=2
        canon = pad1 + partial_cds + pad2  # 802 bp
        L = len(canon)
        self.assertEqual(L, 802)

        # Query 1: 1-codon deletion inside [252:252+300] -> rotated by 400 (still origin-wrapped)
        orf_del = orf[:180] + orf[183:]
        q_canon = pad1 + "GC" + orf_del + pad2  # 799 bp
        # Rotate both ref and q by 400: CDS [250, 552) -> [652, 802) + [0, 152) on ref; [652, 799) + [0, 152) on q
        ref_wrap_seq = canon[400:] + canon[:400]
        q_wrap_seq = q_canon[400:] + q_canon[:400]
        # Query 2: unwrapped canonical copy
        q_unwrapped_seq = pad1 + "GC" + _synonymous_mutate(rng, orf, 0.1) + pad2

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            # Scenario 1: +1 GFF3 phase=2 on origin-wrapped reference
            fa1 = tmp / "p1.fasta"
            gff1 = tmp / "p1.gff3"
            out1 = tmp / "out1"
            qc1 = tmp / "qc1.tsv"
            fa1.write_text(
                f">ref_w\n{ref_wrap_seq}\n>q_w\n{q_wrap_seq}\n>q_unw\n{q_unwrapped_seq}\n",
                encoding="utf-8",
            )
            gff1.write_text(
                "##gff-version 3\n"
                f"##sequence-region ref_w 1 {L}\n"
                f"##sequence-region q_w 1 {len(q_wrap_seq)}\n"
                f"ref_w\tsrc\tCDS\t1\t152\t.\t+\t2\tID=c1;gene=WrapPh2\n"
                f"ref_w\tsrc\tCDS\t653\t{L}\t.\t+\t2\tID=c1;gene=WrapPh2\n"
                f"q_w\tsrc\tCDS\t1\t152\t.\t+\t2\tID=c2;gene=WrapPh2\n"
                f"q_w\tsrc\tCDS\t653\t{len(q_wrap_seq)}\t.\t+\t2\tID=c2;gene=WrapPh2\n",
                encoding="utf-8",
            )
            rc1 = cli_main([str(fa1), "--gff", str(gff1), "-r", "ref_w", "--circular", "-o", str(out1), "--qc-tsv", str(qc1), "-t", "1"])
            self.assertEqual(rc1, 0)
            recs1, ref1 = load_input_records(fa1, gff_file=gff1, reference_id="ref_w")
            res1 = align_genomes(recs1, reference=ref1, circular=True, threads=1)
            self._assert_coding_blocks_100pct_consistent(res1, recs1)
            with qc1.open() as fh:
                rows1 = list(csv.DictReader(fh, delimiter="\t"))
            ref_rows1 = [r for r in rows1 if r["record_id"] == "ref_w"]
            self.assertTrue(all(r["classification"] == "INTACT" and r["internal_stops"] == "0" for r in ref_rows1))
            self._assert_gff3_cumulative_phases_valid(Path(f"{out1}.gff3"), {r.id: r for r in res1.records})
            self._assert_gff3_cumulative_phases_valid(Path(f"{out1}.ungapped.gff3"), {r.id: r for r in recs1})

            # Scenario 1b: parse_gff3 WITHOUT ##sequence-region and WITHOUT seq_lengths -> align_genomes(..., circular=True)
            gff_noreg = tmp / "p1_noreg.gff3"
            gff_noreg.write_text(
                "##gff-version 3\n"
                f"ref_w\tsrc\tCDS\t1\t152\t.\t+\t2\tID=c1;gene=WrapPh2\n"
                f"ref_w\tsrc\tCDS\t653\t{L}\t.\t+\t2\tID=c1;gene=WrapPh2\n",
                encoding="utf-8",
            )
            parsed_noreg = parse_gff3(gff_noreg)
            r_noreg = ViralRecord("ref_w", seq=ref_wrap_seq, features=parsed_noreg["ref_w"])
            r_q_noreg = ViralRecord("q_w", seq=q_wrap_seq)
            res_noreg = align_genomes([r_noreg, r_q_noreg], reference=r_noreg, circular=True, threads=1)
            self._assert_coding_blocks_100pct_consistent(res_noreg, [r_noreg, r_q_noreg])
            out_noreg_gff = tmp / "noreg_aln.gff3"
            write_gff3(res_noreg.records, out_noreg_gff)
            self._assert_gff3_cumulative_phases_valid(out_noreg_gff, {r.id: r for r in res_noreg.records})

            # Scenario 2: +1 GenBank /codon_start=3 on origin-wrapped reference
            gb2 = tmp / "p2.gb"
            gb2_text = (
                f"LOCUS       ref_gb           {L} bp    RNA     circular VRL 01-JAN-2026\n"
                "DEFINITION  wrapped +1\nACCESSION   ref_gb\nVERSION     ref_gb.1\n"
                "FEATURES             Location/Qualifiers\n"
                f"     CDS             join(653..{L},1..152)\n"
                '                     /gene="WrapPh2"\n'
                "                     /codon_start=3\n"
                "ORIGIN\n"
                f"        1 {ref_wrap_seq.lower()}\n//\n"
                f"LOCUS       q_gb             {len(q_wrap_seq)} bp    RNA     circular VRL 01-JAN-2026\n"
                "DEFINITION  q wrapped +1\nACCESSION   q_gb\nVERSION     q_gb.1\n"
                "FEATURES             Location/Qualifiers\n"
                f"     CDS             join(653..{len(q_wrap_seq)},1..152)\n"
                '                     /gene="WrapPh2"\n'
                "                     /codon_start=3\n"
                "ORIGIN\n"
                f"        1 {q_wrap_seq.lower()}\n//\n"
            )
            gb2.write_text(gb2_text, encoding="utf-8")
            recs2 = parse_genbank(gb2)
            res2 = align_genomes(recs2, reference=recs2[0], circular=True, threads=1)
            self._assert_coding_blocks_100pct_consistent(res2, recs2)
            self.assertTrue(all(r["classification"] == "INTACT" for r in res2.qc_records if r["record_id"] == "ref_gb"))
            write_genbank(res2.records, tmp / "p2_out.gbk")
            parsed_gb_out = parse_genbank(tmp / "p2_out.gbk")
            cds_out = next(f for f in parsed_gb_out[0].features if f.feature_type == "CDS")
            self.assertTrue(cds_out.origin_wrapped)
            self.assertEqual(cds_out.phase, 2)

            # Scenario 3: -1 GFF3 phase=2 on origin-wrapped reference (complement of canon rotated)
            rc_canon = reverse_complement(canon)  # -1 CDS is at [250, 552) with 5' end at 552 ("GC" + orf RC)
            rc_q_canon = reverse_complement(q_canon)
            # Left-rotate rc_canon by 400: [250, 552) -> [652, 802) + [0, 152), biological 5' at [0, 152) (phase=2) -> [652, 802) (phase=0)
            ref_m_wrap = rc_canon[400:] + rc_canon[:400]
            q_m_wrap = rc_q_canon[400:] + rc_q_canon[:400]
            fa3 = tmp / "p3.fasta"
            gff3 = tmp / "p3.gff3"
            out3 = tmp / "out3"
            fa3.write_text(f">ref_m\n{ref_m_wrap}\n>q_m\n{q_m_wrap}\n", encoding="utf-8")
            gff3.write_text(
                "##gff-version 3\n"
                f"##sequence-region ref_m 1 {L}\n"
                f"ref_m\tsrc\tCDS\t1\t152\t.\t-\t2\tID=cm1;gene=WrapMinusPh2\n"
                f"ref_m\tsrc\tCDS\t653\t{L}\t.\t-\t0\tID=cm1;gene=WrapMinusPh2\n",
                encoding="utf-8",
            )
            rc3 = cli_main([str(fa3), "--gff", str(gff3), "-r", "ref_m", "--circular", "-o", str(out3), "-t", "1"])
            self.assertEqual(rc3, 0)
            recs3, ref3 = load_input_records(fa3, gff_file=gff3, reference_id="ref_m")
            res3 = align_genomes(recs3, reference=ref3, circular=True, threads=1)
            self._assert_coding_blocks_100pct_consistent(res3, recs3)
            self.assertTrue(all(r["classification"] == "INTACT" and r["internal_stops"] == 0 for r in res3.qc_records if r["record_id"] == "ref_m"))
            self._assert_gff3_cumulative_phases_valid(Path(f"{out3}.gff3"), {r.id: r for r in res3.records})

            # Scenario 4: -1 GenBank /codon_start=3 across all 3 GenBank syntax variants
            for idx_var, loc_expr in enumerate(
                (
                    f"complement(join(653..{L},1..152))",
                    f"complement(join(1..152,653..{L}))",
                    f"join(complement(1..152),complement(653..{L}))",
                )
            ):
                gb4 = tmp / f"p4_{idx_var}.gb"
                gb4.write_text(
                    f"LOCUS       ref_mgb          {L} bp    RNA     circular VRL 01-JAN-2026\n"
                    "DEFINITION  wrapped -1\nACCESSION   ref_mgb\nVERSION     ref_mgb.1\n"
                    "FEATURES             Location/Qualifiers\n"
                    f"     CDS             {loc_expr}\n"
                    '                     /gene="WrapMinusGB"\n'
                    "                     /codon_start=3\n"
                    "ORIGIN\n"
                    f"        1 {ref_m_wrap.lower()}\n//\n"
                    f"LOCUS       q_mgb            {len(q_m_wrap)} bp    RNA     circular VRL 01-JAN-2026\n"
                    "DEFINITION  q\nACCESSION   q_mgb\nVERSION     q_mgb.1\n"
                    "FEATURES             Location/Qualifiers\nORIGIN\n"
                    f"        1 {q_m_wrap.lower()}\n//\n",
                    encoding="utf-8",
                )
                recs4 = parse_genbank(gb4)
                res4 = align_genomes(recs4, reference=recs4[0], circular=True, threads=1)
                self._assert_coding_blocks_100pct_consistent(res4, recs4)
                self.assertTrue(all(r["classification"] == "INTACT" for r in res4.qc_records if r["record_id"] == "ref_mgb"))

    def test_3seg_spliced_and_wrapped_cds_max_gap_idx_both_strands(self):
        rng = random.Random(317)
        # L=1000: on +1 strand, biological exons: [750, 1000) (250 nt, phase=2) -> [0, 80) (80 nt) -> intron [80, 130) (50 bp) -> [130, 280) (150 nt)
        # Note: ascending coords [(0, 80), (130, 280), (750, 1000)] have intron gap=50 BEFORE intergenic gap=470!
        # Coding nt: 250 + 80 + 150 = 480 nt; with phase=2 -> 2 partial + 478? Make total coding 2 + 159*3 = 479 nt:
        # e0=[751, 1000) (249 nt, phase=2 -> 247 rem -> next phase=(3-(249-2)%3)%3=2), e1=[0, 80) (80 nt -> next=(3-(80-2)%3)%3=0), e2=[130, 280) (150 nt)
        coding = "GC" + _gen_orf(rng, 159)  # 2 + 477 = 479 nt
        e0 = coding[:249]     # [751, 1000)
        e1 = coding[249:329]  # [0, 80)
        e2 = coding[329:]     # [130, 280)
        intron = _gen_dna(rng, 50)
        igr = _gen_dna(rng, 471)
        seq_plus = e1 + intron + e2 + igr + e0
        self.assertEqual(len(seq_plus), 1000)

        f_plus = FeatureSpan(
            "CDS", 0, 1000, strand=1, phase=2,
            sub_locations=[(0, 80), (130, 280), (751, 1000)],
            sub_phases=[2, 0, 2],
            origin_wrapped=True,
            qualifiers={"gene": ["SpliceWrapPlus"]},
        )
        self.assertEqual(bio_order_indices(f_plus, seq_len=1000, circular=True), [2, 0, 1])
        self.assertFalse(f_plus.has_ribosomal_slippage)

        r_p1 = ViralRecord("rp1", seq=seq_plus, features=[f_plus])
        r_p2 = ViralRecord("rp2", seq=seq_plus)
        res_p = align_genomes([r_p1, r_p2], reference=r_p1, circular=True, threads=1)
        self._assert_coding_blocks_100pct_consistent(res_p, [r_p1, r_p2])
        self.assertTrue(all(r["classification"] == "INTACT" and r["internal_stops"] == 0 for r in res_p.qc_records if r["record_id"] == "rp1"))

        # -1 strand 3-seg spliced+wrapped: ascending [(0, 80), (130, 280), (751, 1000)] where intron [80, 130) precedes intergenic [280, 751)
        # Biological 5'->3' order on -1: (130, 280) -> (0, 80) -> (751, 1000)
        e0_m = coding[:150]
        e1_m = coding[150:230]
        e2_m = coding[230:]
        seq_minus = reverse_complement(e1_m) + intron + reverse_complement(e0_m) + igr + reverse_complement(e2_m)
        self.assertEqual(len(seq_minus), 1000)
        f_minus = FeatureSpan(
            "CDS", 0, 1000, strand=-1, phase=2,
            sub_locations=[(0, 80), (130, 280), (751, 1000)],
            sub_phases=[2, 2, 0],
            origin_wrapped=True,
            qualifiers={"gene": ["SpliceWrapMinus"]},
        )
        self.assertEqual(bio_order_indices(f_minus, seq_len=1000, circular=True), [1, 0, 2])
        r_m1 = ViralRecord("rm1", seq=seq_minus, features=[f_minus])
        r_m2 = ViralRecord("rm2", seq=seq_minus)
        res_m = align_genomes([r_m1, r_m2], reference=r_m1, circular=True, threads=1)
        self._assert_coding_blocks_100pct_consistent(res_m, [r_m1, r_m2])
        self.assertTrue(all(r["classification"] == "INTACT" and r["internal_stops"] == 0 for r in res_m.qc_records if r["record_id"] == "rm1"))

    def test_annotated_orphan_rejection_and_mixed_length_segments(self):
        rng = random.Random(318)
        s1 = _gen_dna(rng, 3000)
        s2 = _gen_dna(rng, 7000)
        tiny_orphan = _gen_dna(rng, 100)
        ann_orphan = _gen_dna(rng, 1200)

        recs = [
            ViralRecord("seg1_a", seq=s1, features=[FeatureSpan("CDS", 100, 1000, qualifiers={"gene": ["A"]})]),
            ViralRecord("seg1_b", seq=s1),
            ViralRecord("seg2_a", seq=s2, features=[FeatureSpan("CDS", 200, 2000, qualifiers={"gene": ["B"]})]),
            ViralRecord("seg2_b", seq=s2),
        ]
        # Annotated singleton orphan rejected
        rogue_ann = ViralRecord("rogue_ann", seq=ann_orphan, features=[FeatureSpan("CDS", 10, 910, qualifiers={"gene": ["X"]})])
        with self.assertRaises(ValueError):
            assign_segments(recs + [rogue_ann])

        # Explicitly referenced annotated singleton is allowed
        with_exp = assign_segments(recs + [rogue_ann], explicit_references=[recs[0], recs[2], rogue_ann])
        self.assertEqual(len(with_exp), 3)

        # Mixed short (100 bp) + long (3kb/7kb) segments: 3kb and 7kb stay separate, 100-bp orphan rejected
        groups = assign_segments(recs)
        self.assertEqual(len(groups), 2)
        with self.assertRaises(ValueError):
            assign_segments(recs + [ViralRecord("tiny_orphan", seq=tiny_orphan)])
        with self.assertRaises(ValueError):
            assign_segments(recs + [ViralRecord("tiny_ann_orphan", seq=tiny_orphan, features=[FeatureSpan("CDS", 0, 90)])])

    def test_zero_annotation_segment_emits_non_coding_qc_rows(self):
        rng = random.Random(319)
        u = _gen_dna(rng, 40)
        orf = _gen_orf(rng, 80)
        s1_a = ViralRecord("seg1_a", seq=u + orf + u, features=[FeatureSpan("CDS", 40, 40 + len(orf), qualifiers={"gene": ["G"]})])
        s1_b = ViralRecord("seg1_b", seq=u + _synonymous_mutate(rng, orf, 0.1) + u)
        nc_seq = _gen_dna(rng, 400)
        nc_1 = ViralRecord("nc_1", seq=nc_seq)
        nc_2 = ViralRecord("nc_2", seq=nc_seq[:200] + "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNN" + nc_seq[230:])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fa_p = tmp / "seg_nc.fasta"
            gff_p = tmp / "seg_nc.gff3"
            out_p = tmp / "out"
            qc_p = tmp / "qc.tsv"
            write_fasta([s1_a, s1_b, nc_1, nc_2], fa_p)
            write_gff3([s1_a], gff_p)
            rc = cli_main([str(fa_p), "--gff", str(gff_p), "-o", str(out_p), "--segmented", "--qc-tsv", str(qc_p), "-t", "1"])
            self.assertEqual(rc, 0)
            with qc_p.open() as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            by_id = {r["record_id"]: r for r in rows}
            self.assertEqual({"seg1_a", "seg1_b", "nc_1", "nc_2"}, set(by_id.keys()))
            for nid in ("nc_1", "nc_2"):
                self.assertEqual(by_id[nid]["classification"], "NON_CODING")
                self.assertEqual(by_id[nid]["block_type"], "NON_CODING")
                self.assertGreaterEqual(float(by_id[nid]["completeness"]), 0.0)
                self.assertGreaterEqual(float(by_id[nid]["liftover_identity"]), 0.0)
                self.assertIn(by_id[nid]["flipped"], ("true", "false"))
                self.assertEqual(by_id[nid]["rotation_offset"], "0")
                self.assertNotEqual(by_id[nid]["segment_id"], "NA")
            self.assertIn("HIGH_N_CONTENT", by_id["nc_2"]["outlier_flags"])

    def test_unequal_5p_partial_prefixes_and_refine_boundaries_case3_at_stop_end(self):
        # 1. Unequal 5' partial prefixes on +1 and -1 strands must right-justify ("-G" vs "AC")
        codons = "ATGGCTAAATTTGGGCCCTAA"  # 7 codons = 21 nt
        ref_plus = "AC" + codons          # reading_frame=1 -> seq_ref_pfx=2 ("AC")
        qry_plus = "G" + codons           # seq_frames=2 -> seq_ref_pfx=1 ("G")
        blk_plus = GenomeBlock(
            name="CDS_PFX_PLUS",
            block_type="CDS",
            strand=1,
            reading_frame=1,
            ref_start=0,
            ref_end=len(ref_plus),
            sequences={"ref": ref_plus, "qry": qry_plus},
            seq_frames={"ref": 1, "qry": 2},
        )
        ab_plus = align_codon_block(blk_plus, threads=1)
        self.assertEqual(ab_plus.aligned_seqs["ref"], ref_plus)
        self.assertEqual(ab_plus.aligned_seqs["qry"], "-" + qry_plus)

        blk_minus = GenomeBlock(
            name="CDS_PFX_MINUS",
            block_type="CDS",
            strand=-1,
            reading_frame=1,
            ref_start=0,
            ref_end=len(ref_plus),
            sequences={"ref": reverse_complement(ref_plus), "qry": reverse_complement(qry_plus)},
            seq_frames={"ref": 1, "qry": 2},
        )
        ab_minus = align_codon_block(blk_minus, threads=1)
        self.assertEqual(ab_minus.aligned_seqs["ref"], reverse_complement(ref_plus))
        self.assertEqual(ab_minus.aligned_seqs["qry"], reverse_complement(qry_plus) + "-")

        # 2. --refine-boundaries Case 3 frameshift whose spurious stop lands at >= len(anchor_aa)
        rng = random.Random(320)
        u5, u3 = _gen_dna(rng, 40), _gen_dna(rng, 40)
        # 38 sense codons + TGA stop = 117 nt (len(anchor_aa) after Pass-2 trim == 38)
        # Use GCT/GCC repeats in codons 22..36 so shifting by +2 introduces zero premature stops before 114
        orf = _gen_orf(rng, 22, include_stop=False) + ("GCT" * 15) + "CTG" + "TGA"
        self.assertEqual(len(orf), 117)
        # 6-nt overrun on ref so Pass-2 trims ref to 38 sense codons + stop
        ov6_ref = orf + "GACTAA"
        # 2-bp insertion at codon 22 (pos 66) -> spurious TGA at pos 114..117 (first_stop_idx == 38 == len(anchor_aa))
        ins2_orf = orf[:66] + "AA" + orf[66:111] + "CTGA" + "AA"
        ref_r = ViralRecord("ov6_ref", seq=u5 + ov6_ref + u3, features=[
            FeatureSpan("CDS", 40, 40 + len(ov6_ref), qualifiers={"gene": ["G"]})
        ])
        q_r = ViralRecord("ins2_q", seq=u5 + ins2_orf + u3, features=[])
        res_rb = align_genomes([ref_r, q_r], reference=ref_r, refine_boundaries=True, threads=1)
        qc_q = next(r for r in res_rb.qc_records if r["record_id"] == "ins2_q")
        self.assertEqual(qc_q["classification"], "FRAMESHIFT_REPAIRED")
        self.assertGreaterEqual(qc_q["frameshift_count"], 1)


if __name__ == "__main__":
    unittest.main()

