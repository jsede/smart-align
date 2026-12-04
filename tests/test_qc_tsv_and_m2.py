"""
Unit and regression tests for M2 25-column --qc-tsv, cohort outlier flags,
--report / Geneious compatibility, and real-data WPDV / Nobeco accuracy invariants.
"""
import collections
import csv
import io
import tempfile
import unittest
import xml.etree.ElementTree as ET
import zipfile
from contextlib import redirect_stdout
from pathlib import Path

import pytest

from smart_align import align_genomes, load_input_records
from smart_align.cli import main as cli_main
from smart_align.io import QC_TSV_COLUMNS, write_geneious, write_qc_tsv
from smart_align.models import AlignedBlock, ViralRecord
from smart_align.stitcher import build_raw_to_aln_map, stitch_alignment

PRIVATE_COV_FASTA = Path("examples/private/AUS.CoV.Genomes.20261017.fasta")
PRIVATE_COV_GFF = Path("examples/private/AUS.CoV.Genomes.20261017.gff")


class TestQcTsvAndOutliers(unittest.TestCase):
    def test_qc_tsv_25_columns_rectangular_and_all_classifications(self):
        # Construct 6 records across 2 coding blocks exercising all 6 classifications & NA deltas
        rec_ids = ["r_intact", "r_trim", "r_pstop", "r_fs", "r_absent", "r_degraded"]
        records = [ViralRecord(id=rid, seq="ATGGCTAAATGA") for rid in rec_ids]

        b1 = AlignedBlock(
            name="CDS_G1_0_12",
            block_type="CDS",
            aligned_seqs={rid: ("------------" if rid == "r_absent" else "ATGGCTAAATGA") for rid in rec_ids},
            aligned_length=12,
            ref_start=0,
            ref_end=12,
            metrics={
                "gene_name": "G1",
                "prefix_cols": 0,
                "suffix_cols": 0,
                "stop_cols": [9, 10, 11],
                "has_terminal_stop_col": True,
                "frameshifted_sequences": ["r_fs"],
                "boundary_trimmed_sequences": ["r_trim"],
                "premature_stop_sequences": ["r_pstop"],
                "absent_sequences": ["r_absent"],
                "degraded_sequences": ["r_degraded"],
                "qc_per_seq": {
                    "r_intact": {"classification": "INTACT", "boundary_source": "REFERENCE", "boundary_delta_5p": 0, "boundary_delta_3p": 0, "liftover_identity": 100.0},
                    "r_trim": {"classification": "BOUNDARY_TRIMMED", "overrun_nt": 4, "boundary_source": "LIFTOVER", "boundary_delta_5p": None, "boundary_delta_3p": None, "liftover_delta_3p": 4, "liftover_identity": 98.0},
                    "r_pstop": {"classification": "PREMATURE_STOP", "internal_stops": 1, "boundary_source": "OWN_CDS", "boundary_delta_5p": 0, "boundary_delta_3p": 0, "liftover_identity": 97.5},
                    "r_fs": {"classification": "FRAMESHIFT_REPAIRED", "frameshifts": 1, "boundary_source": "MINIPROT", "boundary_delta_5p": None, "boundary_delta_3p": None, "liftover_identity": 95.0},
                    "r_absent": {"classification": "ABSENT", "boundary_source": "ABSENT_COLLAPSED", "boundary_delta_5p": None, "boundary_delta_3p": None, "liftover_delta_5p": -20, "liftover_identity": 0.0},
                    "r_degraded": {"classification": "DEGRADED", "internal_stops": 2, "boundary_source": "LIFTOVER", "boundary_delta_5p": None, "boundary_delta_3p": None, "liftover_identity": 40.0},
                },
            },
        )
        b_nc = AlignedBlock(
            name="3UTR",
            block_type="NON_CODING",
            aligned_seqs={rid: "" for rid in rec_ids},
            aligned_length=0,
            ref_start=12,
            ref_end=12,
        )
        res = stitch_alignment([b1, b_nc], records, verify_lossless=False, project_annotations=False)
        self.assertEqual(len(res.qc_records), 6)
        self.assertEqual(len(QC_TSV_COLUMNS), 25)
        self.assertEqual(QC_TSV_COLUMNS[-3:], ("flipped", "rotation_offset", "segment_id"))

        with tempfile.TemporaryDirectory() as tmpdir:
            tsv_path = Path(tmpdir) / "qc.tsv"
            write_qc_tsv(res.qc_records, tsv_path)
            with open(tsv_path, "r", encoding="utf-8") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                self.assertEqual(tuple(reader.fieldnames or ()), QC_TSV_COLUMNS)
                rows = list(reader)

            self.assertEqual(len(rows), 6)
            by_id = {r["record_id"]: r for r in rows}
            self.assertEqual(by_id["r_intact"]["classification"], "INTACT")
            self.assertEqual(by_id["r_trim"]["classification"], "BOUNDARY_TRIMMED")
            self.assertEqual(by_id["r_trim"]["overrun_trimmed_nt"], "4")
            self.assertEqual(by_id["r_trim"]["boundary_delta_5p"], "NA")
            self.assertEqual(by_id["r_pstop"]["classification"], "PREMATURE_STOP")
            self.assertEqual(by_id["r_fs"]["classification"], "FRAMESHIFT_REPAIRED")
            self.assertEqual(by_id["r_absent"]["classification"], "ABSENT")
            self.assertEqual(by_id["r_degraded"]["classification"], "DEGRADED")

    def test_cohort_outlier_flags_triggers(self):
        rec_ids = ["r1", "r2", "r3", "r_outlier", "r_highn", "r_lowcomp", "r_delta", "r_fs_dense"]
        records = [ViralRecord(id=rid, seq="ATGGCTAAATGA") for rid in rec_ids]
        b = AlignedBlock(
            name="CDS_OUTLIERS_0_120",
            block_type="CDS",
            aligned_seqs={rid: ("ATGGCT" if rid == "r_lowcomp" else "ATGGCTAAATGA") for rid in rec_ids},
            aligned_length=12,
            ref_start=0,
            ref_end=120,
            metrics={
                "gene_name": "G1",
                "qc_per_seq": {
                    "r1": {"classification": "INTACT", "liftover_identity": 99.0},
                    "r2": {"classification": "INTACT", "liftover_identity": 98.5},
                    "r3": {"classification": "INTACT", "liftover_identity": 99.2},
                    "r_outlier": {"classification": "INTACT", "liftover_identity": 70.0},
                    "r_highn": {"classification": "INTACT", "liftover_identity": 98.0},
                    "r_lowcomp": {"classification": "INTACT", "liftover_identity": 98.0},
                    "r_delta": {"classification": "INTACT", "boundary_delta_5p": 20, "liftover_delta_3p": -18, "liftover_identity": 98.0},
                    "r_fs_dense": {"classification": "FRAMESHIFT_REPAIRED", "frameshifts": 1, "internal_stops": 1, "liftover_identity": 98.0},
                },
            },
        )
        # Inject N content directly into r_highn's aligned sequence
        b.aligned_seqs["r_highn"] = "ATGNNNAAATGA"
        res = stitch_alignment([b], records, verify_lossless=False, project_annotations=False)
        by_id = {r["record_id"]: r for r in res.qc_records}
        self.assertIn("IDENTITY_OUTLIER", by_id["r_outlier"]["outlier_flags"])
        self.assertIn("HIGH_N_CONTENT", by_id["r_highn"]["outlier_flags"])
        self.assertIn("LOW_COMPLETENESS", by_id["r_lowcomp"]["outlier_flags"])
        self.assertIn("HIGH_BOUNDARY_DELTA", by_id["r_delta"]["outlier_flags"])
        self.assertIn("HIGH_LIFTOVER_DRIFT", by_id["r_delta"]["outlier_flags"])
        self.assertIn("HIGH_FRAMESHIFT_DENSITY", by_id["r_fs_dense"]["outlier_flags"])
        self.assertIn("PREMATURE_STOP", by_id["r_fs_dense"]["outlier_flags"])

    def test_cli_report_qc_tsv_and_geneious_m2_metrics_integration(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fa = tmp / "cohort.fasta"
            gff = tmp / "cohort.gff3"
            out_prefix = tmp / "out"
            qc_path = tmp / "cohort.qc.tsv"

            ref_cds = "ATGGCTAAATTTGGGCCCAAATTTGGGAAATGA"
            pstop_cds = "ATGGCTAAATTTTAGCCCAAATTTGGGAAATGA"  # premature TAG at codon 5
            fa.write_text(
                f">ref\nAAA{ref_cds}TTT\n>pstop\nAAA{pstop_cds}TTT\n",
                encoding="utf-8",
            )
            gff.write_text(
                f"##gff-version 3\nref\tsrc\tCDS\t4\t{3 + len(ref_cds)}\t.\t+\t0\tID=c1;gene=G1\n"
                f"pstop\tsrc\tCDS\t4\t{3 + len(pstop_cds)}\t.\t+\t0\tID=c2;gene=G1\n",
                encoding="utf-8",
            )

            stdout_buf = io.StringIO()
            with redirect_stdout(stdout_buf):
                rc = cli_main([
                    str(fa), "--gff", str(gff),
                    "-o", str(out_prefix),
                    "--qc-tsv", str(qc_path),
                    "--report",
                    "-t", "1",
                ])
            self.assertEqual(rc, 0)
            out_txt = stdout_buf.getvalue()
            self.assertIn("Syntenic Block QC Report", out_txt)
            self.assertIn("[StopCol]", out_txt)
            self.assertIn("PrematureStop:pstop", out_txt)
            self.assertTrue(qc_path.exists())

            with open(qc_path, "r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(rows), 2)
            pstop_row = next(r for r in rows if r["record_id"] == "pstop")
            self.assertEqual(pstop_row["classification"], "PREMATURE_STOP")
            self.assertIn("PREMATURE_STOP", pstop_row["outlier_flags"])

            # Geneious export compatibility
            recs, ref = load_input_records(fa, gff_file=gff)
            res = align_genomes(recs, reference=ref, threads=1)
            g_out = tmp / "check.geneious"
            write_geneious(res.records, g_out, aligned_blocks=res.blocks)
            with zipfile.ZipFile(g_out, "r") as zf:
                root = ET.fromstring(zf.read(zf.namelist()[0]))
            self.assertGreater(len(root.findall(".//annotationsOnConsensus/annotation")), 0)

    def test_completeness_clamped_to_100_when_query_longer_than_ref(self):
        records = [
            ViralRecord(id="ref", seq="ATGGCTAAATGA"),
            ViralRecord(id="longer", seq="ATGGCTGCTAAATGA"),
        ]
        b = AlignedBlock(
            name="CDS_LONG_0_12",
            block_type="CDS",
            aligned_seqs={"ref": "ATGGCT---AAATGA", "longer": "ATGGCTGCTAAATGA"},
            aligned_length=15,
            ref_start=0,
            ref_end=12,
            metrics={
                "gene_name": "G1",
                "qc_per_seq": {
                    "ref": {"classification": "INTACT", "boundary_source": "REFERENCE"},
                    "longer": {"classification": "INTACT", "boundary_source": "OWN_CDS"},
                },
            },
        )
        res = stitch_alignment([b], records, verify_lossless=True, project_annotations=False)
        by_id = {r["record_id"]: r for r in res.qc_records}
        self.assertEqual(by_id["ref"]["completeness"], 100.0)
        self.assertEqual(by_id["longer"]["completeness"], 100.0)
        self.assertLessEqual(by_id["longer"]["completeness"], 100.0)

    def test_real_data_wpdv_and_nobeco_m2_invariants(self):
        # 1. WPDV real-data verification: GP4 NC_026811/JN116253 split-gene Case 4 DEGRADED (0 false frameshift rescues),
        #    100% lossless, 100% codon cols
        wpdv_recs, _ = load_input_records("examples/public/WPDV.gb")
        wpdv_res = align_genomes(wpdv_recs, threads=4)
        for orig, aln in zip(wpdv_recs, wpdv_res.records):
            self.assertEqual(aln.seq.replace("-", ""), orig.seq)

        gp4_qc = {
            r["record_id"]: r
            for r in wpdv_res.qc_records
            if "GP4" in r["block_name"]
        }
        self.assertEqual(gp4_qc["NC_026811"]["classification"], "DEGRADED")
        self.assertEqual(gp4_qc["JN116253"]["classification"], "DEGRADED")
        self.assertEqual(gp4_qc["NC_026811"]["frameshift_count"], 0)
        self.assertEqual(gp4_qc["JN116253"]["frameshift_count"], 0)
        self.assertEqual(gp4_qc["NC_026811"]["boundary_source"], "OWN_CDS_SPLIT")
        self.assertEqual(gp4_qc["JN116253"]["boundary_source"], "OWN_CDS_SPLIT")
        for rid, row in gp4_qc.items():
            if rid not in ("NC_026811", "JN116253"):
                self.assertEqual(row["classification"], "INTACT")
                self.assertEqual(row["frameshift_count"], 0)

        # 2. Public Nobeco real-data verification: 0 false rescues on M & ORFx, lacking genomes ABSENT, 100% codon consistency
        nobeco_recs, ref_pv = load_input_records(
            "examples/public/Nobeco.fasta",
            gff_file="examples/public/Nobeco.gff",
            reference_id="PV683359",
        )
        nobeco_res = align_genomes(nobeco_recs, reference=ref_pv, threads=4)
        for orig, aln in zip(nobeco_recs, nobeco_res.records):
            self.assertEqual(aln.seq.replace("-", ""), orig.seq)

        m_rows = {
            r["record_id"]: r
            for r in nobeco_res.qc_records
            if "membrane glycoprotein" in r["block_name"] and "small" not in r["block_name"]
        }
        orfx_rows = {
            r["record_id"]: r
            for r in nobeco_res.qc_records
            if "hypothetical protein" in r["block_name"]
        }

        for rid in ("OK067319", "PV683359", "PV683365", "PV683366"):
            self.assertEqual(m_rows[rid]["frameshift_count"], 0)
            self.assertEqual(m_rows[rid]["classification"], "INTACT")

        for rid in ("PV683359", "PV683360", "PV683363", "PV683365", "PV683366"):
            self.assertEqual(orfx_rows[rid]["frameshift_count"], 0)
            self.assertEqual(orfx_rows[rid]["classification"], "INTACT")

        for rid in ("OK067319", "PV683367", "PV683361", "PV683362"):
            self.assertEqual(orfx_rows[rid]["classification"], "ABSENT")
            self.assertEqual(orfx_rows[rid]["frameshift_count"], 0)

        # Verify 100% codon-column consistency across M and ORFx blocks against own annotations
        raw_by_id = {r.id: r for r in nobeco_recs}
        aln_by_id = {r.id: r.seq for r in nobeco_res.records}
        col_offset = 0
        for blk in nobeco_res.blocks:
            c0, c1 = col_offset, col_offset + blk.aligned_length
            col_offset = c1
            if blk.block_type != "CDS":
                continue
            if "membrane glycoprotein" in blk.name and "small" not in blk.name:
                target_gene = "membrane glycoprotein"
            elif "hypothetical protein" in blk.name:
                target_gene = "hypothetical protein"
            else:
                continue
            col_phases = collections.defaultdict(set)
            for rid, r in raw_by_id.items():
                feats = [f for f in r.get_cds_features() if target_gene in f.gene_name]
                if not feats:
                    continue
                f = feats[0]
                r2a = build_raw_to_aln_map(r.seq, aln_by_id[rid])
                for ri in range(f.start, f.end):
                    ci = r2a[ri]
                    if c0 <= ci < c1:
                        col_phases[ci].add((ri - f.start - f.phase) % 3)
            self.assertGreater(len(col_phases), 0)
            for ci, phases in col_phases.items():
                self.assertEqual(len(phases), 1, f"Inconsistent codon phase at col {ci} of {blk.name}: {phases}")

    @pytest.mark.skipif(
        not PRIVATE_COV_FASTA.exists() or not PRIVATE_COV_GFF.exists(),
        reason="Private AUS.CoV dataset not present in examples/private/",
    )
    def test_private_aus_cov_m2_invariants(self):
        cov_recs, _ = load_input_records(
            str(PRIVATE_COV_FASTA),
            gff_file=str(PRIVATE_COV_GFF),
        )
        cov_res = align_genomes(cov_recs, threads=4)
        for orig, aln in zip(cov_recs, cov_res.records):
            self.assertEqual(aln.seq.replace("-", ""), orig.seq)

        m_rows = {
            r["record_id"]: r
            for r in cov_res.qc_records
            if "membrane glycoprotein" in r["block_name"] and "small" not in r["block_name"]
        }
        orfx_rows = {
            r["record_id"]: r
            for r in cov_res.qc_records
            if "hypothetical protein" in r["block_name"]
        }
        for row in m_rows.values():
            self.assertEqual(row["frameshift_count"], 0)
            self.assertEqual(row["classification"], "INTACT")
        for rid, row in orfx_rows.items():
            self.assertEqual(row["frameshift_count"], 0)
            self.assertIn(row["classification"], ("INTACT", "ABSENT"))
            if "PV683364" in rid or "PV683367" in rid:
                self.assertEqual(row["classification"], "ABSENT")
            elif "PV683365" in rid or "PV683366" in rid:
                self.assertEqual(row["classification"], "INTACT")


if __name__ == "__main__":
    unittest.main()
