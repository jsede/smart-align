"""
Regression tests for CLI unification, strict input validation, stderr surfacing, and H3 identity speed.
"""
import io
import os
import random
import stat
import tempfile
import time
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from typing import Dict

import smart_align
from smart_align import align_genomes, load_input_records
from smart_align.aligner import _parse_fasta_dict, align_codon_block, align_nucleotide_block
from smart_align.cli import _compute_block_identity
from smart_align.cli import main as cli_main
from smart_align.io import parse_fasta, parse_genbank
from smart_align.liftover import LiftoverError, PairwiseLiftover
from smart_align.models import (
    AlignedBlock,
    ExternalToolError,
    GenomeBlock,
    ViralRecord,
    run_external_command,
)
from smart_align.partitioner import GenomePartitioner
from smart_align.stitcher import stitch_alignment


def _naive_pairwise_identity(aligned_seqs: Dict[str, str]) -> float:
    seqs = [s for s in aligned_seqs.values() if s.replace("-", "")]
    if len(seqs) < 2 or not seqs[0]:
        return 100.0
    matches = 0
    comparisons = 0
    n = len(seqs)
    for i in range(n):
        s1 = seqs[i]
        for j in range(i + 1, n):
            s2 = seqs[j]
            for c1, c2 in zip(s1, s2):
                if c1 != "-" and c2 != "-":
                    comparisons += 1
                    if c1 == c2:
                        matches += 1
    return (100.0 * matches / comparisons) if comparisons > 0 else 100.0


def _make_failing_mafft_script(directory: Path, stderr_msg: str, exit_code: int = 2) -> Path:
    script = directory / "fake_mafft.sh"
    script.write_text(
        f"#!/bin/sh\necho '{stderr_msg}' >&2\nexit {exit_code}\n",
        encoding="utf-8",
    )
    os.chmod(script, os.stat(script).st_mode | stat.S_IEXEC)
    return script


class TestInputValidation(unittest.TestCase):
    def test_duplicate_ids_rejected_across_modules(self):
        with self.assertRaises(ValueError):
            parse_fasta(">dup\nATGGCC\n>dup\nATGTTT\n")

        gb_dup = (
            "LOCUS       D1 6 bp RNA linear VRL 01-JAN-2025\n"
            "ACCESSION   D1\n"
            "ORIGIN\n"
            "        1 atggcc\n"
            "//\n"
            "LOCUS       D1 6 bp RNA linear VRL 01-JAN-2025\n"
            "ACCESSION   D1\n"
            "ORIGIN\n"
            "        1 atgttt\n"
            "//\n"
        )
        with self.assertRaises(ValueError):
            parse_genbank(gb_dup)

        with self.assertRaises(ValueError):
            _parse_fasta_dict(">dup\nATG\n>dup\nTTT\n")

        r1 = ViralRecord(id="dup", seq="ATGGCCAAATGA")
        r2 = ViralRecord(id="dup", seq="ATGGCTAAATGA")
        with self.assertRaises(ValueError):
            align_genomes([r1, r2])
        with self.assertRaises(ValueError):
            GenomePartitioner([r1, r2])
        blk = AlignedBlock(name="B", block_type="NON_CODING", aligned_seqs={"dup": "ATGGCCAAATGA"}, aligned_length=12)
        with self.assertRaises(ValueError):
            stitch_alignment([blk], [r1, r2])

    def test_empty_sequences_and_empty_ids_rejected(self):
        with self.assertRaises(ValueError):
            parse_fasta(">r1\n\n>r2\nATG\n")
        with self.assertRaises(ValueError):
            parse_fasta(">r1\n---\n")
        with self.assertRaises(ValueError):
            align_genomes([ViralRecord(id="", seq="ATG")])
        with self.assertRaises(ValueError):
            align_genomes([ViralRecord(id="r1", seq="")])

    def test_gff_validation_rules(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fa = tmp / "seqs.fasta"
            fa.write_text(">seq1\nATGGCCAAATGA\n>seq2\nATGGCTAAATGA\n", encoding="utf-8")

            # Missing GFF raises FileNotFoundError
            with self.assertRaises(FileNotFoundError):
                load_input_records(fa, gff_file=tmp / "missing.gff3")

            # Zero matching GFF seqids raises ValueError
            gff_zero = tmp / "zero.gff3"
            gff_zero.write_text("##gff-version 3\nother\tsrc\tCDS\t1\t12\t.\t+\t0\tID=c1;gene=G\n", encoding="utf-8")
            with self.assertWarns(UserWarning):
                with self.assertRaises(ValueError):
                    load_input_records(fa, gff_file=gff_zero)

            # Unmatched GFF seqid warns and skips when at least one matches
            gff_partial = tmp / "partial.gff3"
            gff_partial.write_text(
                "##gff-version 3\n"
                "seq1\tsrc\tCDS\t1\t12\t.\t+\t0\tID=c1;gene=G\n"
                "ghost_seq\tsrc\tCDS\t1\t12\t.\t+\t0\tID=c2;gene=G\n",
                encoding="utf-8",
            )
            with self.assertWarns(UserWarning) as cm:
                recs, _ = load_input_records(fa, gff_file=gff_partial)
            self.assertIn("ghost_seq", str(cm.warning))
            self.assertEqual(len(recs[0].get_cds_features()), 1)

            # Chosen reference with 0 annotations raises ValueError
            with self.assertRaises(ValueError):
                load_input_records(fa, gff_file=gff_partial, reference_id="seq2")

            # Nonexistent reference raises ValueError
            with self.assertRaises(ValueError):
                load_input_records(fa, gff_file=gff_partial, reference_id="no_such_id")

            # Empty-string reference raises ValueError instead of falling back silently
            with self.assertRaises(ValueError):
                load_input_records(fa, gff_file=gff_partial, reference_id="")

            out_prefix = tmp / "empty_ref_out"
            stderr_buf = io.StringIO()
            with redirect_stderr(stderr_buf):
                rc_empty_ref = cli_main([str(fa), "--gff", str(gff_partial), "-o", str(out_prefix), "-r", ""])
            self.assertEqual(rc_empty_ref, 1)
            self.assertIn("Error:", stderr_buf.getvalue())


class TestStderrSurfacingAndCLI(unittest.TestCase):
    def test_subprocess_stderr_surfaced_across_all_mafft_sites(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            err_msg = "CUSTOM_MAFFT_FATAL_STDERR_XYZ"
            fake_mafft = _make_failing_mafft_script(tmp, err_msg)

            # 1. Liftover
            lo = PairwiseLiftover("ATGGCCAAATGA", "ATGGCTAAATGA", mafft_bin=str(fake_mafft))
            with self.assertRaises(LiftoverError) as ctx1:
                lo._align()
            self.assertIn(err_msg, str(ctx1.exception))
            self.assertIn(err_msg, ctx1.exception.stderr)

            # 2. Nucleotide block
            nuc_blk = GenomeBlock(
                name="UTR",
                block_type="NON_CODING",
                sequences={"a": "ATGGCC", "b": "ATGGCT"},
            )
            with self.assertRaises(ExternalToolError) as ctx2:
                align_nucleotide_block(nuc_blk, mafft_bin=str(fake_mafft))
            self.assertIn(err_msg, str(ctx2.exception))

            # 3. Codon block protein MSA (different AAs so MAFFT is invoked)
            cds_blk = GenomeBlock(
                name="CDS_G",
                block_type="CDS",
                sequences={"a": "ATGGCCAAATGA", "b": "ATGTTTAAATGA"},
            )
            with self.assertRaises(ExternalToolError) as ctx3:
                align_codon_block(cds_blk, mafft_bin=str(fake_mafft))
            self.assertIn(err_msg, str(ctx3.exception))

            # 4. Codon block --add frameshift rescue (clean AAs identical so only --add calls MAFFT)
            fs_blk = GenomeBlock(
                name="CDS_FS",
                block_type="CDS",
                sequences={
                    "a": "ATGGCCAAATTTGGGCCCAAATTTGGGCCCAAATGA",
                    "b": "ATGGCCAAATTTGGGCCCAAATTTGGGCCCAAATGA",
                    "fs": "TAACTAGATTGATAACTAGATTGATAACTAGATTGA",  # Case 4 DEGRADED -> calls mafft --add
                },
            )
            with self.assertRaises(ExternalToolError) as ctx4:
                align_codon_block(fs_blk, mafft_bin=str(fake_mafft))
            self.assertIn(err_msg, str(ctx4.exception))

    def test_cli_main_unification_algorithm_and_error_exit(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fa = tmp / "in.fasta"
            gff = tmp / "in.gff3"
            out_prefix = tmp / "out"
            fa.write_text(">r1\nTTTATGCTTGCTTAAGGG\n>r2\nTTTATGTTAGCCTAAGGG\n", encoding="utf-8")
            gff.write_text("##gff-version 3\nr1\tsrc\tCDS\t4\t15\t.\t+\t0\tID=c1;gene=G1\n", encoding="utf-8")

            stdout_buf = io.StringIO()
            with redirect_stdout(stdout_buf):
                rc = cli_main([
                    str(fa),
                    "--gff", str(gff),
                    "-o", str(out_prefix),
                    "--algorithm", "localpair",
                    "-t", "2",
                    "--report",
                ])
            self.assertEqual(rc, 0)
            out_txt = stdout_buf.getvalue()
            self.assertIn("Algorithm:     localpair", out_txt)
            self.assertIn("Syntenic Block QC Report", out_txt)
            self.assertTrue((tmp / "out.fasta").exists())
            self.assertTrue((tmp / "out.geneious").exists())

            # Error path returns 1 and prints Error: to stderr
            stderr_buf = io.StringIO()
            with redirect_stderr(stderr_buf):
                rc_err = cli_main([str(fa), "--gff", str(gff), "-o", str(out_prefix), "-r", "MISSING_REF"])
            self.assertEqual(rc_err, 1)
            self.assertIn("Error:", stderr_buf.getvalue())

    def test_non_executable_mafft_wrapped_cleanly_even_with_skip_failed_liftover(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            non_exec = tmp / "non_exec_mafft.sh"
            non_exec.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            os.chmod(non_exec, 0o644)

            with self.assertRaises(ExternalToolError) as ctx_cmd:
                run_external_command([str(non_exec)], context="Test")
            self.assertTrue(ctx_cmd.exception.is_missing_binary)

            lo = PairwiseLiftover("ATGGCCAAATGA", "ATGGCTAAATGA", mafft_bin=str(non_exec))
            with self.assertRaises(LiftoverError) as ctx_lo:
                lo._align()
            self.assertTrue(ctx_lo.exception.is_missing_binary)

            fa = tmp / "in.fasta"
            gff = tmp / "in.gff3"
            out_prefix = tmp / "out"
            fa.write_text(">r1\nATGGCCAAATGA\n>r2\nATGGCTAAATGA\n", encoding="utf-8")
            gff.write_text("##gff-version 3\nr1\tsrc\tCDS\t1\t12\t.\t+\t0\tID=c1;gene=G1\n", encoding="utf-8")

            stderr_buf = io.StringIO()
            with redirect_stderr(stderr_buf):
                rc = cli_main([
                    str(fa),
                    "--gff", str(gff),
                    "-o", str(out_prefix),
                    "--mafft-path", str(non_exec),
                    "--skip-failed-liftover",
                ])
            self.assertEqual(rc, 1)
            self.assertIn("Error:", stderr_buf.getvalue())


class TestIdentitySpeedAndEquivalence(unittest.TestCase):
    def test_o_nl_identity_matches_o_n2l_exactly(self):
        rng = random.Random(42)
        alphabet = ["A", "C", "G", "T", "-", "N", "R", "Y"]
        for trial in range(10):
            n_seqs = rng.randint(2, 12)
            aln_len = rng.randint(1, 80)
            seqs = {}
            for i in range(n_seqs):
                s = "".join(rng.choice(alphabet) for _ in range(aln_len))
                seqs[f"s{i}"] = s
            self.assertAlmostEqual(
                _compute_block_identity(seqs),
                _naive_pairwise_identity(seqs),
                places=12,
                msg=f"Mismatch on random trial {trial}",
            )

        # Edge cases
        self.assertEqual(_compute_block_identity({"a": "----", "b": "----"}), 100.0)
        self.assertEqual(_compute_block_identity({"a": "A---", "b": "-C--"}), 100.0)
        self.assertEqual(_compute_block_identity({"a": "ACGT"}), 100.0)
        self.assertEqual(_compute_block_identity({"a": "", "b": ""}), 100.0)

    def test_o_nl_identity_benchmark_500_by_5000(self):
        seqs = {f"seq_{i}": ("ACGT-ACGTN" * 500) for i in range(500)}
        t0 = time.perf_counter()
        val = _compute_block_identity(seqs)
        elapsed = time.perf_counter() - t0
        self.assertEqual(val, 100.0)
        self.assertLess(elapsed, 1.5, f"_compute_block_identity took {elapsed:.3f}s on 500x5000")


class TestCLIHelpAndVersion(unittest.TestCase):
    def test_version_exposed_and_cli_version_matches(self):
        self.assertEqual(smart_align.__version__, "0.2.0")
        self.assertIn("__version__", smart_align.__all__)

        out_buf = io.StringIO()
        err_buf = io.StringIO()
        with redirect_stdout(out_buf), redirect_stderr(err_buf):
            with self.assertRaises(SystemExit) as ctx:
                cli_main(["--version"])
        self.assertEqual(ctx.exception.code, 0)
        combined = out_buf.getvalue() + err_buf.getvalue()
        self.assertIn(f"smart-align {smart_align.__version__}", combined)

    def test_main_help_documents_validate_and_accurate_flags(self):
        out_buf = io.StringIO()
        with redirect_stdout(out_buf):
            with self.assertRaises(SystemExit) as ctx:
                cli_main(["--help"])
        self.assertEqual(ctx.exception.code, 0)
        help_txt = out_buf.getvalue()
        self.assertIn("smart-align validate", help_txt)
        self.assertIn("examples/public/WPDV.gb", help_txt)
        self.assertIn(".geneious", help_txt)
        self.assertIn(".ungapped.gff3", help_txt)
        self.assertIn("comma-separated for --segmented", help_txt)
        for flag in (
            "--algorithm",
            "--overlap-mode",
            "--priority-genes",
            "--block-mode",
            "--scale-mode",
            "--per-gene-dir",
            "--strip-stops",
            "--report",
        ):
            self.assertIn(flag, help_txt)

    def test_validate_help_exposes_subcommand_options(self):
        out_buf = io.StringIO()
        with redirect_stdout(out_buf):
            with self.assertRaises(SystemExit) as ctx:
                cli_main(["validate", "--help"])
        self.assertEqual(ctx.exception.code, 0)
        help_txt = out_buf.getvalue()
        self.assertIn("usage: smart-align validate", help_txt)
        for flag in (
            "--raw",
            "--gff",
            "--blocks-tsv",
            "--blocks-bed",
            "--manifest",
            "--qc-tsv",
            "--min-codon-consistency",
            "--overlap-mode",
            "--block-mode",
            "--json",
        ):
            self.assertIn(flag, help_txt)


if __name__ == "__main__":
    unittest.main()
