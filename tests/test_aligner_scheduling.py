"""
Regression tests for H6 block scheduling, proportional MAFFT --thread allocation, and algorithm flags.
"""
import subprocess
import threading
import time
import unittest
from unittest.mock import patch

from smart_align.aligner import align_all_blocks_parallel, align_codon_block
from smart_align.models import AlignedBlock, GenomeBlock


class TestAlignerScheduling(unittest.TestCase):
    def test_largest_first_submission_and_proportional_threads(self):
        # Create 4 non-trivial blocks of sizes: 100, 1000, 50, 400 (in genome order 0..3)
        blocks = [
            GenomeBlock(name="B0_small", block_type="NON_CODING", sequences={"a": "A" * 50, "b": "T" * 50}),
            GenomeBlock(name="B1_huge", block_type="CDS", sequences={"a": "ATG" * 167, "b": "TTT" * 167}),
            GenomeBlock(name="B2_tiny", block_type="NON_CODING", sequences={"a": "C" * 25, "b": "G" * 25}),
            GenomeBlock(name="B3_med", block_type="CDS", sequences={"a": "GCC" * 67, "b": "AAA" * 67}),
        ]

        recorded = []
        active_threads = 0
        max_concurrent_threads = 0
        lock = threading.Lock()

        def fake_align_block(block, mafft_bin="mafft", genetic_code=1, algorithm="auto", extra_flags=None, threads=1):
            nonlocal active_threads, max_concurrent_threads
            with lock:
                recorded.append((block.name, threads))
                active_threads += threads
                max_concurrent_threads = max(max_concurrent_threads, active_threads)
            time.sleep(0.02)
            with lock:
                active_threads -= threads
            return AlignedBlock(
                name=block.name,
                block_type=block.block_type,
                aligned_seqs=dict(block.sequences),
                aligned_length=len(next(iter(block.sequences.values()))),
                ref_start=block.ref_start,
                ref_end=block.ref_end,
                strand=block.strand,
                reading_frame=block.reading_frame,
            )

        with patch("smart_align.aligner.align_block", side_effect=fake_align_block):
            res = align_all_blocks_parallel(blocks, threads=6)

        # Output order strictly matches original genome order
        self.assertEqual([b.name for b in res], ["B0_small", "B1_huge", "B2_tiny", "B3_med"])
        # B1_huge was submitted first and received k > 1 proportional threads
        self.assertEqual(recorded[0][0], "B1_huge")
        self.assertGreater(recorded[0][1], 1)
        # No thread oversubscription across concurrent workers
        self.assertLessEqual(max_concurrent_threads, 6)

    def test_single_block_receives_all_threads(self):
        block = GenomeBlock(name="ONLY", block_type="NON_CODING", sequences={"a": "ACGT", "b": "TGCA"})
        seen_threads = []

        def fake_align_block(b, mafft_bin="mafft", genetic_code=1, algorithm="auto", extra_flags=None, threads=1):
            seen_threads.append(threads)
            return AlignedBlock(name=b.name, block_type=b.block_type, aligned_seqs=dict(b.sequences), aligned_length=4)

        with patch("smart_align.aligner.align_block", side_effect=fake_align_block):
            align_all_blocks_parallel([block], threads=5)

        self.assertEqual(seen_threads, [5])

    def test_genafpair_and_thread_flags_passed_to_mafft_codon_and_add(self):
        cmds = []

        def fake_run(cmd, context=""):
            cmds.append(list(cmd))
            # Read input fasta path (last argument) to build valid aligned stdout
            fasta_path = cmd[-1]
            with open(fasta_path, "r", encoding="utf-8") as fh:
                content = fh.read()
            if "--add" in cmd:
                # Merge clean + fs fasta lines
                add_idx = cmd.index("--add")
                clean_path = cmd[add_idx + 2]
                fs_path = cmd[add_idx + 1]
                out = open(clean_path, encoding="utf-8").read() + open(fs_path, encoding="utf-8").read()
                return subprocess.CompletedProcess(cmd, 0, stdout=out, stderr="")
            return subprocess.CompletedProcess(cmd, 0, stdout=content, stderr="")

        blk = GenomeBlock(
            name="CDS_GENAF",
            block_type="CDS",
            sequences={
                "a": "ATGGCCAAATTTGGGCCCAAATTTGGGCCCAAATGA",
                "b": "ATGTTTAAATTTGGGCCCAAATTTGGGCCCAAATGA",
                "fs": "TAACTAGATTGATAACTAGATTGATAACTAGATTGA",  # Case 4 DEGRADED -> triggers mafft --add
            },
        )
        with patch("smart_align.aligner.run_external_command", side_effect=fake_run):
            align_codon_block(blk, algorithm="genafpair", threads=3)

        self.assertEqual(len(cmds), 2)
        prot_cmd, add_cmd = cmds
        self.assertIn("--genafpair", prot_cmd)
        self.assertIn("--maxiterate", prot_cmd)
        self.assertIn("--thread", prot_cmd)
        self.assertEqual(prot_cmd[prot_cmd.index("--thread") + 1], "3")
        self.assertIn("--thread", add_cmd)
        self.assertEqual(add_cmd[add_cmd.index("--thread") + 1], "3")


if __name__ == "__main__":
    unittest.main()
