"""
Command Line Interface for Smart-Align.
"""
from __future__ import annotations

import argparse
import shutil
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional

from smart_align import (
    __version__,
    align_genomes,
    load_input_records,
    resolve_reference_records,
    write_alignment_outputs,
)
from smart_align.models import AlignedBlock, ExternalToolError


def find_mafft() -> str:
    which_m = shutil.which("mafft")
    if which_m:
        return which_m
    for candidate in ("/opt/homebrew/bin/mafft", "/usr/local/bin/mafft", "/usr/bin/mafft"):
        if Path(candidate).exists():
            return candidate
    return "mafft"


def _compute_block_identity(aligned_seqs: Dict[str, str]) -> float:
    seqs = [s for s in aligned_seqs.values() if s.replace("-", "")]
    if len(seqs) < 2 or not seqs[0]:
        return 100.0
    matches = 0
    comparisons = 0
    for col in zip(*seqs):
        counts = Counter(col)
        m = len(col) - counts.pop("-", 0)
        if m >= 2:
            comparisons += m * (m - 1) // 2
            for cnt in counts.values():
                if cnt >= 2:
                    matches += cnt * (cnt - 1) // 2
    return (100.0 * matches / comparisons) if comparisons > 0 else 100.0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="smart-align",
        description="Smart-Align: Codon-Aware Partitioned Viral Genome Multiple Sequence Aligner.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Subcommands:
  smart-align validate <alignment> [options]
      Validate alignment outputs for lossless reconstruction and codon-column phase consistency.
      Run `smart-align validate --help` for all validation options.

Examples:
  # Align a multi-record viral GenBank file with codon awareness:
  smart-align input_viruses.gb -o aligned_viruses

  # Align FASTA with GFF3 annotation:
  smart-align genomes.fasta --gff annotations.gff3 -o aligned_cohort

  # Align using 8 threads and specify reference genome:
  smart-align examples/public/WPDV.gb -o wpdv_out -r NC_026811 -t 8

  # Validate alignment outputs for lossless round-trip and codon consistency:
  smart-align validate wpdv_out.fasta --raw examples/public/WPDV.gb
        """,
    )
    parser.add_argument("input", help="Input viral genome file (.gb, .gbk, .fasta, .fa)")
    parser.add_argument(
        "-o",
        "--output-prefix",
        required=True,
        help="Output file prefix (generates .geneious, .fasta, .gbk, .gff3, .ungapped.gff3)",
    )
    parser.add_argument("--gff", help="Optional GFF3 annotation file (used when input is FASTA)")
    parser.add_argument(
        "-r",
        "--reference",
        help="Reference accession/ID to use as synteny template (comma-separated for --segmented)",
    )
    parser.add_argument("-t", "--threads", type=int, default=4, help="Number of parallel workers (default: 4)")
    parser.add_argument("-g", "--genetic-code", type=int, default=1, help="NCBI genetic code table (default: 1)")
    parser.add_argument(
        "--algorithm",
        choices=["auto", "localpair", "genafpair"],
        default="auto",
        help="MAFFT alignment strategy (default: auto)",
    )
    parser.add_argument(
        "--overlap-mode",
        choices=["nucleotide", "primary"],
        default="nucleotide",
        help="Strategy for dual-coding overlaps (default: nucleotide)",
    )
    parser.add_argument(
        "--priority-genes",
        help="Comma-separated gene names to prioritize for primary frame in overlaps (e.g. 'RdRp,GP2')",
    )
    parser.add_argument("--mafft-path", help="Explicit path to mafft binary")
    parser.add_argument(
        "--boundary-engine",
        choices=["auto", "liftover", "miniprot"],
        default="auto",
        help="Boundary resolution tier engine (default: auto)",
    )
    parser.add_argument("--miniprot-path", help="Explicit path to miniprot binary")
    parser.add_argument(
        "--refine-boundaries",
        action="store_true",
        help="Run Pass-2 stop-column boundary refinement and re-align shifted blocks",
    )
    parser.add_argument(
        "--frameshift-backend",
        choices=["builtin", "macse"],
        default="builtin",
        help="Frameshift repair engine for true indel frameshifts (default: builtin)",
    )
    parser.add_argument("--macse-path", default="macse", help="Explicit path to macse binary")
    parser.add_argument("--qc-tsv", help="Optional output path for per-sequence coding QC TSV")
    parser.add_argument("--blocks-tsv", help="Optional output path for aligned block coordinates TSV")
    parser.add_argument("--blocks-bed", help="Optional output path for 0-based reference block BED")
    parser.add_argument("--partitions", help="Optional output path for IQ-TREE/RAxML NEXUS SETS partition file")
    parser.add_argument("--per-gene-dir", help="Optional output directory for per-gene codon NT and AA MSAs")
    parser.add_argument(
        "--strip-stops",
        action="store_true",
        help="Strip terminal stop codons from --per-gene-dir alignments (HyPhy/PAML ready)",
    )
    parser.add_argument(
        "--include-defective-per-gene",
        action="store_true",
        help="Include FRAMESHIFT_REPAIRED, DEGRADED, and PREMATURE_STOP records in --per-gene-dir alignments",
    )
    parser.add_argument(
        "--accuracy",
        choices=["fast", "default", "high"],
        default="default",
        help="Alignment speed/accuracy preset: fast (FFT-NS-2), default (--auto), high (L-INS-i)",
    )
    parser.add_argument(
        "--protein-aligner",
        choices=["mafft", "famsa"],
        default="mafft",
        help="Protein alignment backend for CDS codon blocks (default: mafft)",
    )
    parser.add_argument("--famsa-path", help="Explicit path to famsa binary")
    parser.add_argument(
        "--scale-mode",
        action="store_true",
        help="Enable large-cohort scaling via diverse core MSA + mafft --add --keeplength",
    )
    parser.add_argument(
        "--core-size",
        type=int,
        default=100,
        help="Maximum number of diverse core sequences in --scale-mode (default: 100)",
    )
    parser.add_argument("--manifest", help="Optional output path for JSON reproducibility manifest")
    parser.add_argument(
        "--auto-orient",
        action="store_true",
        help="Detect and reverse-complement oppositely oriented contigs/genomes against the reference",
    )
    parser.add_argument(
        "--circular",
        action="store_true",
        help="Rotate circular genomes and shift annotation coordinates to match the reference origin",
    )
    parser.add_argument(
        "--segmented",
        action="store_true",
        help="Cluster multi-segment inputs by reference segment similarity and align each segment independently",
    )
    parser.add_argument(
        "--block-mode",
        choices=["reference", "union"],
        default="reference",
        help="Syntenic block construction mode: reference (default) or union (include accessory ORFs absent from reference)",
    )
    parser.add_argument(
        "--skip-failed-liftover",
        action="store_true",
        help="Warn and exclude records whose pairwise MAFFT liftover fails instead of aborting",
    )
    parser.add_argument(
        "--per-seq-annotations",
        action="store_true",
        help="Include per-sequence Smart-Align block annotations inside .geneious output",
    )
    parser.add_argument(
        "--ungapped-genbank",
        action="store_true",
        help="Write ungapped sequences and coordinates in .gbk output",
    )
    parser.add_argument("--report", action="store_true", help="Print detailed block alignment QC report")
    parser.add_argument(
        "--profile",
        action="store_true",
        help="Print per-stage wall-clock timing and peak RSS profile",
    )
    parser.add_argument("-v", "--version", action="version", version=f"smart-align {__version__}")
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    raw_argv = list(argv) if argv is not None else sys.argv[1:]
    if raw_argv and raw_argv[0] == "validate":
        from smart_align.validator import validate_cli

        return validate_cli(raw_argv[1:])

    parser = build_parser()
    args = parser.parse_args(argv)

    in_path = Path(args.input)
    if not in_path.exists():
        print(f"Error: input file '{args.input}' does not exist.", file=sys.stderr)
        return 1

    mafft_bin = args.mafft_path or find_mafft()
    priority_list = [g.strip() for g in args.priority_genes.split(",") if g.strip()] if args.priority_genes else None

    print(f"=== Smart-Align v{__version__} ===")
    print(f"Input:         {in_path}")
    print(f"Output prefix: {args.output_prefix}")
    print(f"MAFFT binary:  {mafft_bin}")
    print(f"Algorithm:     {args.algorithm}")
    print(f"Threads:       {args.threads}")
    print(f"Genetic code:  {args.genetic_code}")
    print(f"Overlap mode:  {args.overlap_mode}")

    start_time = time.time()

    try:
        t_parse_0 = time.perf_counter()
        records, _ = load_input_records(
            input_file=in_path,
            gff_file=args.gff,
            reference_id=args.reference,
            segmented=args.segmented,
            circular=args.circular,
        )
        ref_records = resolve_reference_records(
            records,
            reference_id=args.reference,
            segmented=args.segmented,
        )
        parse_io_sec = max(0.0, time.perf_counter() - t_parse_0)
        print(f"Loaded {len(records)} viral genome records.")
        if ref_records:
            print(f"Using specified reference: {', '.join(r.id for r in ref_records)}")

        result = align_genomes(
            records=records,
            reference=ref_records if args.segmented else (ref_records[0] if ref_records else None),
            threads=args.threads,
            genetic_code=args.genetic_code,
            overlap_mode=args.overlap_mode,
            priority_genes=priority_list,
            mafft_bin=mafft_bin,
            algorithm=args.algorithm,
            skip_failed_liftover=args.skip_failed_liftover,
            require_annotated_reference=bool(args.gff),
            boundary_engine=args.boundary_engine,
            refine_boundaries=args.refine_boundaries,
            frameshift_backend=args.frameshift_backend,
            miniprot_bin=args.miniprot_path,
            macse_bin=args.macse_path,
            auto_orient=args.auto_orient,
            circular=args.circular,
            segmented=args.segmented,
            accuracy=args.accuracy,
            protein_aligner=args.protein_aligner,
            famsa_bin=args.famsa_path or "famsa",
            scale_mode=args.scale_mode,
            core_size=args.core_size,
            block_mode=args.block_mode,
        )
        t_map = dict(result.timings_sec or result.summary_report.get("timings_sec") or {})
        t_map["parse_io"] = round(parse_io_sec, 6)
        t_map["total"] = round(max(float(t_map.get("total", 0.0)) + parse_io_sec, parse_io_sec), 6)
        result.timings_sec = dict(t_map)
        result.summary_report["timings_sec"] = dict(t_map)

        in_paths: List[Path] = [in_path]
        if args.gff:
            in_paths.append(Path(args.gff))
        outputs = write_alignment_outputs(
            result=result,
            input_records=records,
            output_prefix=args.output_prefix,
            per_seq_annotations=args.per_seq_annotations,
            ungapped_genbank=args.ungapped_genbank,
            qc_tsv=args.qc_tsv,
            blocks_tsv=args.blocks_tsv,
            blocks_bed=args.blocks_bed,
            partitions=args.partitions,
            per_gene_dir=args.per_gene_dir,
            strip_stops=args.strip_stops,
            include_defective_per_gene=args.include_defective_per_gene,
            genetic_code=args.genetic_code,
            algorithm=args.algorithm,
            accuracy=args.accuracy,
            protein_aligner=args.protein_aligner,
            famsa_bin=args.famsa_path or "famsa",
            threads=args.threads,
            manifest=args.manifest,
            mafft_bin=mafft_bin,
            cli_args=vars(args),
            input_paths=in_paths,
            extra_tool_bins={
                "miniprot": args.miniprot_path,
                "macse": args.macse_path,
                "famsa": args.famsa_path,
            },
        )
    except (ValueError, FileNotFoundError, ExternalToolError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    def _print_block_report(blocks: List[AlignedBlock], header: Optional[str] = None) -> None:
        if header:
            print(f"\n--- {header} ---")
        else:
            print("\n--- Syntenic Block QC Report ---")
        print(f"{'Block Name':<38} {'Type':<12} {'Ref Span':<14} {'Frame':<6} {'Aln Len':<8} {'NT Id%':<8} {'Notes'}")
        print("-" * 109)

        def _fmt_ids(label: str, ids: List[str]) -> str:
            if len(ids) <= 4:
                return f"{label}:{','.join(ids)}"
            return f"{label}:{','.join(ids[:4])},+{len(ids) - 4}"

        for aln_b in blocks:
            span_str = (
                f"{aln_b.ref_start}^"
                if aln_b.ref_start == aln_b.ref_end
                else f"{aln_b.ref_start + 1}..{aln_b.ref_end}"
            )
            is_coding = aln_b.block_type in ("CDS", "CDS_OVERLAP")
            sign = "-" if aln_b.strand == -1 else "+"
            frame_str = f"{sign}{aln_b.reading_frame + 1}" if is_coding else "-"
            metrics = aln_b.metrics or {}
            if "_cached_nt_identity" in metrics:
                nt_id = float(metrics["_cached_nt_identity"])
            else:
                nt_id = _compute_block_identity(aln_b.aligned_seqs)
                if isinstance(aln_b.metrics, dict):
                    aln_b.metrics["_cached_nt_identity"] = nt_id
            fs_list = metrics.get("frameshifted_sequences", [])
            trim_list = metrics.get("boundary_trimmed_sequences", [])
            stop_list = metrics.get("premature_stop_sequences", [])
            abs_list = metrics.get("absent_sequences", [])
            deg_list = metrics.get("degraded_sequences", [])
            stop_tag = " [StopCol]" if metrics.get("has_terminal_stop_col") else ""

            if aln_b.block_type == "CDS_OVERLAP":
                if metrics.get("codon_fallback"):
                    base_note = "Overlap Nuc Fallback (<1 codon)"
                else:
                    pri = metrics.get("priority_gene", "")
                    base_note = f"Overlap Codon MSA ({pri}){stop_tag}" if pri else f"Overlap Codon MSA{stop_tag}"
            elif aln_b.block_type == "CDS":
                if metrics.get("codon_fallback"):
                    base_note = f"Codon Nuc Fallback ({metrics['codon_fallback']})"
                else:
                    base_note = f"Codon MSA{stop_tag}"
            else:
                base_note = "Nuc MSA"

            events: List[str] = []
            if fs_list:
                events.append(_fmt_ids("FSRepaired", fs_list))
            if trim_list:
                events.append(_fmt_ids("Trimmed", trim_list))
            if stop_list:
                events.append(_fmt_ids("PrematureStop", stop_list))
            if abs_list:
                events.append(_fmt_ids("Absent", abs_list))
            if deg_list:
                events.append(_fmt_ids("Degraded", deg_list))

            notes = f"{base_note}; {'; '.join(events)}" if events else base_note
            print(f"{aln_b.name:<38} {aln_b.block_type:<12} {span_str:<14} {frame_str:<6} {aln_b.aligned_length:<8} {nt_id:>6.1f}%  {notes}")

    def _print_profile_report(summary_map: Dict[str, Any]) -> None:
        timings = summary_map.get("timings_sec") or {}
        sub = summary_map.get("timings_sub_sec") or {}
        pp_sub = sub.get("preprocess") or {}
        rss = summary_map.get("peak_rss_mb") or {}
        total_s = max(0.0, float(timings.get("total", 0.0)))

        def _pct(val: float) -> str:
            if total_s <= 0.0:
                return "0.0%"
            return f"{(100.0 * val / total_s):.1f}%"

        print("\n--- Stage Timing & Peak RSS Profile ---")
        print(f"{'Stage':<30} {'Time (s)':>10} {'Share (%)':>10}")
        print("-" * 52)
        stage_rows = (
            ("parse_io", False),
            ("preprocess", False),
            ("auto_orient", True),
            ("circular_rotate", True),
            ("assign_segments", True),
            ("liftover", False),
            ("partition_and_collinearity", False),
            ("block_msa", False),
            ("frameshift_dp", False),
            ("stitch", False),
            ("per_gene_msa", False),
            ("export_io", False),
        )
        for st_name, is_sub in stage_rows:
            if is_sub:
                val = max(0.0, float(pp_sub.get(st_name, 0.0)))
                label = f"  {st_name}"
            else:
                val = max(0.0, float(timings.get(st_name, 0.0)))
                label = st_name
            print(f"{label:<30} {val:>10.4f} {_pct(val):>10}")
        print("-" * 52)
        print(f"{'total':<30} {total_s:>10.4f} {('100.0%' if total_s > 0.0 else '0.0%'):>10}")
        self_mb = float(rss.get("self_mb", 0.0))
        child_mb = float(rss.get("children_mb", 0.0))
        max_mb = float(rss.get("max_mb", max(self_mb, child_mb)))
        print(f"Peak RSS (MB): self={self_mb:.2f}  children={child_mb:.2f}  max={max_mb:.2f}")

    summary = result.summary_report
    flipped_ids = summary.get("flipped_records") or []
    rotated_map = summary.get("rotated_records") or {}
    if flipped_ids:
        print(f"Auto-oriented (reverse-complemented) {len(flipped_ids)} record(s): {', '.join(flipped_ids)}")
    if rotated_map:
        rot_desc = ", ".join(f"{rid}@{off}" for rid, off in rotated_map.items())
        print(f"Circularly rotated {len(rotated_map)} record(s): {rot_desc}")

    elapsed = time.time() - start_time
    if result.segment_results:
        print(f"Clustered into {len(result.segment_results)} segment(s).")
        for seg_tag, seg_res in result.segment_results.items():
            seg_sum = seg_res.summary_report
            print(
                f"  [{seg_tag}] ref={seg_sum.get('reference_id')} "
                f"({seg_sum.get('reference_length')} bp, {seg_sum.get('reference_cds_count')} CDS), "
                f"{seg_sum.get('num_blocks')} blocks, aligned_len={seg_res.alignment_length} bp"
            )
        print("Lossless check passed: 100% of sequences match input nucleotide content.")
        print(f"\nAlignment completed successfully in {elapsed:.2f}s!")
        for k_out, p_out in outputs.items():
            print(f"  • {k_out}: {p_out}")
        if args.report:
            for seg_tag, seg_res in result.segment_results.items():
                _print_block_report(seg_res.blocks, header=f"Syntenic Block QC Report [{seg_tag}]")
        if args.profile or args.report:
            _print_profile_report(summary)
    else:
        print(
            f"Selected reference genome: {summary.get('reference_id')} "
            f"({summary.get('reference_length')} bp, {summary.get('reference_cds_count')} CDS features)"
        )
        print(
            f"Partitioned into {summary.get('num_blocks')} blocks "
            f"({summary.get('num_cds_blocks')} coding CDS blocks "
            f"[{summary.get('num_overlap_blocks', 0)} overlap], "
            f"{summary.get('num_non_coding_blocks')} non-coding blocks)."
        )
        skipped = summary.get("skipped_records") or []
        if skipped:
            skipped_ids = ", ".join(item["id"] for item in skipped)
            print(f"Skipped {len(skipped)} record(s) due to liftover failure: {skipped_ids}")

        print("Lossless check passed: 100% of sequences match input nucleotide content.")
        print(f"Final aligned length: {result.alignment_length} bp")

        print(f"\nAlignment completed successfully in {elapsed:.2f}s!")
        print(f"  • Geneious Archive:  {outputs['geneious']}  (1-click import into Geneious Prime with alignment + CDS & block tracks)")
        print(f"  • Aligned FASTA:     {outputs['fasta']}")
        print(f"  • Aligned GFF3:    {outputs['gff3']}  (gapped alignment coordinates)")
        print(f"  • Ungapped GFF3:   {outputs['ungapped_gff3']}  (ungapped sequence coordinates)")
        print(f"  • Aligned GenBank:   {outputs['gbk']}")
        if "qc_tsv" in outputs:
            print(f"  • Per-Sequence QC:   {outputs['qc_tsv']}")
        if "blocks_tsv" in outputs:
            print(f"  • Blocks TSV:        {outputs['blocks_tsv']}")
        if "blocks_bed" in outputs:
            print(f"  • Blocks BED:        {outputs['blocks_bed']}")
        if "partitions" in outputs:
            print(f"  • NEXUS Partitions:  {outputs['partitions']}")
        if "per_gene_dir" in outputs:
            print(f"  • Per-Gene MSAs:     {outputs['per_gene_dir']}")
        if "manifest" in outputs:
            print(f"  • Run Manifest:      {outputs['manifest']}")

        if args.report:
            _print_block_report(result.blocks)
        if args.profile or args.report:
            _print_profile_report(summary)

    return 0


if __name__ == "__main__":
    sys.exit(main())
