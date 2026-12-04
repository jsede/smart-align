"""
Smart-Align: Codon-Aware Partitioned Viral Genome Multiple Sequence Aligner.
"""
from __future__ import annotations

import warnings
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from smart_align.aligner import (
    align_all_blocks_parallel,
    align_block,
    refine_block_boundaries_pass2,
)
from smart_align.codon import get_genetic_code_table, reverse_complement
from smart_align.io import (
    BLOCKS_TSV_COLUMNS,
    QC_TSV_COLUMNS,
    blocks_to_table,
    parse_fasta,
    parse_genbank,
    parse_gff3,
    write_blocks_bed,
    write_blocks_tsv,
    write_fasta,
    write_genbank,
    write_geneious,
    write_gff3,
    write_manifest_json,
    write_nexus_partitions,
    write_qc_tsv,
)
from smart_align.liftover import (
    LiftoverError,
    PairwiseLiftover,
    find_miniprot,
    liftover_features,
    parse_miniprot_gff3,
    run_miniprot_boundary_transfer,
)
from smart_align.models import (
    AlignedBlock,
    AlignmentResult,
    ExternalToolError,
    FeatureSpan,
    GenomeBlock,
    TransformRecord,
    ViralRecord,
    is_origin_wrapped_feature,
    resolve_executable,
    resolve_feature_bio_5p_phase,
    validate_records,
)
from smart_align.partitioner import GenomePartitioner
from smart_align.preprocess import (
    assign_segments,
    auto_orient_records,
    rotate_circular_records,
    rotate_record,
    select_core_record_ids,
    transform_record_rc,
    untransform_sequence,
)
from smart_align.stitcher import stitch_alignment, write_per_gene_msas
from smart_align.validator import validate_alignment

__version__ = "0.1.0"


def resolve_reference_records(
    records: List[ViralRecord],
    reference_id: Optional[str] = None,
    segmented: bool = False,
) -> List[ViralRecord]:
    """Resolves single or (when segmented=True) comma-separated reference IDs against records."""
    if reference_id is None:
        return []
    if segmented:
        raw_ids = [tok.strip() for tok in reference_id.split(",") if tok.strip()]
        if not raw_ids:
            raise ValueError(f"Specified reference '{reference_id}' not found in input records.")
    else:
        raw_ids = [reference_id]
    resolved: List[ViralRecord] = []
    seen: set[str] = set()
    for rid in raw_ids:
        matches = [r for r in records if r.id == rid or r.name == rid]
        if not matches:
            raise ValueError(f"Specified reference '{rid}' not found in input records.")
        if matches[0].id not in seen:
            resolved.append(matches[0])
            seen.add(matches[0].id)
    return resolved


def load_input_records(
    input_file: Union[str, Path],
    gff_file: Optional[Union[str, Path]] = None,
    reference_id: Optional[str] = None,
    segmented: bool = False,
    circular: bool = False,
) -> Tuple[List[ViralRecord], Optional[ViralRecord]]:
    """
    Loads viral genome records from GenBank or FASTA (with optional GFF3),
    validates records and GFF3 seqid matching, and resolves reference_id if provided.
    """
    in_path = Path(input_file)
    if not in_path.exists():
        raise FileNotFoundError(f"Input file '{input_file}' does not exist.")

    suffix = in_path.suffix.lower()
    if suffix in (".gb", ".gbk", ".genbank"):
        records = parse_genbank(in_path, circular=circular)
    else:
        records = parse_fasta(in_path)

    validate_records(records)

    ref_records = resolve_reference_records(records, reference_id=reference_id, segmented=segmented)
    ref_record: Optional[ViralRecord] = ref_records[0] if ref_records else None

    if gff_file:
        gff_path = Path(gff_file)
        if not gff_path.exists():
            raise FileNotFoundError(f"GFF3 file '{gff_file}' not found.")
        gff_features = parse_gff3(
            gff_path,
            seq_lengths={r.id: len(r.seq) for r in records},
            circular=circular,
        )
        fasta_ids = {r.id for r in records}
        gff_ids = set(gff_features.keys())
        unmatched = sorted(gff_ids - fasta_ids)
        matched = sorted(gff_ids & fasta_ids)

        if unmatched:
            preview = ", ".join(unmatched[:10]) + ("..." if len(unmatched) > 10 else "")
            warnings.warn(
                f"Skipping {len(unmatched)} GFF3 seqid(s) not present in FASTA: {preview}",
                UserWarning,
                stacklevel=2,
            )

        if not matched:
            raise ValueError(
                f"Zero GFF3 seqids match any FASTA record ID. "
                f"GFF3 seqids={sorted(gff_ids)[:5]}, FASTA IDs={sorted(fasta_ids)[:5]}"
            )

        for r in records:
            if r.id in gff_features:
                r.features.extend(gff_features[r.id])

        for rr in ref_records:
            if not gff_features.get(rr.id):
                raise ValueError(
                    f"Chosen reference '{rr.id}' has no matching annotations in GFF3 file '{gff_file}'."
                )

    return records, ref_record


def write_alignment_outputs(
    result: AlignmentResult,
    input_records: List[ViralRecord],
    output_prefix: Union[str, Path],
    per_seq_annotations: bool = False,
    ungapped_genbank: bool = False,
    qc_tsv: Optional[Union[str, Path]] = None,
    blocks_tsv: Optional[Union[str, Path]] = None,
    blocks_bed: Optional[Union[str, Path]] = None,
    partitions: Optional[Union[str, Path]] = None,
    per_gene_dir: Optional[Union[str, Path]] = None,
    strip_stops: bool = False,
    genetic_code: Optional[int] = None,
    algorithm: str = "auto",
    accuracy: str = "default",
    protein_aligner: str = "mafft",
    famsa_bin: str = "famsa",
    threads: int = 4,
    manifest: Optional[Union[str, Path]] = None,
    mafft_bin: str = "mafft",
    cli_args: Optional[Dict[str, Any]] = None,
    input_paths: Optional[Sequence[Union[str, Path]]] = None,
    extra_tool_bins: Optional[Dict[str, Optional[str]]] = None,
) -> Dict[str, Path]:
    """
    Writes all standard Smart-Align output files from an AlignmentResult (single or segmented).
    """
    out_p = Path(output_prefix)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    outputs: Dict[str, Path] = {}
    all_output_paths: List[Path] = []
    eff_gc = int(genetic_code if genetic_code is not None else result.summary_report.get("genetic_code", 1))

    if result.segment_results:
        for seg_tag, seg_res in result.segment_results.items():
            seg_prefix = Path(f"{out_p}_{seg_tag}")
            seg_btsv = (
                Path(blocks_tsv).parent / f"{Path(blocks_tsv).stem}_{seg_tag}{Path(blocks_tsv).suffix}"
                if blocks_tsv is not None
                else None
            )
            seg_bbed = (
                Path(blocks_bed).parent / f"{Path(blocks_bed).stem}_{seg_tag}{Path(blocks_bed).suffix}"
                if blocks_bed is not None
                else None
            )
            seg_part = (
                Path(partitions).parent / f"{Path(partitions).stem}_{seg_tag}{Path(partitions).suffix}"
                if partitions is not None
                else None
            )
            seg_pg = (Path(per_gene_dir) / seg_tag) if per_gene_dir is not None else None
            seg_inputs = seg_res.preprocessed_records or input_records
            seg_outs = write_alignment_outputs(
                result=seg_res,
                input_records=seg_inputs,
                output_prefix=seg_prefix,
                per_seq_annotations=per_seq_annotations,
                ungapped_genbank=ungapped_genbank,
                qc_tsv=None,
                blocks_tsv=seg_btsv,
                blocks_bed=seg_bbed,
                partitions=seg_part,
                per_gene_dir=seg_pg,
                strip_stops=strip_stops,
                genetic_code=eff_gc,
                algorithm=algorithm,
                accuracy=accuracy,
                protein_aligner=protein_aligner,
                famsa_bin=famsa_bin,
                threads=threads,
                mafft_bin=mafft_bin,
            )
            for k, p in seg_outs.items():
                outputs[f"{seg_tag}:{k}"] = p
                if k != "per_gene_dir":
                    all_output_paths.append(p)
            if seg_pg is not None and seg_pg.is_dir():
                for pg_file in sorted(seg_pg.glob("*.fasta")):
                    if pg_file not in all_output_paths:
                        all_output_paths.append(pg_file)

        if qc_tsv is not None:
            qc_path = Path(qc_tsv)
            write_qc_tsv(result.qc_records, qc_path)
            outputs["qc_tsv"] = qc_path
            all_output_paths.append(qc_path)

        if manifest is not None:
            man_path = Path(manifest)
            blocks_data = {
                seg_tag: blocks_to_table(sr.blocks, include_excluded=True)
                for seg_tag, sr in result.segment_results.items()
            }
            ref_ids = {seg_tag: str(sr.summary_report.get("reference_id", "")) for seg_tag, sr in result.segment_results.items()}
            all_skipped = [
                item
                for sr in result.segment_results.values()
                for item in (sr.summary_report.get("skipped_records") or [])
            ]
            write_manifest_json(
                man_path,
                mafft_bin=mafft_bin,
                cli_args=cli_args,
                reference_id=ref_ids,
                block_mode=str(result.summary_report.get("block_mode", "reference")),
                blocks_data=blocks_data,
                transforms=result.transforms,
                qc_records=result.qc_records,
                skipped_records=all_skipped,
                extra_tool_bins=extra_tool_bins,
                input_paths=input_paths,
                output_paths=all_output_paths,
            )
            outputs["manifest"] = man_path

        return outputs

    geneious_out = Path(f"{out_p}.geneious")
    fasta_out = Path(f"{out_p}.fasta")
    gbk_out = Path(f"{out_p}.gbk")
    gff_out = Path(f"{out_p}.gff3")
    ungapped_gff_out = Path(f"{out_p}.ungapped.gff3")

    source_ungapped = result.preprocessed_records or input_records
    active_ids = {r.id for r in result.records}
    active_input_records = [r for r in source_ungapped if r.id in active_ids]

    write_geneious(
        result.records,
        geneious_out,
        aligned_blocks=result.blocks,
        alignment_name=out_p.name,
        per_seq_annotations=per_seq_annotations,
        circular=bool(result.summary_report.get("circular", False)),
    )
    write_fasta(result.records, fasta_out)
    write_genbank(
        result.records,
        gbk_out,
        ungapped=ungapped_genbank,
        overlap_mode=result.summary_report.get("overlap_mode"),
        priority_genes=result.summary_report.get("priority_genes"),
        circular=bool(result.summary_report.get("circular", False)),
        block_mode=result.summary_report.get("block_mode"),
    )
    write_gff3(
        result.records,
        gff_out,
        circular=bool(result.summary_report.get("circular", False)),
    )
    write_gff3(
        active_input_records,
        ungapped_gff_out,
        circular=bool(result.summary_report.get("circular", False)),
    )

    outputs.update(
        {
            "geneious": geneious_out,
            "fasta": fasta_out,
            "gbk": gbk_out,
            "gff3": gff_out,
            "ungapped_gff3": ungapped_gff_out,
        }
    )
    all_output_paths.extend([geneious_out, fasta_out, gbk_out, gff_out, ungapped_gff_out])

    if qc_tsv is not None:
        qc_path = Path(qc_tsv)
        write_qc_tsv(result.qc_records, qc_path)
        outputs["qc_tsv"] = qc_path
        all_output_paths.append(qc_path)

    if blocks_tsv is not None:
        btsv_path = Path(blocks_tsv)
        write_blocks_tsv(result.blocks, btsv_path)
        outputs["blocks_tsv"] = btsv_path
        all_output_paths.append(btsv_path)

    if blocks_bed is not None:
        bbed_path = Path(blocks_bed)
        ref_chrom = str(result.summary_report.get("reference_id") or "reference")
        write_blocks_bed(result.blocks, bbed_path, chrom=ref_chrom)
        outputs["blocks_bed"] = bbed_path
        all_output_paths.append(bbed_path)

    if partitions is not None:
        part_path = write_nexus_partitions(result.blocks, partitions)
        outputs["partitions"] = part_path
        all_output_paths.append(part_path)

    if per_gene_dir is not None:
        raw_core_ids = result.summary_report.get("core_ids")
        pg_core_ids = (
            set(raw_core_ids)
            if (result.summary_report.get("scale_mode") and raw_core_ids)
            else None
        )
        pg_written = write_per_gene_msas(
            result=result,
            output_dir=per_gene_dir,
            strip_stops=strip_stops,
            genetic_code=eff_gc,
            mafft_bin=mafft_bin,
            algorithm=algorithm,
            accuracy=accuracy,
            protein_aligner=protein_aligner,
            famsa_bin=famsa_bin,
            threads=threads,
            scale_mode=bool(result.summary_report.get("scale_mode", False)),
            core_size=int(result.summary_report.get("core_size", 100)),
            core_ids=pg_core_ids,
        )
        outputs["per_gene_dir"] = Path(per_gene_dir)
        all_output_paths.extend(pg_written.values())

    if manifest is not None:
        man_path = Path(manifest)
        manifest_blocks = blocks_to_table(result.blocks, include_excluded=True)
        write_manifest_json(
            man_path,
            mafft_bin=mafft_bin,
            cli_args=cli_args,
            reference_id=str(result.summary_report.get("reference_id", "")),
            block_mode=str(result.summary_report.get("block_mode", "reference")),
            blocks_data=manifest_blocks,
            transforms=result.transforms,
            qc_records=result.qc_records,
            skipped_records=result.summary_report.get("skipped_records") or [],
            extra_tool_bins=extra_tool_bins,
            input_paths=input_paths,
            output_paths=all_output_paths,
        )
        outputs["manifest"] = man_path

    return outputs


def _align_single_cohort(
    records: List[ViralRecord],
    reference: Optional[ViralRecord] = None,
    threads: int = 4,
    genetic_code: int = 1,
    overlap_mode: str = "nucleotide",
    priority_genes: Optional[List[str]] = None,
    mafft_bin: str = "mafft",
    algorithm: str = "auto",
    skip_failed_liftover: bool = False,
    require_annotated_reference: bool = False,
    boundary_engine: str = "auto",
    refine_boundaries: bool = False,
    frameshift_backend: str = "builtin",
    miniprot_bin: Optional[str] = None,
    resolved_macse: str = "macse",
    auto_orient: bool = False,
    circular: bool = False,
    segment_id: Optional[str] = None,
    accuracy: str = "default",
    protein_aligner: str = "mafft",
    resolved_famsa: str = "famsa",
    scale_mode: bool = False,
    core_size: int = 100,
    block_mode: str = "reference",
) -> AlignmentResult:
    raw_seq_by_id = {r.id: r.seq for r in records}
    work_records = [r.copy() for r in records]
    anchor_ref = (
        next((r for r in work_records if r.id == reference.id), reference.copy())
        if reference is not None
        else GenomePartitioner._select_best_reference(work_records)
    )
    flipped_map: Dict[str, bool] = {r.id: False for r in work_records}
    rot_map: Dict[str, int] = {r.id: 0 for r in work_records}

    if auto_orient:
        work_records, flipped_map = auto_orient_records(
            work_records,
            reference=anchor_ref,
            circular=circular,
            mafft_bin=mafft_bin,
        )
        anchor_ref = next((r for r in work_records if r.id == anchor_ref.id), anchor_ref)
    if circular:
        work_records, rot_map = rotate_circular_records(
            work_records,
            reference=anchor_ref,
            mafft_bin=mafft_bin,
        )
        anchor_ref = next((r for r in work_records if r.id == anchor_ref.id), anchor_ref)

    if circular:
        for rec in work_records:
            rec_len = len(rec.seq)
            for feat in rec.features:
                if is_origin_wrapped_feature(feat, seq_len=rec_len, circular=True):
                    feat.origin_wrapped = True
                    feat.phase = resolve_feature_bio_5p_phase(feat, seq_len=rec_len, circular=True)
        anchor_ref = next((r for r in work_records if r.id == anchor_ref.id), anchor_ref)

    transforms: Dict[str, TransformRecord] = {}
    for r in work_records:
        raw_s = raw_seq_by_id[r.id]
        has_u = "U" in raw_s
        has_t = "T" in raw_s
        u_pos = [idx_u for idx_u, ch_u in enumerate(raw_s) if ch_u == "U"] if (has_u and has_t) else None
        transforms[r.id] = TransformRecord(
            record_id=r.id,
            flipped=flipped_map.get(r.id, False),
            rotation_offset=rot_map.get(r.id, 0),
            segment_id=segment_id,
            uses_uracil=(has_u and not has_t),
            u_positions=u_pos,
        )
    preprocessed_seq_by_id = {r.id: r.seq for r in work_records}

    work_ref = anchor_ref

    partitioner = GenomePartitioner(
        records=work_records,
        reference=work_ref,
        overlap_mode=overlap_mode,
        priority_genes=priority_genes,
        mafft_bin=mafft_bin,
        threads=threads,
        skip_failed_liftover=skip_failed_liftover,
        boundary_engine=boundary_engine,
        miniprot_bin=miniprot_bin,
        genetic_code=genetic_code,
        circular=circular,
        accuracy=accuracy,
        block_mode=block_mode,
    )
    if require_annotated_reference and not partitioner.reference.features:
        raise ValueError(
            f"Chosen reference '{partitioner.reference.id}' has no matching annotations."
        )

    blocks = partitioner.build_blocks()
    preprocessed_records = [r.copy() for r in partitioner.active_records]

    core_ids: Optional[set[str]] = None
    if scale_mode and len(partitioner.active_records) > core_size:
        core_ids = select_core_record_ids(
            partitioner.active_records,
            reference=partitioner.reference,
            core_size=core_size,
            threads=threads,
        )

    aligned_blocks = align_all_blocks_parallel(
        blocks=blocks,
        threads=threads,
        mafft_bin=mafft_bin,
        genetic_code=genetic_code,
        algorithm=algorithm,
        frameshift_backend=frameshift_backend,
        macse_bin=resolved_macse,
        accuracy=accuracy,
        protein_aligner=protein_aligner,
        famsa_bin=resolved_famsa,
        scale_mode=scale_mode,
        core_size=core_size,
        core_ids=core_ids,
    )

    if refine_boundaries:
        blocks, aligned_blocks = refine_block_boundaries_pass2(
            blocks=blocks,
            aligned_blocks=aligned_blocks,
            threads=threads,
            mafft_bin=mafft_bin,
            genetic_code=genetic_code,
            algorithm=algorithm,
            frameshift_backend=frameshift_backend,
            macse_bin=resolved_macse,
            accuracy=accuracy,
            protein_aligner=protein_aligner,
            famsa_bin=resolved_famsa,
            scale_mode=scale_mode,
            core_size=core_size,
            core_ids=core_ids,
        )

    result = stitch_alignment(
        aligned_blocks=aligned_blocks,
        original_records=partitioner.active_records,
        verify_lossless=True,
        project_annotations=True,
        transforms=transforms,
        segment_id=segment_id,
    )

    # Dual lossless verification: (1) aligned ungapped == preprocessed, (2) inverse transform == original raw
    for aln_r in result.records:
        ungapped = aln_r.seq.replace("-", "")
        if ungapped != preprocessed_seq_by_id[aln_r.id]:
            raise AssertionError(
                f"Preprocessed lossless check failed for record '{aln_r.id}'."
            )
        tf = transforms[aln_r.id]
        recovered_raw = untransform_sequence(
            ungapped,
            flipped=tf.flipped,
            rotation_offset=tf.rotation_offset,
            uses_uracil=tf.uses_uracil,
            u_positions=tf.u_positions,
        )
        if recovered_raw != raw_seq_by_id[aln_r.id]:
            raise AssertionError(
                f"Inverse transform lossless check failed for record '{aln_r.id}' "
                f"(flipped={tf.flipped}, rotation_offset={tf.rotation_offset})."
            )

    result.transforms = transforms
    result.preprocessed_records = preprocessed_records
    result.summary_report.update(
        {
            "reference_id": partitioner.reference.id,
            "reference_length": len(partitioner.reference.seq),
            "reference_cds_count": len(partitioner.reference.get_cds_features()),
            "skipped_records": [
                {"id": rid, "reason": reason}
                for rid, reason in partitioner.skipped_records
            ],
            "boundary_engine": boundary_engine,
            "frameshift_backend": frameshift_backend,
            "refine_boundaries": refine_boundaries,
            "auto_orient": auto_orient,
            "circular": circular,
            "flipped_records": [rid for rid, tf in transforms.items() if tf.flipped],
            "rotated_records": {
                rid: tf.rotation_offset
                for rid, tf in transforms.items()
                if tf.rotation_offset != 0
            },
            "segment_id": segment_id,
            "genetic_code": genetic_code,
            "accuracy": accuracy,
            "protein_aligner": protein_aligner,
            "scale_mode": scale_mode,
            "core_size": core_size,
            "core_ids": sorted(core_ids) if core_ids is not None else None,
            "overlap_mode": overlap_mode,
            "priority_genes": list(priority_genes or []),
            "block_mode": block_mode,
        }
    )
    return result


def align_genomes(
    records: List[ViralRecord],
    reference: Optional[Union[ViralRecord, List[ViralRecord]]] = None,
    threads: int = 4,
    genetic_code: int = 1,
    overlap_mode: str = "nucleotide",
    priority_genes: Optional[List[str]] = None,
    mafft_bin: str = "mafft",
    algorithm: str = "auto",
    skip_failed_liftover: bool = False,
    require_annotated_reference: bool = False,
    boundary_engine: str = "auto",
    refine_boundaries: bool = False,
    frameshift_backend: str = "builtin",
    miniprot_bin: Optional[str] = None,
    macse_bin: str = "macse",
    auto_orient: bool = False,
    circular: bool = False,
    segmented: bool = False,
    accuracy: str = "default",
    protein_aligner: str = "mafft",
    famsa_bin: str = "famsa",
    scale_mode: bool = False,
    core_size: int = 100,
    block_mode: str = "reference",
) -> AlignmentResult:
    """
    High-level entry point to align a list of ViralRecord objects.
    """
    if threads < 1:
        raise ValueError(f"threads must be >= 1, got {threads}.")
    if block_mode not in ("reference", "union"):
        raise ValueError(f"Invalid block_mode '{block_mode}'. Must be 'reference' or 'union'.")
    if boundary_engine not in ("auto", "liftover", "miniprot"):
        raise ValueError(
            f"Invalid boundary_engine '{boundary_engine}'. Must be 'auto', 'liftover', or 'miniprot'."
        )
    if frameshift_backend not in ("builtin", "macse"):
        raise ValueError(
            f"Invalid frameshift_backend '{frameshift_backend}'. Must be 'builtin' or 'macse'."
        )
    if accuracy not in ("fast", "default", "high"):
        raise ValueError(f"Invalid accuracy '{accuracy}'. Must be 'fast', 'default', or 'high'.")
    if protein_aligner not in ("mafft", "famsa"):
        raise ValueError(
            f"Invalid protein_aligner '{protein_aligner}'. Must be 'mafft' or 'famsa'."
        )
    if core_size < 1:
        raise ValueError(f"core_size must be >= 1 (a positive integer), got {core_size}.")
    get_genetic_code_table(genetic_code)
    validate_records(records)

    if boundary_engine == "miniprot":
        find_miniprot(miniprot_bin or "miniprot")
    elif boundary_engine == "auto" and miniprot_bin is not None:
        find_miniprot(miniprot_bin)

    resolved_macse = macse_bin
    if frameshift_backend == "macse":
        found_macse = resolve_executable(macse_bin)
        if not found_macse:
            raise ExternalToolError(
                f"MACSE binary '{macse_bin}' not found or not executable.",
                cmd=[macse_bin],
                is_missing_binary=True,
            )
        resolved_macse = found_macse

    resolved_famsa = famsa_bin or "famsa"
    if protein_aligner == "famsa":
        found_famsa = resolve_executable(resolved_famsa)
        if not found_famsa:
            raise ExternalToolError(
                f"FAMSA binary '{resolved_famsa}' not found or not executable.",
                cmd=[resolved_famsa],
                is_missing_binary=True,
            )
        resolved_famsa = found_famsa

    ref_list: List[ViralRecord] = (
        list(reference)
        if isinstance(reference, list)
        else ([reference] if reference is not None else [])
    )
    record_ids = {r.id for r in records}
    for rr in ref_list:
        if rr.id not in record_ids:
            raise ValueError(f"Specified reference '{rr.id}' not found in input records.")

    if not segmented:
        single_ref = ref_list[0] if ref_list else None
        return _align_single_cohort(
            records=records,
            reference=single_ref,
            threads=threads,
            genetic_code=genetic_code,
            overlap_mode=overlap_mode,
            priority_genes=priority_genes,
            mafft_bin=mafft_bin,
            algorithm=algorithm,
            skip_failed_liftover=skip_failed_liftover,
            require_annotated_reference=require_annotated_reference,
            boundary_engine=boundary_engine,
            refine_boundaries=refine_boundaries,
            frameshift_backend=frameshift_backend,
            miniprot_bin=miniprot_bin,
            resolved_macse=resolved_macse,
            auto_orient=auto_orient,
            circular=circular,
            segment_id=None,
            accuracy=accuracy,
            protein_aligner=protein_aligner,
            resolved_famsa=resolved_famsa,
            scale_mode=scale_mode,
            core_size=core_size,
            block_mode=block_mode,
        )

    segments = assign_segments(records, explicit_references=ref_list, mafft_bin=mafft_bin)
    segment_results: Dict[str, AlignmentResult] = {}
    all_records: List[ViralRecord] = []
    all_qc: List[Dict[str, Any]] = []
    all_transforms: Dict[str, TransformRecord] = {}
    all_preprocessed: List[ViralRecord] = []
    cls_agg: Counter = Counter()
    total_aln_len = 0

    for seg_tag, seg_records, seg_ref in segments:
        seg_req_ann = require_annotated_reference and (seg_ref is not None)
        seg_res = _align_single_cohort(
            records=seg_records,
            reference=seg_ref,
            threads=threads,
            genetic_code=genetic_code,
            overlap_mode=overlap_mode,
            priority_genes=priority_genes,
            mafft_bin=mafft_bin,
            algorithm=algorithm,
            skip_failed_liftover=skip_failed_liftover,
            require_annotated_reference=seg_req_ann,
            boundary_engine=boundary_engine,
            refine_boundaries=refine_boundaries,
            frameshift_backend=frameshift_backend,
            miniprot_bin=miniprot_bin,
            resolved_macse=resolved_macse,
            auto_orient=auto_orient,
            circular=circular,
            segment_id=seg_tag,
            accuracy=accuracy,
            protein_aligner=protein_aligner,
            resolved_famsa=resolved_famsa,
            scale_mode=scale_mode,
            core_size=core_size,
            block_mode=block_mode,
        )
        segment_results[seg_tag] = seg_res
        all_records.extend(seg_res.records)
        all_qc.extend(seg_res.qc_records)
        all_transforms.update(seg_res.transforms)
        all_preprocessed.extend(seg_res.preprocessed_records)
        total_aln_len += seg_res.alignment_length
        for k_c, v_c in (seg_res.summary_report.get("qc_classification_counts") or {}).items():
            cls_agg[k_c] += v_c

    return AlignmentResult(
        records=all_records,
        blocks=[],
        alignment_length=total_aln_len,
        summary_report={
            "segmented": True,
            "num_segments": len(segment_results),
            "reference_id": {
                seg_tag: str(sr.summary_report.get("reference_id", ""))
                for seg_tag, sr in segment_results.items()
            },
            "segments": {seg_tag: sr.summary_report for seg_tag, sr in segment_results.items()},
            "qc_classification_counts": dict(sorted(cls_agg.items())),
            "auto_orient": auto_orient,
            "circular": circular,
            "genetic_code": genetic_code,
            "accuracy": accuracy,
            "protein_aligner": protein_aligner,
            "scale_mode": scale_mode,
            "core_size": core_size,
            "core_ids": {
                seg_tag: sr.summary_report.get("core_ids")
                for seg_tag, sr in segment_results.items()
            },
            "overlap_mode": overlap_mode,
            "priority_genes": list(priority_genes or []),
            "block_mode": block_mode,
            "flipped_records": [rid for rid, tf in all_transforms.items() if tf.flipped],
            "rotated_records": {
                rid: tf.rotation_offset
                for rid, tf in all_transforms.items()
                if tf.rotation_offset != 0
            },
            "rearranged_records": sorted(
                {
                    rid
                    for sr in segment_results.values()
                    for rid in (sr.summary_report.get("rearranged_records") or [])
                }
            ),
        },
        qc_records=all_qc,
        transforms=all_transforms,
        preprocessed_records=all_preprocessed,
        segment_results=segment_results,
    )


def align_file(
    input_file: Union[str, Path],
    output_prefix: Optional[Union[str, Path]] = None,
    gff_file: Optional[Union[str, Path]] = None,
    reference_id: Optional[str] = None,
    threads: int = 4,
    genetic_code: int = 1,
    overlap_mode: str = "nucleotide",
    priority_genes: Optional[List[str]] = None,
    mafft_bin: str = "mafft",
    algorithm: str = "auto",
    skip_failed_liftover: bool = False,
    per_seq_annotations: bool = False,
    ungapped_genbank: bool = False,
    boundary_engine: str = "auto",
    refine_boundaries: bool = False,
    frameshift_backend: str = "builtin",
    miniprot_bin: Optional[str] = None,
    macse_bin: str = "macse",
    qc_tsv: Optional[Union[str, Path]] = None,
    auto_orient: bool = False,
    circular: bool = False,
    segmented: bool = False,
    blocks_tsv: Optional[Union[str, Path]] = None,
    blocks_bed: Optional[Union[str, Path]] = None,
    partitions: Optional[Union[str, Path]] = None,
    per_gene_dir: Optional[Union[str, Path]] = None,
    strip_stops: bool = False,
    manifest: Optional[Union[str, Path]] = None,
    accuracy: str = "default",
    protein_aligner: str = "mafft",
    famsa_bin: str = "famsa",
    scale_mode: bool = False,
    core_size: int = 100,
    block_mode: str = "reference",
) -> AlignmentResult:
    """
    Aligns genomes from a GenBank or FASTA file and optionally writes outputs.
    """
    records, _ = load_input_records(
        input_file=input_file,
        gff_file=gff_file,
        reference_id=reference_id,
        segmented=segmented,
        circular=circular,
    )
    ref_list = resolve_reference_records(records, reference_id=reference_id, segmented=segmented)

    result = align_genomes(
        records=records,
        reference=ref_list if segmented else (ref_list[0] if ref_list else None),
        threads=threads,
        genetic_code=genetic_code,
        overlap_mode=overlap_mode,
        priority_genes=priority_genes,
        mafft_bin=mafft_bin,
        algorithm=algorithm,
        skip_failed_liftover=skip_failed_liftover,
        require_annotated_reference=bool(gff_file),
        boundary_engine=boundary_engine,
        refine_boundaries=refine_boundaries,
        frameshift_backend=frameshift_backend,
        miniprot_bin=miniprot_bin,
        macse_bin=macse_bin,
        auto_orient=auto_orient,
        circular=circular,
        segmented=segmented,
        accuracy=accuracy,
        protein_aligner=protein_aligner,
        famsa_bin=famsa_bin,
        scale_mode=scale_mode,
        core_size=core_size,
        block_mode=block_mode,
    )

    in_paths: List[Union[str, Path]] = [input_file]
    if gff_file is not None:
        in_paths.append(gff_file)

    extra_bins = {
        "miniprot": miniprot_bin,
        "macse": macse_bin,
        "famsa": famsa_bin,
    }

    if output_prefix:
        write_alignment_outputs(
            result=result,
            input_records=records,
            output_prefix=output_prefix,
            per_seq_annotations=per_seq_annotations,
            ungapped_genbank=ungapped_genbank,
            qc_tsv=qc_tsv,
            blocks_tsv=blocks_tsv,
            blocks_bed=blocks_bed,
            partitions=partitions,
            per_gene_dir=per_gene_dir,
            strip_stops=strip_stops,
            genetic_code=genetic_code,
            algorithm=algorithm,
            accuracy=accuracy,
            protein_aligner=protein_aligner,
            famsa_bin=famsa_bin,
            threads=threads,
            manifest=manifest,
            mafft_bin=mafft_bin,
            input_paths=in_paths,
            extra_tool_bins=extra_bins,
        )
    elif qc_tsv is not None:
        write_qc_tsv(result.qc_records, qc_tsv)

    return result


__all__ = [
    "__version__",
    "ViralRecord",
    "FeatureSpan",
    "GenomeBlock",
    "AlignedBlock",
    "AlignmentResult",
    "TransformRecord",
    "ExternalToolError",
    "LiftoverError",
    "PairwiseLiftover",
    "GenomePartitioner",
    "BLOCKS_TSV_COLUMNS",
    "QC_TSV_COLUMNS",
    "align_block",
    "align_genomes",
    "align_file",
    "assign_segments",
    "auto_orient_records",
    "blocks_to_table",
    "find_miniprot",
    "liftover_features",
    "load_input_records",
    "parse_miniprot_gff3",
    "refine_block_boundaries_pass2",
    "resolve_reference_records",
    "reverse_complement",
    "rotate_circular_records",
    "rotate_record",
    "run_miniprot_boundary_transfer",
    "select_core_record_ids",
    "transform_record_rc",
    "untransform_sequence",
    "validate_alignment",
    "write_alignment_outputs",
    "parse_genbank",
    "parse_fasta",
    "parse_gff3",
    "write_blocks_bed",
    "write_blocks_tsv",
    "write_fasta",
    "write_genbank",
    "write_geneious",
    "write_gff3",
    "write_manifest_json",
    "write_nexus_partitions",
    "write_per_gene_msas",
    "write_qc_tsv",
    "stitch_alignment",
]
