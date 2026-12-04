# Smart-Align: Codon-Aware Partitioned Viral Genome Multiple Sequence Aligner

[![CI](https://github.com/jsede/smart-align/actions/workflows/ci.yml/badge.svg)](https://github.com/jsede/smart-align/actions/workflows/ci.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

**Smart-Align** is a codon-aware, synteny-partitioned multiple sequence aligner engineered specifically for multi-gene viral genomes. It partitions viral cohorts into coding (`CDS`, `CDS_OVERLAP`) and non-coding (`5'UTR`, `INTERGENIC`, `3'UTR`) blocks, aligns coding blocks in their biological reading frames via amino acid translation and back-translation, and stitches the full-genome alignment together under a **100% lossless round-trip invariant**.

Unlike reference-projection tools (e.g., Nextclade / Nextalign) that discard insertions relative to a single reference, Smart-Align builds a **true multiple sequence alignment (MSA)** while eliminating manual block slicing and `"concatenation"` artifacts in downstream tools such as Geneious Prime, IQ-TREE, RAxML, HyPhy, and PAML.

---

## Smart-Align vs. MAFFT / Nextalign / MACSE

Smart-Align **orchestrates** MAFFT (and optionally `miniprot`, `FAMSA`, `MACSE`, and `mash`) rather than replacing MAFFT's alignment heuristics. The table below summarizes where Smart-Align fits alongside standard viral alignment tools:

| Capability / Workflow | **Smart-Align** | **MAFFT** (nucleotide) | **Nextalign / Nextclade** | **MACSE v2** |
|---|---|---|---|---|
| **Primary Output** | Full-genome **true MSA** (FASTA, `.geneious`, `.gbk`, `.gff3`, `.ungapped.gff3`) + per-gene codon MSAs | Full-genome nucleotide MSA (FASTA) | Reference-projected CDS + nucleotide alignment (**drops non-ref insertions** in aligned coordinates) | Single-CDS frameshift-aware codon MSA |
| **Codon-Frame Integrity** | **Yes** — partitions CDS / `CDS_OVERLAP` / UTR / intergenic; aligns CDS via AA back-translation (`StopCol`, `-1`/`+1` PRF) | **No** — nucleotide alignment inserts 1–2 nt gaps inside CDS, shattering reading frames | **Yes (per-CDS)** — codon-aware relative to a single reference | **Yes (single locus)** — $O(N^2 L^2)$ DNA/AA DP per CDS |
| **Multi-Gene / Spliced / Overlapping ORFs** | **Yes** — GenBank/GFF3 `join(...)`, cumulative phase, `-1`/`+1` PRF, `--overlap-mode primary`, `--block-mode union` | **No** — unaware of ORFs or overlaps | **Partial** — single-reference gene map; no `union` accessory discovery | **No** — requires manually sliced single-CDS inputs |
| **Frameshift Indel Handling** | **Yes** — 4-case engine (`BOUNDARY_TRIMMED`, `PREMATURE_STOP`, `FRAMESHIFT_REPAIRED`, `ABSENT`/`DEGRADED`) + built-in 3-frame DP or optional `--frameshift-backend macse` | **No** | **Yes** — flags/masks frameshifts relative to reference | **Yes** — native frameshift-aware alignment |
| **Lossless Round-Trip & Provenance** | **100% invariant** (`ungap(aligned) == raw` + inverse transform check), `--qc-tsv`, `--manifest`, `smart-align validate` | **Yes** (FASTA only; no QC/validation) | **No** — insertions relative to reference are omitted from reference-coordinate output | Inserts `!` / swaps stop symbols unless exported/cleaned |
| **When to Choose** | Multi-gene viral genomes for IQ-TREE/RAxML (`--partitions`), HyPhy/PAML (`--per-gene-dir --strip-stops`), or Geneious | Unannotated genomes, non-coding loci, or fast rough nucleotide MSAs | Rapid clade assignment, QC, or mutation calling against an established reference | Deep *de novo* single-CDS frameshift-aware alignment on small cohorts |

---

## Core Scientific Capabilities (v2)

1. **100% Lossless Round-Trip Invariant**
   - Stripping `-` gaps from any stitched alignment is verified byte-for-byte against the input nucleotide sequence (`ungap(aligned) == original`).
   - When `--auto-orient` (reverse-complement) or `--circular` (origin rotation) is active, dual verification confirms that applying the inverse transform logged in `--manifest` reproduces every raw input nucleotide sequence bit-for-bit.
2. **100% Codon-Column Integrity**
   - Inside every intact `CDS` block and prioritized `CDS_OVERLAP` block, codon positions 1, 2, and 3 align column-for-column (`smart-align validate` verifies this independently).
   - Supports cumulative reading-phase tracking across spliced/joined `CDS` features and `-1` / `+1` programmed ribosomal frameshift (PRF) slippage junctions (e.g., *Arteriviridae* / *Coronaviridae* `ORF1ab`) on both `+` and `-` strands.
   - Supports **27 NCBI genetic code tables** (`1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 15, 16, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33`; default `1`).
3. **3-Tier Boundary Anchoring Hierarchy & Pass-2 Refinement**
   - **Tier 1 (Own Orthologous CDS):** Anchors each genome's block boundaries directly to its own annotated CDS matched by coordinate overlap with the lifted reference CDS (invariant to naming differences such as `S` vs. `spike glycoprotein CDS`).
   - **Tier 2 (Optional Protein-Level Transfer via `miniprot`):** Uses `miniprot` when available (or explicitly requested via `--boundary-engine miniprot`) to transfer CDS boundaries across divergent cohorts.
   - **Tier 3 (Codon-Snapped Nucleotide Liftover):** Snaps lifted nucleotide coordinates to the nearest in-frame start/stop codons within a bounded search window. Failed liftover fails loudly unless `--skip-failed-liftover` is specified.
   - **Pass-2 Refinement (`--refine-boundaries`):** Re-derives 3' block boundaries from the aligned stop-codon column of the initial codon MSA and re-aligns shifted blocks.
4. **Terminal Stop-Column Enforcement**
   - Strips terminal stop codons prior to protein MSA and re-appends them as a dedicated, forced-aligned final stop-codon column (`StopCol`), preventing C-terminal length differences from causing stop codons to drift into internal columns.
5. **4-Case Frameshift-Aware CDS Engine & Per-Sequence QC (`--qc-tsv`)**
   - Classifies coding anomalies explicitly rather than blindly ejecting sequences to nucleotide alignment:
     1. **Boundary overrun (`BOUNDARY_TRIMMED`)**: trims trailing overrun bases at the true in-frame stop.
     2. **Genuine premature stop (`PREMATURE_STOP`)**: preserves codon alignment (masking internal stops as `X` during protein MSA).
     3. **True indel frameshift (`FRAMESHIFT_REPAIRED`)**: repairs frame using Smart-Align's built-in frameshift-aware aligner or optional MACSE v2 (`--frameshift-backend macse`).
     4. **Absent or degraded gene (`ABSENT` / `DEGRADED`)**: aligns at the nucleotide level and flags the record explicitly.
   - Writes a 25-column per-`(record, block)` QC TSV (`--qc-tsv`) with completeness, internal stops, frameshift counts, `% N`, liftover identity, boundary deltas, outlier flags, and transform metadata.
6. **Virosphere Generalization (`strand == -1`, `--auto-orient`, `--circular`, `--segmented`)**
   - **Minus-Strand CDS:** Extracts, reverse-complements, applies minus-strand cumulative phase/start/stop logic, codon-aligns, and reverse-complements back before stitching.
   - **`--auto-orient`:** Detects and reverse-complements oppositely oriented contigs/assemblies against the reference, transforms accompanying annotations consistently, and logs flipped IDs in `--qc-tsv` and `--manifest`.
   - **`--circular`:** Rotates circular genomes and shifts feature coordinates modulo genome length (preserving origin-wrapped `join(...)` features) to align with the reference origin.
   - **`--segmented`:** Clusters multi-segment FASTA/GenBank inputs to reference segments by k-mer/MAFFT similarity and runs the full pipeline per segment.
7. **Union Block Architecture (`--block-mode {reference,union}`)**
   - `reference` (default) partitions strictly along the selected reference's synteny.
   - `union` discovers orthologous CDS clusters across *all* annotated input genomes, cleanly capturing lineage-specific accessory ORFs (e.g., coronavirus `ORFx`) even when absent from the chosen reference genome.
8. **Dual-Coding Overlaps (`--overlap-mode`, `--priority-genes`)**
   - `--overlap-mode primary` routes `CDS_OVERLAP` blocks to the codon aligner in the priority gene's frame (configured via `--priority-genes`, defaulting to the longest/most conserved overlapping CDS) so triplet gaps preserve reading frame across both genes.
9. **Large-Cohort Scaling & Presets (`--scale-mode`, `--accuracy`, `--protein-aligner`)**
   - `--accuracy {fast,default,high}` maps to MAFFT `FFT-NS-2` (`--retree 2`), `--auto`, and `L-INS-i` (`--localpair --maxiterate 1000`), with optional `--protein-aligner {mafft,famsa}`.
   - `--scale-mode` (with `--core-size`, default `100`) selects a diverse core via `mash` (if installed) or fast canonical k-mer farthest-first clustering, builds a high-accuracy core MSA, and places remaining sequences via `mafft --add --keeplength --mapout` while reconstructing insertions losslessly.
   - Largest-first parallel block scheduling with proportional `mafft --thread k` allocation and $O(N \cdot L)$ exact pairwise identity reporting in `--report`.
10. **Built-In Validator & Provenance (`smart-align validate`, `--manifest`)**
    - `smart-align validate` verifies uniform alignment length, lossless reconstruction, and per-block / overall codon-column phase consistency against configurable `--min-codon-consistency` thresholds.
    - `--manifest` writes a JSON provenance record capturing Smart-Align and external tool versions, CLI arguments, reference IDs, block tables, orientation/rotation transforms, QC summaries, and SHA-256 input/output checksums.

---

## Requirements & Installation

### 1. Required Prerequisites
- **Python:** `>= 3.10` (pure Python standard library at runtime; zero required third-party Python runtime packages)
- **MAFFT (`>= 7.490` recommended/tested):** required on `PATH` (or passed via `--mafft-path`) for nucleotide/protein MSAs, pairwise liftover, and `--scale-mode` placement:
  ```bash
  # macOS (Homebrew)
  brew install mafft

  # Ubuntu / Debian
  sudo apt-get update && sudo apt-get install -y mafft

  # Conda / Bioconda
  conda install -c bioconda "mafft>=7.490"
  ```

### 2. Optional Accelerators & Downstream Tools
Smart-Align works out of the box with only Python and `mafft`. Optional external tools accelerate or specialize specific stages (or run downstream phylogenetic analyses):

```bash
# Optional Smart-Align backends / accelerators (Bioconda)
conda install -c bioconda miniprot famsa macse mash

# Alternative macOS / Ubuntu installs where packaged
brew install brewsci/bio/famsa mash        # macOS
sudo apt-get install -y mash               # Ubuntu / Debian

# Optional downstream phylogenetic / selection tools used in examples
conda install -c bioconda iqtree hyphy
```

*(See [Optional External Tools & Built-in Fallbacks](#optional-external-tools--built-in-fallbacks) for exact behavior when any optional binary is omitted.)*

### 3. Install Smart-Align
```bash
git clone https://github.com/jsede/smart-align.git
cd smart-align

# Standard user installation
pip install .

# Or editable installation for local development
pip install -e .
```

For development, linting, and running the test suite (installs `pytest>=7.0`, `ruff>=0.4`, `biopython>=1.80`):
```bash
pip install -e ".[dev]"
```

---

## Quick Start

### Runnable Examples (Shipped in `examples/public/`)

```bash
# 1. Multi-record GenBank cohort (WPDV) with QC report and built-in validation
smart-align examples/public/WPDV.gb -o wpdv_aligned -t 8 --report \
  --qc-tsv wpdv_qc.tsv --manifest wpdv_manifest.json
smart-align validate wpdv_aligned.fasta --raw examples/public/WPDV.gb \
  --manifest wpdv_manifest.json --qc-tsv wpdv_qc.tsv

# 2. FASTA + GFF3 cohort (Nobecovirus) using union block mode (captures accessory ORFs absent from reference)
smart-align examples/public/Nobeco.fasta \
  --gff examples/public/Nobeco.gff \
  -r OK067319 \
  --block-mode union -o nobeco_union -t 8 \
  --qc-tsv nobeco_qc.tsv --manifest nobeco_manifest.json
```

### Expected Quick Start Output (`examples/public/WPDV.gb`)

Running example #1 above produces the following terminal output:

```text
=== Smart-Align v0.1.0 ===
Input:         examples/public/WPDV.gb
Output prefix: wpdv_aligned
MAFFT binary:  /opt/homebrew/bin/mafft
Algorithm:     auto
Threads:       8
Genetic code:  1
Overlap mode:  nucleotide
Loaded 11 viral genome records.
Selected reference genome: MN508192 (13339 bp, 7 CDS features)
Partitioned into 15 blocks (7 coding CDS blocks [0 overlap], 8 non-coding blocks).
Lossless check passed: 100% of sequences match input nucleotide content.
Final aligned length: 13583 bp

Alignment completed successfully in 24.76s!
  • Geneious Archive:  wpdv_aligned.geneious  (1-click import into Geneious Prime with alignment + CDS & block tracks)
  • Aligned FASTA:     wpdv_aligned.fasta
  • Aligned GFF3:    wpdv_aligned.gff3  (gapped alignment coordinates)
  • Ungapped GFF3:   wpdv_aligned.ungapped.gff3  (ungapped sequence coordinates)
  • Aligned GenBank:   wpdv_aligned.gbk
  • Per-Sequence QC:   wpdv_qc.tsv
  • Run Manifest:      wpdv_manifest.json

--- Syntenic Block QC Report ---
Block Name                             Type         Ref Span       Frame  Aln Len  NT Id%   Notes
-------------------------------------------------------------------------------------------------------------
5UTR                                   NON_CODING   1..649         -      660        86.4%  Nuc MSA
CDS_RdRp1ab_part1_649_6664             CDS          650..6664      +1     6086       78.2%  Codon MSA [StopCol]
OVERLAP_RdRp1ab_RdRp1a_6664_6688       NON_CODING   6665..6688     -      96         78.5%  Nuc MSA
CDS_RdRp1ab_part2_6688_10754           CDS          6689..10754    +2     4066       82.1%  Codon MSA
OVERLAP_RdRp1ab_GP2_10754_10899        NON_CODING   10755..10899   -      145        78.4%  Nuc MSA
CDS_GP2_10899_11236                    CDS          10900..11236   +2     349        68.4%  Codon MSA
OVERLAP_GP2_GP3_11236_11375            NON_CODING   11237..11375   -      139        84.4%  Nuc MSA
CDS_GP3_11375_11769                    CDS          11376..11769   +2     397        73.1%  Codon MSA
OVERLAP_GP3_GP4_11769_11887            NON_CODING   11770..11887   -      118        81.9%  Nuc MSA
CDS_GP4_11887_12485                    CDS          11888..12485   +2     604        75.4%  Codon MSA; Degraded:NC_026811,JN116253
OVERLAP_GP4_M_12485_12549              NON_CODING   12486..12549   -      112        95.8%  Nuc MSA
CDS_M_12549_12858                      CDS          12550..12858   +2     309        79.6%  Codon MSA
OVERLAP_M_N_12858_13028                NON_CODING   12859..13028   -      170        84.5%  Nuc MSA
CDS_N_13028_13239                      CDS          13029..13239   +3     217        81.4%  Codon MSA [StopCol]
3UTR                                   NON_CODING   13240..13339   -      115        93.1%  Nuc MSA
```

Validation output:

```text
=== Smart-Align Validation Report ===
Alignment:       wpdv_aligned.fasta
Sequences:       11
Aligned length:  13583 bp
Uniform length:  PASS
Lossless check:  PASS
Threshold:       100.00%
Overall codon %: 100.00%

Block Name                               Cols  Consistent%  Status  Discordant
--------------------------------------------------------------------------------------------
CDS_RdRp1ab_part1_649_6664               6086      100.00%  PASS    
CDS_RdRp1ab_part2_6688_10754             4066      100.00%  PASS    
CDS_GP2_10899_11236                       349      100.00%  PASS    
CDS_GP3_11375_11769                       397      100.00%  PASS    
CDS_GP4_11887_12485                       604      100.00%  PASS    
CDS_M_12549_12858                         309      100.00%  PASS    
CDS_N_13028_13239                         211      100.00%  PASS    

Overall validation: PASS
```

### Illustrative Workflow Templates (Replace with Your Own Input Files)

The following commands illustrate `--segmented` and `--circular` flags using placeholder filenames (`segmented_cohort.gb` and `circovirus_cohort.gb` are not shipped in `examples/public/`):

```bash
# Multi-segment / ambisense cohort with mixed-orientation contigs
smart-align segmented_cohort.gb -o seg_aligned --segmented --auto-orient -t 8

# Circular genome cohort rotated to the reference origin
smart-align circovirus_cohort.gb -o circo_aligned --circular --auto-orient -t 8
```

### Standard Output Files (`-o <prefix>`)
| File | Description |
|---|---|
| `<prefix>.geneious` | Native Geneious Prime alignment archive (`.geneious` XML inside ZIP) with projected annotations and consensus `Smart-Align: Codon MSA` / `Smart-Align: Nucleotide MSA` block tracks. |
| `<prefix>.fasta` | Aligned multi-FASTA. |
| `<prefix>.gbk` | Aligned multi-record GenBank flatfile with projected coordinates (or ungapped coordinates with `--ungapped-genbank`). |
| `<prefix>.gff3` | Alignment-coordinate (gapped) GFF3 feature track. |
| `<prefix>.ungapped.gff3` | Ungapped sequence-coordinate GFF3 feature track (after any `--auto-orient` / `--circular` preprocessing). |

---

## Downstream Phylogenetics & Tooling Workflows

### 1. IQ-TREE / RAxML Partitioned Phylogenetics (`--partitions`, `--blocks-bed`, `--blocks-tsv`)
Export a complete, disjoint 1-based NEXUS `SETS` block containing separate `charset`s for codon positions 1, 2, and 3 (`_pos1`, `_pos2`, `_pos3`) of every coding block, Case-4 insertion columns (`_ins`), and non-coding blocks (`5UTR`, `INTERGENIC`, `3UTR`, `OVERLAP_*`), along with BED6+3 (`--blocks-bed`) and 16-column coordinate metadata (`--blocks-tsv`):

```bash
smart-align examples/public/WPDV.gb -o wpdv_aligned -t 8 \
  --overlap-mode primary \
  --partitions wpdv_partitions.nex \
  --blocks-tsv wpdv_blocks.tsv \
  --blocks-bed wpdv_blocks.bed
```

Then pass the alignment and partition file to an external phylogenetic tool such as IQ-TREE2 (must be installed separately):

```bash
# Illustrative external IQ-TREE2 command
iqtree2 -s wpdv_aligned.fasta -p wpdv_partitions.nex -m MFP+MERGE -B 1000 -T AUTO
```

### 2. HyPhy / PAML Selection & dN/dS Analysis (`--per-gene-dir`, `--strip-stops`)
Generate a full-length, in-frame codon nucleotide MSA (`<gene>.fasta`) and matching amino acid MSA (`<gene>.aa.fasta`) for every CDS gene cluster—spanning any internal `CDS_OVERLAP` boundaries and re-aligned in that gene's own reading frame. Add `--strip-stops` to remove terminal stop codons and trailing all-gap codon columns for HyPhy/codeml compatibility:

```bash
smart-align examples/public/WPDV.gb -o wpdv_aligned -t 8 \
  --per-gene-dir wpdv_per_gene --strip-stops
```

Then run HyPhy (must be installed separately) with your gene tree (`gene_tree.nwk` is user-supplied):

```bash
# Illustrative external HyPhy command (requires user-supplied gene_tree.nwk)
hyphy meme --alignment wpdv_per_gene/RdRp1ab.fasta --tree gene_tree.nwk
```

### 3. Geneious Prime Import & Inspection
Drag-and-drop **`<prefix>.geneious`** into Geneious Prime (or **File -> Import -> From File...**):
- Opens directly as a single **Multiple Sequence Alignment** with all `-` gaps intact and zero `"concatenation"` labels.
- Carries per-sequence `CDS`, `gene`, `UTR`, and `join(...)` features plus consensus tracks (`Smart-Align: Codon MSA`, `Smart-Align: Nucleotide MSA`) annotating frame, strand, and any frameshift-repaired / fallback blocks.
- Per-sequence Smart-Align block annotations are omitted by default to avoid $N \times \text{blocks}$ clutter; pass **`--per-seq-annotations`** to include them when needed.
- Standard `.gbk` (or `--ungapped-genbank`) and `.gff3` / `.ungapped.gff3` tracks are written alongside `.geneious` for interoperability.

### 4. Validation & Reproducibility Auditing (`smart-align validate`, `--qc-tsv`, `--manifest`)
Run `smart-align validate` in CI or downstream pipelines to enforce lossless reconstruction and codon-column phase consistency:

```bash
# Produce alignment + metadata (auto-selected reference)
smart-align examples/public/Nobeco.fasta \
  --gff examples/public/Nobeco.gff \
  -o nobeco_aligned -t 8 \
  --qc-tsv nobeco_qc.tsv \
  --blocks-tsv nobeco_blocks.tsv \
  --manifest nobeco_manifest.json

# Validate with strict 100% codon-column consistency (exits non-zero on failure)
smart-align validate nobeco_aligned.fasta \
  --raw examples/public/Nobeco.fasta \
  --gff examples/public/Nobeco.gff \
  --manifest nobeco_manifest.json \
  --qc-tsv nobeco_qc.tsv \
  --min-codon-consistency 100.0

# Machine-readable JSON report directly from a .geneious archive
smart-align validate nobeco_aligned.geneious --json
```

---

## Optional External Tools & Built-in Fallbacks

Smart-Align requires only `mafft` (`>= 7.490` recommended/tested). Optional bioinformatics binaries accelerate or specialize specific stages when installed, with well-defined automatic or built-in fallbacks:

| Tool | CLI Flags | Behavior When Installed | Fallback / Missing-Binary Behavior |
|---|---|---|---|
| **`miniprot`** | `--boundary-engine {auto,liftover,miniprot}` (default: `auto`)<br>`--miniprot-path PATH` | Used in Tier 2 (`--boundary-engine auto` or `miniprot`) to transfer protein-level CDS boundaries for unannotated/divergent records. | **`auto`**: silently skips Tier 2 and falls back to Tier-3 codon-snapped nt liftover (unless `--miniprot-path` is explicitly given and missing, which raises an error).<br>**`miniprot`**: exits with a clear missing-binary error if `miniprot` is not found.<br>**`liftover`**: disables `miniprot` even if installed. |
| **`MACSE v2`** | `--frameshift-backend {builtin,macse}` (default: `builtin`)<br>`--macse-path PATH` (default: `macse`) | Invokes `macse -prog alignSequences` when `--frameshift-backend macse` is selected to repair Case-3 true indel frameshifts. | **`builtin`** (default): uses Smart-Align's built-in frameshift-aware protein-nucleotide dynamic-programming aligner.<br>**`macse`**: exits with a clear missing-binary error if `macse` is not found/executable. |
| **`FAMSA`** | `--protein-aligner {mafft,famsa}` (default: `mafft`)<br>`--famsa-path PATH` | Uses FAMSA (`-t <threads>`) to align translated CDS proteins when `--protein-aligner famsa` is selected. | **`mafft`** (default): aligns CDS translations via `mafft --amino`.<br>**`famsa`**: exits with a clear missing-binary error if `famsa` is not found/executable. |
| **`mash`** | Automatic when `--scale-mode` is enabled | Computes pairwise k-mer sketch distances (`mash sketch` + `mash dist`) for farthest-first core sequence selection in `--scale-mode`. | Transparently falls back to Smart-Align's pure-Python canonical k-mer Jaccard farthest-first clustering with zero extra configuration. |

---

## Scope & Known Limitations

1. **Macro-Synteny Assumption & Non-Collinear / Rearranged Genomes (`NON_COLLINEAR`):**
   - Smart-Align is designed for **collinear (macro-syntenic)** viral cohorts (plus origin-shifted circular genomes via `--circular`, reverse-complemented contigs via `--auto-orient`, and multi-segment genomes via `--segmented`).
   - Genomes carrying large inversions, translocations, or multi-gene deletions (`>= 100 nt`, and most `24–75 nt` inversions above ~55% reverse-complement identity) are flagged `NON_COLLINEAR` in `--qc-tsv` and `--manifest` (`rearranged_records`) rather than silently corrupting the alignment, and `smart-align validate --raw ...` exits non-zero.
   - **Sub-gene `<100 nt` micro-inversion noise floor:** Very short sub-gene inversions (`< 24 nt` internal inversions, or `<= 60 nt` inversions at `<= 53–54%` true reverse-complement identity near hypervariable viral indel noise floors) may not trigger `NON_COLLINEAR`. Conversely, forcing an extreme outgroup reference in `--block-mode union` across highly divergent accessory loci can occasionally trigger conservative short-window `NON_COLLINEAR` flags during `smart-align validate --manifest --qc-tsv`; selecting a representative central reference avoids these edge-case flags.
2. **`--block-mode union` Unannotated Edge Accessories:**
   - Inter-core unannotated `union` accessory insertions/inversions are detected when carrier genomes retain flanking core gene annotations. If a carrier has **zero annotations** or carries an unannotated accessory at a **genome edge lacking a trailing core anchor**, adjacent CDS boundaries may absorb or truncate it (flagged `DEGRADED` / `PREMATURE_STOP` and caught by `smart-align validate`).
3. **Genetic Codes, Paramyxovirus RNA Editing & Stop-Codon Readthrough:**
   - Supports **27 NCBI genetic code tables** (`1–6, 9–16, 21–33`; unsupported IDs raise `ValueError`). All records in a single run share one `-g` table.
   - **Paramyxovirus-style unsplit co-transcriptional RNA editing:** Unsplit non-mod-3 genomic CDS features do not have pseudo-templated `G` nucleotides computationally inserted; `--per-gene-dir` cleanly trims trailing non-mod-3 remainders for HyPhy/PAML codon compatibility, while whole-genome raw `smart-align validate` flags the unsplit frameshift unless `--qc-tsv` and `--manifest` are supplied.
   - **Selenocysteine / stop-codon readthrough:** Internal in-frame stop codons (e.g., `UGA` readthrough) are classified as `PREMATURE_STOP` and masked as `X` during protein MSA while preserving exact original nucleotides.
4. **Validating Repaired / Degraded Cohorts (`smart-align validate`):**
   - Always pass `--qc-tsv` and `--manifest` (plus `--blocks-tsv` when generated) to `smart-align validate` when validating cohorts containing ONT homopolymer frameshift repairs (`FRAMESHIFT_REPAIRED`), non-mod-3 `N`-runs, `DEGRADED` / `ABSENT` genes, or unsplit RNA-editing features so the validator accounts for documented QC records.
5. **Memory, Scale & Short-Fragment / External-Tool Bounds:**
   - Standard mode aligns full blocks in memory via MAFFT. For large cohorts (`> 100` genomes), enable `--scale-mode` (tuning `--core-size`, default `100`) and `--accuracy fast` (or `--protein-aligner famsa`) to avoid $O(N^2)$ protein/nucleotide MSA bottlenecks. `-t/--threads` acts as a total parallel thread budget distributed proportionally across blocks.
   - Multi-segment clustering (`--segmented`) uses 11-mer / 5-aa anchored `2.5 kb` sliced MAFFT for segments `> 10 kb`; short contigs `< 250 nt` at `< 74%` nucleotide identity lacking 11-mer/5-aa seeds inside `> 10 kb` segments only probe 5'/mid/3' `2.5 kb` windows rather than tiling the full segment.
   - `mafft` is strictly required for standard alignment and segmented clustering; without `mafft` (or on artificial low-complexity `8`-/12-/22-codon synthetic vocabularies), k-mer heuristics alone can merge unrelated sequences. Optional external tools (`miniprot`, `famsa`, `macse`, `iqtree2`/`iqtree3`, `hyphy`) are not bundled and must be installed separately when explicitly selected.

---

## Complete CLI Reference

### `smart-align` (Alignment Command)

```text
usage: smart-align [-h] -o OUTPUT_PREFIX [--gff GFF] [-r REFERENCE]
                   [-t THREADS] [-g GENETIC_CODE]
                   [--algorithm {auto,localpair,genafpair}]
                   [--overlap-mode {nucleotide,primary}]
                   [--priority-genes PRIORITY_GENES] [--mafft-path MAFFT_PATH]
                   [--boundary-engine {auto,liftover,miniprot}]
                   [--miniprot-path MINIPROT_PATH] [--refine-boundaries]
                   [--frameshift-backend {builtin,macse}]
                   [--macse-path MACSE_PATH] [--qc-tsv QC_TSV]
                   [--blocks-tsv BLOCKS_TSV] [--blocks-bed BLOCKS_BED]
                   [--partitions PARTITIONS] [--per-gene-dir PER_GENE_DIR]
                   [--strip-stops] [--accuracy {fast,default,high}]
                   [--protein-aligner {mafft,famsa}] [--famsa-path FAMSA_PATH]
                   [--scale-mode] [--core-size CORE_SIZE]
                   [--manifest MANIFEST] [--auto-orient] [--circular]
                   [--segmented] [--block-mode {reference,union}]
                   [--skip-failed-liftover] [--per-seq-annotations]
                   [--ungapped-genbank] [--report] [-v]
                   input
```

| Argument / Flag | Choices / Type | Default | Description |
|---|---|---|---|
| `input` | positional path | required | Input viral genome file (`.gb`, `.gbk`, `.fasta`, `.fa`). |
| `-h`, `--help` | flag | — | Show help message and exit (includes `smart-align validate` subcommand usage). |
| `-o`, `--output-prefix` | path prefix | required | Output file prefix (generates `.geneious`, `.fasta`, `.gbk`, `.gff3`, `.ungapped.gff3`). |
| `--gff` | path | `None` | Optional GFF3 annotation file (used when input is FASTA). |
| `-r`, `--reference` | string | auto | Reference accession/ID to use as synteny template (comma-separated for `--segmented`). |
| `-t`, `--threads` | int | `4` | Number of parallel workers. |
| `-g`, `--genetic-code` | int | `1` | NCBI genetic code table (`1–6, 9–16, 21–33`). |
| `--algorithm` | `{auto,localpair,genafpair}` | `auto` | MAFFT alignment strategy. |
| `--overlap-mode` | `{nucleotide,primary}` | `nucleotide` | Strategy for dual-coding overlaps. |
| `--priority-genes` | comma-separated str | `None` | Gene names to prioritize for primary frame in overlaps (e.g. `'RdRp,GP2'`). |
| `--mafft-path` | path | auto-detect | Explicit path to `mafft` binary. |
| `--boundary-engine` | `{auto,liftover,miniprot}` | `auto` | Boundary resolution tier engine. |
| `--miniprot-path` | path | auto-detect | Explicit path to `miniprot` binary. |
| `--refine-boundaries` | flag | `False` | Run Pass-2 stop-column boundary refinement and re-align shifted blocks. |
| `--frameshift-backend` | `{builtin,macse}` | `builtin` | Frameshift repair engine for true indel frameshifts. |
| `--macse-path` | path | `macse` | Explicit path to `macse` binary. |
| `--qc-tsv` | path | `None` | Optional output path for per-sequence coding QC TSV (25 columns). |
| `--blocks-tsv` | path | `None` | Optional output path for aligned block coordinates TSV (16 columns). |
| `--blocks-bed` | path | `None` | Optional output path for 0-based reference block BED (BED6+3). |
| `--partitions` | path | `None` | Optional output path for IQ-TREE/RAxML NEXUS `SETS` partition file. |
| `--per-gene-dir` | dir path | `None` | Optional output directory for per-gene codon NT (`<gene>.fasta`) and AA (`<gene>.aa.fasta`) MSAs. |
| `--strip-stops` | flag | `False` | Strip terminal stop codons from `--per-gene-dir` alignments (HyPhy/PAML ready). |
| `--accuracy` | `{fast,default,high}` | `default` | Alignment speed/accuracy preset: `fast` (`FFT-NS-2`), `default` (`--auto`), `high` (`L-INS-i`). |
| `--protein-aligner` | `{mafft,famsa}` | `mafft` | Protein alignment backend for CDS codon blocks. |
| `--famsa-path` | path | `None` (`famsa`) | Explicit path to `famsa` binary. |
| `--scale-mode` | flag | `False` | Enable large-cohort scaling via diverse core MSA + `mafft --add --keeplength`. |
| `--core-size` | int | `100` | Maximum number of diverse core sequences in `--scale-mode`. |
| `--manifest` | path | `None` | Optional output path for JSON reproducibility manifest. |
| `--auto-orient` | flag | `False` | Detect and reverse-complement oppositely oriented contigs/genomes against the reference. |
| `--circular` | flag | `False` | Rotate circular genomes and shift annotation coordinates to match the reference origin. |
| `--segmented` | flag | `False` | Cluster multi-segment inputs by reference segment similarity and align each segment independently. |
| `--block-mode` | `{reference,union}` | `reference` | Syntenic block construction mode: `reference` (default) or `union` (include accessory ORFs absent from reference). |
| `--skip-failed-liftover` | flag | `False` | Warn and exclude records whose pairwise MAFFT liftover fails instead of aborting. |
| `--per-seq-annotations` | flag | `False` | Include per-sequence Smart-Align block annotations inside `.geneious` output. |
| `--ungapped-genbank` | flag | `False` | Write ungapped sequences and coordinates in `.gbk` output. |
| `--report` | flag | `False` | Print detailed block alignment QC report. |
| `-v`, `--version` | flag | — | Show program's version number (`smart-align 0.1.0`) and exit. |

### `smart-align validate` (Validation Subcommand)

```text
usage: smart-align validate [-h] [--raw RAW] [--gff GFF]
                            [--blocks-tsv BLOCKS_TSV]
                            [--blocks-bed BLOCKS_BED] [--manifest MANIFEST]
                            [--qc-tsv QC_TSV]
                            [--min-codon-consistency MIN_CODON_CONSISTENCY]
                            [-g GENETIC_CODE]
                            [--overlap-mode {auto,nucleotide,primary}]
                            [--priority-genes PRIORITY_GENES]
                            [--block-mode {auto,reference,union}]
                            [--segmented] [--circular] [--json]
                            alignment
```

| Argument / Flag | Choices / Type | Default | Description |
|---|---|---|---|
| `alignment` | positional path | required | Alignment file (`.fasta`, `.fa`, `.gb`, `.gbk`, `.geneious`). |
| `-h`, `--help` | flag | — | Show help message and exit. |
| `--raw` | path | `None` | Optional raw unaligned FASTA or GenBank file for lossless verification. |
| `--gff` | path | `None` | Optional GFF3 annotation file. |
| `--blocks-tsv` | path | `None` | Optional Smart-Align blocks TSV file. |
| `--blocks-bed` | path | `None` | Optional Smart-Align blocks BED file. |
| `--manifest` | path | `None` | Optional Smart-Align manifest JSON file (pass with `--qc-tsv` for repaired/degraded cohorts). |
| `--qc-tsv` | path | `None` | Optional Smart-Align per-sequence QC TSV file. |
| `--min-codon-consistency` | float | `100.0` | Minimum required codon-column consistency percentage in `[0, 100]` (exits non-zero on failure). |
| `-g`, `--genetic-code` | int | `1` | NCBI genetic code table (`1–6, 9–16, 21–33`). |
| `--overlap-mode` | `{auto,nucleotide,primary}` | `auto` | Overlap block handling when inferring blocks from raw/GFF/GBK/legacy BED. |
| `--priority-genes` | comma-separated str | `None` | Comma-separated priority gene names for `CDS_OVERLAP` validation. |
| `--block-mode` | `{auto,reference,union}` | `auto` | Block inference mode when validating without `--blocks-tsv`/`--manifest`. |
| `--segmented` | flag | `False` | Segmented alignment context. |
| `--circular` | flag | `False` | Circular genome alignment context. |
| `--json` | flag | `False` | Emit validation report as JSON. |

---

## Python API Usage

```python
from smart_align import align_file, align_genomes, parse_genbank, validate_alignment

# Align directly from file with v2 downstream outputs
result = align_file(
    input_file="examples/public/WPDV.gb",
    output_prefix="wpdv_aligned",
    threads=8,
    overlap_mode="primary",
    block_mode="union",
    qc_tsv="wpdv_qc.tsv",
    partitions="wpdv_partitions.nex",
    per_gene_dir="wpdv_per_gene",
    strip_stops=True,
    manifest="wpdv_manifest.json",
)
print(f"Aligned {len(result.records)} genomes to {result.alignment_length} bp")

# Validate programmatically
report = validate_alignment(
    alignment_path="wpdv_aligned.fasta",
    raw_path="examples/public/WPDV.gb",
    manifest_path="wpdv_manifest.json",
    qc_tsv_path="wpdv_qc.tsv",
    min_codon_consistency=100.0,
)
assert report["passed"]

# Or operate on ViralRecord objects in memory
records = parse_genbank("examples/public/WPDV.gb")
mem_result = align_genomes(records=records, reference=records[2], threads=4)
```

---

## Development, Linting & Testing

Continuous Integration (`.github/workflows/ci.yml`) runs across Python `3.10`–`3.13` on `ubuntu-latest` with `mafft` installed via `apt-get`, verifying a non-editable `pip install .` smoke test, `ruff`, and `pytest` across the full unit, regression, and end-to-end test suite:

```bash
# Lint source and tests
ruff check src tests

# Run the entire test suite (unit/regression + E2E)
pytest

# Run unit/regression tests only, or E2E Tiers 1-4 separately
pytest --ignore=tests/e2e
pytest tests/e2e

# Run milestone-scoped E2E subsets (-m m1 .. -m m5)
pytest -m m1 tests/e2e
```

---

## License

GNU General Public License v3.0 (GPL-3.0) — see [`LICENSE`](LICENSE). If you use Smart-Align in your research, see [`CITATION.cff`](CITATION.cff).
