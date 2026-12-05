# Smart-Align Virosphere Showcase Datasets

This directory contains four compact, reproducible real-world viral genome alignment showcases curated from authentic NCBI GenBank records (`rettype=gbwithparts`). Each subset demonstrates a distinct viral genome architecture—circular genomes with extensive overlapping ORFs, bidirectional circular genomes with mixed strand orientations and shifted origins, divergent multi-serotype polyprotein genomes, and multi-segment genomes with spliced and overlapping genes—while keeping repository footprint lightweight (`304 KB` total; large `.fasta`, `.gb`, `.gbk`, and `.geneious` binaries are excluded and reproducible on demand from the accession lists).

---

## Summary Comparison

| Showcase Dataset | Organism / Scope | Records (Strains) | Biological Features Tested | Primary Flags | `validate` Consistency | Frame-Breaking Indels (Smart-Align vs MAFFT) | Key QC & Transform Highlights |
|---|---|---:|---|---|---|---|---|
| `hepadnaviridae_hbv` | Hepatitis B virus (genotypes A–F + recombinants) | 18 (18) | Circular dsDNA-RT, 5 overlapping `CDS_OVERLAP` regions (`P/S`, `P/X`, `X/preC`, `P/C`), origin-wrapping `P` | `--circular --auto-orient --overlap-mode primary` | **100.0%** (`9/9` blocks, `3,221 bp`) | `0.0%` vs `0.0%` (`0/105` vs `0/105` intact CDS disrupted) | Circularly rotated `NC_003977@2` & `MW926562@1399`; `160 INTACT`, `2 PREMATURE_STOP` (`G1896A` precore stop in `OR250061`, `MW926562`); `14 LIFTOVER` |
| `circoviridae_pcv2` | Porcine circovirus 2 (genotypes 2a, 2b, 2d, 2e) | 18 (18) | Circular ssDNA, bidirectional `+Rep` (`+1`) / `-Cap` (`-1`), mixed orientations & shifted origins | `--circular --auto-orient --overlap-mode primary` | **100.0%** (`5/5` blocks, `1,784 bp`) | **`0.0%` vs `60.53%`** (`0/42` vs `13/42` [`30.95%`] intact CDS disrupted) | Auto-oriented 2 records (`KJ094606`, `PX068375`); rotated 1 record (`PX464744@738`); `36/36 INTACT` |
| `flaviviridae_denv` | Dengue virus serotypes 1–4 (4 per serotype incl. all 4 RefSeqs) | 16 (16) | Linear `+ssRNA`, single `~10.2 kb` polyprotein CDS, divergent 5'/3' UTRs (`72.87%` mean NT id) | `--auto-orient` | **100.0%** (`3/3` blocks, `10,783 bp`) | **`0.0%` vs `54.17%`** (`0/16` vs `16/16` [`100.0%`] intact CDS disrupted) | Smart-Align preserves all 64 internal polyprotein gap runs in-frame; MAFFT breaks 52/96 gap runs across 100% of genomes |
| `orthomyxoviridae_flua` | Influenza A virus (H1N1, H3N2, H5N1, H9N2; complete 8-segment strains) | 120 (15) | Segmented `-ssRNA`, spliced `M1/M2` & `NS1/NEP`, overlapping `PB1/PB1-F2` & `PA/PA-X` | `--segmented --overlap-mode primary --auto-orient` | **100.0%** (`8/8` segments, `13,371` audited cols) | **`0.0%` vs `33.76%`** (`0/168` vs `28/168` [`16.67%`] intact CDS disrupted) | Pass-3 segment merging unifies all 120 records into exact **8** genomic segments (`15/15` strains per segment across H1N1/H3N2/H5N1/H9N2); `270/270 INTACT` |

---

## Showcase Details

### 1. `hepadnaviridae_hbv/` — Hepatitis B Virus (18 Genomes, Genotypes A–F)
* **Biological challenge:** Compact `~3.2 kb` circular genome where over half the nucleotides encode overlapping reading frames (`OVERLAP_P_S`, `OVERLAP_P_X`, `OVERLAP_X_preC/C`, `OVERLAP_P_preC/C_C`) and the polymerase (`P`) wraps across the circular origin (`0/L` seam).
* **Included RefSeq & diversity:** Starts with NCBI RefSeq `NC_003977.2` (genotype D, *ayw*), spanning genotypes A1/A2, B1/B4, C1/C2, D1/D2/D7, E, F/F1b, and natural `A/D`, `D/E`, and `B4/C` recombinants from Kenya, Gabon, Venezuela, Japan, China, Viet Nam, Turkiye, Russia, French Polynesia, and the UK.
* **Results & QC:** Auto-selected `QB060665` (`3,221 bp`, 7 CDS) as reference; rotated `NC_003977@2` and `MW926562@1399` to a shared origin; partitioned into **9 coding blocks (5 `CDS_OVERLAP`)**; passed lossless check and `smart-align validate` with **100.0%** codon consistency across all 9 blocks (`160 INTACT`, `2 PREMATURE_STOP` in `CDS_preC/C` reflecting authentic precore stop variants `OR250061` and `MW926562`).

### 2. `circoviridae_pcv2/` — Porcine Circovirus 2 (18 Genomes, Genotypes 2a–2e)
* **Biological challenge:** Small `~1.77 kb` circular ambisense genome containing `+Rep` (`+1` frame) and `-Cap` (`-1` frame) on opposite strands, with public GenBank entries frequently deposited on opposite strands or with shifted linearization coordinates.
* **Included RefSeq & diversity:** Starts with NCBI RefSeq `NC_005148.1` and `NC_006232.1`, spanning genotypes PCV2a, PCV2b, PCV2d, and PCV2e from Canada, USA, Brazil, Portugal, Germany, Japan, China, Indonesia, Thailand, and Namibia.
* **Results & QC:** Auto-oriented 2 reverse-complemented records (`KJ094606`, `PX068375`) and circularly rotated 1 shifted record (`PX464744@738`); aligned into 5 blocks (`5UTR`, `CDS_Rep_50_995`, `INTERGENIC_995_1028`, `CDS_Cap_1028_1745`, `3UTR`) of `1,784 bp`; passed `smart-align validate` with **100.0%** codon consistency (`36/36 INTACT`) while eliminating `60.53%` frame-breaking gap runs produced by naive `mafft --auto`.

### 3. `flaviviridae_denv/` — Dengue Virus Serotypes 1–4 (16 Genomes)
* **Biological challenge:** Cross-serotype (`~72.9%` mean pairwise nucleotide identity) alignment across all four Dengue serotypes (`DENV-1` through `DENV-4`), each encoding a single `~3,390 aa` polyprotein flanked by structured 5' and 3' UTRs.
* **Included RefSeq & diversity:** Includes all four NCBI RefSeqs (`NC_001477.1`, `NC_001474.2`, `NC_001475.2`, `NC_002640.1`) plus 3 additional diverse global strains per serotype (Kenya, Nicaragua, Thailand, Finland, Seychelles, Philippines, Colombia, India, Mexico, Viet Nam).
* **Results & QC:** Partitioned into 3 blocks (`5UTR`, `CDS_POLY_95_10274`, `3UTR`) of `10,783 bp`; passed `smart-align validate` with **100.0%** codon consistency (`16/16 INTACT`). Across 64 internal polyprotein gap runs, Smart-Align introduced **0** frame-breaking indels (`0.0%`), whereas naive `mafft --auto` introduced 52 non-mod-3 gap runs (`54.17%`), disrupting **100.0% (16/16)** of polyprotein CDSs.

### 4. `orthomyxoviridae_flua/` — Influenza A Virus (15 Complete 8-Segment Strains = 120 Records)
* **Biological challenge:** Multi-segment genome (`PB2`, `PB1`, `PA`, `HA`, `NP`, `NA`, `M`, `NS`) combining spliced multi-exon CDSs (`M2` and `NEP`/`NS2`), overlapping ORFs (`M1/M2`, `NS1/NEP`, `PB1/PB1-F2`, `PA/PA-X`), and deep subtype divergence across `H1N1`, `H3N2`, `H5N1`, and `H9N2`.
* **Cohort composition:** 15 complete 8-segment strains (`2 H1N1`, `2 H3N2`, `5 H5N1`, `6 H9N2`; 120 GenBank records total).
* **Results & QC:** `assign_segments()` (with `v0.2.0` Pass-3 cluster-to-cluster merging) unified all 120 records into the exact **8 Influenza A genomic segments** (`PB2`, `PB1`, `PA`, `HA`, `NP`, `NA`, `M1/M2`, `NS1/NEP` — `15/15` strains per segment across `H1N1`, `H3N2`, `H5N1`, and `H9N2`). All 8 segment alignments passed `smart-align validate` with **100.0%** weighted codon consistency (`13,371` audited columns; `270/270 INTACT`), maintaining **0.0%** (`0/233`) frame-breaking internal CDS gap runs (`0/168` disrupted CDSs) versus **`33.76%`** (`53/157`, `28/168` disrupted CDSs) in naive `mafft --auto`.

---

## Files Included Per Showcase Directory

* `<name>_accessions.txt` — Exact NCBI GenBank accession list (one per line, RefSeq first where present).
* `<name>_manifest.json` — Full Smart-Align v0.2.0 reproducibility manifest (CLI args, tool versions, transforms, block coordinates, QC summary, per-stage `timings_sec`, `peak_rss_mb`, checksums).
* `<name>_qc.tsv` — 25-column per-`(record, coding_block)` quality control report.
* `<name>_blocks.tsv` (or `<name>_blocks_<seg>.tsv`) — 16-column aligned syntenic block coordinate table.
* `<name>_partitions.nex` (or `<name>_partitions_<seg>.nex`) — NEXUS `SETS` partition file covering `1..L` contiguously (ready for IQ-TREE / MrBayes / PartitionFinder).
* `<name>_validate.json` — Structured JSON output from `smart-align validate --json`.
* `<name>_report.txt` — Captured stdout summary and `Syntenic Block QC Report` from `--report`.

---

## Reproducing Any Showcase Subset

### Step 1: Download the Authentic GenBank Records from NCBI
Using `curl` and the accession list (here shown for `circoviridae_pcv2`):

```bash
NAME=circoviridae_pcv2
IDS=$(paste -sd, examples/showcase/${NAME}/${NAME}_accessions.txt)
curl -sSL --fail \
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${IDS}&rettype=gbwithparts&retmode=text" \
  -o ${NAME}.gb
```

### Step 2: Run `smart-align` and `smart-align validate`

**`hepadnaviridae_hbv`:**
```bash
smart-align hepadnaviridae_hbv.gb -o hepadnaviridae_hbv -t 4 \
  --circular --auto-orient --overlap-mode primary \
  --qc-tsv hepadnaviridae_hbv_qc.tsv \
  --blocks-tsv hepadnaviridae_hbv_blocks.tsv \
  --partitions hepadnaviridae_hbv_partitions.nex \
  --manifest hepadnaviridae_hbv_manifest.json \
  --report

smart-align validate hepadnaviridae_hbv.fasta \
  --raw hepadnaviridae_hbv.gb \
  --manifest hepadnaviridae_hbv_manifest.json \
  --qc-tsv hepadnaviridae_hbv_qc.tsv \
  --blocks-tsv hepadnaviridae_hbv_blocks.tsv \
  --circular --json
```

**`circoviridae_pcv2`:**
```bash
smart-align circoviridae_pcv2.gb -o circoviridae_pcv2 -t 4 \
  --circular --auto-orient --overlap-mode primary \
  --qc-tsv circoviridae_pcv2_qc.tsv \
  --blocks-tsv circoviridae_pcv2_blocks.tsv \
  --partitions circoviridae_pcv2_partitions.nex \
  --manifest circoviridae_pcv2_manifest.json \
  --report

smart-align validate circoviridae_pcv2.fasta \
  --raw circoviridae_pcv2.gb \
  --manifest circoviridae_pcv2_manifest.json \
  --qc-tsv circoviridae_pcv2_qc.tsv \
  --blocks-tsv circoviridae_pcv2_blocks.tsv \
  --circular --json
```

**`flaviviridae_denv`:**
```bash
smart-align flaviviridae_denv.gb -o flaviviridae_denv -t 4 \
  --auto-orient \
  --qc-tsv flaviviridae_denv_qc.tsv \
  --blocks-tsv flaviviridae_denv_blocks.tsv \
  --partitions flaviviridae_denv_partitions.nex \
  --manifest flaviviridae_denv_manifest.json \
  --report

smart-align validate flaviviridae_denv.fasta \
  --raw flaviviridae_denv.gb \
  --manifest flaviviridae_denv_manifest.json \
  --qc-tsv flaviviridae_denv_qc.tsv \
  --blocks-tsv flaviviridae_denv_blocks.tsv \
  --json
```

**`orthomyxoviridae_flua` (segmented):**
```bash
smart-align orthomyxoviridae_flua.gb -o orthomyxoviridae_flua -t 4 \
  --segmented --overlap-mode primary --auto-orient \
  --qc-tsv orthomyxoviridae_flua_qc.tsv \
  --blocks-tsv orthomyxoviridae_flua_blocks.tsv \
  --partitions orthomyxoviridae_flua_partitions.nex \
  --manifest orthomyxoviridae_flua_manifest.json \
  --report

# Validate each segment cluster recorded in manifest["blocks"]:
for SEG in $(python3 -c 'import json; print(" ".join(json.load(open("orthomyxoviridae_flua_manifest.json"))["blocks"].keys()))'); do
  smart-align validate "orthomyxoviridae_flua_${SEG}.fasta" \
    --raw orthomyxoviridae_flua.gb \
    --manifest orthomyxoviridae_flua_manifest.json \
    --qc-tsv orthomyxoviridae_flua_qc.tsv \
    --blocks-tsv "orthomyxoviridae_flua_blocks_${SEG}.tsv" \
    --segmented --json
done
```

### Step 3: Inspect Output Files
* View block structure & QC summary: `cat examples/showcase/hepadnaviridae_hbv/hepadnaviridae_hbv_report.txt`
* Check per-record classifications & transforms: `column -ts $'\t' examples/showcase/circoviridae_pcv2/circoviridae_pcv2_qc.tsv`
* Inspect codon partition sets: `cat examples/showcase/flaviviridae_denv/flaviviridae_denv_partitions.nex`
* Inspect per-segment spliced blocks (e.g. Influenza A `M1/M2`): `column -ts $'\t' examples/showcase/orthomyxoviridae_flua/orthomyxoviridae_flua_blocks_QB417194.tsv`
