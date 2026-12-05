# Smart-Align (`v0.2.0`) Virosphere GenBank Benchmark & `v0.1.0 → v0.2.0` Delta Report

**Branch:** `feat/v0.2.0-hardening-perf` (comparing `Smart-Align v0.2.0` against archived `Smart-Align v0.1.0` and `MAFFT v7.490 (--auto)`)  
**`v0.2.0` Benchmark Run Timestamp (UTC):** `2026-12-05T18:20:05Z` | **`v0.1.0` Baseline Timestamp (UTC):** `2026-12-05T03:34:17Z`  
**Frozen Cohort Scope:** 10 core viral families (`1,049` authentic NCBI GenBank records, `5,112` annotated CDS features, `5,008` intact input CDSs after `v0.2.0` RNA-editing synthesis, unified into `18` segment clusters)

---

## 1. Before (`v0.1.0`) vs. After (`v0.2.0`) Executive Scorecard

Every metric below was computed programmatically from `benchmarks/results/v0.1.0/benchmark_summary.json`, `benchmarks/results/benchmark_summary.json`, `benchmarks/results/v0.1.0_profile.json`, and per-family `downstream_checks.json` / `validate.json` artifacts on the exact same 1,049 frozen GenBank records (`benchmarks/workspace/raw/`).

### 1.1 Aggregate Suite Scorecard

| Metric | `Smart-Align v0.1.0` | `Smart-Align v0.2.0` | Delta / Improvement | Notes |
|---|---:|---:|---|---|
| **Validation PASS Rate** (`smart-align validate`) | `6/10` | **`9/10`** | **`+3` panels** | `coronaviridae` (`99.78% → 100.00%`), `hepadnaviridae` (`99.94% → 100.00%`), `adenoviridae` (`97.86% → 100.00%`) all PASS; `retroviridae` `99.9789%` (`CDS_nef` fixed; single `NC_001802` `CDS_gag` 2-col PRF offset remains) |
| **HyPhy / PAML Per-Gene Pass Rate** | `5/10` (`151` MSAs) | **`10/10` (`116` MSAs)** | **`+5` panels** | **`100.0%` mod-3** and **`100.0%` zero internal stops** across all 10 families (`460` defective records cleanly quarantined) |
| **Segment Clustering (`--segmented`)** | `37` total clusters | **`18` total clusters** | **`-19` over-splits** | `orthomyxoviridae` **`18 → 8`**, `arenaviridae` **`11 → 2`** (`0` false merges) |
| **False `NON_COLLINEAR` Warnings** | `10` (`retroviridae` `1`, `adenoviridae` `9`) | **`0`** | **`-10` (`10/10` clean)** | Eliminated `NC_001802` collapsed-overlap false positive and all HAdV-C `22K`-overrun / mislabeled-`pTP` warnings |
| **Lossless Round-Trip Invariant** | `10/10` PASS (`0` dropped) | **`10/10` PASS (`0` dropped)** | Maintained `100%` | Byte-for-byte `untransform_sequence` reconstruction verified across all `1,049` records |
| **Downstream Format Integrity (`GBK` / `GFF3` / `NEXUS`)** | `10/10` / `10/10` / `10/10` | **`10/10` / `10/10` / `10/10`** | Maintained `100%` | Biopython `SeqIO`, cumulative-phase GFF3, and contiguous `1..L` NEXUS partitions |
| **Total Wall-Clock Runtime (10 Panels, `-t 4`)** | `2,901.64 s` | **`684.27 s`** | **`4.24×` speedup (`-76.4%`)** | Every single panel sped up `2.23×–8.37×` |
| **Max Process-Tree Peak RSS Memory** | `3,786.55 MB` (`coronaviridae`) | **`902.02 MB`** (`flaviviridae`) | **`-76.2%` (`-2,884.5 MB`)** | `coronaviridae` RSS cut `-78.8%` (`3,786.55 → 802.52 MB`); `retroviridae` `-74.7%` |
| **Pooled Internal CDS Frame-Breaking Gap Runs** | `960 / 17,900` (`5.36%`) | **`754 / 17,767` (`4.24%`)** | **`-206` (`-21.5%`)** | `hepadnaviridae` `90 → 0` (`0.00%`); `coronaviridae` `271 → 68`; vs. Naive MAFFT `6,004 / 16,955` (`35.41%`, `8.35×` higher) |
| **Intact Input CDSs Preserved w/ 0 Frame Breaks** | `4,160 / 4,989` (`83.38%`) | **`4,386 / 5,008` (`87.58%`)** | **`+226` CDSs (`+4.20 pp`)** | Disrupted intact CDSs cut `829 → 622` (vs. `2,047 / 5,008` [`40.87%`] disrupted in Naive MAFFT) |

### 1.2 Per-Family `v0.1.0 → v0.2.0` Delta Breakdown

| Family (Scope) | Segments (`v0.1 → v0.2`) | Wall-Clock Time (`v0.1 → v0.2`) | Peak RSS (`v0.1 → v0.2`) | `validate` (`v0.1 → v0.2`) | HyPhy `per_gene` (`v0.1 → v0.2`) | `NON_COLLINEAR` | SA FB Gap Runs (`v0.1 → v0.2`) |
|---|---:|---:|---:|---|---|---:|---:|
| `coronaviridae` (PEDV) | `1 → 1` | `579.02s → 69.18s` (**`8.37×`**) | `3,786.5 → 802.5 MB` (**`-78.8%`**) | `FAIL 99.78%` → **`PASS 100.00%`** | `FAIL (8/9 mod3)` → **`PASS` (8 MSAs)** | `0 → 0` | `271 (19.84%) → 68 (6.37%)` |
| `flaviviridae` (DENV-1–4) | `1 → 1` | `271.17s → 74.43s` (**`3.64×`**) | `1,258.8 → 902.0 MB` (`-28.3%`) | `PASS 100.00%` → **`PASS 100.00%`** | `PASS` → **`PASS` (1 MSA)** | `0 → 0` | `0 (0.00%) → 0 (0.00%)` |
| `picornaviridae` (Enterovirus A) | `1 → 1` | `158.05s → 38.34s` (**`4.12×`**) | `754.9 → 637.2 MB` (`-15.6%`) | `PASS 100.00%` → **`PASS 100.00%`** | `PASS` → **`PASS` (1 MSA)** | `0 → 0` | `0 (0.00%) → 0 (0.00%)` |
| `paramyxoviridae` (Measles) | `1 → 1` | `110.02s → 41.44s` (**`2.66×`**) | `305.9 → 207.6 MB` (`-32.1%`) | `PASS 100.00%` → **`PASS 100.00%`** | `FAIL (7/8 mod3)` → **`PASS` (8 MSAs)** | `0 → 0` | `0 (0.00%) → 0 (0.00%)` |
| `orthomyxoviridae` (Influenza A) | **`18 → 8`** | `437.01s → 109.50s` (**`3.99×`**) | `159.9 → 126.7 MB` (`-20.8%`) | `PASS 100.00%` → **`PASS 100.00%`** | `PASS` → **`PASS` (12 MSAs)** | `0 → 0` | `0 (0.00%) → 0 (0.00%)` |
| `arenaviridae` (Lassa virus) | **`11 → 2`** | `397.30s → 70.86s` (**`5.61×`**) | `881.5 → 623.1 MB` (`-29.3%`) | `PASS 100.00%` → **`PASS 100.00%`** | `PASS` → **`PASS` (4 MSAs)** | `0 → 0` | `0 (0.00%) → 0 (0.00%)` |
| `circoviridae` (PCV2) | `1 → 1` | `45.60s → 12.28s` (**`3.71×`**) | `80.8 → 71.0 MB` (`-12.2%`) | `PASS 100.00%` → **`PASS 100.00%`** | `PASS` → **`PASS` (3 MSAs, 1 excl.)** | `0 → 0` | `0 (0.00%) → 0 (0.00%)` |
| `hepadnaviridae` (HBV) | `1 → 1` | `123.57s → 55.53s` (**`2.23×`**) | `191.0 → 168.2 MB` (`-11.9%`) | `FAIL 99.94%` → **`PASS 100.00%`** | `FAIL (9/10 0-stop)` → **`PASS` (9 MSAs, 118 excl.)** | `0 → 0` | **`90 (6.32%) → 0 (0.00%)`** |
| `retroviridae` (HIV-1 Group M) | `1 → 1` | `499.55s → 94.92s` (**`5.26×`**) | `774.3 → 195.7 MB` (**`-74.7%`**) | `FAIL 99.98%` → `FAIL 99.98%` | `FAIL (0/10 mod3)` → **`PASS` (10 MSAs, 56 excl.)** | **`1 → 0`** | `433 (6.05%) → 433 (6.05%)` |
| `adenoviridae` (HAdV-C) | `1 → 1` | `280.34s → 117.80s` (**`2.38×`**) | `365.2 → 396.4 MB` (`+8.5%`) | `FAIL 97.86%` → **`PASS 100.00%`** | `FAIL (53/63 mod3)` → **`PASS` (60 MSAs, 285 excl.)** | **`9 → 0`** | `166 (2.48%) → 253 (3.92%)` |

### 1.3 Stage-Level Hotspot Profile Comparison (`v0.1.0_profile.json` vs. `v0.2.0` `timings_sec`)

| Panel | Pipeline Total (`v0.1 → v0.2`) | `preprocess` (`v0.1 → v0.2`) | `liftover` (`v0.1 → v0.2`) | `partition_and_collinearity` (`v0.1 → v0.2`) | `block_msa` (`v0.1 → v0.2`) | `frameshift_dp` (`v0.1 → v0.2`) | `per_gene_msa` (`v0.1 → v0.2`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `coronaviridae` | `550.73s → 68.81s` (**`8.00×`**) | `3.54s → 0.71s` | `6.63s → 6.91s` | `4.02s → 1.66s` | `137.69s → 12.03s` (**`11.4×`**) | `0.00s → 0.00s` | `397.89s → 46.58s` (**`8.5×`**) |
| `retroviridae` | `456.94s → 94.74s` (**`4.82×`**) | `1.15s → 0.18s` | `10.93s → 10.95s` | `220.47s → 48.47s` (**`4.5×`**) | `19.96s → 15.47s` | `16.18s → 2.50s` (**`6.5×`**) | `187.86s → 16.85s` (**`11.1×`**) |
| `orthomyxoviridae` | `396.14s → 109.30s` (**`3.62×`**) | `252.11s → 36.19s` (**`7.0×`**) | `36.76s → 37.45s` | `82.85s → 18.90s` (**`4.4×`**) | `12.08s → 10.42s` | `0.00s → 0.00s` | `11.85s → 6.01s` |
| `arenaviridae` | `372.12s → 70.66s` (**`5.27×`**) | `203.91s → 31.09s` (**`6.6×`**) | `12.04s → 18.59s` | `23.16s → 2.25s` (**`10.3×`**) | `66.22s → 18.39s` (**`3.6×`**) | `0.00s → 0.00s` | `66.48s → 0.16s` (**`406×`**) |
| `flaviviridae` | `260.40s → 74.18s` (**`3.51×`**) | `1.73s → 0.29s` | `46.93s → 47.13s` | `9.42s → 5.63s` | `103.63s → 20.33s` (**`5.1×`**) | `0.00s → 0.00s` | `98.11s → 0.38s` (**`258×`**) |

Key drivers of the `4.24×` runtime speedup and `-76.2%` peak RSS drop:
- **Zero-dependency stage optimization (M4):** Fast canonical ACGT 13-mer strand voting in `auto_orient_records()`, strict global thread budget across block workers and `mafft --thread k`, size-aware `FFT-NS-i` dispatch for large `--accuracy default` blocks, immediate `partitioner.release_caches()` after block construction, direct block slicing in `write_per_gene_msas()` for single-block non-overlapping genes (`flaviviridae` `98.11s → 0.38s`, `arenaviridae` `66.48s → 0.16s`), banded `array`-backed 3-frame BLOSUM62 DP (`retroviridae` `16.18s → 2.50s`), and monotonic high-identity collinearity fast-paths (`retroviridae` `220.47s → 48.47s`).

---

## 2. Methodology & `v0.2.0` Executive Summary Table

### 2.1 Frozen Benchmark & Resource Protocol
- **Frozen Dataset:** Exact same `10` NCBI GenBank panels (`1,049` records in `benchmarks/workspace/raw/*.gb`; accession lists archived in `benchmarks/accessions/<family>.txt`) curated via `benchmarks/fetch_datasets.py` and never re-fetched or edited between `v0.1.0` and `v0.2.0`.
- **Execution (`benchmarks/run_benchmark.py`):** Run sequentially (`--threads 4 --max-workers 1`) on macOS Apple Silicon (16 GB RAM) against orientation- and rotation-matched `MAFFT v7.490 (--auto --thread 4)` using `manifest.json["transforms"]` and unified segment assignments. Optional accelerators (`miniprot`, `macse`, `famsa`, `mash`) were absent, exercising Smart-Align's built-in `stdlib` + `mafft` pipeline (`fallback_used = NONE`, `10/10` exit code `0`).
- **Per-Gene HyPhy/PAML Check:** Under `v0.2.0` default `--per-gene-dir --strip-stops`, records classified `FRAMESHIFT_REPAIRED`, `DEGRADED`, or `PREMATURE_STOP` are quarantined from `<gene>.fasta` / `<gene>.aa.fasta` and logged to `manifest.json["per_gene_excluded"]` and `per_gene/per_gene_excluded.tsv` (opt back in with `--include-defective-per-gene`).

### 2.2 `Smart-Align v0.2.0` Executive Summary Table (All 10 Families)

| Family (Taxon / Scope) | `N` (Segs) | Median Len (bp) | Mean NT Id (%) | SA Time (s) | MAFFT Time (s) | SA Peak RSS (MB) | MAFFT Peak RSS (MB) | Lossless | `validate` Codon Cons. (%) | SA FB Indels (%) [Disr. CDS] | MAFFT FB Indels (%) [Disr. CDS] | Downstream (`GBK` / `GFF3` / `NEX` / `HyPhy`) |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|:---|
| `coronaviridae` (PEDV) | 70 (1) | 28,038.0 | 98.20 | 69.18 | 7.62 | 802.52 | 251.52 | PASS | **PASS** 100.00% | 6.37% [68/428] | 1.54% [3/428] | PASS / PASS / PASS / **PASS** (100% / 100%; 8 MSAs) |
| `flaviviridae` (DENV-1–4) | 90 (1) | 10,648.5 | 75.84 | 74.43 | 14.16 | 902.02 | 1,326.91 | PASS | **PASS** 100.00% | **0.00% [0/88]** | 55.15% [88/88] | PASS / PASS / PASS / **PASS** (100% / 100%; 1 MSA) |
| `picornaviridae` (Enterovirus A) | 70 (1) | 7,372.5 | 78.72 | 38.34 | 15.26 | 637.17 | 1,055.05 | PASS | **PASS** 100.00% | **0.00% [0/70]** | 42.24% [70/70] | PASS / PASS / PASS / **PASS** (100% / 100%; 1 MSA) |
| `paramyxoviridae` (Measles) | 70 (1) | 15,871.5 | 95.24 | 41.44 | 2.80 | 207.64 | 200.00 | PASS | **PASS** 100.00% | **0.00% [0/560]** | 0.00% [0/560] | PASS / PASS / PASS / **PASS** (100% / 100%; 8 MSAs) |
| `orthomyxoviridae` (Influenza A) | 372 (8) | 1,557.0 | 81.79 | 109.50 | 74.44 | 126.66 | 359.41 | PASS | **PASS** 100.00% | **0.00% [0/531]** | 30.04% [95/531] | PASS / PASS / PASS / **PASS** (100% / 100%; 12 MSAs) |
| `arenaviridae` (Lassa virus) | 72 (2) | 5,283.5 | 76.26 | 70.86 | 12.22 | 623.08 | 1,353.75 | PASS | **PASS** 100.00% | **0.00% [0/139]** | 44.62% [33/139] | PASS / PASS / PASS / **PASS** (100% / 100%; 4 MSAs) |
| `circoviridae` (PCV2) | 90 (1) | 1,767.0 | 95.63 | 12.28 | 32.50 | 70.97 | 242.80 | PASS | **PASS** 100.00% | **0.00% [0/199]** | 67.42% [90/199] | PASS / PASS / PASS / **PASS** (100% / 100%; 3 MSAs, 1 excl.) |
| `hepadnaviridae` (HBV) | 90 (1) | 3,212.0 | 90.78 | 55.53 | 1.87 | 168.20 | 265.45 | PASS | **PASS** 100.00% | **0.00% [0/495]** | 25.32% [177/495] | PASS / PASS / PASS / **PASS** (100% / 100%; 9 MSAs, 118 excl.) |
| `retroviridae` (HIV-1 Group M) | 70 (1) | 8,997.5 | 85.23 | 94.92 | 21.62 | 195.73 | 1,247.31 | PASS | **FAIL** 99.98% (min 99.85%) | 6.05% [321/513] | 39.19% [512/513] | PASS / PASS / PASS / **PASS** (100% / 100%; 10 MSAs, 56 excl.) |
| `adenoviridae` (HAdV-C) | 55 (1) | 35,915.0 | 95.56 | 117.80 | 79.81 | 396.41 | 236.30 | PASS | **PASS** 100.00% | 3.92% [233/1,985] | 30.78% [979/1,985] | PASS / PASS / PASS / **PASS** (100% / 100%; 60 MSAs, 285 excl.) |
| **Aggregate Totals (10 Panels)** | **1,049 (18)** | — | — | **684.27** | **262.31** | **902.02** *(max)* | **1,353.75** *(max)* | **10/10 PASS** | **9/10 PASS** | **4.24% (754/17,767) [622/5,008]** | **35.41% (6,004/16,955) [2,047/5,008]** | **10/10 GBK, 10/10 GFF3, 10/10 NEX, 10/10 HyPhy (116 MSAs)** |

*Notes:* Notice that in `v0.2.0`, unifying `orthomyxoviridae` (`18 → 8` segments) and `arenaviridae` (`11 → 2` segments) exposes Naive MAFFT's true cross-subtype/cross-lineage frame disruption (`30.04%` [95/531] on Influenza A and `44.62%` [33/139] on Lassa virus), whereas `Smart-Align v0.2.0` maintains **0.00%** frame-breaking indels on both unified segmented cohorts.

---

## 3. Publication Figures

### Figure 1 — Coding-Frame Preservation: `Smart-Align v0.2.0` vs. Naive MAFFT

![Coding-Frame Preservation Across 10 Real-World GenBank Viral Panels](figures/fig1_frame_disruption_comparison.png)

*Vector edition:* [`figures/fig1_frame_disruption_comparison.svg`](figures/fig1_frame_disruption_comparison.svg)

**Caption:** **Coding-frame preservation across 10 real-world NCBI GenBank viral panels (`N = 1,049` records, `5,008` intact input CDSs).** **(A)** Percentage of internal CDS gap runs that are non-mod-3 (frame-breaking) in Naive `MAFFT --auto` (vermilion) versus `Smart-Align v0.2.0` (blue), annotated with exact `frame-breaking / total internal gap runs`. Smart-Align achieves `0.0%` frame-breaking indels across **7 of 10** panels (`flaviviridae`, `picornaviridae`, `paramyxoviridae`, `orthomyxoviridae`, `arenaviridae`, `circoviridae`, and `hepadnaviridae` — down from `6.3%` after `R-03` split-codon seam coupling), while `coronaviridae` drops from `19.8%` to `6.4%` (remaining 68 runs reflect the genuine 26-nt `S` C-terminal shortening spacer in `MH726390`/`OR596889` spanned by intact `S` annotations). **(B)** Percentage of intact input CDSs preserved with zero frame-breaking indels (`87.58%` overall vs. `59.13%` for Naive MAFFT).

---

### Figure 2 — Virosphere Validation, QC Anchoring, and Resource Scaling Overview

![Virosphere Overview: Codon Consistency, QC Classifications, and Resource Scaling](figures/fig2_virosphere_overview.png)

*Vector edition:* [`figures/fig2_virosphere_overview.svg`](figures/fig2_virosphere_overview.svg)

**Caption:** **Multi-panel virosphere validation, QC anchoring, and computational scaling overview (`v0.2.0`).** **(A)** `smart-align validate` overall codon-column consistency (bars, zoomed `97–100%`) and minimum per-block consistency (vermilion diamonds). **9 of 10** panels pass at `100.0%` (`coronaviridae`, `hepadnaviridae`, and `adenoviridae` all resolved to `100.0%`); `retroviridae` scores `99.98%` (`min block 99.85%`) solely from `NC_001802`'s 2-col `CDS_gag` gag-pol `-1` PRF boundary convention offset. **(B)** Stacked 100% breakdown of `(record × coding block)` QC classifications (`INTACT`, `BOUNDARY_TRIMMED`, `PREMATURE_STOP`, `FRAMESHIFT_REPAIRED`, `DEGRADED`, `ABSENT`) from `qc_summary.json` (`100% INTACT` in `flaviviridae`, `picornaviridae`, `paramyxoviridae`, `orthomyxoviridae`, `arenaviridae`, and `circoviridae`). **(C1–C2)** Log–log scaling of wall-clock runtime (`s`) and macOS `/usr/bin/time -l` peak RSS memory (`MB`) versus median genome/segment length (`kb`) for `Smart-Align v0.2.0` (blue circles) and `MAFFT --auto` (vermilion squares), showing Smart-Align's peak RSS staying below Naive MAFFT on `flaviviridae`, `picornaviridae`, `orthomyxoviridae`, `arenaviridae`, `circoviridae`, `hepadnaviridae`, and `retroviridae`.

---

### Figure 3 — `Smart-Align v0.1.0` vs. `v0.2.0`: Accuracy, Cleanliness, Speed & Memory Improvements

![Smart-Align v0.1.0 vs. v0.2.0 Improvement Summary](figures/fig3_v01_vs_v02_improvement.png)

*Vector edition:* [`figures/fig3_v01_vs_v02_improvement.svg`](figures/fig3_v01_vs_v02_improvement.svg)

**Caption:** **Direct before (`v0.1.0`, amber) vs. after (`v0.2.0`, blue/teal) comparison across the exact same 1,049 frozen GenBank genomes.** **(A)** Wall-clock runtime (`2,901.64s → 684.27s`, **`4.24×` speedup** overall, `2.23×–8.37×` per panel). **(B)** Process-tree peak RSS memory (`3,786.55 MB → 902.02 MB` max, **`-76.2%`**). **(C)** Per-family and pooled frame-breaking internal CDS gap runs (`960 → 754`, **`-21.5%`**; `hepadnaviridae` `90 → 0`, `coronaviridae` `271 → 68`). **(D)** Suite-level validation and HyPhy/PAML quality gates: `validate` PASS `6/10 → 9/10`, HyPhy/PAML per-gene PASS `5/10 → 10/10`, per-gene mod-3 mean `86.1% → 100.0%`, per-gene zero-stops mean `93.5% → 100.0%`, lossless round-trip `10/10 → 10/10`, and panels with `0` `NON_COLLINEAR` warnings `8/10 → 10/10`.

---

## 4. Per-Family `v0.2.0` Mini-Profiles & Remaining Biological Edge Cases

### 1. `coronaviridae` — Porcine Epidemic Diarrhea Virus (PEDV)
* **Flags:** `--overlap-mode primary --block-mode union --auto-orient`
* **`v0.1.0 → v0.2.0` Outcomes:** Runtime `579.02s → 69.18s` (**`8.37×`**); Peak RSS `3,786.55 → 802.52 MB` (**`-78.8%`**); `validate` `99.78% FAIL` → **`100.00% PASS`** (`27,501/27,501` coding cols across `10` coding blocks, `28,801` total aln cols); `per_gene` HyPhy `FAIL (8/9)` → **`PASS` (`8/8` MSAs at `100%` mod-3, `100%` 0-stop, `0` excluded)**.
* **What Fixed It (`R-01`, `R-02`, `R-08`):** (1) PRF-aware `ORF1ab` splitting isolated the downstream `ORF1a` tail (`CDS_ORF1a_12635_12635`, `30` cols) instead of stretching `CDS_ORF1ab_part1`, and aligned all `70` genomes at the homologous `TTTAAAC` slippage site (`100.0%` consistency in `part1` and `part2`); (2) `0`-ref-len intergenic spacer injection (`INTERGENIC_24812_24812_sep_int_8` `26` cols; `INTERGENIC_25467_25467_sep_int_10` `330` cols) kept `OVERLAP_S_ORF3` (`1` col, `0` false `DEGRADED`) and `OVERLAP_ORF3_E` (`20` cols) intact while quarantining truncated `MH726390`/`OR596889`/`MK796238`/`PZ495893` spans cleanly (`63 ABSENT`); (3) edit-distance-1 gene matching + relaxed truncated-ortholog overlap resolved `MK796238` `OFR3` (`OFR3 → ORF3`).
* **Remaining Biological Edge Case:** `68/1,067` (`6.37%`) pooled FB gap runs remain in `smart_align_cds_metrics` because `68` intact full-length `S` CDSs span across the `26`-nt non-coding `INTERGENIC_24812_24812_sep_int_8` spacer created by `MH726390`/`OR596889`'s natural `25`-nt Spike C-terminal deletion; within `CDS_S`, `OVERLAP_S_ORF3`, and `per_gene/S.fasta`, all codons are `100.0%` in-frame.

### 2. `flaviviridae` — Dengue Virus Serotypes 1–4 (DENV-1–4)
* **Flags:** `--auto-orient`
* **`v0.1.0 → v0.2.0` Outcomes:** Runtime `271.17s → 74.43s` (**`3.64×`**); Peak RSS `1,258.81 → 902.02 MB` (`-28.3%`); `validate` **`100.00% PASS`** (`10,189/10,189` coding cols, `10,788` total aln cols); `0/372` (`0.00%`) FB gap runs (`0/88` disrupted intact CDSs) vs. Naive MAFFT `273/495` (`55.15%`, `88/88` disrupted); `per_gene` **`PASS` (`1/1` MSA, `per_gene_msa` stage `98.11s → 0.38s` via direct block slicing)**.
* **Biological Note:** `2` records (`OQ427011`, `OQ427031`) carry 5'-partial `<` polyprotein starts (`88/90` intact input CDSs); `90/90` QC rows `INTACT`.

### 3. `picornaviridae` — Enterovirus A (EV-A)
* **Flags:** `--auto-orient`
* **`v0.1.0 → v0.2.0` Outcomes:** Runtime `158.05s → 38.34s` (**`4.12×`**); Peak RSS `754.92 → 637.17 MB` (`-15.6%`); `validate` **`100.00% PASS`** (`6,633/6,633` coding cols, `7,612` total aln cols); `0/234` (`0.00%`) FB gap runs (`0/70` disrupted) vs. Naive MAFFT `128/303` (`42.24%`, `70/70` disrupted); `per_gene` **`PASS` (`1/1` MSA)**; `70/70` QC rows `INTACT`, `0` warnings.

### 4. `paramyxoviridae` — Measles Morbillivirus
* **Flags:** `--overlap-mode primary --auto-orient`
* **`v0.1.0 → v0.2.0` Outcomes:** Runtime `110.02s → 41.44s` (**`2.66×`**); Peak RSS `305.88 → 207.64 MB` (`-32.1%`); `validate` **`100.00% PASS`** (`14,169/14,169` coding cols, `15,918` total aln cols); `per_gene` HyPhy `FAIL (7/8 mod3)` → **`PASS` (`8/8` MSAs at `100%` mod-3, `100%` 0-stop, `0` excluded)**.
* **What Fixed It (`R-08`):** `parse_genbank()` now synthesizes two-segment `+1` frameshift `FeatureSpan`s for the `19` unjoined `899-nt` RNA-edited `V` CDSs (`MW916919..MW916933`, `OP609650..OP609664`) at `TTAAAAAGGGCACAG`. Consequently, intact input CDSs increased `541 → 560`, `ABSENT` rows dropped `19 → 0` (`700/700 INTACT`), `LIFTOVER` dropped `19 → 0`, and `P_V_C_2.fasta` no longer leaks `'AA-'`.

### 5. `orthomyxoviridae` — Influenza A Virus (Multi-Segment)
* **Flags:** `--segmented --overlap-mode primary --auto-orient`
* **`v0.1.0 → v0.2.0` Outcomes:** Segment clusters **`18 → 8`** (`PB2` `n=38`, `PB1/PB1-F2` `n=40`, `PA/PA-X` `n=55`, `HA` `n=49`, `NP` `n=48`, `NA` `n=50`, `M1/M2` `n=45`, `NS1/NEP` `n=47`; `0` false merges); Runtime `437.01s → 109.50s` (**`3.99×`**); Peak RSS `159.86 → 126.66 MB` (`-20.8%`); `validate` **`100.00% PASS`** across all `8` segments (`13,485` audited cols, `14,025` total aln cols); `0/803` (`0.00%`) FB gap runs vs. Naive MAFFT `170/566` (`30.04%`, `95/531` disrupted); `per_gene` **`PASS` (`12/12` MSAs at `100%` mod-3, `100%` 0-stop)**; `838/838 INTACT`.

### 6. `arenaviridae` — *Mammarenavirus lassaense* (Lassa Virus, Ambisense S & L)
* **Flags:** `--segmented --auto-orient`
* **`v0.1.0 → v0.2.0` Outcomes:** Segment clusters **`11 → 2`** (`L` `n=36`, `S` `n=36`; `0` false merges); Runtime `397.30s → 70.86s` (**`5.61×`**); Peak RSS `881.53 → 623.08 MB` (`-29.3%`); `validate` **`100.00% PASS`** (`10,283` audited cols, `11,504` total aln cols); `0/266` (`0.00%`) FB gap runs vs. Naive MAFFT `170/381` (`44.62%`, `33/139` disrupted); `per_gene` **`PASS` (`4/4` MSAs at `100%` mod-3, `100%` 0-stop)**; `144/144 INTACT` (`8` S-segment records auto-oriented relative to `OL774863`).

### 7. `circoviridae` — Porcine Circovirus 2 (PCV2)
* **Flags:** `--circular --auto-orient --overlap-mode primary`
* **`v0.1.0 → v0.2.0` Outcomes:** Runtime `45.60s → 12.28s` (**`3.71×`**); Peak RSS `80.83 → 70.97 MB` (`-12.2%`); `validate` **`100.00% PASS`** (`1,674/1,674` coding cols, `1,796` total aln cols); `0/89` (`0.00%`) FB gap runs (`0/199` disrupted) vs. Naive MAFFT `178/264` (`67.42%`, `90/199` disrupted); `per_gene` **`PASS` (`3/3` MSAs at `100%` mod-3, `100%` 0-stop; `1` `PREMATURE_STOP` `ORF3` record quarantined)**; `180/180 INTACT` (`2` auto-oriented, `1` circularly rotated).

### 8. `hepadnaviridae` — Hepatitis B Virus (HBV)
* **Flags:** `--circular --auto-orient --overlap-mode primary`
* **`v0.1.0 → v0.2.0` Outcomes:** Runtime `123.57s → 55.53s` (**`2.23×`**); Peak RSS `190.98 → 168.20 MB` (`-11.9%`); `validate` `99.94% FAIL` → **`100.00% PASS`** (`3,485/3,485` coding cols across `9` coding blocks, `3,509` total aln cols); FB gap runs **`90/1,424 (6.32%) → 0/1,324 (0.00%)`** (`0/495` disrupted vs. Naive MAFFT `180/711` [`25.32%`], `177/495` disrupted); `per_gene` HyPhy `FAIL (9/10)` → **`PASS` (`9/9` MSAs at `100%` mod-3, `100%` 0-stop)**.
* **What Fixed It (`R-03`, `R-05`):** Joint split-codon seam coupling bridged `CDS_P_part1_2458_2853 | OVERLAP_P_S_2853_3221` across all 90 HBV genomes (eliminating all `90/90` 1-nt Genotype D seam gaps), and default per-gene quarantine cleanly excluded `118` defective entries (`113 PREMATURE_STOP` primarily from authentic PreCore `G1896A` `W28*` stop variants across `preC_C`/`Core`/`preC`, `4 FRAMESHIFT_REPAIRED`, `1 DEGRADED`).

### 9. `retroviridae` — HIV-1 Group M
* **Flags:** `--overlap-mode primary --block-mode union --auto-orient`
* **`v0.1.0 → v0.2.0` Outcomes:** Runtime `499.55s → 94.92s` (**`5.26×`**); Peak RSS `774.27 → 195.73 MB` (**`-74.7%`**); `NON_COLLINEAR` warnings **`1 → 0`**; `validate` `99.9789%` (`CDS_nef` fixed to `801/801` `100.00%` PASS; `18/19` coding blocks `100.00%` PASS); `per_gene` HyPhy `FAIL (0/10 mod3, 5/10 0-stop)` → **`PASS` (`10/10` MSAs at `100%` mod-3, `100%` 0-stop; `56` defective proviral entries quarantined: `36 FRAMESHIFT_REPAIRED`, `14 PREMATURE_STOP`, `6 DEGRADED`)**.
* **Remaining Biological & Convention Edge Cases:**
  1. **`NC_001802` `CDS_gag protein_808_2106` (`99.8534%`, 2 discordant cols):** HIV-1 RefSeq `NC_001802` annotates `gag` (`335..1838`) and `gag-pol` (`1636..4642` `-1` PRF join) with an annotation convention offset of 2 nt at the `gag | OVERLAP_gag_pol` boundary relative to the cohort reference `KU168272` (`CDS_gag` `808..2106`). Every other coding block in `retroviridae` (`18/19`, `8,103/8,103` cols) scores `100.00%`.
  2. **Defective / Hypermutated Proviruses (`433/7,160` [`6.05%`] FB gap runs vs. MAFFT `2,882/7,354` [`39.19%`]):** Authentic proviral frameshifts (`33 FRAMESHIFT_REPAIRED`), APOBEC3G/F `PREMATURE_STOP` (`8`), `DEGRADED` (`3`), and multi-exon spliced `env`/`tat`/`rev`/`vpr`/`vif` overlaps account for the remaining intra-cohort gaps in the full-genome alignment, while `--per-gene-dir` produces `10/10` strictly HyPhy/PAML-clean gene MSAs.

### 10. `adenoviridae` — Human Mastadenovirus C (HAdV-C)
* **Flags:** `--overlap-mode primary --auto-orient`
* **`v0.1.0 → v0.2.0` Outcomes:** Runtime `280.34s → 117.80s` (**`2.38×`**); Peak RSS `365.20 → 396.41 MB` (`+8.5%`); `NON_COLLINEAR` warnings **`9 → 0`**; `validate` `97.86% FAIL (min 14.43%)` → **`100.00% PASS`** (`34,369/34,369` coding cols across `51` coding blocks, `40,749` total aln cols); `per_gene` HyPhy `FAIL (53/63 mod3)` → **`PASS` (`60/60` MSAs at `100%` mod-3, `100%` 0-stop; `285` defective/isoform entries quarantined: `55 FRAMESHIFT_REPAIRED`, `150 DEGRADED`, `80 PREMATURE_STOP`)**.
* **Remaining Biological Edge Cases:** `253/6,452` (`3.92%`) pooled FB gap runs (vs. `2,018/6,557` [`30.78%`] in Naive MAFFT) arise from genuine biological and GenBank structural diversity across HAdV-C (`E4` alternative splice isoforms `ORF6/7`/`34K`/`ORF3`, `7` Japanese strains lacking `22K`/`33K` exon 1, serotype-specific `E3 CR1-alpha0`/`CR1-beta0` length variants, inverted-strand annotations in `PP386306`, and divergent Simian adenovirus GZ2-7 `OP921948`). All `51` coding blocks pass `smart-align validate` at `100.00%`, and all `60` gene MSAs pass HyPhy/PAML checks at `100.0%`.

---

## 5. `v0.1.0 → v0.2.0` Defect Resolution & Pre-Tag Caveats

| Roadmap ID | `v0.1.0` Findings Resolved | Target Modules | Verified `v0.2.0` Status |
|---|---|---|---|
| `R-01` | `F-A01`, `F-B01`, `F-C01` (`coronaviridae` `ORF1ab`/`ORF1a` PRF split & PRF seam validation) | `partitioner.py`, `validator.py` | **RESOLVED** — `coronaviridae` `validate` `99.78% → 100.00% PASS` |
| `R-02` | `F-A02`, `F-C01` (`coronaviridae` `OVERLAP_S_ORF3` & `OVERLAP_ORF3_E` spacer routing + `<3 nt` micro-overlap exemption) | `partitioner.py`, `aligner.py` | **RESOLVED** — `69` false `DEGRADED` → **`0`**; `FB` `271 → 68` |
| `R-03` | `F-A03`, `F-C03` (`hepadnaviridae` `CDS_P_part1 \| OVERLAP_P_S` split-codon seam coupling) | `aligner.py`, `stitcher.py` | **RESOLVED** — HBV `validate` `99.94% → 100.00% PASS`; `FB` **`90 → 0`** |
| `R-04` | `F-A06`, `F-A07`, `F-B05`, `F-C05` (`validator.py` explicit `case4_insertion_cols`, same-strand only, alt-isoform CDS guard) | `validator.py` | **RESOLVED** — `CDS_nef` fixed (`100.00%`); `adenoviridae` `97.86% → 100.00% PASS` |
| `R-05` | `F-A10`–`F-A14` (HyPhy/PAML clean default quarantine + `--include-defective-per-gene` + truncated overlap & locus clustering) | `stitcher.py`, `cli.py`, `__init__.py` | **RESOLVED** — `per_gene_hyphy_ok` **`5/10 → 10/10` PASS (`116` MSAs)** |
| `R-06` | `F-A08`, `F-A09` (Pass-3 cluster-to-cluster segment merging in `assign_segments()`) | `preprocess.py` | **RESOLVED** — `orthomyxoviridae` **`18 → 8`**, `arenaviridae` **`11 → 2`**, `0` false merges |
| `R-07` | `F-A04`, `F-A05`, `F-B05` (eliminate false `NON_COLLINEAR` triggers on `NC_001802` and HAdV-C) | `partitioner.py` | **RESOLVED** — `NON_COLLINEAR` **`10 → 0`** (`10/10` clean) |
| `R-08` | `F-B01`, `F-B02`, `F-C02` (Paramyxoviridae RNA-editing synthesis + edit-distance-1 fuzzy gene names) | `io.py`, `partitioner.py` | **RESOLVED** — `19/19` Measles `V` synthesized (`0` `ABSENT`); `OFR3 → ORF3` |

### Remaining Caveats Worth Noting Before Merging & Tagging `v0.2.0`
1. **`retroviridae` `NC_001802` `CDS_gag` 2-column boundary convention offset (`99.9789%` overall):** When `KU168272` is auto-selected as reference in `--block-mode union`, `NC_001802`'s `gag` 3' coordinate convention relative to `gag-pol` `-1` PRF differs by 2 nt from `KU168272`, leaving 2 discordant columns in `CDS_gag protein_808_2106`. Selecting `-r NC_001802` or quarantining defective proviruses in `--per-gene-dir` avoids any downstream HyPhy impact (`10/10` HIV-1 per-gene MSAs pass at `100%` mod-3 / `100%` 0-stop).
2. **Cross-block intact CDS spans over injected `0`-ref-len intergenic spacers (`coronaviridae` `S`):** When an outlier isolate's C-terminal truncation (`MH726390`/`OR596889` Spike `-25 nt`) decouples an overlapping gene pair into a `NON_CODING` spacer block, intact full-length CDSs in other isolates legitimately span across that `26`-nt spacer between `CDS_S` and `OVERLAP_S_ORF3`. Both coding blocks and `--per-gene-dir` (`S.fasta`) remain `100.0%` codon-consistent.
3. **Default `--per-gene-dir` quarantine behavior:** Users wishing to retain `FRAMESHIFT_REPAIRED`, `DEGRADED`, or `PREMATURE_STOP` records inside `<gene>.fasta` / `<gene>.aa.fasta` (legacy `v0.1.0` behavior) should pass `--include-defective-per-gene`; otherwise excluded records and reasons are audited in `manifest.json["per_gene_excluded"]` and `per_gene_dir/per_gene_excluded.tsv`.

---

## 6. Curated Showcase Pointer (`examples/showcase/`)

Four lightweight, reproducible real-world subsets (`304 KB` total; large `.fasta`, `.gb`, `.gbk`, and `.geneious` binaries excluded and reproducible via NCBI E-utilities) are refreshed with verified `Smart-Align v0.2.0` outputs in [`examples/showcase/`](../examples/showcase/README.md):

1. **[`hepadnaviridae_hbv/`](../examples/showcase/hepadnaviridae_hbv/)** — *Hepatitis B virus* (`18` circular genomes, genotypes A–F + recombinants, `NC_003977.2`): `100.0%` `validate` consistency (`9/9` blocks, `3,221` bp), circular rotation (`NC_003977@2`, `MW926562@1399`), `0.0%` FB indels (`0/46`, `0/105` disrupted CDSs).
2. **[`circoviridae_pcv2/`](../examples/showcase/circoviridae_pcv2/)** — *Porcine circovirus 2* (`18` circular genomes, genotypes 2a–2e): auto-orientation (`KJ094606`, `PX068375`), rotation (`PX464744@738`), `100.0%` `validate` consistency (`5/5` blocks, `1,784` bp), and **`0.0%` vs. `60.53%`** FB indels (`0/42` vs. `13/42` disrupted CDSs) against MAFFT.
3. **[`flaviviridae_denv/`](../examples/showcase/flaviviridae_denv/)** — *Dengue virus serotypes 1–4* (`16` linear genomes, `4` per serotype incl. all 4 RefSeqs): `100.0%` `validate` consistency (`3/3` blocks, `10,783` bp), and **`0.0%` vs. `54.17%`** FB indels (`0/16` vs. `16/16` [`100.0%`] disrupted polyproteins) against MAFFT.
4. **[`orthomyxoviridae_flua/`](../examples/showcase/orthomyxoviridae_flua/)** — *Influenza A virus* (`15` complete 8-segment strains = `120` records across H1N1, H3N2, H5N1, H9N2): Pass-3 segment merging unifies all 120 records into **8/8 exact genomic segments** (`13,371` audited columns, `270/270 INTACT`, `100.0%` weighted `validate` consistency), with **`0.0%` vs. `33.76%`** FB indels (`0/168` vs. `28/168` disrupted CDSs) against MAFFT.
