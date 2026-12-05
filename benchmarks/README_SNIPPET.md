## Virosphere Benchmark & Example Results (`v0.2.0`)

`Smart-Align v0.2.0` was re-benchmarked end-to-end against orientation- and rotation-matched `MAFFT v7.490 (--auto)` across the exact **10 frozen NCBI GenBank viral panels** (**1,049 records**, **18 unified segment clusters**, **5,112 annotated CDS features**, **5,008 intact input CDSs**).

### Before (`v0.1.0`) vs. After (`v0.2.0`) Highlights

* **Validation & Codon Integrity (`6/10 → 9/10` PASS):** `coronaviridae` (`99.78% → 100.00%`), `hepadnaviridae` (`99.94% → 100.00%`), and `adenoviridae` (`97.86% → 100.00%`) all advance to **100.00% PASS**. In `retroviridae` (`99.98%`, `CDS_nef` fixed and `0` `NON_COLLINEAR`), only a single 2-column `CDS_gag` gag-pol `-1` PRF boundary convention offset in `NC_001802` remains.
* **100% HyPhy/PAML Per-Gene Cleanliness (`5/10 → 10/10` PASS):** Default defective-record quarantine (`FRAMESHIFT_REPAIRED`, `DEGRADED`, `PREMATURE_STOP` logged to `manifest.json` and `per_gene_excluded.tsv`) plus Paramyxoviridae RNA-editing synthesis and locus-based synonym clustering achieve **100.0% mod-3** and **100.0% zero internal stops** across all **116 per-gene MSAs** in all 10 families.
* **Segment Merging & Collinearity:** Pass-3 cluster merging unifies `orthomyxoviridae` (**`18 → 8` segments**) and `arenaviridae` (**`11 → 2` segments**) with **0 false merges**; false `NON_COLLINEAR` warnings drop **`10 → 0`** (`10/10` clean); lossless round-trip remains **`10/10` PASS**.
* **Frame-Breaking Indels & Runtime / Memory:** Pooled frame-breaking internal CDS gap runs drop **`960 (5.36%) → 754 (4.24%)`** (`hepadnaviridae` `90 → 0`, `coronaviridae` `271 → 68`), preserving **87.58%** (`4,386/5,008`) of intact input CDSs with zero frame breaks versus **59.13%** (`2,961/5,008`) in Naive MAFFT (**8.35×** lower frame-breaking rate: `4.24%` vs. `35.41%`). Total wall-clock runtime improves **4.24×** (**`2,901.64s → 684.27s`**) and max peak RSS drops **76.2%** (**`3,786.55 MB → 902.02 MB`**).

### Compact Benchmark Summary (`Smart-Align v0.2.0` vs. `MAFFT --auto`)

| Family (Scope) | `N` (Segs) | Median Len (bp) | Time (`v0.1 → v0.2`) | Peak RSS (`v0.1 → v0.2`) | `validate` Cons. (%) | SA FB Indels (%) [Disr. CDS] | MAFFT FB Indels (%) [Disr. CDS] | HyPhy `per_gene` |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| `coronaviridae` (PEDV) | 70 (1) | 28,038.0 | 579.02s → **69.18s** | 3,786.5 → **802.5 MB** | **PASS 100.00%** | 6.37% [68/428] | 1.54% [3/428] | **PASS** (8 MSAs) |
| `flaviviridae` (DENV-1–4) | 90 (1) | 10,648.5 | 271.17s → **74.43s** | 1,258.8 → **902.0 MB** | **PASS 100.00%** | **0.00% [0/88]** | 55.15% [88/88] | **PASS** (1 MSA) |
| `picornaviridae` (Enterovirus A) | 70 (1) | 7,372.5 | 158.05s → **38.34s** | 754.9 → **637.2 MB** | **PASS 100.00%** | **0.00% [0/70]** | 42.24% [70/70] | **PASS** (1 MSA) |
| `paramyxoviridae` (Measles) | 70 (1) | 15,871.5 | 110.02s → **41.44s** | 305.9 → **207.6 MB** | **PASS 100.00%** | **0.00% [0/560]** | 0.00% [0/560] | **PASS** (8 MSAs) |
| `orthomyxoviridae` (Influenza A) | 372 (8) | 1,557.0 | 437.01s → **109.50s** | 159.9 → **126.7 MB** | **PASS 100.00%** | **0.00% [0/531]** | 30.04% [95/531] | **PASS** (12 MSAs) |
| `arenaviridae` (Lassa virus) | 72 (2) | 5,283.5 | 397.30s → **70.86s** | 881.5 → **623.1 MB** | **PASS 100.00%** | **0.00% [0/139]** | 44.62% [33/139] | **PASS** (4 MSAs) |
| `circoviridae` (PCV2) | 90 (1) | 1,767.0 | 45.60s → **12.28s** | 80.8 → **71.0 MB** | **PASS 100.00%** | **0.00% [0/199]** | 67.42% [90/199] | **PASS** (3 MSAs) |
| `hepadnaviridae` (HBV) | 90 (1) | 3,212.0 | 123.57s → **55.53s** | 191.0 → **168.2 MB** | **PASS 100.00%** | **0.00% [0/495]** | 25.32% [177/495] | **PASS** (9 MSAs) |
| `retroviridae` (HIV-1 Group M) | 70 (1) | 8,997.5 | 499.55s → **94.92s** | 774.3 → **195.7 MB** | FAIL 99.98% | 6.05% [321/513] | 39.19% [512/513] | **PASS** (10 MSAs) |
| `adenoviridae` (HAdV-C) | 55 (1) | 35,915.0 | 280.34s → **117.80s** | 365.2 → **396.4 MB** | **PASS 100.00%** | 3.92% [233/1,985] | 30.78% [979/1,985] | **PASS** (60 MSAs) |
| **Total (10 Panels)** | **1,049 (18)** | — | **2,901.64s → 684.27s (4.24×)** | **3,786.5 → 902.0 MB (-76.2%)** | **9/10 PASS** | **4.24% [622/5,008]** | **35.41% [2,047/5,008]** | **10/10 PASS (116 MSAs)** |

* **Full `v0.2.0` Report & Scorecard:** [`benchmarks/virosphere_benchmark_report.md`](benchmarks/virosphere_benchmark_report.md)
* **Figures:** [`fig1_frame_disruption_comparison.png`](benchmarks/figures/fig1_frame_disruption_comparison.png) | [`fig2_virosphere_overview.png`](benchmarks/figures/fig2_virosphere_overview.png) | [`fig3_v01_vs_v02_improvement.png`](benchmarks/figures/fig3_v01_vs_v02_improvement.png)
* **Reproducible Curated Showcases (`304 KB`):** [`examples/showcase/`](examples/showcase/README.md) — ready-to-inspect `hepadnaviridae_hbv`, `circoviridae_pcv2`, `flaviviridae_denv`, and unified 8-segment `orthomyxoviridae_flua` subsets (accession lists, `v0.2.0` manifests, QC TSVs, block tables, NEXUS partitions, and validation outputs).
