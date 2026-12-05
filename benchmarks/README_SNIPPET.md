## Virosphere Benchmark & Example Results

`Smart-Align v0.1.0` was benchmarked end-to-end against orientation- and rotation-matched `MAFFT v7.490 (--auto)` across **10 diverse viral families** curated directly from NCBI GenBank (**1,049 records**, **37 segment clusters**, **5,112 annotated CDS features**, **4,989 intact input CDSs**).

* **Lossless round-trip & downstream serialization:** `10/10` panels passed byte-for-byte lossless reconstruction, Biopython `SeqIO` `.gbk` parsing, cumulative-phase `.gff3` integrity, and contiguous `1..L` NEXUS partition coverage (`0` primary crashes; `5/10` panels passed HyPhy/PAML-ready `--per-gene-dir` checks, with `5/10` flagged for `v0.2.0` per-gene filtering).
* **Frame-breaking indel reduction:** Across all `4,989` intact input CDSs, Smart-Align cut frame-breaking (non-mod-3) internal CDS gap runs **5.86×** (`5.36%` [`960/17,900`] vs. `35.03%` [`5,629/16,071`] in MAFFT) and reduced disrupted intact CDSs **2.32×** (`829/4,989` [`16.62%`] vs. `1,927/4,989` [`38.62%`]), achieving **0.0% frame-breaking indels** and **100.0% `smart-align validate` codon consistency** across 6 of 10 families (`flaviviridae`, `picornaviridae`, `paramyxoviridae`, `orthomyxoviridae`, `arenaviridae`, `circoviridae`).
* **Transparent `v0.1.0` forensic baseline:** Four panels (`coronaviridae` `99.78%`, `hepadnaviridae` `99.94%`, `retroviridae` `99.98%`, `adenoviridae` `97.86%`) scored `< 100%` in `validate` (plus false `NON_COLLINEAR` warnings on `1` HIV-1 and `7` HAdV-C records and `69` `DEGRADED` calls on PEDV micro-overlaps); all `32` forensic findings (14 Category A bugs, 8 Category B GenBank quirks, 10 Category C viral biology) and the prioritized `v0.2.0` roadmap are documented in the full report.

### Compact Benchmark Summary (`Smart-Align v0.1.0` vs. `MAFFT --auto`)

| Family (Scope) | `N` (Segs) | Median Len (bp) | Lossless | `validate` Cons. (%) | SA FB Indels (%) [Disr. CDS] | MAFFT FB Indels (%) [Disr. CDS] | HyPhy `per_gene` |
|---|---:|---:|:---:|---:|---:|---:|:---:|
| `coronaviridae` (PEDV) | 70 (1) | 28,038.0 | PASS | FAIL 99.78% | 19.84% [271/428] | 1.54% [3/428] | FAIL (8/9 mod3) |
| `flaviviridae` (DENV-1–4) | 90 (1) | 10,648.5 | PASS | PASS 100.00% | **0.00% [0/88]** | 55.15% [88/88] | PASS (1/1) |
| `picornaviridae` (Enterovirus A) | 70 (1) | 7,372.5 | PASS | PASS 100.00% | **0.00% [0/70]** | 43.42% [70/70] | PASS (1/1) |
| `paramyxoviridae` (Measles) | 70 (1) | 15,871.5 | PASS | PASS 100.00% | 0.00% [0/541] | 0.00% [0/541] | FAIL (7/8 mod3) |
| `orthomyxoviridae` (Influenza A) | 372 (18) | 1,557.0 | PASS | PASS 100.00% | 0.00% [0/531] | 0.00% [0/531] | PASS (24/24) |
| `arenaviridae` (Lassa virus) | 72 (11) | 5,283.5 | PASS | PASS 100.00% | **0.00% [0/139]** | 20.20% [8/139] | PASS (22/22) |
| `circoviridae` (PCV2) | 90 (1) | 1,767.0 | PASS | PASS 100.00% | **0.00% [0/199]** | 67.42% [90/199] | PASS (3/3) |
| `hepadnaviridae` (HBV) | 90 (1) | 3,212.0 | PASS | FAIL 99.94% | **6.32% [90/495]** | 25.32% [177/495] | FAIL (9/10 0-stop) |
| `retroviridae` (HIV-1 Group M) | 70 (1) | 8,997.5 | PASS | FAIL 99.98% | **6.05% [321/513]** | 38.70% [512/513] | FAIL (0/10 mod3) |
| `adenoviridae` (HAdV-C) | 55 (1) | 35,915.0 | PASS | FAIL 97.86% | **2.48% [147/1,985]** | 30.78% [979/1,985] | FAIL (53/63 mod3) |
| **Total (10 Panels)** | **1,049 (37)** | — | **10/10** | **6/10 PASS** | **5.36% [829/4,989]** | **35.03% [1,927/4,989]** | **5/10 PASS (151 MSAs)** |

* **Full Report & Forensic Roadmap:** [`benchmarks/virosphere_benchmark_report.md`](benchmarks/virosphere_benchmark_report.md)
* **Figures:** [`benchmarks/figures/fig1_frame_disruption_comparison.png`](benchmarks/figures/fig1_frame_disruption_comparison.png) | [`benchmarks/figures/fig2_virosphere_overview.png`](benchmarks/figures/fig2_virosphere_overview.png)
* **Reproducible Curated Showcases (`~230 KB`):** [`examples/showcase/`](examples/showcase/README.md) — ready-to-inspect `hepadnaviridae_hbv`, `circoviridae_pcv2`, `flaviviridae_denv`, and `orthomyxoviridae_flua` subsets (accession lists, manifests, QC TSVs, block tables, NEXUS partitions, and validation outputs).
