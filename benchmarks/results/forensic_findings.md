# Smart-Align v0.1.0 Virosphere Benchmark — Forensic Findings & v0.2.0 Roadmap

**Generated (UTC):** `2026-12-05T03:51:15Z`  
**Panels Inspected:** 10 (`coronaviridae`, `flaviviridae`, `picornaviridae`, `paramyxoviridae`, `orthomyxoviridae`, `arenaviridae`, `circoviridae`, `hepadnaviridae`, `retroviridae`, `adenoviridae`)  
**Findings Summary:** **32 total** — Category A (Smart-Align v0.1.0 Bugs): **14** | Category B (GenBank Annotation Quirks): **8** | Category C (True Viral Biology): **10**

## 1. Executive Cross-Panel Anomaly Matrix

| Family | N (Segs) | Primary | Lossless | Validate (%) | SA FB Indels (%) | MAFFT FB Indels (%) | QC Anomalies (DEG/ABS/FS/STOP/BT/NC) | Per-Gene HyPhy (Mod3% / 0-Stop%) |
|---|---:|---|---|---:|---:|---:|---|---|
| `coronaviridae` | 70 (1) | PASS | PASS | FAIL (99.7784%, min 99.62%) | 19.84% (271/428) | 1.54% (3/428) | DEG=69, ABS=0, FS=0, STOP=1, BT=1, NC=0 | FAIL (88.89% / 100.00%) |
| `flaviviridae` | 90 (1) | PASS | PASS | PASS (100.0000%, min 100.00%) | 0.00% (0/88) | 55.15% (88/88) | DEG=0, ABS=0, FS=0, STOP=0, BT=0, NC=0 | PASS (100.00% / 100.00%) |
| `picornaviridae` | 70 (1) | PASS | PASS | PASS (100.0000%, min 100.00%) | 0.00% (0/70) | 43.42% (70/70) | DEG=0, ABS=0, FS=0, STOP=0, BT=0, NC=0 | PASS (100.00% / 100.00%) |
| `paramyxoviridae` | 70 (1) | PASS | PASS | PASS (100.0000%, min 100.00%) | 0.00% (0/541) | 0.00% (0/541) | DEG=0, ABS=19, FS=0, STOP=0, BT=0, NC=0 | FAIL (87.50% / 100.00%) |
| `orthomyxoviridae` | 372 (18) | PASS | PASS | PASS (100.0000%, min 100.00%) | 0.00% (0/531) | 0.00% (0/531) | DEG=0, ABS=0, FS=0, STOP=0, BT=0, NC=0 | PASS (100.00% / 100.00%) |
| `arenaviridae` | 72 (11) | PASS | PASS | PASS (100.0000%, min 100.00%) | 0.00% (0/139) | 20.20% (8/139) | DEG=0, ABS=0, FS=0, STOP=0, BT=0, NC=0 | PASS (100.00% / 100.00%) |
| `circoviridae` | 90 (1) | PASS | PASS | PASS (100.0000%, min 100.00%) | 0.00% (0/199) | 67.42% (90/199) | DEG=0, ABS=0, FS=0, STOP=0, BT=0, NC=0 | PASS (100.00% / 100.00%) |
| `hepadnaviridae` | 90 (1) | PASS | PASS | FAIL (99.9426%, min 99.73%) | 6.32% (90/495) | 25.32% (177/495) | DEG=1, ABS=2, FS=1, STOP=40, BT=0, NC=0 | FAIL (100.00% / 90.00%) |
| `retroviridae` | 70 (1) | PASS | PASS | FAIL (99.9789%, min 99.85%) | 6.05% (321/513) | 38.70% (512/513) | DEG=3, ABS=2, FS=33, STOP=8, BT=2, NC=1 | FAIL (0.00% / 50.00%) |
| `adenoviridae` | 55 (1) | PASS | PASS | FAIL (97.8614%, min 14.43%) | 2.48% (147/1985) | 30.78% (979/1985) | DEG=32, ABS=45, FS=4, STOP=1, BT=19, NC=9 | FAIL (84.13% / 95.24%) |

## 2. Category A — Genuine Smart-Align v0.1.0 Bugs

| Rank | ID | Family | Sev | Freq | Impact | Title | Stage / Source | Sample Accessions |
|---:|---|---|---|---:|---:|---|---|---|
| 1 | `F-A03` | `hepadnaviridae` | high | 90 | 9.0 | Split-codon boundary padding (suffix_cols=2 / prefix_cols=2) inserts 1-nt gap at CDS_P_part1|OVERLAP_P_S seam across all 90 HBV genomes | `src/smart_align/aligner.py:1240-1310,2060-2117; src/smart_align/validator.py:1746-1809` | `AB014366, AB194948, AB674411, AB674412, AB674413 (+85 more)` |
| 2 | `F-A02` | `coronaviridae` | critical | 69 | 9.5 | 1-nt OVERLAP_S_ORF3 stretched to 26 cols & misclassified DEGRADED (68 records); OVERLAP_ORF3_E stretched to 219 cols | `src/smart_align/partitioner.py:2288-2326; src/smart_align/aligner.py:1321-1336,2118-2318` | `KR265786, KR265845, KT860508, KT941120, KU380331 (+65 more)` |
| 3 | `F-A01` | `coronaviridae` | critical | 62 | 10.0 | -1 PRF ORF1ab_part1 stretched 47 nt past ribosomal slippage site by ORF1a matching in union mode | `src/smart_align/partitioner.py:1480-1561,2637-4480; src/smart_align/validator.py:1746-1809` | `KR265786, KR265845, KT860508, KT941120, KU380331 (+65 more)` |
| 10 | `F-A07` | `adenoviridae` | critical | 28 | 9.5 | validator.py Case-4 heuristic + opposite-strand/alt-isoform CDS matching causes 5 false block failures (CR1-beta0, E4 ORF6/7_part1, pol_part2, pTP_part2, RID-alpha/ORF4) | `src/smart_align/validator.py:1311-1427,1434-1445` | `AC_000017, LC791170, OP921948, OR999279, PP386306 (+9 more)` |
| 14 | `F-A08` | `orthomyxoviridae` | high | 18 | 8.0 | assign_segments() over-splits 8 Influenza A segments into 18 subtype/clade clusters | `src/smart_align/preprocess.py:768-1176` | `PV717757, PV717767, PX632400, PX632403, PX632404 (+13 more)` |
| 15 | `F-A12` | `paramyxoviridae` | medium | 19 | 7.5 | write_per_gene_msas leaks 1-nt frameshift-repair gap 'AA-' at P/V/W RNA-editing site in P_V_C_2.fasta | `src/smart_align/stitcher.py:703-825` | `MW916919, MW916921, MW916922, MW916923, MW916924 (+14 more)` |
| 19 | `F-A13` | `adenoviridae` | medium | 13 | 7.5 | write_per_gene_msas exports 10 split-codon & 3 premature-stop genes (and fragments synonymous genes into 63 files) | `src/smart_align/stitcher.py:479-523,773-825` | `AC_000008, LC068713, LC068718, LC703522, LC791182 (+8 more)` |
| 20 | `F-A09` | `arenaviridae` | high | 11 | 8.0 | assign_segments() over-splits 2 Lassa virus segments (L & S) into 11 lineage clusters | `src/smart_align/preprocess.py:768-1176` | `MG812641, MG812674, OL774858, OL774861, OL774863 (+6 more)` |
| 21 | `F-A10` | `retroviridae` | high | 10 | 8.5 | write_per_gene_msas exports FRAMESHIFT_REPAIRED split-codon gaps and PREMATURE_STOP codons across all 10 HIV-1 genes | `src/smart_align/stitcher.py:412-827` | `KF716476, MN153478, MN153480, MN153482, MN153486 (+18 more)` |
| 23 | `F-A04` | `adenoviridae` | critical | 7 | 8.5 | False NON_COLLINEAR displaced_coding_region triggered on 7 collinear HAdV-C strains via adjacent LIFTOVER overrun | `src/smart_align/partitioner.py:1153-1174,2577-2593` | `LC791187, LC791189, LC851168, LC851176, LC851184 (+2 more)` |
| 24 | `F-A06` | `retroviridae` | high | 7 | 8.0 | validator.py heuristic Case-4 column inference breaks codon triplets (retro CDS_nef width=836) | `src/smart_align/validator.py:1434-1445` | `MN153492, MW006067, OK392124, OK392125, OR496590` |
| 27 | `F-A14` | `hepadnaviridae` | medium | 2 | 6.5 | write_per_gene_msas exports internal '*' stop codons in C.aa.fasta for PreCore G1896A mutants | `src/smart_align/stitcher.py:568-621,804-825` | `AB014366, AB194948` |
| 28 | `F-A05` | `retroviridae` | high | 1 | 8.5 | False NON_COLLINEAR anchor_order_inversion on HIV-1 RefSeq NC_001802 when own_matched=False | `src/smart_align/partitioner.py:1094-1097,2588,5534` | `NC_001802` |
| 30 | `F-A11` | `coronaviridae` | medium | 1 | 7.0 | write_per_gene_msas 50% reciprocal overlap rejects truncated MK796238 OFR3 and re-includes post-stop sequence ('TC-' split codon) | `src/smart_align/stitcher.py:470,623-819` | `MK796238` |

### `F-A03` (hepadnaviridae — HIGH, rank #1): Split-codon boundary padding (suffix_cols=2 / prefix_cols=2) inserts 1-nt gap at CDS_P_part1|OVERLAP_P_S seam across all 90 HBV genomes
- **Stage / Location:** `aligner & validator` — `src/smart_align/aligner.py:1240-1310,2060-2117; src/smart_align/validator.py:1746-1809`
- **Frequency x Impact:** `90 * 9.0 = 810.0`
- **Evidence:** smart-align validate: CDS_P_part1_2458_2853 99.75% (80 discordant records, 1 col each), OVERLAP_P_S_2853_3221 99.73% (10 genotype-D discordant records, 1 col each); benchmark_summary: sa_frame_breaking_indels_pct=6.32% (90/495 disrupted P/pol CDSs, all at aln col 3140).
- **Root Cause:** In 80 HBV genomes (LC773632 etc.), CDS_P_part1_2458_2853 (pre=1) ends with 1 split-codon base (suf=1), whereas in 10 Genotype D/variant genomes (PZ954311 etc.) PreS1 starts 2 nt shifted, leaving suf=2 in P_part1 and pre=2 in OVERLAP_P_S. aligner.py pads suffix_cols to max_sfx=2 independently per block, placing a 1-nt gap '-' at col 3140 in the 80 genomes and at col 3141 in the 10 genomes inside the continuous Polymerase exon.
- **Accessions (90):** `AB014366, AB194948, AB674411, AB674412, AB674413, AB674416, AB674424, AB674425, LC150335, LC773632, LC791220, LC884508, LC886235, LC886238, MW926561, MW926562, MW926563, MW926564, MW926565, MW926566, NC_003977, OP009528, OP009532, OR250048, OR250060, OR250061, OR250062, OR936041, PP445053, PQ046054, PV526052, PV526127, PV526134, PV526187, PV526211, PV526231, PX116402, PX116419, PX116421, PX116425, PX116426, PX116461, PX116509, PX116511, PX116514, PZ495690, PZ495691, PZ495692, PZ495786, PZ495791, PZ495792, PZ495795, PZ495803, PZ495813, PZ495816, PZ495819, PZ495832, PZ495839, PZ495841, PZ495842, PZ495843, PZ495849, PZ495855, PZ495858, PZ495859, PZ495860, PZ495862, PZ495863, PZ495864, PZ495867, PZ495868, PZ495869, PZ495870, PZ495882, PZ577797, PZ954292, PZ954294, PZ954308, PZ954310, PZ954311, PZ954313, PZ954318, PZ954339, PZ954348, PZ954349, PZ954351, PZ954357, QB060665, QB060667, QB060671`
- **v0.2.0 Action:** When a continuous CDS spans a CDS|CDS_OVERLAP boundary whose split-codon offset varies across strains (e.g. HBV PreS1 start variation), bridge or jointly align the boundary codon rather than inserting uncoupled 1-nt boundary gaps inside suffix_cols/prefix_cols.

### `F-A02` (coronaviridae — CRITICAL, rank #2): 1-nt OVERLAP_S_ORF3 stretched to 26 cols & misclassified DEGRADED (68 records); OVERLAP_ORF3_E stretched to 219 cols
- **Stage / Location:** `partitioner & aligner` — `src/smart_align/partitioner.py:2288-2326; src/smart_align/aligner.py:1321-1336,2118-2318`
- **Frequency x Impact:** `69 * 9.5 = 655.5`
- **Evidence:** qc.tsv: OVERLAP_S_ORF3_24812_24813 classified DEGRADED in 68/70 records (including reference PZ188955), LIFTOVER in MH726390 & OR596889 (aln 25069..25095, L=26); OVERLAP_ORF3_E_25467_25487 stretched to L=219 (prefix_cols=188, 199 case4_insertion_cols) by truncated ORF3 in PZ495893; sa_coronaviridae.fasta: 7-nt gap in S (25069..25076) and 13-nt gap in ORF3/E (25964..25977) across 68+ genomes.
- **Root Cause:** In MH726390 and OR596889, Spike ends 26 nt earlier, separating S and ORF3 by a non-coding spacer; LIFTOVER mapped the 1-nt OVERLAP_S_ORF3 block onto that 26-nt spacer, inserting a 7-nt (non-mod-3) prefix gap inside S across all 68 normal PEDV records. Because the normal 1-nt overlap has len(raw_seq)=1 < 3 while MH726390/OR596889 have 26 nt, aligner.py:1321-1336 routed all 68 intact 1-nt records (even PZ188955) into Case-4 DEGRADED. Similarly, PZ495893's truncated ORF3 pulled 219 nt of sequence into OVERLAP_ORF3_E, injecting a 13-nt (non-mod-3) internal gap across ORF3 and E in the other 69 genomes.
- **Accessions (70):** `KR265786, KR265845, KT860508, KT941120, KU380331, MH726365, MH726367, MH726368, MH726370, MH726372, MH726373, MH726374, MH726376, MH726380, MH726382, MH726383, MH726384, MH726390, MH726392, MH726393, MH726394, MH726395, MH726401, MH726404, MH726407, MK071624, MK071638, MK558089, MK644604, MK644605, MK673545, MK796238, MK841495, MN056942, MW143081, MW143084, MW143090, MW143093, MW143094, NC_003436, ON944188, OR085234, OR085239, OR085287, OR085297, OR596889, PP958821, PQ846960, PV036765, PV036772, PV036774, PV036781, PV524657, PV805677, PX482648, PX482652, PX578469, PX578477, PX578499, PX578502, PX578512, PX955317, PX996112, PZ105934, PZ126941, PZ188955, PZ495893, PZ730012, PZ949040, QB148670`
- **v0.2.0 Action:** In aligner.py:1321-1336, never classify a reference-length <3 nt micro-overlap block as DEGRADED; in partitioner.py, bound LIFTOVER expansion of CDS_OVERLAP blocks when an adjacent gene terminates early so non-coding intergenic spacers remain in NON_CODING blocks.

### `F-A01` (coronaviridae — CRITICAL, rank #3): -1 PRF ORF1ab_part1 stretched 47 nt past ribosomal slippage site by ORF1a matching in union mode
- **Stage / Location:** `partitioner & validator` — `src/smart_align/partitioner.py:1480-1561,2637-4480; src/smart_align/validator.py:1746-1809`
- **Frequency x Impact:** `62 * 10.0 = 620.0`
- **Evidence:** smart-align validate: Block 'CDS_ORF1ab_part1_311_12635' codon consistency 99.62% < 100.00% (62 discordant records: 47 cols in MH726384 et al., 32 cols in NC_003436/PZ188955-cohort, 5 in MK673545, 2 in MK796238, 1 in MK071624); Block 'CDS_ORF1ab_part2_12635_20652' 99.83% (MK071624: 1, QB148670: 14); benchmark_summary: sa_disrupted_intact_cds_count=271/428 (19.84% frame-breaking gap runs).
- **Root Cause:** In --block-mode union, _match_cds_segments_by_overlap and _build_blocks_union matched single-exon ORF1a annotations (which continue 45-47 nt past the -1 PRF slippery site to the ORF1a stop codon in PV805677/PV524657/MK796238/MK673545) onto CDS_ORF1ab_part1_311_12635, stretching aln 383..12775 with suffix_cols=2. This injected a 32-nt or 47-nt (non-mod-3) gap between ORF1ab exon 1 and its 1-nt-overlapping exon 2 (aln 12742..20892). Additionally, validator.py:1778-1782 treated the 1-nt PRF overlap seam as an intra-exon gap (because sm_seg[1] starts 1 nt left of g_s), flagging 62 ORF1ab records (and MK071624/QB148670 in part2 due to +/-1 nt GenBank PRF join offset).
- **Accessions (70):** `KR265786, KR265845, KT860508, KT941120, KU380331, MH726365, MH726367, MH726368, MH726370, MH726372, MH726373, MH726374, MH726376, MH726380, MH726382, MH726383, MH726384, MH726390, MH726392, MH726393, MH726394, MH726395, MH726401, MH726404, MH726407, MK071624, MK071638, MK644604, MK644605, MK673545, MK796238, MK841495, MW143081, MW143084, MW143090, MW143093, MW143094, NC_003436, ON944188, OR085234, OR085239, OR085287, OR085297, OR596889, PQ846960, PV036772, PV036774, PV036781, PX482648, PX482652, PX578469, PX578477, PX578499, PX578502, PX578512, PX955317, PX996112, PZ126941, PZ188955, PZ495893, PZ730012, PZ949040, MK558089, MN056942, PP958821, PV524657, PV805677, PZ105934, MK071624, QB148670`
- **v0.2.0 Action:** Split any ORF1a 3' extension downstream of a ribosomal_slippage junction into a dedicated trailing block (never stretch a PRF part1 block past the slippage coordinate), and exempt 1-2 nt PRF overlap seams from intra-exon gap checks in validator.py:1778-1782 alongside circular wrap seams.

### `F-A07` (adenoviridae — CRITICAL, rank #10): validator.py Case-4 heuristic + opposite-strand/alt-isoform CDS matching causes 5 false block failures (CR1-beta0, E4 ORF6/7_part1, pol_part2, pTP_part2, RID-alpha/ORF4)
- **Stage / Location:** `validator (_audit_coding_block)` — `src/smart_align/validator.py:1311-1427,1434-1445`
- **Frequency x Impact:** `28 * 9.5 = 266.0`
- **Evidence:** smart-align validate: CDS_E4 ORF6/7_part1_33952_34046 14.43% (PX461421/420/415, PX687338: 83 cols each); CDS_pol_part2_5716_8580 89.54% (PQ581170/1171: 276, OR999279: 300); CDS_pTP_part2_8782_10587 99.21% (PQ581170/1171: 16); CDS_E3 CR1-beta0_29387_29804 95.21% (PX255352 et al.: 21, LC791170/OP921948: 3); CDS_E3 RID-alpha 50.0% & CDS_E4 ORF4 48.84% (PP386306: 138, 177).
- **Root Cause:** Three validator bugs combined in adenoviridae: (1) validator.py:1435 heuristic Case-4 detector removed 3 partial triplet columns [171, 172, 195] in CR1-beta0, frame-shifting 21 valid columns 174..194; (2) validator.py:1315-1316 (pool = same_strand if same_strand else overlapping_cds) fell back to opposite-strand CDSs when pol/pTP were unannotated (matching + strand 13.6/16.7 kDa protein) or when PP386306 had wrong-strand GenBank features; (3) validator.py:1365 skipped alternative-frame filtering on block_type=='CDS', matching alternative E4 splice isoforms (PX461421 20/27/32 kDa, PX687338 E4) against cleanly lifted-over E4 ORF6/7_part1.
- **Accessions (14):** `AC_000017, LC791170, OP921948, OR999279, PP386306, PQ581170, PQ581171, PX146720, PX146725, PX255352, PX461415, PX461420, PX461421, PX687338`
- **v0.2.0 Action:** Restrict validator CDS auditing to same_strand only (never fall back to opposite-strand features), exclude unanchored LIFTOVER/CODON_SNAPPED records from being audited against unrelated alternative-frame splice isoforms on CDS blocks, and disable heuristic Case-4 inference when metadata supplies case4_insertion_cols.

### `F-A08` (orthomyxoviridae — HIGH, rank #14): assign_segments() over-splits 8 Influenza A segments into 18 subtype/clade clusters
- **Stage / Location:** `preprocess (assign_segments)` — `src/smart_align/preprocess.py:768-1176`
- **Frequency x Impact:** `18 * 8.0 = 144.0`
- **Evidence:** manifest.json: 18 segment tags for 372 Influenza A records: HA split into 5 clusters (QB417193 n=9, PV717757 n=13, PX632403 n=7, QB416400 n=8, QB401272 n=12), NA into 3 (17,22,11), NS into 3 (34,11,2), PB2 into 2 (17,21), NP into 2 (8,40); only PB1 (n=40), PA (n=55), M (n=45) stayed single.
- **Root Cause:** assign_segments Pass 1 (preprocess.py:1045-1058) clusters using a strict 13-mer nucleotide containment threshold >= 0.06 against a single seed record, which mathematically fails below ~80.5% nucleotide identity (0.80^13 = 0.055). Divergent HA/NA subtypes and NS/PB2/NP clades each form >=2-member clusters, and Pass 2 (preprocess.py:1104-1175) explicitly merges only singletons (len(members)==1), leaving multi-member clusters of the same segment fragmented.
- **Accessions (18):** `PV717757, PV717767, PX632400, PX632403, PX632404, PX632405, PX859855, QB401272, QB416400, QB416404, QB417193, QB417194, QB417195, QB417196, QB417197, QB417200, QB417206, QB417207`
- **v0.2.0 Action:** Add a Pass-3 hierarchical cluster-to-cluster merge in assign_segments() using AA 5-mer containment, MAFFT verification, and optional GenBank /segment qualifier matching so multi-member clades coalesce.

### `F-A12` (paramyxoviridae — MEDIUM, rank #15): write_per_gene_msas leaks 1-nt frameshift-repair gap 'AA-' at P/V/W RNA-editing site in P_V_C_2.fasta
- **Stage / Location:** `stitcher (write_per_gene_msas)` — `src/smart_align/stitcher.py:703-825`
- **Frequency x Impact:** `19 * 7.5 = 142.5`
- **Evidence:** downstream_checks.json: per_gene_mod3_pct=87.5% (1/8 failing): P_V_C_2.fasta: split-codon gap 'AA-' in MW916928 at pos 684 (TTAA-AAAGGGCACAG).
- **Root Cause:** In 19 Measles/Paramyxo records (MW916928, MW916930, OP609664, etc.), the V CDS is annotated as an unjoined 899-nt span lacking the +1 non-templated G edit. write_per_gene_msas aligns those 899-nt spans against PP887450's 900-nt joined V CDS via align_codon_block, triggering Case-3 frameshift repair (AA-) that write_per_gene_msas does not strip/filter.
- **Accessions (19):** `MW916919, MW916921, MW916922, MW916923, MW916924, MW916925, MW916927, MW916928, MW916929, MW916930, MW916931, MW916932, MW916933, OP609650, OP609651, OP609652, OP609653, OP609657, OP609664`
- **v0.2.0 Action:** Detect co-transcriptional RNA-editing notes/motifs in Paramyxoviridae V/W CDSs and exclude FRAMESHIFT_REPAIRED records from HyPhy-ready per-gene codon MSAs.

### `F-A13` (adenoviridae — MEDIUM, rank #19): write_per_gene_msas exports 10 split-codon & 3 premature-stop genes (and fragments synonymous genes into 63 files)
- **Stage / Location:** `stitcher (write_per_gene_msas)` — `src/smart_align/stitcher.py:479-523,773-825`
- **Frequency x Impact:** `13 * 7.5 = 97.5`
- **Evidence:** downstream_checks.json: per_gene_msa_count=63, per_gene_mod3_pct=84.13% (10 split-codon errors), per_gene_zero_internal_stops_pct=95.24% (3 internal stop errors in E3_CR1-beta0, E4_2, E4_ORF4_2).
- **Root Cause:** Same unfiltered per-gene export defect (stitcher.py:412-827) compounded by Simian AdV OP921948, GenBank synonym fragmentation (E2B_3/E2B_4/pol, E4_2/E4_ORF4_2), and missing frameshift/stop filtering.
- **Accessions (13):** `AC_000008, LC068713, LC068718, LC703522, LC791182, LC791189, LC851176, LC851184, OP921948, OR728260, PP386306, PP750815, PX461421`
- **v0.2.0 Action:** Filter FRAMESHIFT_REPAIRED/PREMATURE_STOP records out of HyPhy-ready per-gene MSAs and group per-gene clusters using alignment-coordinate overlap + ref gene names rather than arbitrary raw qualifiers.

### `F-A09` (arenaviridae — HIGH, rank #20): assign_segments() over-splits 2 Lassa virus segments (L & S) into 11 lineage clusters
- **Stage / Location:** `preprocess (assign_segments)` — `src/smart_align/preprocess.py:768-1176`
- **Frequency x Impact:** `11 * 8.0 = 88.0`
- **Evidence:** manifest.json: 11 segment tags for 72 Lassa virus records: L segment split into 6 clusters (MG812674 n=8, OM791229 n=15, OM140826 n=4, PZ239819 n=3, OM140830 n=4, OL774858 n=2); S segment split into 5 clusters (OL774863 n=7, MG812641 n=6, PZ239818 n=3, PX115278 n=17, OL774861 n=3).
- **Root Cause:** Identical root cause to F-A08: Lassa virus lineages (I-IV, ~76-82% NT identity) fall below the Pass-1 13-mer containment cutoff (0.06) and form 11 multi-member clusters (size >= 2) that Pass 2 singleton merging skips.
- **Accessions (11):** `MG812641, MG812674, OL774858, OL774861, OL774863, OM140826, OM140830, OM791229, PX115278, PZ239818, PZ239819`
- **v0.2.0 Action:** Merge homologous multi-member segment clusters via AA 5-mer + MAFFT + /segment metadata in assign_segments().

### `F-A10` (retroviridae — HIGH, rank #21): write_per_gene_msas exports FRAMESHIFT_REPAIRED split-codon gaps and PREMATURE_STOP codons across all 10 HIV-1 genes
- **Stage / Location:** `stitcher (write_per_gene_msas)` — `src/smart_align/stitcher.py:412-827`
- **Frequency x Impact:** `10 * 8.5 = 85.0`
- **Evidence:** downstream_checks.json: per_gene_hyphy_ok=False (0/10 mod3=0.0%, 5/10 stops0=50.0%): asp.fasta ('N--' OL401524), env ('A--' OP169133), gag ('C--' OQ513731), nef ('CA-' MN153492), pol ('A--' OK392124), rev ('N--' OL401524), tat ('CT-' MN153482), vif ('TT-' MN153482), vpr ('C--' MN153492), vpu ('T--' MN153489); '*' stops in asp/env/gag/nef/vif.
- **Root Cause:** write_per_gene_msas (stitcher.py:412-827) re-aligns every gene cluster including FRAMESHIFT_REPAIRED, DEGRADED, and PREMATURE_STOP records, and only strips case4_insertion_cols and terminal stop_cols (lines 773-793), leaving Case-3 1-nt/2-nt frameshift-repair gaps and internal stop codons in <gene>.fasta and <gene>.aa.fasta, breaking HyPhy/PAML compatibility.
- **Accessions (23):** `KF716476, MN153478, MN153480, MN153482, MN153486, MN153489, MN153490, MN153492, MW006060, MW006062, MW006067, NC_001802, OK392124, OK392125, OL401521, OL401524, ON862684, OP169133, OP390172, OQ513731, OR496590, PP212967, PQ046778`
- **v0.2.0 Action:** Filter or mask FRAMESHIFT_REPAIRED, DEGRADED, and PREMATURE_STOP sequences out of HyPhy-ready <gene>.fasta/<gene>.aa.fasta (optionally writing full unfiltered set to <gene>.all.fasta).

### `F-A04` (adenoviridae — CRITICAL, rank #23): False NON_COLLINEAR displaced_coding_region triggered on 7 collinear HAdV-C strains via adjacent LIFTOVER overrun
- **Stage / Location:** `partitioner (_detect_non_collinear_for_block)` — `src/smart_align/partitioner.py:1153-1174,2577-2593`
- **Frequency x Impact:** `7 * 8.5 = 59.5`
- **Evidence:** UserWarning (src/smart_align/__init__.py:502): Non-collinear / rearranged genome detected in record(s): LC791187, LC791189, LC851168, LC851176, LC851184, LC851186, LC851192...; qc.tsv: OVERLAP_33K_22K_26757_26824 seq_start==seq_end (e.g. LC851192 26885..26885), ABSENT, NON_COLLINEAR.
- **Root Cause:** The 7 Japanese HAdV-C records annotate L4 33K exon 2 only (~26885..27122) and omit 22K. Unanchored LIFTOVER overran CDS_22K_26555_26757 up to 26885, squeezing OVERLAP_33K_22K_26757_26824 (67 nt) to span_len=0 (ABSENT). _detect_non_collinear_for_block (partitioner.py:1153-1173) then scanned rec.seq[:26885], found the OVERLAP_33K_22K 11-mers sitting immediately adjacent inside the overrun CDS_22K span, and falsely flagged all 7 collinear genomes as displaced_coding_region.
- **Accessions (7):** `LC791187, LC791189, LC851168, LC851176, LC851184, LC851186, LC851192`
- **v0.2.0 Action:** Exclude a local boundary-overrun buffer (e.g. +/- (ref_len_b + 150) nt) around qs..qe when checking displaced_coding_region, or verify k-mers lie outside neighboring LIFTOVER-expanded blocks.

### `F-A06` (retroviridae — HIGH, rank #24): validator.py heuristic Case-4 column inference breaks codon triplets (retro CDS_nef width=836)
- **Stage / Location:** `validator (_audit_coding_block)` — `src/smart_align/validator.py:1434-1445`
- **Frequency x Impact:** `7 * 8.0 = 56.0`
- **Evidence:** smart-align validate: Block 'CDS_nef protein_8886_9531' coding width 836 (span 9846..10683, prefix=0, suffix=0, case4_ins=1) is not divisible by 3 (blocks.tsv explicitly records aligned_length=837, case4_insertion_cols='').
- **Root Cause:** validator.py:1435 runs heuristic Case-4 column detection whenever interior_c4_cols is empty, failing to distinguish absent metadata from explicit case4_insertion_cols=[]. It matched 1 isolated column inside an excluded DEGRADED/FRAMESHIFT_REPAIRED codon triplet where all non-excluded sequences had '-', subtracting 1 from 837 to produce a false coding_width=836 error.
- **Accessions (5):** `MN153492, MW006067, OK392124, OK392125, OR496590`
- **v0.2.0 Action:** Do not invoke heuristic interior_c4_cols detection when blocks.tsv or manifest.json explicitly supplies the case4_insertion_cols field; when heuristic detection runs without metadata, require contiguous mod-3 runs.

### `F-A14` (hepadnaviridae — MEDIUM, rank #27): write_per_gene_msas exports internal '*' stop codons in C.aa.fasta for PreCore G1896A mutants
- **Stage / Location:** `stitcher (write_per_gene_msas)` — `src/smart_align/stitcher.py:568-621,804-825`
- **Frequency x Impact:** `2 * 6.5 = 13.0`
- **Evidence:** downstream_checks.json: per_gene_zero_internal_stops_pct=90.0% (1/10 failing): C.aa.fasta: '*' stop codon present in 2 record(s) (AB194948, AB014366).
- **Root Cause:** AB194948 and AB014366 annotate full PreCore/Core in GenBank despite carrying the PreCore W28* (G1896A) nonsense mutation; write_per_gene_msas exports PREMATURE_STOP records verbatim into C.aa.fasta.
- **Accessions (2):** `AB014366, AB194948`
- **v0.2.0 Action:** Exclude PREMATURE_STOP records from HyPhy-ready <gene>.fasta/<gene>.aa.fasta when --strip-stops is active.

### `F-A05` (retroviridae — HIGH, rank #28): False NON_COLLINEAR anchor_order_inversion on HIV-1 RefSeq NC_001802 when own_matched=False
- **Stage / Location:** `partitioner (_detect_non_collinear_for_block)` — `src/smart_align/partitioner.py:1094-1097,2588,5534`
- **Frequency x Impact:** `1 * 8.5 = 8.5`
- **Evidence:** UserWarning (src/smart_align/partitioner.py:1911): Non-collinear / rearranged genome detected in record(s): NC_001802; qc.tsv: OVERLAP_vpr protein_tat protein_vpr_5854_5874 ref=5854..5874 seq=5376..5376, LIFTOVER, ABSENT, NON_COLLINEAR; validate.json: Non-collinear / genome rearrangement detected in NC_001802.
- **Root Cause:** In --block-mode union, NC_001802's frameshifted vpr join{5104..5319, 5320..5396} was split across CDS_vpr protein_5644_5854 (5165..5320) and accessory CDS_vpr_5854_5854 (5320..5376, clipped at tat start), collapsing OVERLAP_vpr_tat to 5376..5376 (ov_len=0, own_matched=False). However partitioner.py:2588 (and union equivalent 5534) still passed anchor_entry's span (5104, 5319) as own_anchor_span, tripping a_pe (5319) <= qs - 15 (5361) -> false anchor_order_inversion.
- **Accessions (1):** `NC_001802`
- **v0.2.0 Action:** Pass own_anchor_span to _detect_non_collinear_for_block ONLY when own_matched=True (ov_len > 0), and avoid clipping union accessory extensions across downstream reference OVERLAP boundaries.

### `F-A11` (coronaviridae — MEDIUM, rank #30): write_per_gene_msas 50% reciprocal overlap rejects truncated MK796238 OFR3 and re-includes post-stop sequence ('TC-' split codon)
- **Stage / Location:** `stitcher (write_per_gene_msas)` — `src/smart_align/stitcher.py:470,623-819`
- **Frequency x Impact:** `1 * 7.0 = 7.0`
- **Evidence:** downstream_checks.json: per_gene_mod3_pct=88.89% (1/9 failing): ORF3.fasta: split-codon gap 'TC-' in MK796238 at pos 279 (non-gap len=623 vs raw OFR3 len=276).
- **Root Cause:** MK796238's truncated OFR3 CDS (276 nt) has 41% (< 50%) overlap with PZ188955's 654-nt ORF3 seed, so stitcher.py:470 failed to cluster f_r and fell back to seed_f (full 654-nt span), dragging MK796238's post-stop non-coding sequence and OVERLAP_S_ORF3/ORF3_E non-mod3 gaps into per_gene/ORF3.fasta.
- **Accessions (1):** `MK796238`
- **v0.2.0 Action:** Exclude PREMATURE_STOP/DEGRADED records from HyPhy-ready per_gene MSAs and anchor truncated CDSs by 5'-start + homology rather than requiring >=50% seed_len coverage.

## 3. Category B — Real-World NCBI GenBank Annotation Quirks

| Rank | ID | Family | Sev | Freq | Impact | Title | Stage / Source | Sample Accessions |
|---:|---|---|---|---:|---:|---|---|---|
| 5 | `F-B04` | `retroviridae` | medium | 69 | 7.0 | HIV-1 GenBank records omit pol/env/tat/rev/gag CDS annotations (201 LIFTOVER, 14 CODON_SNAPPED, 2 BOUNDARY_TRIMMED) | `N/A (raw NCBI GenBank input)` | `KU168272, MN153478, MN153480, MN153489, MN153492 (+11 more)` |
| 7 | `F-B03` | `hepadnaviridae` | medium | 58 | 7.0 | HBV GenBank records omit PreCore/Core/X annotations, use gene='?', contain 42 Ns, and use rotated linearizations | `N/A (raw NCBI GenBank input)` | `AB014366, AB194948, AB674411, AB674412, AB674413 (+38 more)` |
| 12 | `F-B05` | `adenoviridae` | high | 25 | 8.0 | HAdV-C GenBank quirks: Simian AdV OP921948 in Mastadenovirus C, opposite-strand PP386306, mislabeled pTP in OR999279, unannotated pol/pTP/22K | `N/A (raw NCBI GenBank input)` | `AC_000008, LC703522, LC756666, LC791182, LC791187 (+22 more)` |
| 16 | `F-B02` | `paramyxoviridae` | medium | 20 | 7.0 | 19 Paramyxoviridae GenBank records annotate edited V CDS as unjoined 899-nt span (plus 1 high-N N CDS) | `N/A (raw NCBI GenBank input)` | `MW916919, MW916921, MW916922, MW916923, MW916924 (+15 more)` |
| 17 | `F-B01` | `coronaviridae` | high | 14 | 8.0 | PEDV GenBank records exhibit missing ORF1ab joins, ORF1a-only entries, missing E CDS, gene typo 'OFR3', and inconsistent PRF join coordinates | `N/A (raw NCBI GenBank input)` | `KU380331, MH726384, MK071624, MK558089, MK673545 (+11 more)` |
| 22 | `F-B06` | `arenaviridae` | low | 16 | 5.0 | 16 Lassa S-segment GenBank records deposited in reverse-complement orientation | `N/A (handled cleanly by src/smart_align/preprocess.py:auto_orient_records)` | `MG812632, MG812650, MG812658, MG812667, MG812679 (+11 more)` |
| 26 | `F-B07` | `circoviridae` | low | 4 | 5.0 | PCV2 GenBank records include 2 reverse-complement submissions, 1 shifted circular origin (+738 nt), and 1 5'-partial Rep | `N/A (handled cleanly by preprocess.py)` | `KJ094606, PX068375, PX464744, PX661867` |
| 29 | `F-B08` | `flaviviridae` | low | 2 | 4.0 | 2 DENV GenBank records carry 5'-partial (<) polyprotein CDS coordinates | `N/A (handled cleanly)` | `OQ427011, OQ427031` |

### `F-B04` (retroviridae — MEDIUM, rank #5): HIV-1 GenBank records omit pol/env/tat/rev/gag CDS annotations (201 LIFTOVER, 14 CODON_SNAPPED, 2 BOUNDARY_TRIMMED)
- **Stage / Location:** `raw GenBank input` — `N/A (raw NCBI GenBank input)`
- **Frequency x Impact:** `69 * 7.0 = 483.0`
- **Evidence:** qc.tsv: 201 LIFTOVER, 14 CODON_SNAPPED (all in CDS_envelope glycoprotein_8743_8885), 2 BOUNDARY_TRIMMED (OL401524); raw/retroviridae.gb: OL401524 lacks pol/rev/env/asp, OK392124 lacks gag/pol/vif, KU168272 has 5'-partial pol <2106:5121.
- **Root Cause:** Real-world HIV-1 GenBank submissions frequently omit accessory/spliced CDSs (tat, rev, vpr, asp) or full-length env/gag/pol when internal stop/frameshift mutations are present.
- **Accessions (16):** `KU168272, MN153478, MN153480, MN153489, MN153492, MW006053, MW006060, MW006062, OK392124, OK392125, OL401521, OL401524, ON862684, OP169133, OQ513731, PQ046778`
- **v0.2.0 Action:** Smart-Align's Tier-3 LIFTOVER/CODON_SNAPPED + Case-3 repair recovered 1,282 INTACT blocks; improve downstream filtering in per_gene export.

### `F-B03` (hepadnaviridae — MEDIUM, rank #7): HBV GenBank records omit PreCore/Core/X annotations, use gene='?', contain 42 Ns, and use rotated linearizations
- **Stage / Location:** `raw GenBank input` — `N/A (raw NCBI GenBank input)`
- **Frequency x Impact:** `58 * 7.0 = 406.0`
- **Evidence:** raw/hepadnaviridae.gb: AB194948 has gene='?' on C; AB674412 lacks C CDS; OP009532 has 42 N's and partial >1822 X; 38 G1896A mutants annotate Core [1900:2452] only (omitting PreCore); 18 records rotated by --circular (MW926561-66 by 1387-1399 nt; 12 others by 2 nt).
- **Root Cause:** Authentic GenBank heterogeneity in circular HBV genomes: arbitrary EcoRI vs Core-start linearization and inconsistent annotation of PreCore/Core and partial X ORFs.
- **Accessions (43):** `AB014366, AB194948, AB674411, AB674412, AB674413, AB674424, AB674425, MW926561, MW926562, MW926563, MW926564, MW926565, MW926566, NC_003977, OP009528, OP009532, OR250060, OR250061, OR250062, PP445053, PV526052, PV526127, PV526134, PV526211, PV526231, PX116402, PX116419, PX116425, PX116426, PX116509, PX116511, PZ954292, PZ954294, PZ954308, PZ954310, PZ954311, PZ954313, PZ954318, PZ954339, PZ954348, PZ954349, PZ954351, PZ954357`
- **v0.2.0 Action:** Maintain --circular rotation (already 100% accurate across all 18 rotated records) and treat placeholder gene='?' as generic.

### `F-B05` (adenoviridae — HIGH, rank #12): HAdV-C GenBank quirks: Simian AdV OP921948 in Mastadenovirus C, opposite-strand PP386306, mislabeled pTP in OR999279, unannotated pol/pTP/22K
- **Stage / Location:** `raw GenBank input` — `N/A (raw NCBI GenBank input)`
- **Frequency x Impact:** `25 * 8.0 = 200.0`
- **Evidence:** adenoviridae_metadata.tsv: OP921948 (Simian adenovirus GZ2-7, host Hylobatidae, mean_nt_id=63.96%) -> 29 IDENTITY_OUTLIER flags; PP386306 has E3 RId alpha (-) & E4 ORF4 (+) on inverted strands; OR999279 mislabels 52K & pIIIa as gene='pTP'; PQ581170/71 (UNVERIFIED) omit pol & pTP; 7 Japanese HAdV-C strains omit 22K & 33K exon 1; PX146757 has HIGH_N_CONTENT.
- **Root Cause:** Authentic GenBank annotation errors and ICTV species-level taxonomic breadth (Simian AdV GZ2-7 sits within Mastadenovirus C alongside HAdV-C1/2/5/6).
- **Accessions (27):** `AC_000008, LC703522, LC756666, LC791182, LC791187, LC791189, LC823186, LC851168, LC851176, LC851184, LC851186, LC851192, NC_001405, OP921948, OR728260, OR999279, PP079214, PP386306, PQ581170, PQ581171, PX146720, PX146757, PX461419, PX461429, PX461440, PX461442, PX637903`
- **v0.2.0 Action:** Verify sequence homology before trusting gene_name in opposite_strand_cds_match (preventing OR999279 mislabeled pTP from triggering false NON_COLLINEAR).

### `F-B02` (paramyxoviridae — MEDIUM, rank #16): 19 Paramyxoviridae GenBank records annotate edited V CDS as unjoined 899-nt span (plus 1 high-N N CDS)
- **Stage / Location:** `raw GenBank input` — `N/A (raw NCBI GenBank input)`
- **Frequency x Impact:** `20 * 7.0 = 140.0`
- **Evidence:** raw/paramyxoviridae.gb: MW916928/MW916930/OP609664 annotate V as [1806:2705](+) with /note='modified by co-transcriptional insertion of non-templated G' instead of join; qc.tsv: 19 ABSENT on OVERLAP_P/V/C_2498_2705, 38 HIGH_LIFTOVER_DRIFT; QB184526 HIGH_N_CONTENT.
- **Root Cause:** NCBI submitters frequently represent Paramyxoviridae RNA-edited V proteins as a single contiguous interval with a /note qualifier rather than a ribosomal_slippage/transl_except join.
- **Accessions (20):** `MW916919, MW916921, MW916922, MW916923, MW916924, MW916925, MW916927, MW916928, MW916929, MW916930, MW916931, MW916932, MW916933, OP609650, OP609651, OP609652, OP609653, OP609657, OP609664, QB184526`
- **v0.2.0 Action:** Parse /note and /transl_except qualifiers for RNA-editing motifs (e.g. A_n G_m) to synthesize an accurate two-segment +1 frame-shifted FeatureSpan during parse_genbank().

### `F-B01` (coronaviridae — HIGH, rank #17): PEDV GenBank records exhibit missing ORF1ab joins, ORF1a-only entries, missing E CDS, gene typo 'OFR3', and inconsistent PRF join coordinates
- **Stage / Location:** `raw GenBank input` — `N/A (raw NCBI GenBank input)`
- **Frequency x Impact:** `14 * 8.0 = 112.0`
- **Evidence:** raw/coronaviridae.gb: PV524657 (UNVERIFIED) & 5 others annotate ORF1a only (no ORF1ab join); MK796238 has gene='OFR3' typo; QB148670 lacks E CDS (CODON_SNAPPED); PRF join breakpoints vary across MH726384 (12601), PZ188955 (12635), MK071624 (+1 nt), QB148670 (-1 nt).
- **Root Cause:** Heterogeneous NCBI GenBank submitter annotations across 70 PEDV strains: unsplit/missing PRF joins, missing small E CDS, gene-name typos, and inconsistent annotation of the slippery heptamer breakpoint.
- **Accessions (16):** `KU380331, MH726384, MK071624, MK558089, MK673545, MK796238, MN056942, ON944188, PP958821, PV036765, PV524657, PV805677, PX482648, PX482652, PZ105934, QB148670`
- **v0.2.0 Action:** Add fuzzy gene-name edit-distance matching (e.g. OFR3->ORF3) and normalize ribosomal_slippage join boundaries to a consensus slippery-site coordinate across records.

### `F-B06` (arenaviridae — LOW, rank #22): 16 Lassa S-segment GenBank records deposited in reverse-complement orientation
- **Stage / Location:** `raw GenBank input (handled cleanly by --auto-orient)` — `N/A (handled cleanly by src/smart_align/preprocess.py:auto_orient_records)`
- **Frequency x Impact:** `16 * 5.0 = 80.0`
- **Evidence:** manifest.json: 16 S-segment records have flipped=True; validate=True (100.0%), sa_fb=0.0%.
- **Root Cause:** Arenaviridae ambisense GenBank submissions appear in both genomic (vRNA) and antigenomic (cRNA) orientations across submitters.
- **Accessions (16):** `MG812632, MG812650, MG812658, MG812667, MG812679, MG812685, MH215279, MH215285, MZ169799, NC_004296, OM735968, OM735974, OM791230, PV847663, PX115302, PZ239820`
- **v0.2.0 Action:** No bug; keep --auto-orient behavior.

### `F-B07` (circoviridae — LOW, rank #26): PCV2 GenBank records include 2 reverse-complement submissions, 1 shifted circular origin (+738 nt), and 1 5'-partial Rep
- **Stage / Location:** `raw GenBank input (handled cleanly by --circular --auto-orient)` — `N/A (handled cleanly by preprocess.py)`
- **Frequency x Impact:** `4 * 5.0 = 20.0`
- **Evidence:** manifest.json: KJ094606 & PX068375 flipped=True; PX464744 rotation_offset=738; raw/circoviridae.gb: PX661867 Rep <50..995 partial; validate=True (100.0%), sa_fb=0.0%.
- **Root Cause:** Mixed strand and origin conventions in public PCV2 GenBank submissions.
- **Accessions (4):** `KJ094606, PX068375, PX464744, PX661867`
- **v0.2.0 Action:** No bug; keep --circular --auto-orient behavior.

### `F-B08` (flaviviridae — LOW, rank #29): 2 DENV GenBank records carry 5'-partial (<) polyprotein CDS coordinates
- **Stage / Location:** `raw GenBank input (handled cleanly)` — `N/A (handled cleanly)`
- **Frequency x Impact:** `2 * 4.0 = 8.0`
- **Evidence:** raw/flaviviridae.gb: OQ427011 & OQ427031 POLY <0..10174 (is_partial_start=True); intact_input_cds_total=88/90; validate=True (100.0%), sa_fb=0.0%.
- **Root Cause:** Incomplete 5' UTR sequencing in 2 Dengue submissions.
- **Accessions (2):** `OQ427011, OQ427031`
- **v0.2.0 Action:** No action needed.

## 4. Category C — True Viral Biology

| Rank | ID | Family | Sev | Freq | Impact | Title | Stage / Source | Sample Accessions |
|---:|---|---|---|---:|---:|---|---|---|
| 4 | `F-C01` | `coronaviridae` | high | 70 | 8.0 | PEDV -1 PRF (ORF1ab), Spike C-terminal deletion (MH726390/OR596889), and attenuated ORF3 truncations (MK796238/PZ495893) | `N/A (viral biology)` | `PZ188955, MH726390, OR596889, MK796238, PZ495893` |
| 6 | `F-C02` | `paramyxoviridae` | medium | 70 | 6.5 | Paramyxoviridae co-transcriptional RNA editing (+1 G insertion at P/V/W slippery poly-A/G motif) | `N/A (viral biology)` | `PP887450, MW916919, MW916921, MW916922, MW916923 (+15 more)` |
| 8 | `F-C03` | `hepadnaviridae` | high | 51 | 7.5 | HBV PreCore G1896A (W28*) stop mutation (38/40), Genotype D 33-nt PreS1 deletion (10), and HBx truncation (PP445053) | `N/A (viral biology)` | `AB014366, AB194948, AB674411, AB674413, AB674424 (+35 more)` |
| 9 | `F-C04` | `retroviridae` | high | 44 | 7.5 | HIV-1 Group M defective/hypermutated proviruses (33 frameshifts, 8 internal stops, 3 degraded) and overlapping spliced/antisense ORFs | `N/A (viral biology)` | `KF716476, KU168272, MN153478, MN153480, MN153482 (+20 more)` |
| 11 | `F-C06` | `orthomyxoviridae` | low | 38 | 5.5 | Influenza A PA-X (+41/+61), PB1-F2, NS1 C-terminal length variation & HA/NA subtype divergence | `N/A (viral biology)` | `PX464942, PX465051, PX465098, PX466381, PX466387 (+23 more)` |
| 13 | `F-C05` | `adenoviridae` | medium | 25 | 7.0 | HAdV-C alternative E4 splice isoforms & serotype-specific E3 CR1-beta0 / CR1-alpha0 length polymorphism | `N/A (viral biology)` | `LC068713, LC068714, LC068716, LC068718, LC068720 (+24 more)` |
| 18 | `F-C08` | `flaviviridae` | low | 21 | 5.0 | DENV-1..4 inter-serotype UTR divergence causes 21 HIGH_LIFTOVER_DRIFT flags (resolved 100% by OWN_CDS) | `N/A (viral biology)` | `NC_002640, OQ427022, OQ427048, PX461033, PX461035 (+16 more)` |
| 25 | `F-C07` | `arenaviridae` | low | 7 | 5.0 | Lassa virus lineage divergence (I-IV) causing UTR/IGR liftover drift & 1 NP identity outlier | `N/A (viral biology)` | `MG812633, MG812640, MG812659, MG812666, MG812675 (+2 more)` |
| 31 | `F-C09` | `circoviridae` | low | 1 | 4.0 | PCV2 Cap 3' stem-loop divergence causes 1 HIGH_LIFTOVER_DRIFT flag (resolved 100% by OWN_CDS) | `N/A (viral biology)` | `PX661861` |
| 32 | `F-C10` | `picornaviridae` | low | 0 | 3.0 | Enterovirus A positive control: zero warnings, zero QC flags, 100% validation & 100% HyPhy readiness | `N/A (clean baseline)` | `—` |

### `F-C01` (coronaviridae — HIGH, rank #4): PEDV -1 PRF (ORF1ab), Spike C-terminal deletion (MH726390/OR596889), and attenuated ORF3 truncations (MK796238/PZ495893)
- **Stage / Location:** `viral biology` — `N/A (viral biology)`
- **Frequency x Impact:** `70 * 8.0 = 560.0`
- **Evidence:** raw/coronaviridae.gb: conserved TTTAAAC -1 PRF across cohort; MH726390/OR596889 carry natural 25-nt S C-terminal shortening decoupling S/ORF3; MK796238 (276 nt) & PZ495893 (435 nt) carry cell-adapted ORF3 C-terminal truncations (5 internal stops in MK796238 ORF3).
- **Root Cause:** True Coronavirus programmed -1 ribosomal frameshifting and known PEDV S/ORF3 adaptive deletions.
- **Accessions (5):** `PZ188955, MH726390, OR596889, MK796238, PZ495893`
- **v0.2.0 Action:** Ensure F-A01 and F-A02 handle PRF seams and truncations cleanly without frame breakage.

### `F-C02` (paramyxoviridae — MEDIUM, rank #6): Paramyxoviridae co-transcriptional RNA editing (+1 G insertion at P/V/W slippery poly-A/G motif)
- **Stage / Location:** `viral biology` — `N/A (viral biology)`
- **Frequency x Impact:** `70 * 6.5 = 455.0`
- **Evidence:** sa_paramyxoviridae.fasta & per_gene/P_V_C_2.fasta: conserved TTAAAAAGGGCACAG editing site; validate=True (100.0%), sa_fb=0.0%.
- **Root Cause:** Canonical Paramyxoviridae RNA polymerase stuttering generating V/W isoforms from P.
- **Accessions (20):** `PP887450, MW916919, MW916921, MW916922, MW916923, MW916924, MW916925, MW916927, MW916928, MW916929, MW916930, MW916931, MW916932, MW916933, OP609650, OP609651, OP609652, OP609653, OP609657, OP609664`
- **v0.2.0 Action:** Recognize co-transcriptional RNA editing sites alongside ribosomal_slippage.

### `F-C03` (hepadnaviridae — HIGH, rank #8): HBV PreCore G1896A (W28*) stop mutation (38/40), Genotype D 33-nt PreS1 deletion (10), and HBx truncation (PP445053)
- **Stage / Location:** `viral biology` — `N/A (viral biology)`
- **Frequency x Impact:** `51 * 7.5 = 382.5`
- **Evidence:** qc.tsv & sa_hepadnaviridae.fasta: 38/40 PREMATURE_STOP hits in CDS_C fall at PreCore codon 19/W28* (ISCSCPTVQASKLCLGWL*); 10 Genotype D strains (PZ954311 et al.) carry the natural PreS1 N-terminal shift; PP445053 carries natural HBx C-terminal truncation (ABSENT in CDS_X & OVERLAP_X_C).
- **Root Cause:** Authentic clinical HBV biology (HBeAg-negative PreCore stop, Genotype D PreS1 deletion, truncated HBx).
- **Accessions (40):** `AB014366, AB194948, AB674411, AB674413, AB674424, AB674425, MW926561, MW926562, MW926563, MW926564, MW926565, MW926566, OP009528, OR250060, OR250061, OR250062, PP445053, PV526052, PV526127, PV526134, PV526211, PV526231, PX116402, PX116419, PX116425, PX116426, PX116509, PX116511, PZ954292, PZ954294, PZ954308, PZ954310, PZ954311, PZ954313, PZ954318, PZ954339, PZ954348, PZ954349, PZ954351, PZ954357`
- **v0.2.0 Action:** Preserve biological PREMATURE_STOP QC flags while fixing F-A03 and F-A14.

### `F-C04` (retroviridae — HIGH, rank #9): HIV-1 Group M defective/hypermutated proviruses (33 frameshifts, 8 internal stops, 3 degraded) and overlapping spliced/antisense ORFs
- **Stage / Location:** `viral biology` — `N/A (viral biology)`
- **Frequency x Impact:** `44 * 7.5 = 330.0`
- **Evidence:** qc.tsv: 33 FRAMESHIFT_REPAIRED, 8 PREMATURE_STOP (APOBEC3G/F hypermutation / truncated nef/vpu), 3 DEGRADED across HIV-1 Group M subtypes; Case-3 repair reduced disrupted CDSs from 99.81% (MAFFT) to 62.57% and frame-breaking indels from 38.70% to 6.05%.
- **Root Cause:** Authentic HIV-1 proviral biology (frameshift indels, APOBEC hypermutation, antisense asp, spliced tat/rev).
- **Accessions (25):** `KF716476, KU168272, MN153478, MN153480, MN153482, MN153486, MN153489, MN153490, MN153492, MW006059, MW006060, MW006062, MW006067, NC_001802, OK392124, OK392125, OL401521, OL401524, ON862684, OP169133, OP390172, OQ513731, OR496590, PP212967, PQ046778`
- **v0.2.0 Action:** Keep Case-3 repair for whole-genome MSA while masking repaired/stop-bearing sequences in per_gene.

### `F-C06` (orthomyxoviridae — LOW, rank #11): Influenza A PA-X (+41/+61), PB1-F2, NS1 C-terminal length variation & HA/NA subtype divergence
- **Stage / Location:** `viral biology (handled cleanly: validate=100%, sa_fb=0%)` — `N/A (viral biology)`
- **Frequency x Impact:** `38 * 5.5 = 209.0`
- **Evidence:** qc.tsv: 14 LOW_COMPLETENESS (8 OVERLAP_PA_PA-X, 5 OVERLAP_NEP_NS1, 1 OVERLAP_PB1_PB1-F2 PX466381), 26 IDENTITY_OUTLIER (HA/NA/NS subtypes); validate=True (100.0%), sa_fb=0.0%.
- **Root Cause:** True Influenza A segmented subtype/allele divergence and accessory ORF truncation variants.
- **Accessions (28):** `PX464942, PX465051, PX465098, PX466381, PX466387, PX859856, QB132030, QB132044, QB292690, QB292692, QB294570, QB294572, QB294578, QB294594, QB375108, QB375148, QB401274, QB401276, QB401444, QB416405, QB416413, QB417189, QB420354, QB420355, QB420356, QB420365, QB420384, QB420391`
- **v0.2.0 Action:** Coalesce split segment clusters via F-A08.

### `F-C05` (adenoviridae — MEDIUM, rank #13): HAdV-C alternative E4 splice isoforms & serotype-specific E3 CR1-beta0 / CR1-alpha0 length polymorphism
- **Stage / Location:** `viral biology` — `N/A (viral biology)`
- **Frequency x Impact:** `25 * 7.0 = 175.0`
- **Evidence:** raw/adenoviridae.gb: PX461421/420/415 (20/27/32 kDa) & PX687338 (E4) express alternative E4 splice junctions; HAdV-C1 encodes 417-nt E3 CR1-beta0 vs 282-306 nt in HAdV-C2/5/6 (19 DEGRADED in CR1-beta0).
- **Root Cause:** True Adenovirus alternative splicing and E3 immune-evasion cassette polymorphism.
- **Accessions (29):** `LC068713, LC068714, LC068716, LC068718, LC068720, LC791170, LC791182, LC791187, LC791189, LC851168, LC851176, LC851184, LC851186, LC851192, OP921948, OQ108498, PP386306, PP786309, PQ581171, PX146757, PX461415, PX461419, PX461420, PX461421, PX461429, PX461440, PX461442, PX637903, PX687338`
- **v0.2.0 Action:** Fix validator (F-A07) so alternative E4 isoforms do not penalize clean E4 ORF6/7 alignments.

### `F-C08` (flaviviridae — LOW, rank #18): DENV-1..4 inter-serotype UTR divergence causes 21 HIGH_LIFTOVER_DRIFT flags (resolved 100% by OWN_CDS)
- **Stage / Location:** `viral biology (handled cleanly: validate=100%, sa_fb=0% vs MAFFT 55.15%)` — `N/A (viral biology)`
- **Frequency x Impact:** `21 * 5.0 = 105.0`
- **Evidence:** qc.tsv: 21 HIGH_LIFTOVER_DRIFT in CDS_POLY_95_10274 (lo_d5=-5, lo_d3=-25..-31, id=65-67%, all OWN_CDS INTACT); validate=True (100.0%), sa_fb=0.0% vs MAFFT 55.15% (88/88 disrupted).
- **Root Cause:** Divergent 5'/3' UTR structures across DENV serotypes 1-4 (mean NT id 75.84%).
- **Accessions (21):** `NC_002640, OQ427022, OQ427048, PX461033, PX461035, PX506266, PZ337023, PZ337064, PZ337116, PZ520589, PZ520596, PZ520601, PZ520608, PZ520609, PZ520613, PZ520617, PZ520626, PZ520628, PZ520629, PZ520630, PZ675960`
- **v0.2.0 Action:** No action needed; Tier-1 OWN_CDS handled 100% cleanly.

### `F-C07` (arenaviridae — LOW, rank #25): Lassa virus lineage divergence (I-IV) causing UTR/IGR liftover drift & 1 NP identity outlier
- **Stage / Location:** `viral biology (handled cleanly: validate=100%, sa_fb=0%)` — `N/A (viral biology)`
- **Frequency x Impact:** `7 * 5.0 = 35.0`
- **Evidence:** qc.tsv: 6 HIGH_LIFTOVER_DRIFT (L 5'/3' UTRs, 31-234 nt, corrected by OWN_CDS), 1 IDENTITY_OUTLIER (MG812675 nucleoprotein 76.32%); validate=True (100.0%), sa_fb=0.0%.
- **Root Cause:** High geographic lineage diversity across West African Lassa virus strains (mean NT id 82.14%).
- **Accessions (7):** `MG812633, MG812640, MG812659, MG812666, MG812675, MK117905, OL774862`
- **v0.2.0 Action:** Coalesce split L/S segment clusters via F-A09.

### `F-C09` (circoviridae — LOW, rank #31): PCV2 Cap 3' stem-loop divergence causes 1 HIGH_LIFTOVER_DRIFT flag (resolved 100% by OWN_CDS)
- **Stage / Location:** `viral biology (handled cleanly: validate=100%, sa_fb=0% vs MAFFT 67.42%)` — `N/A (viral biology)`
- **Frequency x Impact:** `1 * 4.0 = 4.0`
- **Evidence:** qc.tsv: PX661861 HIGH_LIFTOVER_DRIFT (lo_d3=25) in CDS_Cap_1028_1745 (OWN_CDS INTACT); validate=True (100.0%), sa_fb=0.0% vs MAFFT 67.42% (90/199 disrupted).
- **Root Cause:** Intergenic origin stem-loop divergence across PCV2 genotypes a-h.
- **Accessions (1):** `PX661861`
- **v0.2.0 Action:** No action needed.

### `F-C10` (picornaviridae — LOW, rank #32): Enterovirus A positive control: zero warnings, zero QC flags, 100% validation & 100% HyPhy readiness
- **Stage / Location:** `viral biology (clean baseline control)` — `N/A (clean baseline)`
- **Frequency x Impact:** `0 * 3.0 = 0.0`
- **Evidence:** benchmark_summary: validate=True (100.0%), sa_fb=0.0% (vs MAFFT 43.42%, 70/70 disrupted), qc_intact=70/70, per_gene_hyphy_ok=True (100% mod3, 100% stops0).
- **Root Cause:** Clean single-polyprotein architecture across 70 Enterovirus A genomes (mean NT id 78.72%).
- **v0.2.0 Action:** Retain as regression positive control.

## 5. Prioritized v0.2.0 Engineering Roadmap (Ranked by Frequency x Scientific Impact)

| Priority | Roadmap ID | Score | Freq | Impact | Families | Target Modules | Proposed Fix & Expected Gain |
|---:|---|---:|---:|---:|---|---|---|
| 1 | `R-03` | 810.0 | 90 | 9.0 | hepadnaviridae | `src/smart_align/aligner.py, src/smart_align/stitcher.py` | **Joint split-codon boundary alignment across continuous CDS|CDS_OVERLAP seams**: Couple suffix_cols/prefix_cols across adjacent blocks belonging to the same continuous CDS (e.g. HBV P across P_part1 | OVERLAP_P_S) instead of inserting uncoupled 1-nt boundary gaps. *Gain:* Eliminates all 90/90 HBV Polymerase 1-nt boundary disruptions (6.32% -> 0%) and restores HBV validate to 100.0%. |
| 2 | `R-02` | 655.5 | 69 | 9.5 | coronaviridae | `src/smart_align/partitioner.py, src/smart_align/aligner.py` | **Guard CDS_OVERLAP expansion on truncated adjacent genes & exempt <3 nt micro-overlaps from DEGRADED**: Prevent LIFTOVER from stretching 1-20 nt CDS_OVERLAP blocks across non-coding spacers when S or ORF3 truncates; exempt <3 nt reference-length micro-overlap blocks from aligner.py:1321 DEGRADED routing. *Gain:* Eliminates 69 false DEGRADED calls and >200 S/ORF3/E frame-breaking gaps in coronaviridae (19.84% -> ~0%). |
| 3 | `R-01` | 620.0 | 62 | 10.0 | coronaviridae | `src/smart_align/partitioner.py, src/smart_align/validator.py` | **PRF-aware ORF1a/ORF1ab boundary splitting & PRF-seam validation exemption**: Never extend a ribosomal_slippage part1 block past the slippage junction to match single-exon ORF1a; split the downstream ORF1a tail into a separate block and exempt 1-2 nt PRF seams in validator.py:1778. *Gain:* Restores coronaviridae validate from 99.78% (False) to 100.0% and eliminates ~62 ORF1ab frame disruptions. |
| 4 | `R-05` | 360.0 | 45 | 8.0 | coronaviridae, paramyxoviridae, hepadnaviridae, retroviridae, adenoviridae | `src/smart_align/stitcher.py` | **HyPhy/PAML-ready per_gene filtering/masking & locus-based gene clustering**: Exclude or mask FRAMESHIFT_REPAIRED, DEGRADED, and PREMATURE_STOP records in <gene>.fasta/<gene>.aa.fasta (writing full cohort to <gene>.all.fasta), relax 50% reciprocal overlap for truncated orthologs when gene names/5' starts match, and cluster synonymous gene names by aligned locus. *Gain:* Raises per_gene_hyphy_ok from 5/10 panels to 10/10 panels (100% mod-3 and 0 internal stops). |
| 5 | `R-04` | 315.0 | 35 | 9.0 | adenoviridae, retroviridae | `src/smart_align/validator.py` | **Fix validator.py Case-4 heuristic override & opposite-strand / alternative-splice-isoform false failures**: (1) Skip heuristic interior_c4_cols inference when metadata supplies case4_insertion_cols; (2) remove opposite-strand CDS fallback at validator.py:1316; (3) skip alternative-frame isoform auditing on unanchored LIFTOVER/CODON_SNAPPED records in CDS blocks. *Gain:* Eliminates all false validate failures in retroviridae (CDS_nef) and adenoviridae (all 5 failing blocks). |
| 6 | `R-06` | 232.0 | 29 | 8.0 | orthomyxoviridae, arenaviridae | `src/smart_align/preprocess.py` | **Cluster-to-cluster segment merging in assign_segments() using AA 5-mers, MAFFT & /segment metadata**: Add Pass-3 connected-component merging across >=2-member clusters in assign_segments() using translated AA 5-mers, MAFFT verification, and optional GenBank /segment qualifier hints. *Gain:* Collapses orthomyxoviridae from 18 -> 8 segments and arenaviridae from 11 -> 2 segments. |
| 7 | `R-08` | 130.0 | 20 | 6.5 | paramyxoviridae, coronaviridae | `src/smart_align/io.py, src/smart_align/partitioner.py` | **Paramyxoviridae RNA-editing & fuzzy GenBank gene-name normalization**: Parse /note RNA-editing annotations in Paramyxoviridae P/V/W and support edit-distance-1 gene-name matching (e.g. OFR3->ORF3) during Tier-1 boundary matching. *Gain:* Resolves 19 Paramyxoviridae V ABSENT calls and MK796238 OFR3 fallback. |
| 8 | `R-07` | 68.0 | 8 | 8.5 | adenoviridae, retroviridae | `src/smart_align/partitioner.py` | **Eliminate false NON_COLLINEAR triggers from unanchored anchor_order_inversion & local LIFTOVER overrun**: Pass own_anchor_span only when own_matched=True; exclude adjacent LIFTOVER-overrun flanks from displaced_coding_region; verify sequence homology in opposite_strand_cds_match. *Gain:* Eliminates all 8 false NON_COLLINEAR calls (HIV-1 NC_001802 and 7 Japanese HAdV-C strains). |
