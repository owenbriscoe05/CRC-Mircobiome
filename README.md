# Bacterial abundance and gene expression in colorectal tumors

Do tumors with higher levels of a bacterial genus show similar changes in human gene expression across cohorts? This project compares paired microbial and gene expression profiles from TCGA, AC-ICAM and four Gene Expression Omnibus (GEO) studies.

**12 of 525 testable associations** showed the same direction in TCGA and AC-ICAM 16S and passed the follow-up significance threshold. Another 23 passed in the opposite direction. These associations describe patterns in tumor tissue. The data alone cannot establish whether bacteria caused the changes in gene expression.

[Study slides](CRC_continuous/results/CRC_continuous_associations.pptx) · [Cohort sizes and results](CRC_continuous/results/overview.tsv) · [12 follow-up pairs](CRC_continuous/results/validation/primary_shortlist.tsv)

## How the cohorts compare

The discovery analysis used 364 TCGA tumors with measurable bacterial profiles. It tested 53 genera against 18,837 human genes. Within each cohort, Spearman’s correlation (ρ) measures whether expression tends to rise or fall as the relative abundance of a genus increases.

1. **Discovery.** Of 998,361 TCGA gene–genus pairs, 1,019 passed a 5% false discovery rate (FDR) threshold after Benjamini–Hochberg correction.
2. **Coverage.** AC-ICAM 16S had usable measurements for 525 of those pairs. The other 494 lacked an eligible genus (407) or gene (87).
3. **Follow-up.** In 246 AC-ICAM tumors, 35 pairs passed correction across those 525 tests. Of these, 12 agreed in direction with TCGA and 23 reversed direction. The remaining 490 fell short of the threshold.

![Each point compares a TCGA correlation with its AC-ICAM 16S estimate. Teal and orange highlight significant follow-up pairs with matching and opposite signs.](CRC_continuous/results/figures/discovery_validation.png)

**Two pairs also passed the full screen in both cohorts with matching directions.** The full AC-ICAM screen corrected across all 1,073,856 eligible pairs. The follow-up analysis used the same correlations and raw p-values, with correction limited to the 525 TCGA discoveries that could be tested.

| Bacterial genus | Human gene | TCGA ρ | AC-ICAM 16S ρ | TCGA full-screen q | AC-ICAM full-screen q |
|---|---|---:|---:|---:|---:|
| *Parabacteroides* | *WNT2B* | +0.211 | +0.238 | 0.049 | 0.041 |
| *Hungatella* | *AIFM3* | −0.222 | −0.233 | 0.036 | 0.049 |

Both associations kept their direction when each genus was measured relative to the geometric mean of all eligible genera in the same tumor. With this centered log-ratio transformation, the TCGA full-screen q-values rose to 0.229 and 0.094, respectively. Both findings are sensitive to how relative abundance is expressed.

## Selected results

| Question | Files |
|---|---|
| Which pairs agreed, reversed or could not be evaluated? | [Summary by cohort](CRC_continuous/results/validation/summary.tsv) · [All TCGA discoveries and follow-up outcomes](CRC_continuous/results/validation/all_discovery_pairs.tsv) |
| Which genera were measurable across studies? | [Detection rates](CRC_continuous/results/figures/shared_coverage.png) · [Results by genus](CRC_continuous/results/by_genus.tsv) |
| How closely did 16S and whole-genome sequencing agree in the same 167 tumors? | [Matched assay correlations](CRC_continuous/results/sensitivity/matched_assays.tsv) |
| How did the 45 previously identified candidate genes perform? | [Candidate gene summary](CRC_continuous/results/drivers/summary.tsv) |
| How did continuous testing compare with high versus low abundance using the same inputs? | [Comparison plot](CRC_continuous/results/figures/method_comparison.png) · [Counts by genus](CRC_continuous/results/prior/same_input_summary.tsv) |
| What did the earlier high versus low analysis find? | [Cohort comparisons](CRC_three_cohort_comparison/results/cohort_comparison_summary.tsv) · [*Faecalibacterium* signature tests](CRC_three_cohort_comparison/results/Faecalibacterium_signature_summary.tsv) |

In the follow-up tables, `q_screen` covers all eligible pairs in that dataset and `q_validation` covers the testable TCGA discoveries. `same_direction` compares signs regardless of significance. `supported` requires matching signs and a follow-up q-value below 0.05. `NA` denotes an unavailable estimate. AC-ICAM assays share patients. The GEO studies each had 5–10 matched tumors, so their estimates are exploratory.

## Methods and inputs

The [continuous analysis](CRC_continuous/scripts/) excludes 13 TCGA profiles with zeros for every genus. Within each dataset, a genus must be detected in at least three tumors and 20% of tumors. Genes require positive expression in at least 10% of tumors. Both variables require four distinct values. The analysis uses two-sided rank correlations with an approximate test for TCGA and AC-ICAM and exact permutation tests for GEO.

Cross-study comparisons use unique gene identifiers or exact labels where a stable ID is unavailable. The [GEO identifier code](high_low_results_renamed/) uses source annotations to resolve aliases and spreadsheet dates. The [earlier TCGA–GEO comparison](tcga_geo_comparison/) evaluates how gene matching affects the results.

The repository includes analysis code and selected aggregate outputs. A full rerun requires the following local inputs.

- **TCGA** gene expression from UCSC Xena, TCMA whole-exome abundance profiles, taxonomy and sample metadata in `TCGA (TCMA)/downloads/`.
- **AC-ICAM** supplementary workbook `41591_2023_2324_MOESM4_ESM.xlsx` in `AC_ICAM/downloads/`.
- **GEO** Bracken count tables in `abundance/` and matched sample maps and cleaned expression in `high_low_results_renamed/` for GSE95132, GSE104836, GSE137327 and GSE50760.
- **Project inputs** consisting of the processed expression matrices, sample manifest and candidate list in `CRC_three_cohort_comparison/downloads/`, earlier gene-level results in `CRC_three_cohort_comparison/results/microbe results/`, and the slide template `CRC_three_cohort_summary.pptx` at the project root.

The December 2026 run used Python 3.13 with Pillow, R 4.4 with data.table, Rcpp, ggplot2 and ragg, a C++ compiler, gzip and macOS Arial fonts. With those inputs in place, run the following from the repository root. The [runner](CRC_continuous/run.py) writes a new directory and checks the results before completing.

```sh
python3 -B CRC_continuous/run.py --output CRC_continuous/reproduction
```
