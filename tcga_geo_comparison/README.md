# Compare TCGA with the available GEO cohorts

This folder compares existing high-versus-low microbial-abundance host-expression
results. It contains an exact-name baseline and an experimental comparison using
NCBI Gene IDs in the cached GEO annotations. It does **not** perform gene-set
enrichment. Original inputs, scripts, and results outside this folder are preserved.

Open **[results/REPORT.md](results/REPORT.md)** for findings and limitations.

## Reproduce

From the project root:

```sh
python3 tcga_geo_comparison/compare.py
Rscript --vanilla tcga_geo_comparison/plot_results.R
python3 -m unittest discover -s tcga_geo_comparison -v
python3 tcga_geo_comparison/validate_results.py
```

Python uses only the standard library. Figures use base R, including its bundled
KernSmooth package. No package installation, credentials, or network access is
required. The scripts resolve default paths relative to their own location;
`compare.py --root /path/to/project --outdir /path/to/output` overrides them.
`plot_results.R /path/to/output` plots an alternative result directory.

The analysis requires the sibling `high_low_results/`, `high_low_data/`, and
`TCGA (TCMA)/microbe results/` directories. Keep this folder alongside those
directories when sharing, or supply `--root`. Generated output is deterministic
apart from timestamps and environment information. The comparator checks that
the input files have not changed while it runs.

## Experiments

**`exact_names`** matches the gene labels in the saved DE tables and uses the saved
normalized GEO expression matrices. This reproduces the existing comparison's
Pearson correlations, directional agreement, and Faecalibacterium signature tests,
and adds Spearman correlations, complete gene-pair tables, candidate consistency,
and signature-test multiplicity adjustment.

**`source_ids`** builds a local, auditable crosswalk from the cached GSE104836
NCBI Gene links and GSE137327 Gene ID/symbol annotations. Both historical names
can map to the same stable ID when the source annotations support that mapping.
This is not a complete or current HGNC symbol update. The experiment uses the
annotations already present in the project. No external annotation file is used.
The HGNC's [field definitions](https://www.genenames.org/help/statistics-and-downloads/)
describe what a future current-symbol crosswalk could add.

GSE104836 and GSE137327 expression is reconstructed from the original TPM and
FPKM rows, respectively, using the same library-total normalization, matched
samples, high/low groups, Mann–Whitney normal approximation, and BH procedure as
the existing GEO analysis. In particular, GSE104836's distinct genes collapsed
under `1-Mar` and `2-Mar` can be separated using their source IDs.
The original library totals include every original row even if that row's
identity is subsequently excluded. Comparisons against unaffected expression
values are checked during reconstruction.

For GSE95132, the original expression matrix has gene symbols only. Date-like
labels are mapped only when the local crosswalk has a unique candidate ID;
these cross-study inferences are explicitly experimental. Ambiguous date labels
are excluded, and existing DE statistics and genome-wide FDRs are retained.
Leading-zero dates are treated equivalently. GSE50760 is audited but remains
excluded from comparisons because of insufficient group size.

Ambiguous aliases, unresolved date labels, duplicate raw Gene IDs, and all
members of many-to-one mappings are excluded and logged. No mapping is selected
because it improves the result or produces a smaller p-value. Identical names
without a local ID retain an explicitly logged exact-name fallback. TCGA effects,
p-values, and FDRs remain from the reference analysis; TCGA is not reselected or
renormalized for the identifier experiment.

## Outputs

| File | Purpose |
|---|---|
| `results/REPORT.md` | Interpretable findings, methods, and limitations |
| `results/comparison_summary.tsv` | Both experiments; all 12 study/microbe combinations, including skips |
| `results/{experiment}/all_shared_gene_effects.tsv` | Every matched TCGA/GEO gene pair and its statistics |
| `results/{experiment}/TCGA_candidates.tsv` | Pairs selected by TCGA raw p < 0.01; exploratory candidates |
| `results/source_ids/GEO_DE/` | Experimental GEO DE tables after ID reconstruction/alignment |
| `results/candidate_consistency_across_GEO.tsv` | Direction consistency across available cohorts |
| `results/Faecalibacterium_consistent_TCGA_FDR_genes.tsv` | Descriptive shortlist agreeing with TCGA in both evaluable cohorts |
| `results/identifier_sensitivity.tsv` | Change in coverage and agreement relative to exact matching |
| `results/signature_tests.tsv` | Fixed-TCGA signature tests, explicit skips, and BH q-values |
| `results/signature_sample_scores.tsv` | Per-specimen signature scores, including the middle group |
| `results/signature_genes.tsv` | The actual TCGA-selected genes used in each signature |
| `results/identifiers/` | Local crosswalk, date ambiguity, per-source mapping audit, and counts |
| `results/figures/` | Standalone PNG/PDF effect and signature figures |
| `results/input_manifest.tsv` | Paths, sizes, and SHA-256 checksums of the input snapshot |
| `results/run_metadata.json` | Python version, timestamp, test family, and limitations |
| `results/validation.json` | Independent consistency checks after the run |

`NA` means unavailable or inapplicable, not zero evidence. The signature file
includes explicit `no_TCGA_FDR_signature` statuses for microbes with no reference
FDR genes. Numerical sign agreement uses the rounded effects supplied by the
original analysis and excludes zero effects from the overall agreement fraction.
`GEO_genes_available_after_mapping` counts retained identities, whereas
`GEO_FDR_testing_universe` records the gene count used for the reported BH
correction; these differ when an existing DE table is filtered after testing.

The fixed signature includes TCGA FDR < 0.05 genes with measured, nonconstant GEO
expression. Each gene is standardized across all matched GEO tumors; its score
is multiplied by the TCGA effect direction and averaged across signature genes.
The statistic is the high-group mean score minus the low-group mean score. Its
two-sided exact null permutes sample allocations, preserving group sizes and
the middle group, and keeps entire gene profiles together. All 1,680 allocations
are enumerated for each nine-sample evaluable cohort. BH correction covers the
two computed signature tests **separately within each experiment**. The
experiments reuse samples and do not provide independent replication of one
another. No inference treats genes as independent biological replicates.

The candidate tables also provide `GEO_BH_within_TCGA_FDR_genes`: two-sided GEO
p-values adjusted across the covered TCGA FDR < 0.05 genes within each
study/microbe comparison. This is separate from the original genome-wide GEO FDR.
These exploratory tests are not covariate-adjusted. Correlations, candidate
consistency, and direction fractions are descriptive, not pathway or causal tests.
