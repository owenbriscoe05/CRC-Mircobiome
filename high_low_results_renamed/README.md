# GEO-only results with source-supported gene identifiers

**Use this folder for the updated GEO high/low results on Box.** The original
`high_low_results/` folder is preserved as the previous version. These results
do not include TCGA comparisons, TCGA signatures, or pathway enrichment.

The change improves gene identification and cross-study compatibility. It does
not create additional specimens or establish new differential-expression
findings: all completed GEO comparisons still have zero genes at FDR < 0.05.

## What changed

- Every supported identity has a stable primary key such as `ENTREZ:55016`.
  `NCBI_gene_id` contains the unprefixed numeric ID. Unannotated genes retain
  explicit `LITERAL:<source label>` keys; their names are not assumed verified.
- `gene_symbol` provides a readable historical source symbol. When supported,
  the GSE137327 annotation supplies the display symbol; otherwise a unique
  non-date source symbol is used. Blank symbols mean the cached annotations
  do not support a unique readable name. This is not a current HGNC update.
- Each study has `gene_annotations.tsv` connecting primary IDs, source symbols,
  and original labels. DE, ranked, and combined tables also append annotation
  columns while retaining their original numerical columns.
- GSE104836 is rebuilt from its original TPM rows and NCBI Gene links. Distinct
  MARC1/MARCH1 and MARC2/MARCH2 genes previously combined under `1-Mar` and
  `2-Mar` are separated using their source IDs. Duplicate source IDs are
  excluded rather than combined or selected by their p-values.
- GSE137327 is rebuilt from its original gene-ID/FPKM rows. Numeric fallback
  IDs are retained without inventing a symbol.
- GSE95132 and GSE50760 have symbol-only expression inputs. A date label is
  resolved only when the local GSE104836 crosswalk supports a unique ID.
  Cross-study date repairs remain experimental and are marked accordingly.
  The original files contain repeated March labels but do not identify which
  constituent gene each row belongs to; `1-Mar`/`2-Mar` (or their leading-zero
  forms) are therefore excluded. Other ambiguous aliases are also excluded.

Samples, microbial abundances, high/low/middle assignments, minimum group size,
and skip statuses are preserved. Expression retains the original
`log2(1 + per-million expression)` normalization. Excluded identities remain
in the original library-size denominator, so their removal does not rescale
other genes. The same Mann–Whitney normal approximation with tie/continuity
corrections is used. BH FDR is recalculated over **all retained genes for each
study/microbe**. For GSE95132 this differs from the earlier comparison experiment,
which retained the old full-universe FDR after filtering identifiers.

The ranked tables remain sorted by two-sided p-value. The combined table still
uses raw p < 0.01, not FDR < 0.05; the current combined tables are empty.
GSE50760 remains excluded from DE testing because it has only one specimen
per tertile group. Existing no-abundance-contrast exclusions also remain.

## Files to use

- `summary_all_studies.tsv`: completed and skipped comparisons across all studies.
- Each `GSE.../DE_*_high_vs_low.tsv`: primary GEO differential-expression results.
- Each `GSE.../gene_annotations.tsv`: identity and display-symbol crosswalk.
- Each `GSE.../expression_log2_per_million.tsv`: the corresponding cleaned matrix.
- Each `GSE.../*_groups.tsv` and `matched_samples.tsv`: original sample assignments.
- `audit/identifier_summary.tsv`: retained identities and date-repair counts.
  It separates labels removed from the original results from raw rows already
  absent because they were not measured in every matched specimen.
- `audit/mapping_audit.tsv`: supported, ambiguous, excluded, and unshared rows.
- `audit/date_label_crosswalk.tsv`: evidence and ambiguity behind date repairs.
- `audit/effect_and_FDR_changes.tsv`: old/new statistics where labels can be compared.
- `audit/input_manifest.tsv`, `run_metadata.json`, and `validation.json`: provenance
  and verification. All three JSON/TSV provenance files are under `audit/`.

The source crosswalk comes exclusively from cached GEO annotations. IDs were
not chosen to maximize agreement with TCGA. All original source rows and files
remain available in the project input directories.

## Reproduce

Keep this folder alongside the existing `high_low_data/` and original
`high_low_results/` folders. Python uses the standard library only. No TCGA
files, third-party Python packages, or network access are required.

```sh
python3 -B high_low_results_renamed/rebuild.py
python3 -B -m unittest discover -s high_low_results_renamed -v
python3 -B high_low_results_renamed/validate.py
```

Both executable scripts accept `--root /path/to/project` and
`--outdir /path/to/high_low_results_renamed`. Input data are referenced by
checksum, not copied into this output folder; keep the two input folders in
the group archive for reproducibility. Uploading this folder provides the
cleaned results, code, documentation, and audits. Actual upload is left to you.

The separate `high_low_results_renamed_box.zip` packages this folder without
Python caches. It does not include the original input folders.
