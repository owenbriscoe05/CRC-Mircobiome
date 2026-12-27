CONTINUOUS HOST–MICROBIOME ASSOCIATIONS IN COLORECTAL CANCER
Analysis snapshot, 17 December 2026

Start with results/CRC_continuous_associations.pptx. The eight slides summarize the
discovery screen, direction of follow-up effects, two leading pairs, the original
three genera, the matched assay comparison and sensitivity to adjustment.

HOW TO REPRODUCE

From the GEO (Stanford) project folder run
    python3 -B CRC_continuous/run.py
The command builds CRC_continuous/reproduction. For another run use --output
with an unused folder. The pipeline stages outputs, checks them, and publishes
the directory only after verification. Allow about 3 GB of temporary disk space.
The PowerPoint uses the eight-slide master from CRC_three_cohort_summary.pptx,
editable text and embedded graphics. Its narrative describes this data release.
Revisit the interpretation and assertions in presentation.py for new inputs.

The run used Python 3.13 with Pillow, R 4.4.1 with data.table, Rcpp, ggplot2
and ragg, the system gzip utility, a C++ compiler, and macOS Arial fonts.
Run from the original project tree. No online data retrieval is required.

SOURCE FILES AND MATCHING

• CRC_three_cohort_comparison/downloads contains the original sample manifest,
  normalized gene expression, gene identifiers and the 45 Aim 1 genes.
  Its results/microbe results directory supplies historical high/low tests.
  Gene labels in the original matrices are kept alongside their IDs. A gene can
  enter a within-study test even if its identifier is ambiguous. Cross-study and
  driver comparisons require a unique, resolved key in the source expression
  matrix. Keys use the existing local Entrez or exact literal label mapping.
• TCGA (TCMA)/downloads contains the TCMA exome genus table, taxonomy and
  sample metadata. The first 15 barcode characters match primary tumors and
  the last eligible aliquot is used, as in the previous analysis. Of 377
  original matches, 13 have zero reported abundance for every genus. The main
  analysis excludes them. A separate calculation retains all 377 for the three
  original genera. Xena log expression values are used as published.
• AC_ICAM/downloads/41591_2023_2324_MOESM4_ESM.xlsx provides the 16S and WGS
  profiles, clinical covariates, MSI and ESTIMATE scores. The existing AC_ICAM
  workbook reader matches the first six specimen-code fields to the RNA data.
  Host values are published quantile-normalized log2 GRCh38 measurements.
  The WGS and matched-16S rows use the identical 167 tumors from the 246-patient
  16S cohort. These comparisons share patients and host measurements.
• GEO uses the local abundance/ Bracken tables and high_low_results_renamed/
  sample maps. Counts are summed across runs belonging to the same tumor.
  GSE50760 has five tumors and enters this exploratory continuous screen using
  its original cleaned gene table. Its high/low groups were too small for the
  previous analysis. All four GEO studies retain their own log2 per-million
  expression matrices. Each study is analyzed separately.

ELIGIBILITY AND LIMITATIONS

• TCMA supplies genus names. For AC-ICAM WGS, the corresponding full taxonomy
  must identify a bacterial genus. For 16S, retain named bacterial genera and
  exclude unresolved groups, organelles, mixed labels and numbered subgroups.
  GEO genus calls use exact leading names from a local bacterial reference
  combining the TCMA taxonomy and named genera in these tumor datasets.
  Labels absent from this reference are excluded. Taxonomic synonyms are not
  inferred. This conservative approach can miss real genera. A reported zero
  is an assay nondetection. Availability also depends on sequencing method,
  classification database and read depth. All prevalence counts are per assay.
• Use each cohort's published relative abundances. GEO divides by the original
  retained-read totals to preserve the original scale. Filtered genera do not
  change the denominator. The three genera were checked sample by sample
  against the original abundance file before excluding empty profiles.
• The working cutoffs were chosen for this exploratory analysis. Require
  positive abundance in at least 20% of tumors and at least three tumors.
  Require a positive expression value in at least 10% of tumors. Both variables
  must have at least four distinct values. The positive-expression rule depends
  on the source's expression scale. Reapply the filters to the 167-tumor subset.
  A low cutoff with five to ten patients makes GEO results especially unstable.
  Nonbacterial label filtering cannot rule out contamination or misclassification.
• The bacterial measurements are relative. A change in the rest of the
  community can affect a genus's rank. For each large dataset, a sensitivity
  analysis replaces each zero with half that genus's minimum positive value,
  logs the resulting abundances, and subtracts the within-sample mean log value
  across eligible genera. The centered log-ratio (CLR) depends on this choice
  of zero replacement and reference genera. No absolute abundance was measured.

TESTS AND INTERPRETATION

• Within each dataset, correlate expression and relative abundance using
  Spearman's rho with average ranks for ties. TCGA and AC-ICAM use two-sided
  t approximations with n minus two degrees of freedom. In GEO, the exact
  two-sided p-value is the fraction of all permutations with |rho| at least as
  large as observed. ranks.cpp enumerates distinct rank arrangements and caches
  the null distribution by tie pattern. Each arrangement has equal multiplicity.
• q_screen is the Benjamini–Hochberg (BH) adjusted p-value across every eligible
  gene–genus pair in one dataset or assay. q_genus corrects across genes within
  one genus. A smaller or larger BH family can change the threshold in either
  direction. The primary discovery criterion is TCGA q_screen < 0.05.
• Match those discoveries to AC-ICAM 16S using exact genus names and unique gene
  IDs. q_validation applies BH to the 525 available two-sided tests. Report
  same-direction and reverse-direction results separately after correction.
  The follow-up q-values cover both directions together. They do not estimate
  a directional replication FDR. The other datasets apply their own correction
  to available discovery pairs as exploratory or sensitivity checks.
• q_original_drivers applies BH to all eligible pairs among the 45 candidate
  genes and three original genera. q_all_genera_drivers includes all eligible
  genera and measured candidates. These focused analyses address different
  questions from q_screen. All q-values use 0.05 as the cutoff.
• Partial correlations use residuals of the two rank variables after linear
  regression on the same covariates. TCGA adjusts for colon versus rectal
  cancer. AC-ICAM adjusts for anatomic location, age, sex and MSI status.
  p_adjusted uses n minus design rank minus one degrees of freedom, followed by
  BH across the entire adjusted screen. Adjusted follow-up uses the original
  unadjusted discovery set. The driver sensitivity check additionally uses
  expression-derived immune and stromal scores in AC-ICAM. In TCGA only 261
  tumors have these scores, all colon tumors, so that check uses both scores
  alone and reports a within-subset baseline. Expression-derived scores may
  absorb real biology. All results describe associations in bulk tissue.
• Matched-assay estimates compare abundance ranks across identical patients.
  The pattern correlation then compares the vectors of gene-level Spearman
  estimates between assays. Shared genes are correlated and these descriptive
  comparisons cannot substitute for independent replication.

OUTPUT GUIDE   (paths relative to results/)

overview.tsv, by_genus.tsv
    Tumors, retained genera and genes, tests and discoveries. Repeated patient
    groups across assays and matched subsets are counted separately.
correlations/*.tsv.gz
    Complete results in genus order. Use gzip -dc or a gzip-aware reader.
    Files contain concatenated gzip members. Each row includes gene, gene_id,
    comparable, genus, rho, p, q_screen and q_genus. Large studies also include
    rho_adjusted, p_adjusted and q_adjusted. Dataset is given in the filename.
    The largest files exceed a spreadsheet's row limit.
validation/primary_shortlist.tsv, all_discovery_pairs.tsv, summary.tsv
    The 12 same-direction AC-ICAM 16S follow-up pairs with sensitivity results,
    every TCGA discovery with follow-up status including missing pairs, and
    per-study counts. The patterns files cover all shared eligible genes.
drivers/
    Focused results, including all 45 candidates and availability for the
    three original genera. Each compressed study table covers all retained genera.
prior/
    comparison.tsv compares historical and new tests. In the historical joins,
    FDR, i.p and log2FC_high_minus_low are from the original high/low analysis.
    Same-input files repeat the two-sided tie- and continuity-corrected
    Mann–Whitney tests using the new gene and sample eligibility rules and the
    original sample order for ties. They compare upper vs lower thirds against
    continuous tests with the same per-genus BH correction for each method.
sensitivity/
    Identical-patient 16S vs WGS, the 377 vs 364 check, driver composition
    adjustments, and CLR checks for discovery pairs and selected examples.
qc/
    Sample inclusion, taxon labels, detection frequencies, excluded genera and
    per-gene eligibility. Matched RNA sample IDs determine column order.
matrices/
    Rows are features and columns are matched tumors in the same order.
    Expression files begin with gene and gene_id. Abundance files begin with
    genus. The four larger analyses include CLR matrices. These are inputs for
    subsequent MEGENA work. Use unique feature labels and check stability of any
    network, particularly for sparse genera. No network was inferred here.
figures/
    Standalone plots include the original-unit and percentile versions of
    Faecalibacterium versus IL6, leading pairs, method and assay comparisons,
    a validation scatterplot and a heatmap of the 24 genera shared across
    TCGA, AC-ICAM 16S and WGS at the selected thresholds.
