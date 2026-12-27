"""Reproduce the Faecalibacterium directional comparison from the bundled tables.

Run: python3 GEO_TCGA_comparison_4.py
Uses Python's standard library only. Paths default to this script's folder.
Genes were selected using TCGA genome-wide FDR < 0.05, then aligned with the
corrected GEO results using the source-ID harmonization. Missing GEO values
mean a gene was not available after that harmonization, not zero expression.
The comparison uses reported high-minus-low effects, rounded to four decimals.

This regenerates the focused summary. It does not rerun differential expression,
signature permutation tests, or the full all-microbe comparison summary.
Agreement percentages describe direction, not statistical significance.
"""

import argparse
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
GENES_FILE = "TCGA_GEO_Faecalibacterium_genes.tsv"
SUMMARY_FILE = "TCGA_GEO_Faecalibacterium_summary.tsv"
FULL_SUMMARY_FILE = "TCGA_GEO_comparison_summary.tsv"
STUDIES = ("GSE104836", "GSE137327")


def read_table(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def measured(row, study):
    return row[study + "_log2FC"] not in ("", "NA")


def agrees(row, study):
    return measured(row, study) and float(row["TCGA_log2FC"]) * float(row[study + "_log2FC"]) > 0


def compare(genes_path, full_summary_path, outdir):
    genes = read_table(genes_path)
    if not genes or len({row["gene_id"] for row in genes}) != len(genes):
        raise ValueError("The gene table must be nonempty with unique gene IDs")
    for row in genes:
        if not (0 <= float(row["TCGA_FDR"]) < 0.05):
            raise ValueError("The reference table must contain only TCGA FDR < 0.05 genes")
        if not math.isfinite(float(row["TCGA_log2FC"])):
            raise ValueError("Invalid TCGA effect")
        for study in STUDIES:
            if measured(row, study) and not math.isfinite(float(row[study + "_log2FC"])):
                raise ValueError("Invalid GEO effect")
            if (row[study + "_measured"] == "True") != measured(row, study):
                raise ValueError("Measurement flag disagrees with the GEO effect")
            expected = str(agrees(row, study)) if measured(row, study) else "NA"
            if row[study + "_same_direction_as_TCGA"] != expected:
                raise ValueError("Direction flag disagrees with the paired effects")
    all_comparisons = read_table(full_summary_path)
    metadata = {}
    for study in STUDIES:
        rows = [row for row in all_comparisons if row["experiment"] == "source_ids"
                and row["study"] == study and row["microbe"] == "Faecalibacterium"]
        if len(rows) != 1 or rows[0]["status"] != "ok":
            raise ValueError("Missing evaluable source-ID comparison for " + study)
        metadata[study] = rows[0]
    both = [row for row in genes if all(measured(row, study) for study in STUDIES)]
    both_agree = sum(all(agrees(row, study) for study in STUDIES) for row in both)
    summary = []
    for study in STUDIES:
        available = [row for row in genes if measured(row, study)]
        same = sum(agrees(row, study) for row in available)
        if not available:
            raise ValueError("No measurable genes for " + study)
        expected = metadata[study]
        if len(available) != int(expected["TCGA_FDR_genes_covered"]) or same != int(expected["TCGA_FDR_genes_same_direction"]):
            raise ValueError("Gene-level counts differ from the full summary for " + study)
        total, per_group = int(expected["matched_tumors"]), int(expected["n_per_group"])
        summary.append({
            "study": study,
            "microbe": "Faecalibacterium",
            "matched_tumors": total,
            "n_high": per_group,
            "n_low": per_group,
            "n_middle": total - 2 * per_group,
            "TCGA_FDR_lt_0.05_genes_total": len(genes),
            "TCGA_genes_measured_in_GEO": len(available),
            "genes_same_direction_as_TCGA": same,
            "same_direction_fraction": same / len(available),
            "same_direction_percent": round(100 * same / len(available), 2),
            "TCGA_genes_measured_in_both_GEO_cohorts": len(both),
            "genes_same_direction_as_TCGA_in_both_GEO_cohorts": both_agree,
            "interpretation": "Preliminary directional agreement; statistical replication unconfirmed",
            "sampling_caveat": "Currently processed GEO subset; not exhaustive public GEO coverage",
        })
    outdir.mkdir(parents=True, exist_ok=True)
    output = outdir / SUMMARY_FILE
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(summary)
    for row in summary:
        print(f"{row['study']}: {row['genes_same_direction_as_TCGA']}/{row['TCGA_genes_measured_in_GEO']} "
              f"({row['same_direction_percent']:.2f}%) agree with TCGA")
    print(f"Both cohorts: {both_agree}/{len(both)} shared TCGA genes agree with TCGA in both")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genes", type=Path, default=HERE / GENES_FILE)
    parser.add_argument("--full-summary", type=Path, default=HERE / FULL_SUMMARY_FILE)
    parser.add_argument("--outdir", type=Path, default=HERE)
    args = parser.parse_args()
    compare(args.genes.resolve(), args.full_summary.resolve(), args.outdir.resolve())


if __name__ == "__main__":
    main()
