"""Reproduce CRC high/low expression results from the bundled processed inputs.

Run: python3 CRC_microbe_highlow_expression_3.py
Python standard library only. All paths default to this script's directory.

Scope: analyses start from the supplied normalized expression and microbial
abundance matrices, not raw sequencing. Cohort provenance and expression scales
are in downloads/cohorts.tsv. TCGA retains its original Xena log-expression;
GEO retains its existing source-ID-cleaned log2 per-million expression; AC-ICAM
retains the published quantile-normalized log2 GRCh38 expression, with unique
date/ID repairs and ambiguous IDs excluded. No additional normalization is done.
gene_id encodes the conservative local GSE104836/GSE137327 crosswalk. UNRESOLVED
IDs participate in original within-study DE but are excluded from gene matching.

Per microbe and dataset, compare upper/lower thirds using the original two-sided
asymptotic Mann-Whitney test with tie and continuity corrections. BH is across
all supplied genes for each comparison. Constant genes remain in the testing
universe with p=1. TCGA's original aliquot overwrite and abundance-tie order are
preserved in the processed inputs. TCGA uses the legacy normal-CDF expression
and six-decimal FDR output; GEO/AC-ICAM use erfc as in their existing scripts.
None of these tests adjust for clinical covariates or cell composition.
"""

import argparse
import collections
import csv
import gzip
import math
from pathlib import Path
import statistics

ROOT = Path(__file__).resolve().parent
MICROBES = ("Fusobacterium", "Bacteroides", "Faecalibacterium")


def read_rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_rows(path, rows, header=None):
    rows = list(rows)
    header = header or list(rows[0])
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "NA" if row.get(k) is None else row.get(k, "") for k in header})


def bh(values):
    adjusted, previous = [1.0] * len(values), 1.0
    order = sorted(range(len(values)), key=values.__getitem__)
    for rank in range(len(values), 0, -1):
        i = order[rank-1]
        previous = min(previous, values[i] * len(values) / rank)
        adjusted[i] = previous
    return adjusted


def mw_p(a, b, legacy=False):
    n1, n2 = len(a), len(b)
    if not n1 or not n2:
        raise ValueError("Nonempty groups are required")
    combined = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    total, rank_sum, ties, i = n1+n2, 0.0, 0, 0
    while i < total:
        j = i+1
        while j < total and combined[j][0] == combined[i][0]:
            j += 1
        rank_sum += (i+j+1)/2 * sum(g == 0 for _, g in combined[i:j])
        ties += (j-i)**3-(j-i)
        i = j
    variance = n1*n2/12 * (total+1-ties/(total*(total-1)))
    if variance <= 0:
        return 1.0
    u = rank_sum-n1*(n1+1)/2
    z = max(0, abs(u-n1*n2/2)-0.5)/math.sqrt(variance)
    if legacy:
        return min(1., 2*(1-.5*(1+math.erf(z/math.sqrt(2)))))
    return math.erfc(z/math.sqrt(2))


def load_matrix(path, sample_order):
    # Stream the matrix to avoid hundreds of megabytes of string dictionaries.
    expression, identities = {}, {}
    with gzip.open(path, "rt", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        columns = {s: i for i, s in enumerate(header)}
        if any(s not in columns for s in sample_order):
            raise ValueError("Unmatched expression sample")
        for row in reader:
            gene, key = row[:2]
            if gene in expression:
                raise ValueError("Duplicate expression label: " + gene)
            values = [float(row[columns[s]]) for s in sample_order]
            if any(not math.isfinite(x) for x in values):
                raise ValueError("Nonfinite expression: " + gene)
            expression[gene], identities[gene] = values, key
    return expression, identities


def cohort_inputs(root, metadata):
    rows = [r for r in read_rows(root/"downloads/microbial_abundance.tsv") if r["dataset"] == metadata["dataset"]]
    rows.sort(key=(lambda r: int(r["tie_order"])) if metadata["tie_order"] == "input" else (lambda r: r["sample"]))
    samples = [r["sample"] for r in rows]
    if len(set(samples)) != len(samples):
        raise ValueError("Duplicate tumor sample")
    profiles = {r["sample"]: {m: float(r[m]) for m in MICROBES} for r in rows}
    return samples, profiles


def groups(samples, profiles, microbe):
    order = sorted(range(len(samples)), key=lambda i: profiles[samples[i]][microbe])
    t = len(order)//3
    label = {s: "middle" for s in samples}
    low, high = order[:t], order[-t:] if t else []
    label.update({samples[i]: "low" for i in low})
    label.update({samples[i]: "high" for i in high})
    status = "insufficient_group_size" if t < 3 else "ok"
    if status == "ok" and profiles[samples[low[-1]]][microbe] >= profiles[samples[high[0]]][microbe]:
        status = "no_abundance_contrast"
    return label, high, low, status


def run(root=ROOT, output=None):
    output = output or root/"results"
    summary = []
    for metadata in read_rows(root/"downloads/cohorts.tsv"):
        dataset = metadata["dataset"]
        samples, profiles = cohort_inputs(root, metadata)
        expression, identities = ({}, {})
        if metadata["expression_file"]:
            expression, identities = load_matrix(root/"downloads"/metadata["expression_file"], samples)
        for microbe in MICROBES:
            label, high, low, status = groups(samples, profiles, microbe)
            result = []
            if status == "ok":
                if not expression:
                    raise ValueError("Expression input missing for " + dataset)
                for gene, values in expression.items():
                    hv, lv = [values[i] for i in high], [values[i] for i in low]
                    hm, lm = statistics.mean(hv), statistics.mean(lv)
                    result.append({"gene": gene, "gene_id": identities[gene],
                        "log2FC_high_minus_low": round(hm-lm, 4), "mean_high": round(hm, 4), "mean_low": round(lm, 4),
                        "p": mw_p(hv, lv, dataset == "TCGA")})
                for row, q in zip(result, bh([r["p"] for r in result])):
                    row["FDR"] = round(q, 6) if dataset == "TCGA" else q
                result.sort(key=lambda r: (r["p"], r["gene_id"]))
                write_rows(output/"microbe results"/dataset/f"DE_{microbe}_high_vs_low.tsv", result,
                           ["gene", "log2FC_high_minus_low", "mean_high", "mean_low", "p", "FDR", "gene_id"])
            summary.append({"source_family": metadata["source_family"], "dataset": dataset,
                "assay": metadata["assay"], "role": metadata["role"], "microbe": microbe,
                "matched_tumors": len(samples), "n_high": len(high), "n_low": len(low),
                "genes_tested": len(result), "genomewide_FDR_lt_0.05": sum(r["FDR"] < .05 for r in result), "status": status})
            print(dataset, microbe, status, summary[-1]["genomewide_FDR_lt_0.05"], flush=True)
        write_rows(output/"microbe results"/dataset/"sample_groups.tsv",
                   [{"sample": s, **{m+"_relative_abundance": profiles[s][m] for m in MICROBES},
                     **{m+"_group": groups(samples, profiles, m)[0][s] for m in MICROBES}} for s in samples])
    write_rows(output/"expression_summary.tsv", summary)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--outdir", type=Path)
    args = parser.parse_args()
    run(args.root, args.outdir)
