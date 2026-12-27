import argparse
import csv
import itertools
import math
import statistics
from pathlib import Path

from GEO_highlow_download_5 import ROOT, STUDIES, read_tsv, write_tsv
from GEO_highlow_expression_6 import MICROBES


def read_results(path):
    with path.open() as f:
        return {r["gene"]: r for r in csv.DictReader(f, delimiter="\t")}


def effect(row):
    return float(row["log2FC_high_minus_low"])


def correlation(a, b):
    am, bm = statistics.mean(a), statistics.mean(b)
    denominator = math.sqrt(sum((v - am) ** 2 for v in a) * sum((v - bm) ** 2 for v in b))
    return sum((x - am) * (y - bm) for x, y in zip(a, b)) / denominator if denominator else ""


def signature_test(folder, reference):
    rows = read_tsv(folder / "expression_log2_per_million.tsv")
    samples = rows[0][1:]
    expression = {r[0]: list(map(float, r[1:])) for r in rows[1:]}
    groups = {r[0]: r[2] for r in read_tsv(folder / "Faecalibacterium_groups.tsv")[1:]}
    genes = [g for g in reference if float(reference[g]["FDR"]) < 0.05 and
             g in expression and statistics.pstdev(expression[g]) > 0]
    if not genes:
        return []
    scores = [0.0] * len(samples)
    for gene in genes:
        values = expression[gene]
        mean, sd = statistics.mean(values), statistics.pstdev(values)
        direction = 1 if effect(reference[gene]) > 0 else -1
        for i, value in enumerate(values):
            scores[i] += direction * (value - mean) / sd / len(genes)
    high = [i for i, s in enumerate(samples) if groups[s] == "high"]
    low = [i for i, s in enumerate(samples) if groups[s] == "low"]
    difference = lambda h, l: statistics.mean(scores[i] for i in h) - statistics.mean(scores[i] for i in l)
    observed = difference(high, low)
    partitions = math.comb(len(samples), len(high)) * math.comb(len(samples) - len(high), len(low))
    if partitions > 100000:
        raise ValueError("Signature test exceeds 100,000 partitions; use a sampled permutation test")
    extreme = 0
    for h in itertools.combinations(range(len(samples)), len(high)):
        remaining = [i for i in range(len(samples)) if i not in h]
        for l in itertools.combinations(remaining, len(low)):
            extreme += abs(difference(h, l)) >= abs(observed) - 1e-12
    write_tsv(folder / "Faecalibacterium_TCGA_signature_scores.tsv", ["sample", "group", "signature_score"],
              ([s, groups[s], score] for s, score in zip(samples, scores)))
    return [len(genes), observed, extreme / partitions, partitions]


def main():
    parser = argparse.ArgumentParser(description="Compare GEO effects with TCGA by exact gene identifier.")
    parser.add_argument("--results", type=Path, default=ROOT / "high_low_results")
    parser.add_argument("--reference", type=Path, default=ROOT / "TCGA (TCMA)/microbe results")
    args = parser.parse_args()
    summary, genes_out, signatures = [], [], []
    for study in STUDIES:
        folder = args.results / study
        with (folder / "summary.tsv").open() as f:
            statuses = {r["microbe"]: r for r in csv.DictReader(f, delimiter="\t")}
        for microbe in MICROBES:
            status = statuses[microbe]
            prefix = [study, microbe, status["status"], status["matched_tumors"], status["n_per_group"]]
            if status["status"] != "ok":
                summary.append(prefix + [""] * 8)
                continue
            filename = f"DE_{microbe}_high_vs_low.tsv"
            geo, tcga = read_results(folder / filename), read_results(args.reference / filename)
            shared = sorted(set(geo) & set(tcga))
            nonzero = [g for g in shared if effect(geo[g]) * effect(tcga[g]) != 0]
            significant = [g for g in shared if float(tcga[g]["FDR"]) < 0.05]
            same = lambda gs: sum(effect(geo[g]) * effect(tcga[g]) > 0 for g in gs)
            pearson = correlation([effect(geo[g]) for g in shared], [effect(tcga[g]) for g in shared])
            summary.append(prefix + [len(shared), pearson, len(nonzero), same(nonzero) / len(nonzero),
                                      len(significant), same(significant),
                                      same(significant) / len(significant) if significant else "",
                                      sum(float(r["FDR"]) < 0.05 for r in geo.values())])
            for gene in sorted(shared, key=lambda g: float(tcga[g]["p"])):
                if float(tcga[gene]["p"]) < 0.01:
                    genes_out.append([study, microbe, gene] +
                                     [tcga[gene][k] for k in ("log2FC_high_minus_low", "p", "FDR")] +
                                     [geo[gene][k] for k in ("log2FC_high_minus_low", "p", "FDR")] +
                                     [effect(geo[gene]) * effect(tcga[gene]) > 0])
            if microbe == "Faecalibacterium":
                signatures.append([study] + signature_test(folder, tcga))
    write_tsv(args.results / "TCGA_comparison_summary.tsv",
              ["study", "microbe", "status", "matched_tumors", "n_per_group", "shared_genes", "effect_Pearson_r",
               "nonzero_effect_genes", "same_direction_fraction", "TCGA_FDR_genes_covered", "TCGA_FDR_genes_same_direction",
               "TCGA_FDR_genes_same_direction_fraction", "GEO_FDR_significant_genes"], summary)
    write_tsv(args.results / "TCGA_candidate_gene_comparison.tsv",
              ["study", "microbe", "gene", "TCGA_log2FC", "TCGA_p", "TCGA_FDR", "GEO_log2FC", "GEO_p", "GEO_FDR", "same_direction"], genes_out)
    write_tsv(args.results / "Faecalibacterium_signature_comparison.tsv",
              ["study", "TCGA_FDR_genes_scored", "high_minus_low_score", "two_sided_exact_permutation_p", "partitions"], signatures)
    print(f"Saved {len(summary)} comparisons, {len(genes_out)} candidate-gene rows, and {len(signatures)} exploratory signature tests")


if __name__ == "__main__":
    main()
