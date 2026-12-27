"""Compare TCGA, the existing GEO study collection, and AC-ICAM; exclude Priya.

Run everything from the bundled processed matrices:
    python3 CRC_three_cohort_comparison_4.py --rerun-expression
Recompute comparison tables using the included DE results:
    python3 CRC_three_cohort_comparison_4.py
No network access or third-party Python packages are required.

TCGA is the discovery reference, not independent replication. GEO datasets are
analyzed separately. AC-ICAM 16S is primary; WGS is a subset of the same people.
Compare gene-effect direction/correlation rather than pooling expression units.
Identifier ambiguities and many-to-one mappings are excluded from comparisons.
The comparison matches the prior source-ID analysis, not a current HGNC mapping.

The TCGA Faecalibacterium signature uses only TCGA FDR<0.05/nonzero effects,
available nonconstant genes, and mean signed within-dataset gene z scores.
Permutation tests compare mean high-minus-low score, permuting all sample labels
including middle-group labels with group sizes fixed. Small GEO cohorts use
exact enumeration; AC-ICAM uses 50,000 seeded Monte Carlo permutations with
add-one p values. Report both within-source-family BH (matching earlier work)
and BH across all four evaluable validation tests. No signature test is run in
the TCGA discovery samples. Gene coverage differs across validation cohorts.

Aim 1 tests are expression associations of the supplied driver candidates,
not network inference, pathway enrichment or causal tests. For each dataset,
BH covers all measured unique supplied drivers times the available microbe
comparisons; the family size is reported because gene/assay coverage differs.
Genome-wide FDR and targeted Aim 1 FDR are separate quantities.
"""

import argparse
import collections
import itertools
import math
from pathlib import Path
import random
import statistics

from CRC_microbe_highlow_expression_3 import (ROOT, MICROBES, read_rows, write_rows,
    bh, cohort_inputs, load_matrix, groups, run as run_expression)


def mapped(rows):
    counts = collections.Counter(r["gene_id"] for r in rows)
    return {r["gene_id"]: r for r in rows if counts[r["gene_id"]] == 1 and not r["gene_id"].startswith("UNRESOLVED:")}


def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    result, i = [0.0]*len(values), 0
    while i < len(order):
        j = i+1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        for k in order[i:j]:
            result[k] = (i+1+j)/2
        i = j
    return result


def correlation(x, y):
    if len(x) < 2:
        return None
    xm, ym = statistics.mean(x), statistics.mean(y)
    denominator = math.sqrt(sum((v-xm)**2 for v in x)*sum((v-ym)**2 for v in y))
    return sum((a-xm)*(b-ym) for a, b in zip(x, y))/denominator if denominator else None


def score_signature(reference, expression, identities):
    counts = collections.Counter(identities.values())
    by_id = {identities[g]: values for g, values in expression.items() if counts[identities[g]] == 1}
    selected = [g for g in sorted(reference) if float(reference[g]["FDR"]) < .05 and
                float(reference[g]["log2FC_high_minus_low"]) != 0 and g in by_id and statistics.pstdev(by_id[g]) > 0]
    if not selected:
        raise ValueError("No signature genes")
    scores = [0.0]*len(next(iter(expression.values())))
    for g in selected:
        values = by_id[g]
        mean, sd = statistics.mean(values), statistics.pstdev(values)
        direction = 1 if float(reference[g]["log2FC_high_minus_low"]) > 0 else -1
        for i, value in enumerate(values):
            scores[i] += direction*(value-mean)/sd/len(selected)
    return selected, scores


def permutation_test(scores, high, low, seed=1729, permutations=50000):
    n, nh, nl = len(scores), len(high), len(low)
    observed = statistics.mean(scores[i] for i in high)-statistics.mean(scores[i] for i in low)
    partitions = math.comb(n, nh)*math.comb(n-nh, nl)
    extreme = 0
    if partitions <= 100000:
        for h in itertools.combinations(range(n), nh):
            remaining = [i for i in range(n) if i not in h]
            for l in itertools.combinations(remaining, nl):
                delta = statistics.mean(scores[i] for i in h)-statistics.mean(scores[i] for i in l)
                extreme += abs(delta) >= abs(observed)-1e-12
        return observed, extreme/partitions, "exact", partitions, extreme
    center = statistics.mean(scores)
    values = [v-center for v in scores]
    order, rng = list(range(n)), random.Random(seed)
    for _ in range(permutations):
        rng.shuffle(order)
        delta = sum(values[i] for i in order[:nh])/nh-sum(values[i] for i in order[nh:nh+nl])/nl
        extreme += abs(delta) >= abs(observed)-1e-12
    return observed, (extreme+1)/(permutations+1), "Monte_Carlo", permutations, extreme


def run(root=ROOT, output=None, rerun=False, permutations=50000):
    output = output or root/"results"
    if rerun:
        run_expression(root, output)
    metadata = read_rows(root/"downloads/cohorts.tsv")
    statuses = {(r["dataset"], r["microbe"]): r for r in read_rows(output/"expression_summary.tsv")}
    de = {}
    for (dataset, m), status in statuses.items():
        if status["status"] == "ok":
            rows = read_rows(output/"microbe results"/dataset/f"DE_{m}_high_vs_low.tsv")
            de[dataset, m] = mapped(rows)
    reference = {m: de['TCGA', m] for m in MICROBES}
    comparisons, signatures, score_rows, driver_rows, driver_summaries = [], [], [], [], []
    drivers = read_rows(root/"downloads/Aim1_drivers.tsv")
    for meta in metadata:
        dataset = meta["dataset"]
        samples, profiles = cohort_inputs(root, meta)
        tested_drivers = []
        for m in MICROBES:
            status = statuses[dataset, m]
            current = de.get((dataset, m), {})
            shared = sorted(current.keys() & reference[m].keys())
            nonzero = [g for g in shared if float(current[g]["log2FC_high_minus_low"])*float(reference[m][g]["log2FC_high_minus_low"]) != 0]
            selected = [g for g in shared if float(reference[m][g]["FDR"]) < .05]
            same = lambda gg: sum(float(current[g]["log2FC_high_minus_low"])*float(reference[m][g]["log2FC_high_minus_low"]) > 0 for g in gg)
            x, y = [float(reference[m][g]["log2FC_high_minus_low"]) for g in shared], [float(current[g]["log2FC_high_minus_low"]) for g in shared]
            comparisons.append({**status, "shared_genes_with_TCGA": len(shared) if current else None,
                "effect_Pearson_r": correlation(x, y) if dataset != 'TCGA' else None,
                "effect_Spearman_rho": correlation(ranks(x), ranks(y)) if dataset != 'TCGA' else None,
                "TCGA_FDR_genes_covered": len(selected) if current else None,
                "TCGA_FDR_genes_same_direction": same(selected) if current and dataset != 'TCGA' else None,
                "TCGA_FDR_same_direction_percent": 100*same(selected)/len(selected) if selected and dataset != 'TCGA' else None,
                "all_nonzero_same_direction_fraction": same(nonzero)/len(nonzero) if nonzero and dataset != 'TCGA' else None})
            for driver in drivers:
                g = driver["gene_id"]
                row = current.get(g)
                ref = reference[m].get(g)
                record = {"source_family": meta["source_family"], "dataset": dataset, "microbe": m,
                    "Aim1_gene": driver["gene"], "gene_id": g, "Aim1_modules": driver["Aim1_modules"],
                    "cohort_gene": row["gene"] if row else None,
                    "status": "measured" if row else "comparison_unavailable" if status["status"] != 'ok' else "not_measured_or_unresolved",
                    "log2FC_high_minus_low": float(row["log2FC_high_minus_low"]) if row else None,
                    "p": float(row["p"]) if row else None,
                    "genomewide_FDR": float(row["FDR"]) if row else None,
                    "Aim1_FDR": None, "Aim1_FDR_family_tests": None,
                    "same_direction_as_TCGA": float(row["log2FC_high_minus_low"])*float(ref["log2FC_high_minus_low"]) > 0 if row and ref else None}
                driver_rows.append(record)
                if row:
                    tested_drivers.append(record)
        for row, q in zip(tested_drivers, bh([r["p"] for r in tested_drivers])):
            row["Aim1_FDR"], row["Aim1_FDR_family_tests"] = q, len(tested_drivers)
        for m in MICROBES:
            subset = [r for r in tested_drivers if r["microbe"] == m]
            sig = [r for r in subset if r["Aim1_FDR"] < .05]
            driver_summaries.append({"source_family": meta["source_family"], "dataset": dataset, "microbe": m,
                "comparison_status": statuses[dataset, m]["status"], "supplied_drivers": len(drivers),
                "measured_drivers": len(subset), "Aim1_FDR_family_tests": len(tested_drivers),
                "Aim1_FDR_lt_0.05": len(sig), "significant_driver_names": ";".join(sorted(r["Aim1_gene"] for r in sig))})
        status = statuses[dataset, 'Faecalibacterium']
        if dataset == 'TCGA' or status['status'] != 'ok':
            continue
        expression, identities = load_matrix(root/"downloads"/meta["expression_file"], samples)
        genes, scores = score_signature(reference['Faecalibacterium'], expression, identities)
        label, high, low, _ = groups(samples, profiles, 'Faecalibacterium')
        seed = 1730 if dataset == 'AC_ICAM_WGS' else 1729
        delta, p, method, count, extreme = permutation_test(scores, high, low, seed, permutations)
        comp = next(r for r in comparisons if r['dataset'] == dataset and r['microbe'] == 'Faecalibacterium')
        signatures.append({"source_family": meta['source_family'], "dataset": dataset,
            "matched_tumors": len(samples), "n_high": len(high), "n_low": len(low),
            "TCGA_reference_signature_genes": 376, "TCGA_signature_genes_measured": comp['TCGA_FDR_genes_covered'],
            "TCGA_signature_genes_scored": len(genes), "same_direction_percent": comp['TCGA_FDR_same_direction_percent'],
            "high_minus_low_score": delta, "two_sided_permutation_p": p,
            "BH_within_source_family": None, "BH_all_validation_tests": None,
            "permutation_method": method, "partitions_or_permutations": count, "extreme": extreme,
            "seed": seed if method == 'Monte_Carlo' else None})
        score_rows.extend({"dataset": dataset, "sample": s, "group": label[s], "TCGA_signature_score": scores[i]} for i, s in enumerate(samples))
    for row, q in zip(signatures, bh([r['two_sided_permutation_p'] for r in signatures])):
        row['BH_all_validation_tests'] = q
    for family in ['GEO', 'AC_ICAM']:
        rows = [r for r in signatures if r['source_family'] == family]
        for row, q in zip(rows, bh([r['two_sided_permutation_p'] for r in rows])):
            row['BH_within_source_family'] = q
    write_rows(output/'cohort_comparison_summary.tsv', comparisons)
    write_rows(output/'Faecalibacterium_signature_summary.tsv', signatures)
    write_rows(output/'Faecalibacterium_signature_sample_scores.tsv', score_rows)
    write_rows(output/'Aim1_driver_associations.tsv', driver_rows)
    write_rows(output/'Aim1_driver_summary.tsv', driver_summaries)
    sig_genes = []
    for g, ref in reference['Faecalibacterium'].items():
        if float(ref['FDR']) >= .05:
            continue
        row = {'gene_id': g, 'TCGA_gene': ref['gene'], 'TCGA_log2FC': ref['log2FC_high_minus_low'], 'TCGA_FDR': ref['FDR']}
        for meta in metadata:
            dataset = meta['dataset']
            if dataset == 'TCGA':
                continue
            value = de.get((dataset, 'Faecalibacterium'), {}).get(g)
            row.update({dataset+'_gene': value['gene'] if value else None,
                        dataset+'_log2FC': value['log2FC_high_minus_low'] if value else None,
                        dataset+'_FDR': value['FDR'] if value else None})
        sig_genes.append(row)
    write_rows(output/'Faecalibacterium_signature_genes.tsv', sig_genes)
    for r in signatures:
        print(r['dataset'], 'signature genes', r['TCGA_signature_genes_scored'], 'direction %', round(r['same_direction_percent'], 2), 'p', r['two_sided_permutation_p'], flush=True)
    print('Completed comparisons and Aim 1 associations for TCGA, GEO and AC-ICAM.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--outdir', type=Path)
    parser.add_argument('--rerun-expression', action='store_true')
    parser.add_argument('--permutations', type=int, default=50000)
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error('--permutations must be positive')
    run(args.root, args.outdir, args.rerun_expression, args.permutations)
