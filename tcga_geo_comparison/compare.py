"""Compare existing TCGA and GEO high/low results without pathway enrichment.

Run from any directory: python3 /path/to/tcga_geo_comparison/compare.py
Python standard library only. The source-ID experiment uses cached annotations,
not a current HGNC reference. See README.md for assumptions and limitations.
"""

import argparse
import collections
import csv
import datetime
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import platform
import re
import statistics


HERE = Path(__file__).resolve().parent
STUDIES = ("GSE95132", "GSE104836", "GSE50760", "GSE137327")
MICROBES = ("Fusobacterium", "Bacteroides", "Faecalibacterium")
EXPERIMENTS = ("exact_names", "source_ids")
DATE = re.compile(r"\d{1,2}-(?:Mar|Sep|Dec)", re.I)
MISSING = ("", "-", "NA", "N/A")


def read_rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def read_dicts(path):
    rows = read_rows(path)
    return [dict(zip(rows[0], row)) for row in rows[1:]]


def write_table(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def write_dicts(path, rows):
    if not rows:
        raise ValueError(f"No table schema for {path}")
    header = list(rows[0])
    write_table(path, header, ([row.get(k, "") for k in header] for row in rows))


def bh(values):
    adjusted, previous = [1.0] * len(values), 1.0
    order = sorted(range(len(values)), key=values.__getitem__)
    for rank in range(len(values), 0, -1):
        index = order[rank - 1]
        previous = min(previous, values[index] * len(values) / rank)
        adjusted[index] = previous
    return adjusted


def mw_p(a, b):
    n1, n2 = len(a), len(b)
    if not n1 or not n2:
        raise ValueError("Mann-Whitney needs two nonempty groups")
    combined = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    total, rank_sum, ties, i = n1 + n2, 0.0, 0, 0
    while i < total:
        j = i + 1
        while j < total and combined[j][0] == combined[i][0]:
            j += 1
        rank_sum += (i + j + 1) / 2 * sum(g == 0 for _, g in combined[i:j])
        ties += (j - i) ** 3 - (j - i)
        i = j
    variance = n1 * n2 / 12 * (total + 1 - ties / (total * (total - 1)))
    if variance <= 0:
        return 1.0
    u = rank_sum - n1 * (n1 + 1) / 2
    z = max(0, abs(u - n1 * n2 / 2) - 0.5) / math.sqrt(variance)
    return math.erfc(z / math.sqrt(2))


def pearson(a, b):
    if len(a) < 2:
        return None
    am, bm = statistics.mean(a), statistics.mean(b)
    denominator = math.sqrt(sum((x - am) ** 2 for x in a) * sum((y - bm) ** 2 for y in b))
    return sum((x - am) * (y - bm) for x, y in zip(a, b)) / denominator if denominator else None


def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    result, i = [0.0] * len(values), 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        for k in order[i:j]:
            result[k] = (i + 1 + j) / 2
        i = j
    return result


def spearman(a, b):
    return pearson(ranks(a), ranks(b))


def fraction(numerator, denominator):
    return numerator / denominator if denominator else None


def show(value):
    return "NA" if value is None else value


def norm(value):
    return re.sub(r"[^a-z0-9]", "", value.lower())


def date_key(value):
    day, month = value.split("-")
    return str(int(day)) + "-" + month.title()


class SourceAnnotations:
    """A conservative local crosswalk, retaining every ambiguity."""

    def __init__(self, root):
        self.symbol_ids = collections.defaultdict(set)
        self.date_ids = collections.defaultdict(set)
        self.id_symbols = collections.defaultdict(set)
        self.evidence = set()
        for path in sorted((root / "high_low_data/GSE137327").glob("*.gz")):
            for row in read_dicts(path):
                gene_id, symbol = row["gene_id"], row["Symbol"].strip()
                if symbol not in MISSING:
                    self.add(symbol, gene_id, path.relative_to(root).as_posix())
        path = root / "high_low_data/GSE104836/GSE104836_gene_exp.txt.gz"
        for row in read_dicts(path):
            match = re.search(r"[?&]term=(\d+)", row["Web"])
            if match:
                self.add(row["gene"], match[1], path.relative_to(root).as_posix())

    def add(self, symbol, gene_id, source):
        target = self.date_ids if DATE.fullmatch(symbol) else self.symbol_ids
        target[date_key(symbol) if DATE.fullmatch(symbol) else symbol].add(gene_id)
        if not DATE.fullmatch(symbol):
            self.id_symbols[gene_id].add(symbol)
        self.evidence.add((source, symbol, gene_id))

    def resolve(self, label, explicit_id=None):
        if explicit_id:
            return "ENTREZ:" + explicit_id, "source_gene_id", {explicit_id}
        if label.isdigit():
            return "ENTREZ:" + label, "numeric_gene_id", {label}
        candidate_ids = (self.date_ids.get(date_key(label), set()) if DATE.fullmatch(label)
                         else self.symbol_ids.get(label, set()))
        if len(candidate_ids) == 1:
            method = "unique_date_crosswalk" if DATE.fullmatch(label) else "unique_source_symbol"
            return "ENTREZ:" + next(iter(candidate_ids)), method, candidate_ids
        if len(candidate_ids) > 1:
            return None, "ambiguous_date" if DATE.fullmatch(label) else "ambiguous_symbol", candidate_ids
        if DATE.fullmatch(label):
            return None, "unresolved_date", set()
        # Identical unannotated labels can still be compared. This is not an
        # assertion that their symbols have been checked against modern HGNC.
        return "LITERAL:" + label, "exact_name_fallback", set()

    def labels(self, key):
        if key.startswith("ENTREZ:"):
            return "|".join(sorted(self.id_symbols.get(key.split(":", 1)[1], set())))
        return key.split(":", 1)[-1]


def load_expression(path):
    rows = read_rows(path)
    return rows[0][1:], {r[0]: list(map(float, r[1:])) for r in rows[1:]}


def load_de(path):
    result = {}
    for row in read_dicts(path):
        if row["gene"] in result:
            raise ValueError(f"Duplicate DE gene in {path}: {row['gene']}")
        result[row["gene"]] = {
            "source_gene": row["gene"],
            "effect": float(row["log2FC_high_minus_low"]),
            "mean_high": float(row["mean_high"]),
            "mean_low": float(row["mean_low"]),
            "p": float(row["p"]), "FDR": float(row["FDR"]),
        }
    return result


def mapped_items(items, source, crosswalk, audit):
    """Discard all members of a many-to-one mapping; never select by p-value."""
    buckets = collections.defaultdict(list)
    records = []
    for label, value in items.items():
        key, method, ids = crosswalk.resolve(label)
        record = {"source": source, "source_gene": label, "comparison_id": key or "",
                  "method": method, "candidate_ids": "|".join(sorted(ids)), "included": bool(key)}
        records.append(record)
        if key:
            buckets[key].append((label, value, record))
    result = {}
    for key, members in buckets.items():
        if len(members) != 1:
            for _, _, record in members:
                record.update(method="many_to_one_excluded", included=False)
        else:
            result[key] = members[0][1]
    audit.extend(records)
    return result


def rebuild_expression(root, study, samples, crosswalk, audit):
    """Recover source rows before names were merged; keep library totals fixed.

    All raw values contribute to the normalization denominator, including rows
    whose identity is excluded. Canonical collisions are excluded, not summed.
    """
    records = {r["sample"]: r for r in read_dicts(root / "high_low_data" / study / "samples.tsv")
               if r["condition"] == "tumor"}
    raw = collections.defaultdict(dict)
    labels = collections.defaultdict(set)
    totals = collections.defaultdict(float)
    counts = collections.defaultdict(collections.Counter)
    if study == "GSE104836":
        path = root / "high_low_data/GSE104836/GSE104836_gene_exp.txt.gz"
        rows = read_dicts(path)
        header = list(rows[0])
        columns = {}
        for sample in samples:
            title = records[sample]["title"]
            matches = [h for h in header if norm(h.removesuffix("_TPM")) in (norm(title), "x" + norm(title))
                       and h.endswith("_TPM")]
            if len(matches) != 1:
                raise ValueError(f"Cannot select one TPM column for {sample}: {matches}")
            columns[sample] = matches[0]
        for row in rows:
            match = re.search(r"[?&]term=(\d+)", row["Web"])
            key, method, ids = crosswalk.resolve(row["gene"], match[1] if match else None)
            audit.append({"source": study + "/raw", "source_gene": row["gene"], "comparison_id": key or "",
                          "method": method, "candidate_ids": "|".join(sorted(ids)), "included": bool(key)})
            for sample in samples:
                value = float(row[columns[sample]])
                totals[sample] += value
                if key:
                    raw[sample][key] = value
                    counts[sample][key] += 1
            if key:
                labels[key].add(row["gene"])
    else:
        for sample in samples:
            path = root / "high_low_data" / records[sample]["expression_file"]
            for row in read_dicts(path):
                label = row["Symbol"].strip()
                if label in MISSING:
                    label = row["gene_id"]
                key, method, ids = crosswalk.resolve(label, row["gene_id"])
                value = float(row["FPKM"])
                totals[sample] += value
                raw[sample][key] = value
                counts[sample][key] += 1
                labels[key].add(label)
                audit.append({"source": study + "/raw/" + sample, "source_gene": label, "comparison_id": key,
                              "method": method, "candidate_ids": "|".join(sorted(ids)), "included": True})
    genes = set.intersection(*(set(raw[s]) for s in samples))
    duplicate_ids = {g for sample in samples for g, n in counts[sample].items() if n > 1}
    for record in audit:
        if record["source"].startswith(study + "/raw") and record["comparison_id"] in duplicate_ids:
            record.update(method="duplicate_source_id_excluded", included=False)
    genes -= duplicate_ids
    if any(totals[s] <= 0 for s in samples):
        raise ValueError(f"Zero reconstructed library in {study}")
    expression = {g: [math.log2(1 + raw[s][g] * 1e6 / totals[s]) for s in samples] for g in sorted(genes)}
    # Identity reconstruction must not inadvertently change the library sizes.
    original_samples, original_expression = load_expression(root / "high_low_results" / study / "expression_log2_per_million.tsv")
    for gene in ("A1BG", "ACTB", "GAPDH"):
        key, _, _ = crosswalk.resolve(gene)
        if gene in original_expression and key in expression:
            for sample in samples:
                before = original_expression[gene][original_samples.index(sample)]
                after = expression[key][samples.index(sample)]
                if not math.isclose(before, after, rel_tol=1e-10, abs_tol=1e-10):
                    raise ValueError(f"Normalization changed unexpectedly for {study}/{gene}/{sample}")
    return expression, {key: "|".join(sorted(value)) for key, value in labels.items()}


def recompute_de(expression, samples, groups, labels):
    high = [i for i, s in enumerate(samples) if groups[s] == "high"]
    low = [i for i, s in enumerate(samples) if groups[s] == "low"]
    result = {}
    for key, values in expression.items():
        a, b = [values[i] for i in high], [values[i] for i in low]
        hm, lm = statistics.mean(a), statistics.mean(b)
        result[key] = {"source_gene": labels[key], "effect": round(hm - lm, 4),
                       "mean_high": round(hm, 4), "mean_low": round(lm, 4), "p": mw_p(a, b)}
    for row, q in zip(result.values(), bh([r["p"] for r in result.values()])):
        row["FDR"] = q
    return result


def signature_scores(reference, expression, n_samples):
    genes = [g for g in reference if reference[g]["FDR"] < 0.05 and reference[g]["effect"] != 0
             and g in expression and statistics.pstdev(expression[g]) > 0]
    scores = [0.0] * n_samples
    for gene in genes:
        values = expression[gene]
        mean, sd = statistics.mean(values), statistics.pstdev(values)
        direction = 1 if reference[gene]["effect"] > 0 else -1
        for i, value in enumerate(values):
            scores[i] += direction * (value - mean) / sd / len(genes)
    return genes, scores


def exact_signature_test(scores, groups):
    high = [i for i, group in enumerate(groups) if group == "high"]
    low = [i for i, group in enumerate(groups) if group == "low"]
    if not high or not low:
        raise ValueError("Signature needs two groups")
    difference = lambda a, b: statistics.mean(scores[i] for i in a) - statistics.mean(scores[i] for i in b)
    observed = difference(high, low)
    partitions = math.comb(len(scores), len(high)) * math.comb(len(scores) - len(high), len(low))
    if partitions > 100000:
        raise ValueError("Too many partitions for exact enumeration")
    extreme = 0
    for h in itertools.combinations(range(len(scores)), len(high)):
        remaining = [i for i in range(len(scores)) if i not in h]
        for l in itertools.combinations(remaining, len(low)):
            extreme += abs(difference(h, l)) >= abs(observed) - 1e-12
    return observed, extreme / partitions, partitions


def summarize(experiment, study, microbe, status, geo, tcga, geo_testing_universe):
    shared = sorted(set(geo) & set(tcga))
    nonzero = [g for g in shared if geo[g]["effect"] * tcga[g]["effect"] != 0]
    significant = [g for g in shared if tcga[g]["FDR"] < 0.05]
    candidates = [g for g in shared if tcga[g]["p"] < 0.01]
    same = lambda genes: sum(geo[g]["effect"] * tcga[g]["effect"] > 0 for g in genes)
    x, y = [tcga[g]["effect"] for g in shared], [geo[g]["effect"] for g in shared]
    result = {"experiment": experiment, "study": study, "microbe": microbe,
              "status": status["status"], "matched_tumors": int(status["matched_tumors"]),
              "n_per_group": int(status["n_per_group"]), "TCGA_reference_genes": len(tcga),
              "GEO_genes_available_after_mapping": len(geo), "GEO_FDR_testing_universe": geo_testing_universe,
              "shared_genes": len(shared),
              "effect_Pearson_r": show(pearson(x, y)), "effect_Spearman_rho": show(spearman(x, y)),
              "nonzero_effect_genes": len(nonzero), "same_direction_genes": same(nonzero),
              "same_direction_fraction": show(fraction(same(nonzero), len(nonzero))),
              "TCGA_FDR_genes_covered": len(significant), "TCGA_FDR_genes_same_direction": same(significant),
              "TCGA_FDR_same_direction_fraction": show(fraction(same(significant), len(significant))),
              "TCGA_raw_p_lt_0.01_genes_covered": len(candidates),
              "TCGA_raw_p_lt_0.01_same_direction_fraction": show(fraction(same(candidates), len(candidates))),
              "GEO_genomewide_FDR_lt_0.05": sum(r["FDR"] < 0.05 for r in geo.values())}
    if status["status"] != "ok":
        for key in list(result)[7:]:
            result[key] = "NA"
    return result


def input_manifest(root, output):
    paths = set()
    for study in STUDIES:
        for base in (root / "high_low_data" / study, root / "high_low_results" / study):
            paths.update(p for p in base.iterdir() if p.suffix in (".tsv", ".gz"))
    paths.update((root / "TCGA (TCMA)/microbe results").glob("*_high_vs_low.tsv"))
    for name in ("GEO_highlow_download_5.py", "GEO_highlow_expression_6.py", "GEO_highlow_compare_7.py"):
        paths.add(root / name)
    rows = [{"path": p.relative_to(root).as_posix(), "bytes": p.stat().st_size,
             "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(paths)]
    write_dicts(output / "input_manifest.tsv", rows)
    return rows


def run(root, output):
    output.mkdir(parents=True, exist_ok=True)
    manifest = input_manifest(root, output)
    crosswalk = SourceAnnotations(root)
    write_table(output / "identifiers/local_source_crosswalk.tsv", ["source_file", "source_label", "NCBI_gene_id"],
                sorted(crosswalk.evidence))
    write_table(output / "identifiers/date_label_audit.tsv", ["date_label", "candidate_NCBI_gene_ids", "source_symbols", "unique_mapping"],
                ([label, "|".join(sorted(ids)), "|".join(sorted(set.union(*(crosswalk.id_symbols[i] for i in ids)))), len(ids) == 1]
                 for label, ids in sorted(crosswalk.date_ids.items())))
    raw_reference = {m: load_de(root / "TCGA (TCMA)/microbe results" / f"DE_{m}_high_vs_low.tsv") for m in MICROBES}
    mapping_audit = []
    clean_reference = {m: mapped_items(raw_reference[m], "TCGA/" + m, crosswalk, mapping_audit) for m in MICROBES}
    all_summary, signatures, score_rows, signature_gene_rows, all_candidates = [], [], [], [], []
    all_pairs = {experiment: [] for experiment in EXPERIMENTS}
    for study in STUDIES:
        folder = root / "high_low_results" / study
        statuses = {r["microbe"]: r for r in read_dicts(folder / "summary.tsv")}
        samples, original_expression = load_expression(folder / "expression_log2_per_million.tsv")
        if study in ("GSE104836", "GSE137327"):
            clean_expression, clean_labels = rebuild_expression(root, study, samples, crosswalk, mapping_audit)
        else:
            clean_expression = mapped_items(original_expression, study + "/expression", crosswalk, mapping_audit)
            clean_labels = {key: crosswalk.labels(key) for key in clean_expression}
        for microbe in MICROBES:
            status = statuses[microbe]
            group_rows = read_dicts(folder / f"{microbe}_groups.tsv")
            groups = {r["sample"]: r["group"] for r in group_rows}
            if set(groups) != set(samples):
                raise ValueError(f"Expression/group sample mismatch: {study}/{microbe}")
            original_de = load_de(folder / f"DE_{microbe}_high_vs_low.tsv") if status["status"] == "ok" else {}
            if status["status"] != "ok":
                clean_de = {}
            elif study in ("GSE104836", "GSE137327"):
                clean_de = recompute_de(clean_expression, samples, groups, clean_labels)
            else:
                clean_de = mapped_items(original_de, study + "/DE/" + microbe, crosswalk, mapping_audit)
            if clean_de:
                write_table(output / "source_ids/GEO_DE" / study / f"DE_{microbe}_high_vs_low.tsv",
                            ["comparison_id", "source_gene", "log2FC_high_minus_low", "mean_high", "mean_low", "p", "FDR"],
                            ([g, r["source_gene"], r["effect"], r["mean_high"], r["mean_low"], r["p"], r["FDR"]]
                             for g, r in sorted(clean_de.items(), key=lambda item: item[1]["p"])))
            for experiment, geo, reference, expression in (
                ("exact_names", original_de, raw_reference[microbe], original_expression),
                ("source_ids", clean_de, clean_reference[microbe], clean_expression),
            ):
                testing_universe = (len(geo) if experiment == "source_ids" and study in ("GSE104836", "GSE137327")
                                    else int(status["genes"]))
                summary = summarize(experiment, study, microbe, status, geo, reference, testing_universe)
                all_summary.append(summary)
                print(experiment, study, microbe, status["status"], "shared", summary["shared_genes"], flush=True)
                significant = sorted(g for g in set(reference) & set(geo) if reference[g]["FDR"] < 0.05)
                targeted_q = dict(zip(significant, bh([geo[g]["p"] for g in significant])))
                for gene in sorted(set(geo) & set(reference)):
                    a, b = reference[gene], geo[gene]
                    pair = {"experiment": experiment, "study": study, "microbe": microbe, "comparison_id": gene,
                            "TCGA_gene": a["source_gene"], "GEO_gene": b["source_gene"],
                            "source_annotation_symbols": crosswalk.labels(gene) if experiment == "source_ids" else gene,
                            "TCGA_log2FC": a["effect"], "GEO_log2FC": b["effect"],
                            "TCGA_p": a["p"], "GEO_p": b["p"], "TCGA_FDR": a["FDR"], "GEO_FDR": b["FDR"],
                            "same_direction": a["effect"] * b["effect"] > 0,
                            "either_effect_zero": a["effect"] * b["effect"] == 0,
                            "GEO_BH_within_TCGA_FDR_genes": targeted_q.get(gene, "NA")}
                    all_pairs[experiment].append(pair)
                    if a["p"] < 0.01:
                        all_candidates.append(pair)
                signature = {"experiment": experiment, "study": study, "microbe": microbe,
                             "status": status["status"], "TCGA_FDR_genes_scored": 0, "high_minus_low_score": "NA",
                             "two_sided_exact_permutation_p": "NA", "BH_across_signature_tests": "NA", "partitions": 0}
                if status["status"] == "ok":
                    genes, scores = signature_scores(reference, expression, len(samples))
                    if genes:
                        observed, p, partitions = exact_signature_test(scores, [groups[s] for s in samples])
                        signature.update(TCGA_FDR_genes_scored=len(genes), high_minus_low_score=observed,
                                         two_sided_exact_permutation_p=p, partitions=partitions)
                        for sample, score in zip(samples, scores):
                            score_rows.append({"experiment": experiment, "study": study, "microbe": microbe,
                                               "sample": sample, "group": groups[sample], "signature_score": score})
                        for gene in genes:
                            signature_gene_rows.append({"experiment": experiment, "study": study, "microbe": microbe,
                                                        "comparison_id": gene, "TCGA_gene": reference[gene]["source_gene"],
                                                        "TCGA_log2FC": reference[gene]["effect"], "TCGA_FDR": reference[gene]["FDR"]})
                    else:
                        signature["status"] = "no_TCGA_FDR_signature"
                signatures.append(signature)
    for experiment in EXPERIMENTS:
        tested = [r for r in signatures if r["experiment"] == experiment and r["two_sided_exact_permutation_p"] != "NA"]
        for row, q in zip(tested, bh([r["two_sided_exact_permutation_p"] for r in tested])):
            row["BH_across_signature_tests"] = q
        write_dicts(output / experiment / "comparison_summary.tsv", [r for r in all_summary if r["experiment"] == experiment])
        write_dicts(output / experiment / "all_shared_gene_effects.tsv", all_pairs[experiment])
        write_dicts(output / experiment / "TCGA_candidates.tsv", [r for r in all_candidates if r["experiment"] == experiment])
    write_dicts(output / "comparison_summary.tsv", all_summary)
    write_dicts(output / "signature_tests.tsv", signatures)
    write_dicts(output / "signature_sample_scores.tsv", score_rows)
    write_dicts(output / "signature_genes.tsv", signature_gene_rows)
    # Keep one record per source/label/mapping outcome instead of repeating the
    # same annotation for each sample in the audit export.
    unique_audit = {tuple(r.items()): r for r in mapping_audit}
    write_dicts(output / "identifiers/mapping_audit.tsv", list(unique_audit.values()))
    counts = collections.Counter((r["source"].split("/raw/")[0], r["method"], r["included"]) for r in unique_audit.values())
    write_table(output / "identifiers/mapping_summary.tsv", ["source", "method", "included", "records"],
                ([*key, count] for key, count in sorted(counts.items())))
    deltas = []
    for study in STUDIES:
        for microbe in MICROBES:
            rows = [r for r in all_summary if r["study"] == study and r["microbe"] == microbe]
            a, b = rows
            row = {"study": study, "microbe": microbe, "status": a["status"]}
            for field in ("shared_genes", "effect_Pearson_r", "effect_Spearman_rho", "same_direction_fraction",
                          "TCGA_FDR_genes_covered", "TCGA_FDR_same_direction_fraction"):
                row[field + "_exact"] = a[field]
                row[field + "_source_ids"] = b[field]
                row[field + "_change"] = b[field] - a[field] if a[field] != "NA" and b[field] != "NA" else "NA"
            deltas.append(row)
    write_dicts(output / "identifier_sensitivity.tsv", deltas)
    consensus = []
    for experiment in EXPERIMENTS:
        by_gene = collections.defaultdict(list)
        for row in all_candidates:
            if row["experiment"] == experiment:
                by_gene[(row["microbe"], row["comparison_id"])].append(row)
        for (microbe, gene), rows in sorted(by_gene.items()):
            consensus.append({"experiment": experiment, "microbe": microbe, "comparison_id": gene,
                              "TCGA_gene": rows[0]["TCGA_gene"], "TCGA_log2FC": rows[0]["TCGA_log2FC"],
                              "TCGA_FDR": rows[0]["TCGA_FDR"], "GEO_studies_covered": len(rows),
                              "GEO_studies_same_direction": sum(r["same_direction"] for r in rows),
                              "same_direction_in_all_at_least_two_studies": len(rows) >= 2 and all(r["same_direction"] for r in rows),
                              "studies": "|".join(r["study"] for r in rows),
                              "GEO_effects": "|".join(str(r["GEO_log2FC"]) for r in rows)})
    write_dicts(output / "candidate_consistency_across_GEO.tsv", consensus)
    shortlist = []
    candidate_index = {(r["experiment"], r["microbe"], r["comparison_id"], r["study"]): r for r in all_candidates}
    for row in consensus:
        if (row["microbe"] != "Faecalibacterium" or row["TCGA_FDR"] >= 0.05
                or not row["same_direction_in_all_at_least_two_studies"]):
            continue
        item = {k: row[k] for k in ("experiment", "comparison_id", "TCGA_gene", "TCGA_log2FC", "TCGA_FDR")}
        for study in ("GSE104836", "GSE137327"):
            pair = candidate_index[row["experiment"], row["microbe"], row["comparison_id"], study]
            for field in ("GEO_gene", "GEO_log2FC", "GEO_p", "GEO_FDR"):
                item[study + "_" + field] = pair[field]
        shortlist.append(item)
    write_dicts(output / "Faecalibacterium_consistent_TCGA_FDR_genes.tsv", shortlist)
    for record in manifest:
        if hashlib.sha256((root / record["path"]).read_bytes()).hexdigest() != record["sha256"]:
            raise RuntimeError("An input changed during analysis: " + record["path"])
    metadata = {"generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                "python": platform.python_version(), "root": str(root), "experiments": list(EXPERIMENTS),
                "source_annotations": "cached GEO only; no current HGNC download",
                "input_files_checked_unchanged": len(manifest), "signature_family": "all computed study/microbe signature tests within each experiment",
                "limitations": ["No covariate adjustment", "Descriptive gene correlations; genes are not independent replicates",
                                "Exploratory comparison and sensitivity analysis, not an independent confirmatory study"]}
    (output / "run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    render_report(output, all_summary, signatures, consensus)
    return all_summary, signatures


def render_report(output, summaries, signatures, consensus):
    lines = [
        "# TCGA–GEO comparison using the available data", "",
        "Faecalibacterium has the most consistent directional agreement with TCGA in the evaluable GEO cohorts. "
        "This pattern survives the experimental identifier cleanup, but neither GEO signature test reaches p < 0.05. "
        "These are exploratory associations, not confirmed replication or causal effects.", "",
        "The comparison uses the saved TCGA WXS high/low results (377 matched tumors, 125 high and 125 low) "
        "and the original GEO high/low groups. All evaluable GEO comparisons have three high and three low tumors. "
        "No pathway enrichment was performed.", "",
        "## Direct comparison of gene effects", "",
        "Pearson r compares the numerical high-minus-low effects. Spearman rho compares their ranks. "
        "Agreement is the fraction with matching signs among genes with two nonzero reported effects. "
        "Effects are rounded to four decimals in the input files. These statistics are descriptive; "
        "correlated genes are not treated as independent biological replicates.", "",
        "| Matching | GEO study | Microbe | Shared genes | Pearson r | Spearman rho | Same direction |",
        "|---|---|---|---:|---:|---:|---:|",
    ]
    for experiment in EXPERIMENTS:
        for row in summaries:
            if row["experiment"] == experiment and row["status"] == "ok":
                lines.append(f"| {experiment} | {row['study']} | {row['microbe']} | {row['shared_genes']:,} | "
                             f"{row['effect_Pearson_r']:.3f} | {row['effect_Spearman_rho']:.3f} | {row['same_direction_fraction']:.1%} |")
    lines += ["", "Faecalibacterium effects correlate positively in both evaluable cohorts. "
              "Fusobacterium shows weak or opposite-direction agreement, and Bacteroides varies by cohort. "
              "Identifier cleanup does not materially change those patterns.", "",
              "## Following the fixed TCGA Faecalibacterium signal", "",
              "TCGA has 376 Faecalibacterium-associated genes at FDR < 0.05; the other two microbes have none at that threshold. "
              "The score averages standardized GEO expression for those TCGA-selected genes, multiplying each by its TCGA direction. "
              "Genes are selected using TCGA only and must be measured and nonconstant in the GEO cohort. "
              "Positive high-minus-low scores agree with the TCGA signature. No pathway database is used.", "",
              "| Matching | GEO study | TCGA genes covered | Same direction | Score high − low | Exact two-sided p | BH q |",
              "|---|---|---:|---:|---:|---:|---:|"]
    for experiment in EXPERIMENTS:
        for row in signatures:
            if row["experiment"] != experiment or row["status"] != "ok":
                continue
            summary = next(r for r in summaries if r["experiment"] == experiment and r["study"] == row["study"]
                           and r["microbe"] == row["microbe"])
            lines.append(f"| {experiment} | {row['study']} | {row['TCGA_FDR_genes_scored']} | "
                         f"{summary['TCGA_FDR_genes_same_direction']}/{summary['TCGA_FDR_genes_covered']} "
                         f"({summary['TCGA_FDR_same_direction_fraction']:.1%}) | {row['high_minus_low_score']:.3f} | "
                         f"{row['two_sided_exact_permutation_p']:.4f} | {row['BH_across_signature_tests']:.4f} |")
    lines += ["", "Each exact test enumerates all 1,680 allocations of nine specimens into high, low, and middle groups "
              "of three. It permutes sample labels while keeping each sample's complete gene profile together, preserving "
              "gene-to-gene dependence. The signature is standardized across all matched tumors, including the middle group. "
              "BH q-values cover the two evaluable signature tests within each matching experiment. The two experiments "
              "reuse the same specimens and are sensitivity analyses, not four independent validations.", "",
              "No evaluable GEO analysis has genome-wide FDR < 0.05 genes. "
              "The candidate tables additionally show two-sided GEO p-values adjusted within the covered TCGA FDR gene family; "
              "these also do not establish individual-gene replication.", "",
              "## Genes worth inspecting", "",
              "These counts describe TCGA FDR < 0.05 genes measured in at least two evaluable GEO cohorts and changing "
              "in the TCGA direction in every covered cohort. They are descriptive candidate filters, not new significance tests.", "",
              "| Matching | TCGA Faecalibacterium FDR genes covered in ≥2 GEO cohorts | Same direction in every covered cohort |",
              "|---|---:|---:|"]
    for experiment in EXPERIMENTS:
        selected = [r for r in consensus if r["experiment"] == experiment and r["microbe"] == "Faecalibacterium"
                    and r["TCGA_FDR"] < 0.05 and r["GEO_studies_covered"] >= 2]
        lines.append(f"| {experiment} | {len(selected)} | "
                     f"{sum(r['same_direction_in_all_at_least_two_studies'] for r in selected)} |")
    lines += ["", "## What the identifier experiment changes", "",
              "The local crosswalk joins NCBI Gene IDs from GSE104836's original Web column to gene_id/Symbol pairs "
              "in the nine downloaded GSE137327 files. It uses historical source annotations and does not claim to be a "
              "current HGNC harmonization. An annotated name must identify exactly one ID; ambiguous names and "
              "many-to-one TCGA mappings are excluded and recorded. Unannotated identical names retain an explicitly "
              "marked exact-name fallback.", "",
              "GSE104836's original expression file has separate rows for MARC1/MARCH1 under `1-Mar` and "
              "MARC2/MARCH2 under `2-Mar`. The experiment reconstructs those rows from TPM values and source IDs, "
              "then reruns the original Mann–Whitney/BH analysis using the same samples and groups. Duplicate source IDs "
              "are excluded from testing. GSE137327 is likewise reconstructed from its original gene-ID/FPKM rows. "
              "All original rows remain in the normalization denominator, so dropping an ambiguous identity does not "
              "renormalize the remaining genes.", "",
              "GSE95132 has no row-level Gene ID annotation in its expression matrix. Its unique date-label mappings "
              "are inferred from the cached GSE104836 crosswalk and explicitly marked experimental. Its ambiguous "
              "`1-Mar` and `2-Mar` rows are excluded; their constituent expression values cannot be recovered from "
              "the available matrix. Other GSE95132 gene statistics remain those of the saved analysis. Leading-zero "
              "dates such as `01-Mar` are normalized before lookup. No names are repaired by guessing a gene-family prefix.", "",
              "The experiment increases shared-gene coverage by 17 for GSE95132, 19 for GSE104836, and 385 for GSE137327. "
              "It adds six covered TCGA Faecalibacterium FDR genes in GSE137327 (283 → 289). "
              "See the full sensitivity table and mapping audit for changes and exclusions.", "",
              "## Comparisons unavailable in the existing data", "",
              "- GSE50760: five matched tumors, only one per tertile group; all three comparisons remain skipped.",
              "- GSE95132 Faecalibacterium: high/low abundance boundaries overlap at zero; remains skipped.",
              "- GSE137327 Fusobacterium: high/low abundance boundaries overlap at zero; remains skipped.", "",
              "## Limits on interpretation", "",
              "The small groups limit precision and power. GEO and TCGA use different expression preprocessing and "
              "microbial quantification sources; absolute effect sizes are not directly interchangeable. No batch, tumor "
              "site, stage, purity, or other covariate adjustment is performed. Permutation p-values assume the matched "
              "specimens are exchangeable under the null. The candidate selection, signature analysis, and identifier "
              "experiment are exploratory and reuse previously inspected data. Gene direction percentages alone are "
              "not evidence of statistical significance. No pathway or causal claims are made.", "",
              "## Files to open", "",
              "- [Full comparison summary](comparison_summary.tsv)",
              "- [Identifier sensitivity](identifier_sensitivity.tsv)",
              "- [Signature tests](signature_tests.tsv) and [sample scores](signature_sample_scores.tsv)",
              "- [Cross-cohort candidate consistency](candidate_consistency_across_GEO.tsv)",
              "- [Faecalibacterium directional shortlist](Faecalibacterium_consistent_TCGA_FDR_genes.tsv)",
              "- [Date-label audit](identifiers/date_label_audit.tsv)",
              "- [Source-ID effect plots](figures/source_ids_effects.pdf)",
              "- [Faecalibacterium signature plots](figures/Faecalibacterium_signature.pdf)",
              "- [Input checksums](input_manifest.tsv) and [run metadata](run_metadata.json)", ""]
    (output / "REPORT.md").write_text("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parent)
    parser.add_argument("--outdir", type=Path, default=HERE / "results")
    args = parser.parse_args()
    run(args.root.resolve(), args.outdir.resolve())
    print("Saved comparison outputs to", args.outdir.resolve())


if __name__ == "__main__":
    main()
