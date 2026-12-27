"""Standalone GEO identifier utilities, reused from the validated comparison experiment.

Uses cached GEO annotations only; no TCGA files or network access are needed.
"""
import collections
import csv
import gzip
import math
import re
import statistics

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
