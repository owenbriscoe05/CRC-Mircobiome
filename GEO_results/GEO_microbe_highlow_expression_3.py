"""GEO tumor expression: upper versus lower thirds of microbial abundance.

Run: python3 GEO_microbe_highlow_expression_3.py
Inputs: downloads/. Outputs: microbe results/<study>/ and summary.tsv.
"""

import argparse
import collections
import math
import re
import statistics
from pathlib import Path

from GEO_download_1 import ROOT, STUDIES, prepare, read_tsv, write_tsv

MICROBES = ("Fusobacterium", "Bacteroides", "Faecalibacterium")
DATE = re.compile(r"\d{1,2}-(?:Mar|Sep|Dec)", re.I)
MISSING = ("", "-", "NA", "N/A")

def mw_p(a, b):
    n1, n2 = len(a), len(b)
    combined = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    total, rank_sum, tie_sum, i = n1 + n2, 0.0, 0, 0
    while i < total:
        j = i + 1
        while j < total and combined[j][0] == combined[i][0]:
            j += 1
        rank_sum += (i + j + 1) / 2 * sum(group == 0 for _, group in combined[i:j])
        tie_sum += (j - i) ** 3 - (j - i)
        i = j
    variance = n1 * n2 / 12 * (total + 1 - tie_sum / (total * (total - 1)))
    if variance <= 0:
        return 1.0
    u = rank_sum - n1 * (n1 + 1) / 2
    z = max(0, abs(u - n1 * n2 / 2) - 0.5) / math.sqrt(variance)
    return math.erfc(z / math.sqrt(2))


def bh(ps):
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    adjusted, previous = [1.0] * len(ps), 1.0
    for rank in range(len(ps), 0, -1):
        i = order[rank - 1]
        previous = min(previous, ps[i] * len(ps) / rank)
        adjusted[i] = previous
    return adjusted


def norm(value):
    return re.sub(r"[^a-z0-9]", "", value.lower())


def aliases(record):
    patient = record["patient"].split("_")[-1]
    names = [record["sample"], record["title"]] + record["description"].split(" | ")
    if record["study"] == "GSE95132":
        names += [patient + suffix for suffix in ("T", "C", "CRC", "Tumor")]
        names += [prefix + patient for prefix in ("T", "C", "CRC", "Tumor")]
    elif record["study"] == "GSE104836":
        names += [patient + "C"]
    return {norm(n) for n in names if n}


def column_key(header):
    header = re.sub(r"\.(txt|tsv|gz)$", "", header, flags=re.I)
    header = re.sub(r"[_. -]?(FPKM|RPKM|TPM|CPM|counts?|reads?|expression)$", "", header, flags=re.I)
    return norm(header)


def number(value):
    result = float(value)
    if not math.isfinite(result) or result < 0:
        raise ValueError(f"Expected nonnegative linear expression/counts, got {value!r}")
    return result


def expression_table(path, records):
    rows = [r for r in read_tsv(path) if r and not r[0].startswith("!")]
    if not rows:
        raise ValueError(f"Empty expression file: {path}")
    header = rows[0]
    choices = [norm(h) for h in header]
    gene_col = next((choices.index(k) for k in ("genesymbol", "genename", "symbol", "gene") if k in choices), 0)
    columns = {}
    for record in records:
        keys = aliases(record)
        matches = [i for i, h in enumerate(header) if column_key(h) in keys or
                   (column_key(h).startswith("x") and column_key(h)[1:] in keys)]
        if len(records) == 1 and not matches and record["study"] in ("GSE50760", "GSE137327"):
            matches = [choices.index(k) for k in ("fpkm", "tpm", "rpkm", "expectedcount", "counts", "count") if k in choices][:1]
            if not matches and len(header) == 2:
                matches = [1]
                try:
                    number(header[1])
                except ValueError:
                    pass
                else:
                    rows.insert(0, ["gene", "expression"])
                    header = rows[0]
        if len(matches) > 1:
            preferred = [i for i in matches if any(unit in header[i].lower() for unit in ("fpkm", "tpm", "rpkm"))]
            matches = preferred if len(preferred) == 1 else matches
        if len(matches) != 1:
            raise ValueError(f"Cannot uniquely match {record['sample']} ({record['title']}) to columns in {path.name}: {header}")
        columns[record["sample"]] = matches[0]
    if len(set(columns.values())) != len(columns):
        raise ValueError(f"Multiple specimens matched the same expression column in {path}")
    result = {sample: collections.defaultdict(float) for sample in columns}
    for row in rows[1:]:
        gene = row[gene_col].strip()
        if gene in ("", "-", "NA", "N/A"):
            gene = row[0].strip()
        if not gene or gene.startswith("__"):
            continue
        for sample, col in columns.items():
            result[sample][gene] += number(row[col])
    return result


def microbial_counts(path):
    rows = read_tsv(path)
    runs = rows[0][1:]
    counts = {run: collections.defaultdict(float) for run in runs}
    for row in rows[1:]:
        species = row[0]
        if species == "Homo sapiens" or "virus" in species.lower() or "phage" in species.lower():
            continue
        genus = species.split()[0]
        for run, value in zip(runs, row[1:]):
            counts[run][genus] += number(value)
    return counts


def dictionaries(path):
    rows = read_tsv(path)
    return [dict(zip(rows[0], row)) for row in rows[1:]]


def date_key(label):
    day, month = label.split("-")
    return str(int(day)) + "-" + month.title()


class GeneIdentifiers:
    def __init__(self, data):
        self.symbol_ids = collections.defaultdict(set)
        self.date_ids = collections.defaultdict(set)
        self.id_symbols = collections.defaultdict(set)
        self.preferred = collections.defaultdict(set)
        for path in sorted((data / "GSE137327").glob("*.gz")):
            for row in dictionaries(path):
                symbol = row["Symbol"].strip()
                if symbol not in MISSING:
                    self.add(symbol, row["gene_id"])
                    self.preferred[row["gene_id"]].add(symbol)
        path = data / "GSE104836/GSE104836_gene_exp.txt.gz"
        for row in dictionaries(path):
            match = re.search(r"[?&]term=(\d+)", row["Web"])
            if match:
                self.add(row["gene"], match[1])

    def add(self, symbol, gene_id):
        if DATE.fullmatch(symbol):
            self.date_ids[date_key(symbol)].add(gene_id)
        else:
            self.symbol_ids[symbol].add(gene_id)
            self.id_symbols[gene_id].add(symbol)

    def resolve(self, label, explicit_id=None):
        if explicit_id:
            return "ENTREZ:" + explicit_id
        if label.isdigit():
            return "ENTREZ:" + label
        ids = (self.date_ids.get(date_key(label), set()) if DATE.fullmatch(label)
               else self.symbol_ids.get(label, set()))
        if len(ids) == 1:
            return "ENTREZ:" + next(iter(ids))
        if ids or DATE.fullmatch(label):
            return None
        return "LITERAL:" + label

    def display(self, key):
        if key.startswith("LITERAL:"):
            return key.removeprefix("LITERAL:")
        gene_id = key.removeprefix("ENTREZ:")
        preferred = self.preferred.get(gene_id, set())
        if len(preferred) == 1:
            return next(iter(preferred))
        symbols = self.id_symbols.get(gene_id, set())
        return next(iter(symbols)) if len(symbols) == 1 else key


def map_expression(expression, identifiers):
    buckets = collections.defaultdict(list)
    for label, values in expression.items():
        key = identifiers.resolve(label)
        if key:
            buckets[key].append(values)
    return {key: members[0] for key, members in buckets.items() if len(members) == 1}


def source_expression(study, data, records, samples, identifiers):
    """Restore separate source rows before duplicate names were combined.

    Library totals include excluded rows; identity cleanup never rescales the
    other genes. A repeated stable ID is excluded instead of choosing a row.
    """
    raw = collections.defaultdict(dict)
    totals = collections.defaultdict(float)
    counts = collections.defaultdict(collections.Counter)
    if study == "GSE104836":
        rows = dictionaries(data / "GSE104836/GSE104836_gene_exp.txt.gz")
        columns = {}
        for sample in samples:
            title = norm(records[sample]["title"])
            matches = [h for h in rows[0] if h.endswith("_TPM")
                       and norm(h.removesuffix("_TPM")) in (title, "x" + title)]
            if len(matches) != 1:
                raise ValueError(f"Cannot uniquely select TPM for {sample}")
            columns[sample] = matches[0]
        for row in rows:
            match = re.search(r"[?&]term=(\d+)", row["Web"])
            key = identifiers.resolve(row["gene"], match[1] if match else None)
            for sample in samples:
                value = number(row[columns[sample]])
                totals[sample] += value
                if key:
                    raw[sample][key] = value
                    counts[sample][key] += 1
    else:
        for sample in samples:
            for row in dictionaries(data / records[sample]["expression_file"]):
                key = identifiers.resolve(row["Symbol"], row["gene_id"])
                value = number(row["FPKM"])
                totals[sample] += value
                raw[sample][key] = value
                counts[sample][key] += 1
    genes = set.intersection(*(set(raw[s]) for s in samples))
    genes -= {g for s in samples for g, n in counts[s].items() if n > 1}
    if any(totals[s] <= 0 for s in samples):
        raise ValueError(f"Zero expression library in {study}")
    return {g: [math.log2(1 + raw[s][g] * 1e6 / totals[s]) for s in samples] for g in sorted(genes)}


def cleaned_expression(study, data, records, samples, identifiers):
    if study in ("GSE104836", "GSE137327"):
        return source_expression(study, data, records, samples, identifiers)
    files = collections.defaultdict(list)
    for sample in samples:
        files[records[sample]["expression_file"]].append(records[sample])
    raw = {}
    for filename, selected in files.items():
        raw.update(expression_table(data / filename, selected))
    shared = sorted(set.intersection(*(set(raw[s]) for s in samples)))
    normalized = {g: [] for g in shared}
    for sample in samples:
        total = sum(raw[sample].values())
        if total <= 0:
            raise ValueError(f"Zero expression library: {sample}")
        for gene in shared:
            normalized[gene].append(math.log2(1 + raw[sample][gene] * 1e6 / total))
    return map_expression(normalized, identifiers)


def analyze(study, data, out, min_group, identifiers):
    specimens = collections.defaultdict(list)
    for record in dictionaries(data / study / "samples.tsv"):
        if record["condition"] == "tumor":
            specimens[record["sample"]].append(record)
    if len({rows[0]["patient"] for rows in specimens.values()}) != len(specimens):
        raise ValueError(f"Multiple tumor specimens per patient in {study}")
    runs = microbial_counts(data / f"{study}_abundance.tsv")
    profiles = {}
    for sample, rows in sorted(specimens.items()):
        counts = collections.Counter()
        for row in rows:
            counts.update(runs[row["run"]])
        total = sum(counts.values())
        if total > 0:
            profiles[sample] = {m: counts[m] / total for m in MICROBES}
    samples = sorted(profiles)
    if not samples:
        raise ValueError(f"No usable tumors in {study}")
    records = {sample: specimens[sample][0] for sample in samples}
    expression = cleaned_expression(study, data, records, samples, identifiers)
    genes = sorted(expression)
    # If distinct stable IDs share a display name, use their stable keys so the
    # gene column stays unique. Every result row also carries its stable gene_id.
    display_counts = collections.Counter(identifiers.display(g) for g in genes)
    names = {g: identifiers.display(g) if display_counts[identifiers.display(g)] == 1 else g for g in genes}
    folder = out / study
    folder.mkdir(parents=True, exist_ok=True)
    results, summary = {}, []
    for microbe in MICROBES:
        ordered = sorted(samples, key=lambda s: (profiles[s][microbe], s))
        n = len(ordered) // 3
        low, high = ordered[:n], ordered[-n:] if n else []
        separated = n > 0 and profiles[low[-1]][microbe] < profiles[high[0]][microbe]
        status = "ok" if n >= min_group and separated else "insufficient_group_size" if n < min_group else "no_abundance_contrast"
        if status != "ok":
            for suffix in ("high_vs_low", "ranked"):
                (folder / f"DE_{microbe}_{suffix}.tsv").unlink(missing_ok=True)
            summary.append([study, microbe, len(samples), n, 0, 0, status])
            print(study, microbe, status, flush=True)
            continue
        hi, lo = [samples.index(s) for s in high], [samples.index(s) for s in low]
        result = {}
        for gene in genes:
            hv, lv = [expression[gene][i] for i in hi], [expression[gene][i] for i in lo]
            hm, lm = statistics.mean(hv), statistics.mean(lv)
            result[gene] = [round(hm - lm, 4), round(hm, 4), round(lm, 4), mw_p(hv, lv)]
        for row, q in zip(result.values(), bh([r[3] for r in result.values()])):
            row.append(q)
        results[microbe] = result
        ranked = sorted(genes, key=lambda g: (result[g][3], g))
        write_tsv(folder / f"DE_{microbe}_high_vs_low.tsv",
                  ["gene", "log2FC_high_minus_low", "mean_high", "mean_low", "p", "FDR", "gene_id"],
                  ([names[g]] + result[g] + [g] for g in ranked))
        write_tsv(folder / f"DE_{microbe}_ranked.tsv",
                  ["rank", "gene", "log2FC_high_minus_low", "p", "FDR", "gene_id"],
                  ([i, names[g], result[g][0], result[g][3], result[g][4], g] for i, g in enumerate(ranked, 1)))
        count = sum(r[4] < 0.05 for r in result.values())
        summary.append([study, microbe, len(samples), n, len(genes), count, status])
        print(f"{study}/{microbe}: {n} high, {n} low; {len(genes)} genes; {count} FDR<0.05", flush=True)
    combined = []
    for gene in genes:
        count = sum(m in results and results[m][gene][3] < 0.01 for m in MICROBES)
        if count:
            combined.append([names[gene], count] + [v for m in MICROBES for v in
                            ([results[m][gene][i] for i in (0, 3, 4)] if m in results else ["", "", ""])] + [gene])
    combined.sort(key=lambda r: (-r[1], r[0]))
    write_tsv(folder / "DE_3microbes_combined.tsv", ["gene", "number_of_microbes_p_lt_0.01"] +
              [f"{m}_{field}" for m in MICROBES for field in ("log2FC", "p", "FDR")] + ["gene_id"], combined)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--studies", nargs="+", choices=STUDIES, default=list(STUDIES))
    parser.add_argument("--data", type=Path, default=ROOT / "downloads")
    parser.add_argument("--outdir", type=Path, default=ROOT / "microbe results")
    parser.add_argument("--min-group", type=int, default=3)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    if args.min_group < 3:
        parser.error("--min-group must be at least 3")
    if args.download:
        # All studies supply annotations to the shared gene-ID crosswalk.
        for study in STUDIES:
            prepare(study, args.data, args.data)
    identifiers = GeneIdentifiers(args.data)
    summary = []
    for study in args.studies:
        summary.extend(analyze(study, args.data, args.outdir, args.min_group, identifiers))
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.outdir / "summary.tsv",
              ["study", "microbe", "matched_tumors", "n_per_group", "genes", "FDR_lt_0.05", "status"], summary)


if __name__ == "__main__":
    main()
