import argparse
import collections
import csv
import math
import re
import statistics
from pathlib import Path

from GEO_highlow_download_5 import ROOT, STUDIES, prepare, read_tsv, write_tsv

MICROBES = ("Fusobacterium", "Bacteroides", "Faecalibacterium")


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


def analyze(study, data, abundance, output, min_group):
    with (data / study / "samples.tsv").open() as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    specimens = {}
    for record in records:
        if record["condition"] == "tumor":
            specimens.setdefault(record["sample"], []).append(record)
    if len({rs[0]["patient"] for rs in specimens.values()}) != len(specimens):
        raise ValueError("Multiple tumor specimens per patient; resolve these before analysis")
    files = collections.defaultdict(list)
    for rs in specimens.values():
        files[rs[0]["expression_file"]].append(rs[0])
    expression = {}
    for filename, rs in files.items():
        expression.update(expression_table(data / filename, rs))
    runs = microbial_counts(abundance / f"{study}_abundance.tsv")
    profiles, matched = {}, []
    for sample, rs in sorted(specimens.items()):
        counts = collections.Counter()
        for record in rs:
            counts.update(runs[record["run"]])
        total = sum(counts.values())
        if total <= 0:
            print(f"{study}: excluding {sample}: zero retained microbial counts")
            continue
        profiles[sample] = {m: counts[m] / total for m in MICROBES}
        matched.append([sample, rs[0]["patient"], ";".join(r["run"] for r in rs), total])
    folder = output / study
    folder.mkdir(parents=True, exist_ok=True)
    write_tsv(folder / "matched_samples.tsv", ["sample", "patient", "runs", "retained_counts"], matched)
    samples = sorted(profiles)
    if not samples:
        raise ValueError("No usable tumors")
    genes = sorted(set.intersection(*(set(expression[s]) for s in samples)))
    if not genes:
        raise ValueError("Expression files have no shared genes")
    for sample in samples:
        total = sum(expression[sample].values())
        if total <= 0:
            raise ValueError(f"Zero expression library: {sample}")
        expression[sample] = {g: math.log2(1 + expression[sample][g] * 1e6 / total) for g in genes}
    write_tsv(folder / "expression_log2_per_million.tsv", ["gene"] + samples,
              ([g] + [expression[s][g] for s in samples] for g in genes))
    results, summary = {}, []
    for microbe in MICROBES:
        ordered = sorted(samples, key=lambda s: (profiles[s][microbe], s))
        n = len(ordered) // 3
        low, high = ordered[:n], ordered[-n:] if n else []
        separated = n > 0 and profiles[low[-1]][microbe] < profiles[high[0]][microbe]
        status = "ok" if n >= min_group and separated else "insufficient_group_size" if n < min_group else "no_abundance_contrast"
        write_tsv(folder / f"{microbe}_groups.tsv", ["sample", "relative_abundance", "group"],
                  ([s, profiles[s][microbe], "low" if s in low else "high" if s in high else "middle"] for s in ordered))
        if status != "ok":
            for suffix in ("high_vs_low", "ranked"):
                (folder / f"DE_{microbe}_{suffix}.tsv").unlink(missing_ok=True)
            print(f"{study}/{microbe}: skipped ({status}; {n} per group)")
            summary.append([study, microbe, len(samples), n, 0, 0, status])
            continue
        rows = []
        for gene in genes:
            hv, lv = [expression[s][gene] for s in high], [expression[s][gene] for s in low]
            hm, lm = statistics.mean(hv), statistics.mean(lv)
            rows.append([gene, round(hm - lm, 4), round(hm, 4), round(lm, 4), mw_p(hv, lv)])
        for row, q in zip(rows, bh([r[4] for r in rows])):
            row.append(q)
        rows.sort(key=lambda r: r[4])
        results[microbe] = {r[0]: r for r in rows}
        write_tsv(folder / f"DE_{microbe}_high_vs_low.tsv",
                  ["gene", "log2FC_high_minus_low", "mean_high", "mean_low", "p", "FDR"], rows)
        write_tsv(folder / f"DE_{microbe}_ranked.tsv", ["rank", "gene", "log2FC_high_minus_low", "p", "FDR"],
                  ([i, r[0], r[1], r[4], r[5]] for i, r in enumerate(rows, 1)))
        significant = sum(r[5] < 0.05 for r in rows)
        summary.append([study, microbe, len(samples), n, len(rows), significant, status])
        print(f"{study}/{microbe}: {n} high, {n} low; {len(rows)} genes; {significant} FDR<0.05")
    combined = []
    for gene in genes:
        count = sum(m in results and results[m][gene][4] < 0.01 for m in MICROBES)
        if count:
            combined.append([gene, count] + [v for m in MICROBES for v in
                            ([results[m][gene][i] for i in (1, 4, 5)] if m in results else ["", "", ""])])
    combined.sort(key=lambda r: (-r[1], r[0]))
    write_tsv(folder / "DE_3microbes_combined.tsv", ["gene", "number_of_microbes_p_lt_0.01"] +
              [f"{m}_{field}" for m in MICROBES for field in ("log2FC", "p", "FDR")], combined)
    write_tsv(folder / "summary.tsv", ["study", "microbe", "matched_tumors", "n_per_group", "genes", "FDR_lt_0.05", "status"], summary)


def main():
    parser = argparse.ArgumentParser(description="Replicate TCGA high/low tests within each GEO study using log2(1 + per-million expression).")
    parser.add_argument("--studies", nargs="+", choices=STUDIES, default=list(STUDIES))
    parser.add_argument("--data", type=Path, default=ROOT / "high_low_data")
    parser.add_argument("--abundance", type=Path, default=ROOT / "abundance")
    parser.add_argument("--outdir", type=Path, default=ROOT / "high_low_results")
    parser.add_argument("--min-group", type=int, default=3)
    parser.add_argument("--download", action="store_true", help="Download missing inputs before analysis (cached files are reused).")
    args = parser.parse_args()
    if args.min_group < 3:
        parser.error("--min-group must be at least 3")
    errors = []
    for study in args.studies:
        try:
            if args.download:
                prepare(study, args.data, args.abundance)
            analyze(study, args.data, args.abundance, args.outdir, args.min_group)
        except (OSError, ValueError, RuntimeError, KeyError, IndexError) as error:
            errors.append(study)
            print(f"{study}: ERROR: {error}", flush=True)
    if errors:
        parser.exit(1, f"Incomplete studies: {', '.join(errors)}\n")


if __name__ == "__main__":
    main()
