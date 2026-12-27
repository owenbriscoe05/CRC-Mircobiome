"""Align original matched tumors, recover genus profiles and audit eligibility."""
import collections
import csv
import gzip
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "AC_ICAM"))
from AC_ICAM_microbe_highlow_expression_3 import Workbook, ASSAYS, specimen, patient

OUT = Path(sys.argv[1]).resolve()
SOURCE = ROOT / "CRC_three_cohort_comparison/downloads"
TCMA = ROOT / "TCGA (TCMA)/downloads"
ORIGINAL = ["Fusobacterium", "Bacteroides", "Faecalibacterium"]


def read(file):
    with file.open(encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(file, rows, fields):
    file.parent.mkdir(parents=True, exist_ok=True)
    with file.open("w") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def subset(rows, dataset):
    return [row for row in rows if row["dataset"] == dataset]


def tcga(samples):
    with (TCMA / "TCMA_WXS_COADREAD_relabund_matrix.tsv").open() as fh:
        reader = csv.reader(fh, delimiter="\t")
        header, types = next(reader), next(reader)
        # Match the original last-eligible-aliquot rule.
        index = {s[:15]: i for i, s in enumerate(header) if types[i] == "tumor"}
        data = {row[0]: [float(row[index[s]]) for s in samples] for row in reader}
    return data, [header[index[s]] for s in samples]


def ac_data(book, assay, samples):
    data = {}
    taxonomy = set()
    if assay == "WGS":
        for i, row, _ in book.rows("17.1_Full_taxonomy"):
            label = row.get("A", "")
            if label.startswith("k__Bacteria|") and label.split("|")[-1].startswith("g__"):
                taxonomy.add(label.split("|")[-1])
    for i, row, _ in book.rows(ASSAYS[assay]):
        if i == 2:
            lookup = {specimen(s): c for c, s in row.items() if "-PT-" in s}
            cols = [lookup[specimen(s)] for s in samples]
            source_ids = [row[c] for c in cols]
            assert len(set(cols)) == len(samples)
        if i < 3 or not row.get("A"):
            continue
        label = row["A"]
        if assay == "16S":
            name = label.partition("D_5__")[2].strip()
            valid = (label.startswith("D_0__Bacteria ") and
                     not re.search("chloroplast|mitochondria", label, re.I) and
                     re.fullmatch(r"(Candidatus )?[A-Z][a-z]+", name))
        else:
            name = label.removeprefix("g__").replace("_", " ")
            valid = label in taxonomy and not re.search("unclassified|noname", name)
        audit.append((dataset, label, name if valid else "", "included" if valid else "nonbacterial or unresolved genus"))
        if valid:
            values = data.setdefault(name, [0.] * len(cols))
            for j, c in enumerate(cols):
                values[j] += float(row[c])
    return data, source_ids


def geo(dataset, samples):
    mapping = read(ROOT / "high_low_results_renamed" / dataset / "matched_samples.tsv")
    runs = {r["sample"]: r["runs"].split(";") for r in mapping}
    totals = {r["sample"]: float(r["retained_counts"]) for r in mapping}
    data = {}
    with (ROOT / "abundance" / (dataset + "_abundance.tsv")).open() as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        cols = [[header.index(r) for r in runs[s]] for s in samples]
        for row in reader:
            label = row[0].strip()
            parts = label.split()
            genus = parts[0] if parts else ""
            if genus == "Candidatus":
                genus = " ".join(parts[:2])
            valid = (genus in bacterial and not re.search("virus|phage", label, re.I))
            audit.append((dataset, label, genus if valid else "", "included" if valid else "outside bacterial genus reference"))
            if not valid:
                continue
            values = data.setdefault(genus, [0.] * len(samples))
            for j, indices in enumerate(cols):
                values[j] += sum(float(row[k]) for k in indices)
    # Preserve the original per-sample retained-read denominator for comparability.
    for values in data.values():
        for j, s in enumerate(samples):
            values[j] /= totals[s]
    return data, [";".join(runs[s]) for s in samples]


def clinical(book):
    meta = collections.defaultdict(dict)
    for row in read(TCMA / "metadata.WXS.solid.sample.txt"):
        meta[row["bcr_sample_barcode"]]["site"] = row["project"]
    for i, row, _ in book.rows("2.1_Clinical_Data_AC_ICAM"):
        if i > 2 and row.get("A"):
            meta[row["A"]].update(site=row.get("C"), age=row.get("R"), sex=row.get("B"))
    for i, row, _ in book.rows("11_MANTIS"):
        if i > 2 and row.get("E") == "T":
            meta[row["C"]]["msi"] = row.get("F")
    for i, row, _ in book.rows("20_ESTIMATE AC-ICAM + TCGA-COAD"):
        if i > 2 and row.get("A"):
            key = row["A"][:15] if row["A"].startswith("TCGA") else patient(row["A"])
            meta[key].update(immune=row.get("D"), stroma=row.get("C"))
    return meta


def fifth_study():
    # The previous high/low export skipped this five-tumor series entirely.
    folder = ROOT / "high_low_results_renamed/GSE50760"
    labels = {r["gene"]: r["gene_symbol"] for r in read(folder / "gene_annotations.tsv")}
    with (folder / "expression_log2_per_million.tsv").open() as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        rows = ([labels[r[0]] or r[0], *r] for r in reader)
        write(OUT / "work/GSE50760.tsv", rows, ["gene", "gene_id", *header[1:]])


audit, sample_rows, coverage = [], [], []
previous = read(SOURCE / "microbial_abundance.tsv")
bacterial = {r["name"] for r in read(TCMA / "taxonomy.txt")
             if r["kingdom"] == "Bacteria" and r["type"] == "genus"}
book = Workbook(ROOT / "AC_ICAM/downloads/41591_2023_2324_MOESM4_ESM.xlsx")
metadata = clinical(book)
fifth_study()
for dataset in ["TCGA", "AC_ICAM_16S", "AC_ICAM_WGS", "AC_ICAM_16S_matched",
                "GSE95132", "GSE104836", "GSE137327", "GSE50760"]:
    old = subset(previous, dataset.removesuffix("_matched"))
    if dataset.endswith("_matched"):
        subset_ids = {r["sample"] for r in subset(previous, "AC_ICAM_WGS")}
        old = [r for r in old if r["sample"] in subset_ids]
        assert len(old) == len(subset_ids) == 167
    samples = [r["sample"] for r in old]
    assert len(set(samples)) == len(samples)
    if dataset == "TCGA":
        data, source_ids = tcga(samples)
        bacterial.update(data)
    elif dataset.startswith("AC"):
        data, source_ids = ac_data(book, dataset.split("_")[2], samples)
        bacterial.update(data)
    else:
        data, source_ids = geo(dataset, samples)
    for genus in ORIGINAL:
        for row, value in zip(old, data[genus]):
            assert math.isclose(value, float(row[genus]), abs_tol=1e-12), (dataset, genus, row, value)
    kept = []
    for j, sample in enumerate(samples):
        total = sum(v[j] for v in data.values())
        assert 0 <= total <= 1.001, (dataset, sample, total)
        if total > 0:
            kept.append(j)
        if dataset.startswith("AC"):
            cov = metadata[patient(sample)]
        elif dataset == "TCGA":
            cov = {**metadata[source_ids[j]], **metadata[sample]}
        else:
            cov = {}
        sample_rows.append([dataset, sample, source_ids[j], total, int(total > 0)] +
                           [cov.get(k) or "NA" for k in ["site","age","sex","msi","immune","stroma"]])
    accepted = []
    for genus, v in sorted(data.items()):
        x = [v[j] for j in kept]
        assert all(math.isfinite(a) and a >= 0 for a in x)
        n = len(x)
        pos = sum(a > 0 for a in x)
        reason = "eligible"
        if pos < max(3, math.ceil(.2*n)):
            reason = "low_detection"
        elif len(set(x)) < 4:
            reason = "low_variation"
        if reason == "eligible":
            accepted.append([genus, *x])
        coverage.append([dataset, genus, n, pos, pos/n, len(set(x)), reason, int(genus in ORIGINAL)])
    print(dataset, len(samples), len(kept), len(data), len(accepted), flush=True)
    write(OUT / "matrices" / dataset / "abundance.tsv", accepted, ["genus", *[samples[j] for j in kept]])
book.close()
write(OUT / "qc/taxonomy.tsv", audit, ["dataset","source_label","genus","status"])
write(OUT / "qc/samples.tsv", sample_rows, ["dataset","sample","microbial_id","named_fraction","included","site","age","sex","msi","immune","stroma"])
write(OUT / "qc/genera.tsv", coverage, ["dataset","genus","n","positive","prevalence","distinct","status","original"])
