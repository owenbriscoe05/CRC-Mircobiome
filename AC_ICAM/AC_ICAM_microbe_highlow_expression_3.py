"""AC-ICAM host expression, TCGA signature replication, and Aim 1 driver tests.

Run: python3 AC_ICAM_microbe_highlow_expression_3.py
Python standard library only; paths are relative to this script, not the shell.

Inputs: downloads/41591_2023_2324_MOESM4_ESM.xlsx and downloads/reference/.
Reference DE tables are the original TCGA/TCMA high-versus-low analyses. The
local symbol/NCBI-ID crosswalk comes from GSE104836 and GSE137327 annotations;
it is not a current HGNC reference. Aim 1 inputs are the supplied three top-KD
exports; their full module memberships and network edges are not available.

The primary analysis uses tumor 16S; tumor WGS is a sensitivity analysis in a
subset of the same people. RNA is the supplied GRCh38 EDASeq quantile-normalized
log2 matrix, without further rescaling or logging. Only unambiguous gene IDs
are retained. Excel date-formatted names use the local date/ID crosswalk;
ambiguous March 1/2 entries are excluded, never combined or guessed.

Within each assay, lower/upper thirds of microbial abundance define groups.
Gene tests: two-sided asymptotic Mann-Whitney, tie and continuity corrections,
then BH across all retained genes separately for each microbe. No expression
filter is selected from the association results. Constant genes have p=1.
Aim 1 FDR: a separate, prespecified family of all measured unique supplied
drivers times three microbes, corrected within each assay. Module annotations
are carried through; modules themselves are not tested for enrichment.

The TCGA Faecalibacterium signature is selected only using TCGA FDR<0.05 and
nonzero TCGA effect, restricted to available nonconstant AC-ICAM genes. Each
gene is standardized across all matched tumors within the assay and signed by
its TCGA effect; scores are averaged. A two-sided Monte Carlo permutation test
compares mean high-minus-low scores, shuffling all high/middle/low labels with
group sizes preserved. Add-one p=(extreme+1)/(permutations+1); BH across the two
assay signature tests is also reported. WGS is not independent replication.
All tests are unadjusted for clinical covariates and cell composition.
"""

import argparse
import collections
import csv
import datetime
import math
from pathlib import Path
import posixpath
import random
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parent
MICROBES = ("Fusobacterium", "Bacteroides", "Faecalibacterium")
ASSAYS = {"16S": "13_16S_Relative_Abundance", "WGS": "17.4_Genus"}
NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
TAG = lambda name: "{" + NS + "}" + name
DATE_LABEL = re.compile(r"\d{1,2}-(?:Mar|Sep|Dec)", re.I)


def read_dicts(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_rows(path, rows, header=None):
    rows = list(rows)
    if header is None:
        if not rows:
            raise ValueError(f"No schema for {path}")
        header = list(rows[0])
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "NA" if row.get(k) is None else row.get(k, "") for k in header})


class Workbook:
    """Stream large worksheets and retain Excel date-cell identity explicitly."""

    def __init__(self, path):
        self.archive = zipfile.ZipFile(path)
        self.strings = []
        if "xl/sharedStrings.xml" in self.archive.namelist():
            with self.archive.open("xl/sharedStrings.xml") as stream:
                parser = ET.iterparse(stream, events=("start", "end"))
                _, root = next(parser)
                for event, elem in parser:
                    if event == "end" and elem.tag == TAG("si"):
                        self.strings.append("".join(t.text or "" for t in elem.iter(TAG("t"))))
                        elem.clear()
                        root.clear()
        styles = ET.fromstring(self.archive.read("xl/styles.xml"))
        formats = styles.find(TAG("numFmts"))
        custom = {int(r.attrib["numFmtId"]): r.attrib["formatCode"] for r in formats} if formats is not None else {}
        self.date_styles = set()
        for i, style in enumerate(styles.find(TAG("cellXfs"))):
            number_format = int(style.attrib.get("numFmtId", 0))
            if 14 <= number_format <= 22 or number_format in range(45, 48):
                self.date_styles.add(i)
            elif number_format in custom:
                cleaned = re.sub(r'"[^\"]*"|\[[^\]]*\]|\\.', '', custom[number_format])
                if re.search(r"[yd]", cleaned, re.I):
                    self.date_styles.add(i)
        wb = ET.fromstring(self.archive.read("xl/workbook.xml"))
        props = wb.find(TAG("workbookPr"))
        self.date1904 = props is not None and props.attrib.get("date1904") in ("1", "true")
        rels = ET.fromstring(self.archive.read("xl/_rels/workbook.xml.rels"))
        targets = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        self.sheets = {}
        for sheet in wb.find(TAG("sheets")):
            rel = sheet.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
            target = targets[rel]
            self.sheets[sheet.attrib["name"]] = target.lstrip("/") if target.startswith("/") else posixpath.normpath("xl/" + target)

    def rows(self, sheet):
        with self.archive.open(self.sheets[sheet]) as stream:
            parser = ET.iterparse(stream, events=("start", "end"))
            _, root = next(parser)
            for event, elem in parser:
                if event != "end" or elem.tag != TAG("row"):
                    continue
                values, dates = {}, {}
                for cell in elem.findall(TAG("c")):
                    col = cell.attrib["r"].rstrip("0123456789")
                    value = cell.find(TAG("v"))
                    value = value.text if value is not None and value.text is not None else ""
                    kind = cell.attrib.get("t")
                    if kind == "s":
                        value = self.strings[int(value)] if value else ""
                    elif kind == "inlineStr":
                        value = "".join(t.text or "" for t in cell.iter(TAG("t")))
                    if value != "":
                        values[col] = value
                    if value and kind not in ("s", "inlineStr") and int(cell.attrib.get("s", 0)) in self.date_styles:
                        epoch = datetime.datetime(1904, 1, 1) if self.date1904 else datetime.datetime(1899, 12, 30)
                        dates[col] = epoch + datetime.timedelta(days=float(value))
                index = int(elem.attrib["r"])
                elem.clear()
                root.clear()
                yield index, values, dates

    def close(self):
        self.archive.close()


class Identifiers:
    def __init__(self, path):
        self.symbols = collections.defaultdict(set)
        self.dates = collections.defaultdict(set)
        self.labels = collections.defaultdict(set)
        for row in read_dicts(path):
            label, gene_id = row["source_label"], row["NCBI_gene_id"]
            if DATE_LABEL.fullmatch(label):
                self.dates[self.date_key(label)].add(gene_id)
            else:
                self.symbols[label].add(gene_id)
                self.labels[gene_id].add(label)

    @staticmethod
    def date_key(label):
        number, month = label.split("-")
        return str(int(number)) + "-" + month.title()

    def resolve(self, label, date=None):
        if date is not None:
            # This workbook uses mmm-yy: Mar-02 is March 2002 (gene suffix 2),
            # not March 2 in the current year. Check rather than assuming.
            if date.day != 1 or date.month not in (3, 9, 12) or not 2001 <= date.year <= 2014:
                raise ValueError(f"Unexpected Excel gene date: {date.isoformat()}")
            key = str(date.year - 2000) + "-" + {3: "Mar", 9: "Sep", 12: "Dec"}[date.month]
            candidates = self.dates.get(key, set())
        elif DATE_LABEL.fullmatch(label):
            candidates = self.dates.get(self.date_key(label), set())
        elif label.isdigit():
            return "ENTREZ:" + label
        else:
            candidates = self.symbols.get(label, set())
            if not candidates:
                return "LITERAL:" + label
        return "ENTREZ:" + next(iter(candidates)) if len(candidates) == 1 else None


def patient(sample):
    parts = sample.split("-")
    if len(parts) < 6 or parts[:3] != ["SER", "SILU", "CC"]:
        raise ValueError(f"Unexpected sample identifier: {sample}")
    return "-".join(parts[:4])


def specimen(sample):
    patient(sample)
    return "-".join(sample.split("-")[:6])


def bh(values):
    adjusted, previous = [1.0] * len(values), 1.0
    order = sorted(range(len(values)), key=values.__getitem__)
    for rank in range(len(values), 0, -1):
        index = order[rank - 1]
        previous = min(previous, values[index] * len(values) / rank)
        adjusted[index] = previous
    return adjusted


def mw_p(a, b):
    if not a or not b:
        raise ValueError("Two nonempty groups are required")
    n1, n2 = len(a), len(b)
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


def correlation(a, b):
    if len(a) != len(b) or len(a) < 2:
        return None
    am, bm = statistics.mean(a), statistics.mean(b)
    aa, bb = [v - am for v in a], [v - bm for v in b]
    denominator = math.sqrt(sum(v*v for v in aa) * sum(v*v for v in bb))
    return sum(x*y for x, y in zip(aa, bb)) / denominator if denominator else None


def load_expression(book, identifiers):
    expression, labels = {}, {}
    counts = collections.Counter()
    excluded, dates_seen, dates_resolved = 0, 0, 0
    header = None
    rows_seen = 0
    for n, row, dates in book.rows("3.1_RNASeq_GRCh38"):
        if n == 1:
            title = row.get("A", "").lower()
            if "log2" not in title or "quantile" not in title or "grch38" not in title:
                raise ValueError("Expression normalization/build description changed")
        elif n == 2:
            header = {c: s for c, s in row.items() if c != "A"}
            samples = list(header.values())
            if len(set(samples)) != len(samples) or any("-PT-" not in s for s in samples):
                raise ValueError("Expression samples must be unique primary tumors")
        elif row.get("A"):
            rows_seen += 1
            key = identifiers.resolve(row["A"], dates.get("A"))
            dates_seen += "A" in dates
            dates_resolved += "A" in dates and key is not None
            if key is None:
                excluded += 1
                continue
            values = [float(row[c]) for c in header]
            if any(not math.isfinite(v) for v in values):
                raise ValueError(f"Nonfinite expression: {row['A']}")
            counts[key] += 1
            expression[key] = values
            if "A" in dates:
                name = identifiers.labels.get(key.removeprefix("ENTREZ:"), set())
                labels[key] = sorted(name)[0] if name else key
            else:
                labels[key] = row["A"]
    collisions = {k for k, count in counts.items() if count > 1}
    for key in collisions:
        del expression[key]
        del labels[key]
    print(f"RNA: {len(samples)} tumors; {rows_seen} source rows; {len(expression)} unambiguous genes; "
          f"{dates_seen} Excel date rows, {dates_resolved} resolved; "
          f"{excluded} unresolved rows and {len(collisions)} ID collisions excluded", flush=True)
    info = {"source_gene_rows": rows_seen, "retained_genes": len(expression), "date_rows": dates_seen,
            "date_rows_resolved": dates_resolved, "unresolved_rows": excluded,
            "excluded_collision_ids": len(collisions)}
    return samples, expression, labels, info


def load_microbes(book, assay, rna_samples):
    profiles = collections.defaultdict(lambda: collections.defaultdict(float))
    all_totals = collections.defaultdict(float)
    headers = None
    for n, row, _ in book.rows(ASSAYS[assay]):
        if n == 2:
            headers = {c: s for c, s in row.items() if c != "A" and "-PT-" in s}
            if len(set(headers.values())) != len(headers):
                raise ValueError("Duplicate microbial sample columns")
        elif n >= 3 and row.get("A"):
            label = row["A"]
            match = re.search(r"D_5__([^ ]+)", label) if assay == "16S" else None
            genus = match.group(1) if match else label.removeprefix("g__")
            for col, sample in headers.items():
                value = float(row[col])
                if not math.isfinite(value) or value < 0:
                    raise ValueError(f"Invalid microbial abundance: {sample}")
                all_totals[sample] += value
                if genus in MICROBES:
                    profiles[sample][genus] += value
    if set(profiles) != set(headers.values()):
        raise ValueError("Target genera absent from microbial matrix")
    if any(not math.isclose(all_totals[s], 1, abs_tol=1e-5) for s in profiles):
        raise ValueError("Supplied microbial relative abundances do not sum to one")
    rna_index = {specimen(s): i for i, s in enumerate(rna_samples)}
    if len(rna_index) != len(rna_samples):
        raise ValueError("Multiple RNA libraries per tumor specimen")
    matched = sorted(s for s in profiles if specimen(s) in rna_index)
    if len({patient(s) for s in matched}) != len(matched):
        raise ValueError("Multiple microbial tumor specimens per patient")
    if len(matched) != len(profiles):
        raise ValueError("Some microbial tumors lack matching host expression")
    return matched, [rna_index[specimen(s)] for s in matched], profiles


def make_groups(samples, abundance):
    ordered = sorted(samples, key=lambda s: (abundance[s], s))
    t = len(ordered) // 3
    if t < 3 or abundance[ordered[t-1]] >= abundance[ordered[-t]]:
        raise ValueError("Insufficient separated high/low microbial groups")
    labels = {s: "middle" for s in ordered}
    labels.update({s: "low" for s in ordered[:t]})
    labels.update({s: "high" for s in ordered[-t:]})
    high = [i for i, s in enumerate(samples) if labels[s] == "high"]
    low = [i for i, s in enumerate(samples) if labels[s] == "low"]
    return labels, high, low


def differential_expression(expression, high, low, labels):
    result = {}
    for key, values in expression.items():
        hv, lv = [values[i] for i in high], [values[i] for i in low]
        hm, lm = statistics.mean(hv), statistics.mean(lv)
        result[key] = {"gene": labels[key], "gene_id": key,
                       "log2FC_high_minus_low": round(hm-lm, 4), "mean_high": round(hm, 4),
                       "mean_low": round(lm, 4), "p": mw_p(hv, lv)}
    for row, q in zip(result.values(), bh([r["p"] for r in result.values()])):
        row["FDR"] = q
    return result


def reference_tables(folder, identifiers):
    result, raw = {}, {}
    for microbe in MICROBES:
        rows = read_dicts(folder / f"TCGA_DE_{microbe}_high_vs_low.tsv")
        raw[microbe] = rows
        counts = collections.Counter(identifiers.resolve(r["gene"]) for r in rows)
        result[microbe] = {}
        for row in rows:
            key = identifiers.resolve(row["gene"])
            if key is not None and counts[key] == 1:
                result[microbe][key] = {"gene": row["gene"], "effect": float(row["log2FC_high_minus_low"]),
                                          "p": float(row["p"]), "FDR": float(row["FDR"])}
    return result, raw


def summarize(assay, microbe, de, reference, n, t):
    shared = sorted(set(de) & set(reference))
    nonzero = [g for g in shared if de[g]["log2FC_high_minus_low"] * reference[g]["effect"] != 0]
    significant = [g for g in shared if reference[g]["FDR"] < 0.05]
    same = lambda genes: sum(de[g]["log2FC_high_minus_low"] * reference[g]["effect"] > 0 for g in genes)
    x, y = [reference[g]["effect"] for g in shared], [de[g]["log2FC_high_minus_low"] for g in shared]
    return {"assay": assay, "analysis_role": "primary" if assay == "16S" else "same_cohort_sensitivity",
            "microbe": microbe, "matched_tumors": n, "n_per_group": t, "shared_genes": len(shared),
            "effect_Pearson_r": correlation(x, y), "effect_Spearman_rho": correlation(ranks(x), ranks(y)),
            "nonzero_effect_genes": len(nonzero), "same_direction_genes": same(nonzero),
            "same_direction_fraction": same(nonzero)/len(nonzero) if nonzero else None,
            "TCGA_FDR_genes_covered": len(significant), "TCGA_FDR_genes_same_direction": same(significant),
            "TCGA_FDR_same_direction_fraction": same(significant)/len(significant) if significant else None,
            "AC_ICAM_genomewide_FDR_lt_0.05": sum(r["FDR"] < 0.05 for r in de.values()),
            "TCGA_and_AC_ICAM_FDR_lt_0.05_same_direction": sum(de[g]["FDR"] < 0.05 and
                 reference[g]["effect"]*de[g]["log2FC_high_minus_low"] > 0 for g in significant)}


def signature_scores(reference, expression):
    selected = [g for g in sorted(reference) if reference[g]["FDR"] < 0.05 and
                reference[g]["effect"] != 0 and g in expression and statistics.pstdev(expression[g]) > 0]
    if not selected:
        raise ValueError("No available nonconstant TCGA signature genes")
    scores = [0.0] * len(next(iter(expression.values())))
    for gene in selected:
        values = expression[gene]
        mean, sd = statistics.mean(values), statistics.pstdev(values)
        direction = 1 if reference[gene]["effect"] > 0 else -1
        for i, value in enumerate(values):
            scores[i] += direction * (value-mean) / sd / len(selected)
    return selected, scores


def permutation_test(scores, high, low, permutations, seed):
    observed = statistics.mean(scores[i] for i in high) - statistics.mean(scores[i] for i in low)
    # Center scores once to improve numerical stability; never refit/select genes.
    center = statistics.mean(scores)
    scores = [v-center for v in scores]
    rng = random.Random(seed)
    order = list(range(len(scores)))
    nh, nl, extreme = len(high), len(low), 0
    for _ in range(permutations):
        rng.shuffle(order)
        delta = sum(scores[i] for i in order[:nh])/nh - sum(scores[i] for i in order[nh:nh+nl])/nl
        extreme += abs(delta) >= abs(observed) - 1e-12
    return observed, (extreme+1)/(permutations+1), extreme


def load_drivers(folder, identifiers):
    drivers = collections.defaultdict(list)
    for path in sorted(folder.glob("*top.kds.txt")):
        for row in read_dicts(path):
            drivers[row["NODNAMES"]].append(path.name.split(".")[0] + ":" + row["MODNAMES"])
    return {gene: {"gene_id": identifiers.resolve(gene), "Aim1_modules": " | ".join(sorted(set(modules)))}
            for gene, modules in sorted(drivers.items())}


def run(root, output, permutations=50000, seed=1729):
    reference_folder = root / "downloads/reference"
    identifiers = Identifiers(reference_folder / "gene_identifiers.tsv")
    reference, raw_reference = reference_tables(reference_folder, identifiers)
    drivers = load_drivers(reference_folder, identifiers)
    if len(drivers) != 45:
        raise ValueError("Expected the supplied 45 unique Aim 1 driver candidates")
    book = Workbook(root / "downloads/41591_2023_2324_MOESM4_ESM.xlsx")
    try:
        rna_samples, full_expression, labels, info = load_expression(book, identifiers)
        clinical = {}
        for n, row, _ in book.rows("2.1_Clinical_Data_AC_ICAM"):
            if n == 2:
                clinical_header = row
            elif n >= 3 and row.get("A"):
                clinical[row["A"]] = {clinical_header[c]: v for c, v in row.items()}
        all_de, de_summary, comparisons, tests, sample_scores, driver_results, driver_summary = {}, [], [], [], [], [], []
        for assay_number, assay in enumerate(ASSAYS):
            samples, indices, profiles = load_microbes(book, assay, rna_samples)
            print(f"{assay}: {len(samples)} matched tumors; computing three microbe comparisons", flush=True)
            expression = {g: [values[i] for i in indices] for g, values in full_expression.items()}
            groupings, assay_de = {}, {}
            for microbe in MICROBES:
                groups, high, low = make_groups(samples, {s: profiles[s][microbe] for s in samples})
                groupings[microbe] = (groups, high, low)
                de = differential_expression(expression, high, low, labels)
                assay_de[microbe] = de
                ranked = sorted(de.values(), key=lambda r: (r["p"], r["gene_id"]))
                write_rows(output / "microbe results" / assay / f"DE_{microbe}_high_vs_low.tsv", ranked,
                           ["gene", "log2FC_high_minus_low", "mean_high", "mean_low", "p", "FDR", "gene_id"])
                write_rows(output / "microbe results" / assay / f"DE_{microbe}_ranked.tsv",
                           [{"rank": i, **row} for i, row in enumerate(ranked, 1)],
                           ["rank", "gene", "log2FC_high_minus_low", "p", "FDR", "gene_id"])
                de_summary.append({"study": "AC_ICAM", "assay": assay, "microbe": microbe,
                                   "matched_tumors": len(samples), "n_per_group": len(high), "genes": len(de),
                                   "FDR_lt_0.05": sum(r["FDR"] < 0.05 for r in de.values()), "status": "ok"})
                comparisons.append(summarize(assay, microbe, de, reference[microbe], len(samples), len(high)))
                print(f"{assay}/{microbe}: {len(high)} vs {len(low)}; {de_summary[-1]['FDR_lt_0.05']} genomewide FDR<0.05", flush=True)
            all_de[assay] = assay_de
            sample_rows = []
            for i, s in enumerate(samples):
                pid = patient(s)
                c = clinical[pid]
                row = {"patient": pid, "RNA_sample": rna_samples[indices[i]], "microbial_sample": s,
                       "sex": c["Self-reported sex"], "age_at_diagnosis": c["Age_at_dx"],
                       "pathologic_stage": c["AJCC_path_stage"], "tumor_location": c["Tumor_anatomic_location"]}
                for m in MICROBES:
                    row[m+"_relative_abundance"] = profiles[s][m]
                    row[m+"_group"] = groupings[m][0][s]
                sample_rows.append(row)
            write_rows(output / "microbe results" / assay / "sample_groups.tsv", sample_rows)
            ref = reference["Faecalibacterium"]
            signature_genes, scores = signature_scores(ref, expression)
            groups, high, low = groupings["Faecalibacterium"]
            delta, p, extreme = permutation_test(scores, high, low, permutations, seed+assay_number)
            tests.append({"assay": assay, "matched_tumors": len(samples), "n_per_group": len(high),
                          "TCGA_signature_genes_scored": len(signature_genes),
                          "high_minus_low_score": delta, "two_sided_permutation_p": p,
                          "BH_across_two_assay_tests": None, "permutations": permutations,
                          "extreme_permutations": extreme, "seed": seed+assay_number})
            sample_scores.extend({"assay": assay, "patient": patient(s), "microbial_sample": s,
                                  "Faecalibacterium_relative_abundance": profiles[s]["Faecalibacterium"],
                                  "group": groups[s], "TCGA_signature_score": scores[i]} for i, s in enumerate(samples))
            print(f"{assay}: TCGA signature ({len(signature_genes)} genes), high-minus-low={delta:.5g}, p={p:.5g}", flush=True)
            assay_driver_rows = []
            for gene, annotation in drivers.items():
                key = annotation["gene_id"]
                for m in MICROBES:
                    de, tcga = assay_de[m].get(key), reference[m].get(key)
                    assay_driver_rows.append({"assay": assay, "microbe": m, "Aim1_gene": gene,
                        "AC_ICAM_gene": de["gene"] if de else None, "gene_id": key,
                        "Aim1_modules": annotation["Aim1_modules"], "status": "measured" if de else "not_measured_or_unresolved",
                        "log2FC_high_minus_low": de["log2FC_high_minus_low"] if de else None,
                        "p": de["p"] if de else None, "FDR_across_Aim1_genes_and_three_microbes": None,
                        "genomewide_FDR": de["FDR"] if de else None,
                        "TCGA_log2FC_high_minus_low": tcga["effect"] if tcga else None,
                        "TCGA_p": tcga["p"] if tcga else None, "TCGA_FDR": tcga["FDR"] if tcga else None,
                        "same_direction_as_TCGA": de["log2FC_high_minus_low"]*tcga["effect"] > 0 if de and tcga else None})
            measured = [r for r in assay_driver_rows if r["status"] == "measured"]
            for row, q in zip(measured, bh([r["p"] for r in measured])):
                row["FDR_across_Aim1_genes_and_three_microbes"] = q
            for m in MICROBES:
                subset = [r for r in measured if r["microbe"] == m]
                driver_summary.append({"assay": assay, "microbe": m, "supplied_unique_drivers": len(drivers),
                    "measured_drivers": len(subset), "FDR_family_tests": len(measured),
                    "Aim1_FDR_lt_0.05": sum(r["FDR_across_Aim1_genes_and_three_microbes"] < 0.05 for r in subset),
                    "genomewide_FDR_lt_0.05": sum(r["genomewide_FDR"] < 0.05 for r in subset)})
            driver_results.extend(assay_driver_rows)
        for row, q in zip(tests, bh([r["two_sided_permutation_p"] for r in tests])):
            row["BH_across_two_assay_tests"] = q
        write_rows(output / "microbe results/summary.tsv", de_summary)
        write_rows(output / "TCGA comparison/TCGA_AC_ICAM_comparison_summary.tsv", comparisons)
        write_rows(output / "TCGA comparison/Faecalibacterium_signature_tests.tsv", tests)
        write_rows(output / "TCGA comparison/Faecalibacterium_signature_sample_scores.tsv", sample_scores)
        write_rows(output / "Aim1 results/Aim1_driver_summary.tsv", driver_summary)
        write_rows(output / "Aim1 results/Aim1_driver_microbe_associations.tsv", driver_results)
        signature_rows = []
        for row in raw_reference["Faecalibacterium"]:
            if float(row["FDR"]) >= 0.05:
                continue
            key = identifiers.resolve(row["gene"])
            record = {"TCGA_gene": row["gene"], "gene_id": key,
                      "TCGA_log2FC": row["log2FC_high_minus_low"], "TCGA_p": row["p"], "TCGA_FDR": row["FDR"]}
            for assay in ASSAYS:
                de = all_de[assay]["Faecalibacterium"].get(key)
                record.update({assay+"_gene": de["gene"] if de else None,
                               assay+"_log2FC": de["log2FC_high_minus_low"] if de else None,
                               assay+"_p": de["p"] if de else None, assay+"_FDR": de["FDR"] if de else None,
                               assay+"_measured": bool(de), assay+"_same_direction_as_TCGA":
                               float(row["log2FC_high_minus_low"])*de["log2FC_high_minus_low"] > 0 if de else None})
            signature_rows.append(record)
        write_rows(output / "TCGA comparison/TCGA_AC_ICAM_Faecalibacterium_genes.tsv", signature_rows)
        print("Completed: host expression and microbial comparisons, TCGA signature, and Aim 1 driver results.", flush=True)
    finally:
        book.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--outdir", type=Path, default=ROOT)
    parser.add_argument("--permutations", type=int, default=50000)
    parser.add_argument("--seed", type=int, default=1729)
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error("--permutations must be positive")
    run(args.root, args.outdir, args.permutations, args.seed)


if __name__ == "__main__":
    main()
