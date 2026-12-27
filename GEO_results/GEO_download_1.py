"""Download GEO expression and sample metadata; reuse files in downloads/.

Run: python3 GEO_download_1.py
Microbial abundance tables are bundled inputs produced with Kraken2/Bracken.
"""

import argparse
import csv
import gzip
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STUDIES = {"GSE95132": "SRP100445", "GSE104836": "SRP119775",
           "GSE50760": "SRP029880", "GSE137327": "SRP221472"}
MATRICES = {"GSE95132": "GSE95132_RNAseq_read_counts.txt.gz",
            "GSE104836": "GSE104836_gene_exp.txt.gz"}


def read_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def download(url, path):
    if not path.name.endswith((".txt", ".tsv", ".txt.gz", ".tsv.gz")):
        raise ValueError(f"Unsupported download type: {path.name}")
    if path.exists() and path.stat().st_size:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".part")
    for attempt in range(3):
        try:
            print(f"Downloading {path.parent.name}/{path.name}", flush=True)
            request = urllib.request.Request(url, headers={"User-Agent": "GEO-highlow/1.0"})
            with urllib.request.urlopen(request, timeout=120) as source, partial.open("wb") as out:
                while chunk := source.read(1024 * 1024):
                    out.write(chunk)
            rows = read_tsv(partial) if not path.name.endswith(".gz") else None
            if path.name.endswith(".gz"):
                with gzip.open(partial, "rb") as f:
                    while f.read(1024 * 1024):
                        pass
            elif not rows or any("<html" in cell.lower() for row in rows[:5] for cell in row):
                raise ValueError("Server returned an empty file or HTML")
            partial.replace(path)
            return
        except (OSError, ValueError, EOFError) as error:
            partial.unlink(missing_ok=True)
            if attempt == 2:
                raise RuntimeError(f"Could not download {url}: {error}") from error
            time.sleep(2 ** attempt)


def geo_samples(path):
    samples, record = {}, None
    for line in path.read_text().splitlines():
        if line.startswith("^SAMPLE = "):
            record = {}
            samples[line.split(" = ", 1)[1]] = record
        elif line.startswith("^"):
            record = None
        elif record is not None and line.startswith("!Sample_") and " = " in line:
            key, value = line.split(" = ", 1)
            record.setdefault(key.removeprefix("!Sample_"), []).append(value)
    if not samples:
        raise ValueError(f"No GEO samples found in {path}")
    return samples


def condition(title):
    title = title.lower()
    if "metasta" in title:
        return "metastasis"
    if "acf" in title or "aberrant" in title:
        return "precursor"
    if any(word in title for word in ("normal", "adjacent", "control")) or re.fullmatch(r"\d+n", title):
        return "normal"
    if any(word in title for word in ("crc", "cancer", "tumor", "tumour")) or re.fullmatch(r"\d+c", title):
        return "tumor"
    return "unknown"


def prepare(study, data, abundance):
    folder = data / study
    metadata = folder / "metadata.txt"
    query = urllib.parse.urlencode({"acc": study, "targ": "all", "form": "text", "view": "full"})
    download("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?" + query, metadata)
    samples = geo_samples(metadata)
    experiments = {}
    for gsm, record in samples.items():
        for accession in re.findall(r"SRX\d+", " ".join(record.get("relation", []))):
            if accession in experiments and experiments[accession] != gsm:
                raise ValueError(f"Ambiguous experiment mapping: {accession}")
            experiments[accession] = gsm
    runfile = folder / "runs.tsv"
    query = urllib.parse.urlencode({"accession": STUDIES[study], "result": "read_run",
                                   "fields": "run_accession,experiment_accession,sample_alias,sample_title",
                                   "format": "tsv"})
    download("https://www.ebi.ac.uk/ena/portal/api/filereport?" + query, runfile)
    with runfile.open() as f:
        runs = {r["run_accession"]: r for r in csv.DictReader(f, delimiter="\t")}
    records = []
    for run in read_tsv(abundance / f"{study}_abundance.tsv")[0][1:]:
        ena = runs.get(run, {})
        gsm = experiments.get(ena.get("experiment_accession"))
        if not gsm:
            aliases = re.findall(r"GSM\d+", ena.get("sample_alias", ""))
            gsm = next((g for g in aliases if g in samples), None)
        if not gsm:
            raise ValueError(f"Cannot map {run} to a GEO specimen")
        record = samples[gsm]
        title = record["title"][0]
        patient_match = (re.search(r"(?:patient\s*#?|AMC_|No\.?)\s*(\d+)", title, re.I)
                         or re.match(r"(\d+)", title))
        if not patient_match:
            raise ValueError(f"Cannot identify patient: {gsm}: {title}")
        patient = patient_match.group(1)
        label = condition(title)
        if label == "unknown":
            raise ValueError(f"Cannot identify tissue: {gsm}: {title}")
        expression = ""
        if label == "tumor":
            if study in MATRICES:
                filename = MATRICES[study]
                url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{study[:-3]}nnn/{study}/suppl/{filename}"
            else:
                urls = [u for key, values in record.items() if key.startswith("supplementary_file") for u in values
                        if u.endswith((".txt", ".txt.gz", ".tsv", ".tsv.gz"))]
                if len(urls) != 1:
                    raise ValueError(f"Expected one expression TXT/TSV file for {gsm}, found {urls}")
                url = urls[0].replace("ftp://", "https://")
                filename = Path(urllib.parse.urlparse(url).path).name
            download(url, folder / filename)
            expression = str(Path(study) / filename)
        records.append([study, run, gsm, f"{study}_{patient}", label, title,
                        " | ".join(record.get("description", [])), expression])
    write_tsv(folder / "samples.tsv",
              ["study", "run", "sample", "patient", "condition", "title", "description", "expression_file"], records)
    print(f"{study}: mapped {len(records)} runs; {sum(r[4] == 'tumor' for r in records)} tumor runs")


def main():
    parser = argparse.ArgumentParser(description="Download processed GEO expression and text metadata only.")
    parser.add_argument("--studies", nargs="+", choices=STUDIES, default=list(STUDIES))
    parser.add_argument("--data", type=Path, default=ROOT / "downloads")
    parser.add_argument("--abundance", type=Path, default=ROOT / "downloads")
    args = parser.parse_args()
    errors = []
    for study in args.studies:
        try:
            prepare(study, args.data, args.abundance)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            errors.append(study)
            print(f"{study}: ERROR: {error}", flush=True)
    if errors:
        parser.exit(1, f"Incomplete studies (rerun to resume): {', '.join(errors)}\n")


if __name__ == "__main__":
    main()
