"""Download public processed AC-ICAM and Priya data for subsequent Aim 2B work.

Run: python3 CRC_paired_download_1.py
Downloads published supplementary spreadsheets/archives, not raw sequencing.
Falls back to links published on the article/repository pages if metadata
services fail. Download success does not establish complete assay coverage.
Uses the Python standard library. Reuses validated existing files. It does not
infer networks, load Aim 1, or claim that downloaded assays have been matched.
"""

import argparse
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parent
STUDIES = {
    "AC_ICAM": {"pmc": "PMC10202816", "doi": "10.1038/s41591-023-02324-5", "figshare": "16944775"},
    "Priya": {"pmc": "PMC9159953", "doi": "10.1038/s41564-022-01121-z"},
}
FORMATS = (".xlsx", ".xls", ".zip", ".tsv", ".csv", ".txt", ".tsv.gz", ".csv.gz", ".txt.gz")
# Links checked on the publication/repository pages on 2026-11-22. These are
# published archives, rather than filenames inferred from a naming convention.
PUBLISHED_BUNDLES = {
    "AC_ICAM": {
        "name": "AC_ICAM_Figshare_16944775_v1.zip",
        "urls": ["https://figshare.com/ndownloader/articles/16944775/versions/1"],
        "size": None,
    },
    "Priya": {
        "name": "41564_2022_1121_MOESM2_ESM.zip",
        "urls": [
            "https://static-content.springer-cdn.com/esm/art%3A10.1038%2Fs41564-022-01121-z/MediaObjects/41564_2022_1121_MOESM2_ESM.zip",
            "https://pmc.ncbi.nlm.nih.gov/articles/instance/9159953/bin/41564_2022_1121_MOESM2_ESM.zip",
        ],
        "size": None,
    },
}


def request(url, timeout):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "CRC-Aim2B-data/1.0"}), timeout=timeout)


def supplement_item(study, href, base_url=None):
    filename = Path(urllib.parse.unquote(urllib.parse.urlparse(href).path)).name
    if not filename.lower().endswith(FORMATS):
        return None
    config = STUDIES[study]
    publisher = (
        "https://static-content.springer-cdn.com/esm/art%3A"
        + urllib.parse.quote(config["doi"], safe="")
        + "/MediaObjects/" + urllib.parse.quote(filename)
    )
    if base_url:
        direct = urllib.parse.urljoin(base_url, href)
    elif href.startswith("https://"):
        direct = href
    else:
        direct = f"https://pmc.ncbi.nlm.nih.gov/articles/{config['pmc']}/bin/{urllib.parse.quote(filename)}"
    return {"name": filename, "urls": list(dict.fromkeys([publisher, direct])), "size": None}


def xml_supplements(study, timeout):
    config = STUDIES[study]
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{config['pmc']}/fullTextXML"
    with request(url, timeout) as stream:
        article = ET.fromstring(stream.read())
    if article.tag != "article":
        raise ValueError("The metadata endpoint did not return a full-text article")
    result = {}
    for supplement in article.iter("supplementary-material"):
        for node in supplement.iter():
            href = node.attrib.get("{http://www.w3.org/1999/xlink}href", "")
            item = supplement_item(study, href)
            if item:
                result[item["name"]] = item
    if not result:
        raise ValueError("No processed supplementary tables/archives were found in the publication metadata")
    return list(result.values())


class SupplementLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.hrefs = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            href = dict(attrs).get("href", "")
            # Exclude unrelated links to tables elsewhere on the page.
            if "/bin/" in href or "/MediaObjects/" in href:
                self.hrefs.append(href)


def public_supplements(study, timeout):
    errors = []
    try:
        return xml_supplements(study, timeout)
    except Exception as error:
        errors.append("Europe PMC XML: " + str(error))
    config = STUDIES[study]
    for url in [f"https://pmc.ncbi.nlm.nih.gov/articles/{config['pmc']}/",
                f"https://www.nature.com/articles/{config['doi'].split('/')[-1]}"]:
        try:
            with request(url, timeout) as stream:
                parser = SupplementLinks()
                parser.feed(stream.read().decode("utf-8", errors="replace"))
            items = [supplement_item(study, href, url) for href in parser.hrefs]
            items = {item["name"]: item for item in items if item}
            if not items:
                raise ValueError("No supplementary data links found (possibly a browser challenge)")
            print("Using publication-page links after XML discovery failed", flush=True)
            return list(items.values())
        except Exception as error:
            errors.append(url + ": " + str(error))
    raise RuntimeError(" | ".join(errors))


def figshare_files(article_id, timeout):
    with request(f"https://api.figshare.com/v2/articles/{article_id}", timeout) as stream:
        metadata = json.load(stream)
    if not isinstance(metadata, dict) or "files" not in metadata:
        detail = str(metadata)[:300]
        raise ValueError("Figshare response has no file listing: " + detail)
    files = []
    for row in metadata["files"]:
        name = row["name"]
        # Select tables and archives relevant to host expression, microbiome,
        # source data or sample annotations; omit standalone WES/CNA/MAF files.
        relevant = re.search(r"rna|express|transcript|16s|otu|microb|taxon|clinical|metadata|source|supplement|count|tpm|rpkm", name, re.I)
        if relevant and name.lower().endswith(FORMATS):
            files.append({"name": name, "urls": [row["download_url"]], "size": row.get("size")})
    if not files:
        names = ", ".join(str(row.get("name", "")) for row in metadata["files"])
        raise ValueError("No filenames matched the processed-data filter. Listed names: " + names[:1000])
    return files


def validate_file(path, name):
    if not path.exists() or path.stat().st_size == 0:
        raise ValueError("Empty download")
    with path.open("rb") as stream:
        prefix = stream.read(4096).lstrip().lower()
    if prefix.startswith((b"<!doctype html", b"<html")) or b"checking your browser" in prefix:
        raise ValueError("Server returned an HTML/challenge page instead of data")
    if name.lower().endswith((".zip", ".xlsx")):
        with zipfile.ZipFile(path) as archive:
            members = archive.namelist()
            if not members:
                raise ValueError("Empty archive")
            if name.lower().endswith(".xlsx") and "[Content_Types].xml" not in members:
                raise ValueError("Not an XLSX workbook")


def download(item, folder, timeout, max_bytes):
    name = item["name"]
    if Path(name).name != name or name in ("", ".", ".."):
        raise ValueError("Unsafe remote filename")
    destination = folder / name
    if destination.exists():
        validate_file(destination, name)
        print("Using cached", destination, flush=True)
        return destination
    if item.get("size") and item["size"] > max_bytes:
        raise ValueError(f"{name} exceeds --max-file-mb; inspect the source before raising the limit")
    partial = destination.with_name(destination.name + ".part")
    errors = []
    for url in item["urls"]:
        try:
            print("Downloading", name, flush=True)
            with request(url, timeout) as stream, partial.open("wb") as output:
                expected = stream.headers.get("Content-Length")
                count = 0
                while chunk := stream.read(1024 * 1024):
                    count += len(chunk)
                    if count > max_bytes:
                        raise ValueError("Download exceeds --max-file-mb")
                    output.write(chunk)
            if expected and count != int(expected):
                raise ValueError("Incomplete download: Content-Length mismatch")
            if item.get("size") and count != item["size"]:
                raise ValueError("Incomplete download: repository size mismatch")
            validate_file(partial, name)
            partial.replace(destination)
            return destination
        except (OSError, ValueError, zipfile.BadZipFile) as error:
            partial.unlink(missing_ok=True)
            errors.append(str(error))
    raise RuntimeError(name + ": " + " | ".join(errors))


def run(study, root, timeout, max_bytes):
    print("Discovering published processed data:", study, flush=True)
    items, warnings = [], []
    publication_found = False
    try:
        items.extend(public_supplements(study, timeout))
        publication_found = True
    except Exception as error:
        warnings.append("Publication discovery: " + str(error))
        if study == "Priya":
            print("Using the published supplementary tables ZIP directly", flush=True)
            items.append(PUBLISHED_BUNDLES[study])
    if STUDIES[study].get("figshare"):
        try:
            items.extend(figshare_files(STUDIES[study]["figshare"], timeout))
        except Exception as error:
            warnings.append("Figshare metadata: " + str(error))
            print("Using the published Figshare Download all archive directly", flush=True)
            items.append(PUBLISHED_BUNDLES[study])
    if not items:
        raise RuntimeError("; ".join(warnings))
    folder = root / study / "downloads"
    folder.mkdir(parents=True, exist_ok=True)
    unique = {item["name"]: item for item in items}
    completed, failures = [], []
    for item in unique.values():
        try:
            completed.append(download(item, folder, timeout, max_bytes))
        except Exception as error:
            failures.append(str(error))
    print(f"{study}: {len(completed)} processed files available, {len(failures)} file failures", flush=True)
    for warning in warnings:
        print(study + ": WARNING: " + warning, file=sys.stderr, flush=True)
    for error in failures:
        print(study + ": ERROR: " + error, file=sys.stderr, flush=True)
    if study == "AC_ICAM" and not publication_found:
        print("AC_ICAM: Publication source workbooks were not discovered. The Figshare "
              "archive alone does not establish that host expression and sample annotations "
              "are complete; these must still be obtained/checked before analysis.", flush=True)
    if failures:
        raise RuntimeError(f"{study}: incomplete download; review the messages above")
    print(study + ": discovered files downloaded/validated; assay coverage and sample matching remain unchecked.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--studies", nargs="+", choices=STUDIES, default=list(STUDIES))
    parser.add_argument("--outdir", type=Path, default=ROOT)
    parser.add_argument("--timeout", type=int, default=30)
    parser.add_argument("--max-file-mb", type=int, default=512)
    args = parser.parse_args()
    failures = []
    for study in args.studies:
        try:
            run(study, args.outdir, args.timeout, args.max_file_mb * 1024 * 1024)
        except Exception as error:
            failures.append(study)
            print(study + ": ERROR: " + str(error), file=sys.stderr, flush=True)
    if failures:
        parser.exit(1, "No complete download for: " + ", ".join(failures) + "\n")


if __name__ == "__main__":
    main()
