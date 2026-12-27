# gets ENA run metadata

import sys, os, re, urllib.request, urllib.parse

args = [a for a in sys.argv[1:] if not a.startswith("--")]
OUTDIR = "."
if "--outdir" in sys.argv:
    OUTDIR = sys.argv[sys.argv.index("--outdir") + 1]
if not args:
    sys.exit("usage: python3 GEO_1_download.py <study_acc> [<study_acc> ...] [--outdir DIR]")
os.makedirs(OUTDIR, exist_ok=True)

API = "https://www.ebi.ac.uk/ena/portal/api/filereport"

def fetch(acc):
    params = {"accession": acc, "result": "read_run",
              "fields": "run_accession,fastq_ftp,sample_title", "format": "tsv", "download": "true"}
    url = API + "?" + urllib.parse.urlencode(params)
    print(f"querying ENA for {acc} ...")
    with urllib.request.urlopen(url, timeout=120) as r:
        return [l.split("\t") for l in r.read().decode().rstrip("\n").split("\n")]

def parse_title(title):
    """return (condition, patient_number) or (None, None) if unclear."""
    t = title.strip().lower()
    num = re.search(r"(\d+)", t)
    patient = num.group(1) if num else None
    if "normal" in t or "adjacent" in t:
        cond = "normal"
    elif any(k in t for k in ("crc", "tumor", "tumour", "cancer", "carcinoma", "primary")):
        cond = "tumor"
    elif re.search(r"\d+\s*c$", t):            # e.g. 29C -> tumor
        cond = "tumor"
    elif re.search(r"\d+\s*[nt]$", t):         # e.g. 101N -> normal (T handled above)
        cond = "normal" if t.rstrip().endswith("n") else "tumor"
    else:
        cond = None
    return cond, patient

sheet = [["sample", "condition", "patient"]]
skipped = []
for acc in args:
    rows = fetch(acc)
    hdr = rows[0]
    ri, fi, ti = hdr.index("run_accession"), hdr.index("fastq_ftp"), hdr.index("sample_title")
    with open(os.path.join(OUTDIR, f"runlist_{acc}.tsv"), "w") as rl:
        for r in rows[1:]:
            if len(r) <= max(ri, fi, ti) or not r[ri]:
                continue
            rl.write(f"{r[ri]}\t{r[fi]}\n")
            cond, patient = parse_title(r[ti])
            if cond and patient:
                sheet.append([r[ri], cond, f"{acc}_{patient}"])
            else:
                skipped.append((r[ri], r[ti]))
    print(f"  wrote runlist_{acc}.tsv")

with open(os.path.join(OUTDIR, "sample_sheet.tsv"), "w") as w:
    w.write("\n".join("\t".join(r) for r in sheet) + "\n")
print(f"wrote sample_sheet.tsv  ({len(sheet)-1} samples)")
if skipped:
    print(f"WARNING: {len(skipped)} titles could not be parsed (check / edit parse_title):")
    for run, title in skipped[:20]:
        print(f"  {run}\t{title!r}")
