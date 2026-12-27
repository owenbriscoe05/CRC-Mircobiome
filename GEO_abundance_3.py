#makes species table

import sys, os, glob, csv, collections

if len(sys.argv) < 3:
    sys.exit("usage: python3 GEO_2_combine_bracken.py <bracken_dir> <out_table.tsv> [run_to_sample.tsv]")
BRACKEN_DIR, OUT = sys.argv[1], sys.argv[2]

rename = {}
if len(sys.argv) > 3:
    for l in open(sys.argv[3]):
        p = l.rstrip("\r\n").split("\t")
        if len(p) >= 2: rename[p[0]] = p[1]

files = sorted(glob.glob(os.path.join(BRACKEN_DIR, "*.bracken")))
if not files:
    sys.exit(f"no .bracken files found in {BRACKEN_DIR}")

table = collections.defaultdict(dict)   # species -> {sample: new_est_reads}
samples = []
for f in files:
    run = os.path.basename(f)[:-len(".bracken")]
    sample = rename.get(run, run)
    samples.append(sample)
    rows = list(csv.reader(open(f), delimiter="\t"))
    hdr = rows[0]
    ni = hdr.index("name"); ei = hdr.index("new_est_reads")
    for r in rows[1:]:
        if len(r) > ei:
            try: table[r[ni]][sample] = float(r[ei])
            except ValueError: pass

with open(OUT, "w", newline="") as w:
    wr = csv.writer(w, delimiter="\t")
    wr.writerow([""] + samples)
    for sp in sorted(table):
        wr.writerow([sp] + [table[sp].get(s, 0) for s in samples])

print(f"wrote {OUT}: {len(table)} species x {len(samples)} samples")
