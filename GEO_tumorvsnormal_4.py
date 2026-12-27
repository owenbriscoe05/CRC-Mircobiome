# GEO tumor-vs-normal microbial differential abundance (genus level, paired Wilcoxon).

import csv, math, os, statistics, sys, collections

PREV_ABUND = 0.001   # keep genera >0.1% abundance ...
PREV_FRAC  = 0.25    # ... in >=25% of samples

if len(sys.argv) < 4:
    sys.exit("usage: python3 GEO_3_tumor_vs_normal.py sample_sheet.tsv out.tsv abundance1.tsv [...]")
SHEET, OUT = sys.argv[1], sys.argv[2]
TABLES = sys.argv[3:]

try:
    from scipy.stats import wilcoxon
    def signed_rank_p(t, n):
        d = [a - b for a, b in zip(t, n)]
        if sum(1 for x in d if x != 0) < 1: return 1.0
        try: return wilcoxon(t, n).pvalue
        except Exception: return 1.0
except Exception:
    def signed_rank_p(t, n):
        d = [a - b for a, b in zip(t, n) if a - b != 0]
        m = len(d)
        if m < 1: return 1.0
        order = sorted(range(m), key=lambda i: abs(d[i]))
        ranks = [0.0]*m; i = 0; ties = []
        while i < m:
            j = i
            while j+1 < m and abs(d[order[j+1]]) == abs(d[order[i]]): j += 1
            ar = (i + j + 2)/2.0
            for k in range(i, j+1): ranks[order[k]] = ar
            if j > i: ties.append(j-i+1)
            i = j + 1
        Wp = sum(ranks[i] for i in range(m) if d[i] > 0)
        mean = m*(m+1)/4.0
        var = m*(m+1)*(2*m+1)/24.0 - sum(t3-t for t3 in (x**3 for x in ties))/48.0
        if var <= 0: return 1.0
        z = (abs(Wp - mean) - 0.5)/math.sqrt(var)
        return min(1.0, 2.0*(1.0 - 0.5*(1.0 + math.erf(max(z,0)/math.sqrt(2)))))

def bh(ps):
    m = len(ps); order = sorted(range(m), key=lambda i: ps[i]); out = [1.0]*m; prev = 1.0
    for rank, i in enumerate(reversed(order), 1):
        prev = min(prev, ps[i]*m/(m-rank+1)); out[i] = prev
    return out

genus = collections.defaultdict(lambda: collections.defaultdict(float))  # genus -> {sample: reads}
all_samples = []
for path in TABLES:
    rows = [l.rstrip("\r\n").split("\t") for l in open(path, newline="")]
    samples = rows[0][1:]
    all_samples += [s for s in samples if s not in all_samples]
    for r in rows[1:]:
        sp = r[0]
        low = sp.lower()
        if sp == "Homo sapiens" or "virus" in low or "phage" in low:   # drop host/viral/phage
            continue
        g = sp.split()[0]
        for j, s in enumerate(samples):
            try: genus[g][s] += float(r[j+1])
            except (ValueError, IndexError): pass


ra = {s: {} for s in all_samples}
for s in all_samples:
    tot = sum(genus[g].get(s, 0.0) for g in genus)
    for g in genus:
        ra[s][g] = (genus[g].get(s, 0.0)/tot) if tot > 0 else 0.0


keep = [g for g in genus
        if sum(1 for s in all_samples if ra[s].get(g, 0) > PREV_ABUND) >= PREV_FRAC*len(all_samples)]


sheet = [l.rstrip("\r\n").split("\t") for l in open(SHEET, newline="")]
h = sheet[0]; si, ci, pi = h.index("sample"), h.index("condition"), h.index("patient")
by_patient = collections.defaultdict(dict)
for r in sheet[1:]:
    if len(r) <= max(si, ci, pi): continue
    by_patient[r[pi]][r[ci].strip().lower()] = r[si]
pairs = [(v["tumor"], v["normal"]) for v in by_patient.values()
         if "tumor" in v and "normal" in v
         and v["tumor"] in ra and v["normal"] in ra]   # both must be in the abundance data
print(f"samples: {len(all_samples)} | genera after filter: {len(keep)} | matched pairs: {len(pairs)}")
if not pairs: sys.exit("No matched tumor/normal pairs — check the sample sheet.")

res = []
for g in keep:
    tv = [ra[t].get(g, 0) for t, n in pairs]
    nv = [ra[n].get(g, 0) for t, n in pairs]
    if sum(1 for a, b in zip(tv, nv) if a != b) < 3:   # need some non-tied pairs
        continue
    p = signed_rank_p(tv, nv)
    l2 = math.log2((statistics.median(tv)+1e-6)/(statistics.median(nv)+1e-6))
    res.append([g, round(l2, 3), round(statistics.mean(tv)*100, 4),
                round(statistics.mean(nv)*100, 4), p])
for r, f in zip(res, bh([r[4] for r in res])): r.append(f)
res.sort(key=lambda r: r[4])

with open(OUT, "w", newline="") as w:
    wr = csv.writer(w, delimiter="\t")
    wr.writerow(["genus", "log2FC_tumor_vs_normal", "tumor_mean_%", "normal_mean_%", "p", "FDR"])
    for r in res: wr.writerow(r[:5] + [round(r[5], 5)])
print(f"wrote {OUT}  ({len(res)} genera tested; {sum(1 for r in res if r[5]<0.05)} at FDR<0.05)")
