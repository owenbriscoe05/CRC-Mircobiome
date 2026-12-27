#high vs low differential expression in CRC tumors for a given microbe.

import csv, gzip, math, os, statistics, sys

if len(sys.argv) < 3:
    sys.exit("usage: python3 TCGA_3_high_low_expression.py <expr(.gz)> <tcma_matrix.tsv> [microbe=Fusobacterium]")
EXPR = sys.argv[1]; TCMA = sys.argv[2]
MICROBE = sys.argv[3] if len(sys.argv) > 3 else "Fusobacterium"
OUT = "high_low_out"; os.makedirs(OUT, exist_ok=True)
BID = lambda b: b[:15]

def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, newline="")

def mw_p(a, b):
    n1, n2 = len(a), len(b)
    if n1 == 0 or n2 == 0: return 1.0
    comb = sorted([(v, 0) for v in a] + [(v, 1) for v in b], key=lambda x: x[0])
    N = n1 + n2; ranks = [0.0]*N; ties = []; i = 0
    while i < N:
        j = i
        while j+1 < N and comb[j+1][0] == comb[i][0]: j += 1
        ar = (i + j + 2) / 2.0
        for k in range(i, j+1): ranks[k] = ar
        if j > i: ties.append(j - i + 1)
        i = j + 1
    R1 = sum(ranks[k] for k in range(N) if comb[k][1] == 0)
    U1 = R1 - n1*(n1+1)/2.0; mu = n1*n2/2.0
    tie = sum(t**3 - t for t in ties)
    var = n1*n2/12.0*((N+1) - tie/(N*(N-1)))
    if var <= 0: return 1.0
    z = (abs(U1 - mu) - 0.5)/math.sqrt(var)
    if z < 0: z = 0.0
    return min(1.0, 2.0*(1.0 - 0.5*(1.0 + math.erf(z/math.sqrt(2)))))

def bh(ps):
    m = len(ps); order = sorted(range(m), key=lambda i: ps[i]); out = [1.0]*m; prev = 1.0
    for rank, i in enumerate(reversed(order), 1):
        prev = min(prev, ps[i]*m/(m-rank+1)); out[i] = prev
    return out

rows = [l.rstrip("\r\n").split("\t") for l in open(TCMA, newline="")]
hdr = rows[0]; cond = rows[1]
mrow = next((r for r in rows if r and r[0] == MICROBE), None)
if mrow is None: sys.exit(f"{MICROBE} not found in {TCMA}")
ab = {}
for k in range(1, len(hdr)):
    if cond[k].strip() != "tumor": continue
    try: ab[BID(hdr[k])] = float(mrow[k])
    except: pass

with opener(EXPR) as fh:
    er = csv.reader(fh, delimiter="\t")
    esamples = next(er)[1:]
    ecol = {BID(s): j for j, s in enumerate(esamples) if s[13:15] == "01"}
    expr = {}
    for r in er:
        if not r or not r[0]: continue
        expr[r[0]] = r[1:]

shared = [s for s in ab if s in ecol]
shared.sort(key=lambda s: ab[s])
n = len(shared); t = n // 3
low = shared[:t]; high = shared[-t:]
hi_idx = [ecol[s] for s in high]; lo_idx = [ecol[s] for s in low]

def vals(row, idx):
    out = []
    for j in idx:
        try: out.append(float(row[j]))
        except: out.append(0.0)
    return out

res = []
for g, row in expr.items():
    hv = vals(row, hi_idx); lv = vals(row, lo_idx)
    l2fc = statistics.mean(hv) - statistics.mean(lv)
    p = mw_p(hv, lv)
    res.append([g, round(l2fc, 4), round(statistics.mean(hv), 4), round(statistics.mean(lv), 4), p])
fdr = bh([r[4] for r in res])
for r, f in zip(res, fdr): r.append(f)
res.sort(key=lambda r: r[4])

OUTFILE = os.path.join(OUT, f"DE_{MICROBE}_high_vs_low.tsv")
with open(OUTFILE, "w", newline="") as w:
    wr = csv.writer(w, delimiter="\t")
    wr.writerow(["gene", "log2FC_high_minus_low", "mean_high", "mean_low", "p", "FDR"])
    for r in res: wr.writerow(r[:5] + [round(r[5], 6)])

print(f"{MICROBE}: HIGH n={len(high)} LOW n={len(low)} | genes {len(res)} | FDR<0.05 {sum(1 for r in res if r[5]<0.05)} | wrote {OUTFILE}")
