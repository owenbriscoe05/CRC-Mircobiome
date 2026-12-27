# TCMA tumor vs normal, genus level

import csv, math, os, statistics, sys

DIR = sys.argv[1] if len(sys.argv) > 1 else "tcma_full"
OUT = os.path.join(DIR, "tcma_full_out"); os.makedirs(OUT, exist_ok=True)

def rd(path):
    with open(path, newline="") as fh:
        return [l.rstrip("\r\n").split("\t") for l in fh]

def mannwhitney_p(a, b):
    n1, n2 = len(a), len(b)
    if n1 == 0 or n2 == 0:
        return 1.0
    combined = sorted([(v, 0) for v in a] + [(v, 1) for v in b], key=lambda x: x[0])
    N = n1 + n2
    ranks = [0.0] * N
    ties = []
    i = 0
    while i < N:
        j = i
        while j + 1 < N and combined[j + 1][0] == combined[i][0]:
            j += 1
        avg_rank = (i + j + 2) / 2.0
        for k in range(i, j + 1):
            ranks[k] = avg_rank
        t = j - i + 1
        if t > 1:
            ties.append(t)
        i = j + 1
    R1 = sum(ranks[k] for k in range(N) if combined[k][1] == 0)
    U1 = R1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    tie_term = sum(t**3 - t for t in ties)
    var = n1 * n2 / 12.0 * ((N + 1) - tie_term / (N * (N - 1)))
    if var <= 0:
        return 1.0
    sd = math.sqrt(var)
    z = (abs(U1 - mu) - 0.5) / sd
    if z < 0:
        z = 0.0
    p = 2.0 * (1.0 - 0.5 * (1.0 + math.erf(z / math.sqrt(2))))
    return min(1.0, max(0.0, p))

tax = rd(os.path.join(DIR, "taxonomy.txt"))
th = tax[0]; iType = th.index("type"); iName = th.index("name")
genus = {r[0]: r[iName] for r in tax[1:] if len(r) > iType and r[iType] == "genus"}

def detect_cols(md):
    h = md[0]
    iBar = h.index("bcr_sample_barcode") if "bcr_sample_barcode" in h else 0
    iSLC = h.index("ShortLetterCode") if "ShortLetterCode" in h else -1
    iCanc = -1
    for j in range(1, len(h)):
        slc = canc = 0
        for r in md[1:]:
            if len(r) <= j:
                continue
            v = r[j]
            if v in ("TP", "NT"):
                slc += 1
            if v in ("COAD", "READ"):
                canc += 1
        if iSLC < 0 and slc > 20:
            iSLC = j
        if canc > 20:
            iCanc = j
    return iBar, iSLC, iCanc

def analyze(assay):
    md = rd(os.path.join(DIR, f"metadata.{assay}.solid.sample.txt"))
    iBar, iSLC, iCanc = detect_cols(md)
    if iSLC < 0 or iCanc < 0:
        print(f"[{assay}] could not find condition/cancer columns — check this metadata file.")
        return
    info = {}
    for r in md[1:]:
        if len(r) <= max(iBar, iSLC, iCanc):
            continue
        info[r[iBar]] = (r[iSLC], r[iCanc])

    ab = rd(os.path.join(DIR, f"bacteria.{assay}.solid.sample.relabund.txt"))
    cols = ab[0]
    tum, nor = [], []
    for k in range(1, len(cols)):
        m = info.get(cols[k])
        if not m:
            continue
        cond, canc = m
        if canc not in ("COAD", "READ"):
            continue
        if cond == "TP":
            tum.append(k)
        elif cond == "NT":
            nor.append(k)
    if len(tum) == 0 or len(nor) == 0:
        print(f"[{assay}] no usable samples matched — skipping.")
        return

    mat = {}  # genus -> {"t":[...], "n":[...]}
    for r in ab[1:]:
        g = genus.get(r[0])
        if not g:
            continue
        tv = [float(r[k]) if k < len(r) and r[k] not in ("", "NA") else 0.0 for k in tum]
        nv = [float(r[k]) if k < len(r) and r[k] not in ("", "NA") else 0.0 for k in nor]
        d = mat.setdefault(g, {"t": [0.0] * len(tum), "n": [0.0] * len(nor)})
        d["t"] = [a + b for a, b in zip(d["t"], tv)]
        d["n"] = [a + b for a, b in zip(d["n"], nv)]

    res = []
    for g, d in mat.items():
        tv, nv = d["t"], d["n"]
        prev = sum(1 for v in tv + nv if v > 0) / (len(tv) + len(nv))
        if prev < 0.10:
            continue
        p = mannwhitney_p(tv, nv)
        l2 = math.log2((statistics.median(tv) + 1e-6) / (statistics.median(nv) + 1e-6))
        res.append([g, round(l2, 3), round(statistics.mean(tv) * 100, 4),
                    round(statistics.mean(nv) * 100, 4), p])

    m = len(res)
    order = sorted(range(m), key=lambda i: res[i][4]); fdr = [1.0] * m; prev = 1.0
    for rank, i in enumerate(reversed(order), 1):
        prev = min(prev, res[i][4] * m / (m - rank + 1)); fdr[i] = prev
    for r, f in zip(res, fdr):
        r.append(round(f, 5))
    res.sort(key=lambda r: r[4])

    with open(os.path.join(OUT, f"TCMA_{assay}_COADREAD_tumor_vs_normal_genus.tsv"), "w", newline="") as w:
        wr = csv.writer(w, delimiter="\t")
        wr.writerow(["genus", "log2FC_tumor_vs_normal", "tumor_mean_%", "normal_mean_%", "p", "FDR"])
        wr.writerows(res)

    bars = [cols[k] for k in tum] + [cols[k] for k in nor]
    conds = ["tumor"] * len(tum) + ["normal"] * len(nor)
    with open(os.path.join(OUT, f"TCMA_{assay}_COADREAD_genus_relabund_matrix.tsv"), "w", newline="") as w:
        wr = csv.writer(w, delimiter="\t")
        wr.writerow(["genus"] + bars)
        wr.writerow(["__condition__"] + conds)
        for g, d in sorted(mat.items()):
            wr.writerow([g] + [f"{v:.6g}" for v in d["t"]] + [f"{v:.6g}" for v in d["n"]])

    print(f"[{assay}] tumor={len(tum)} normal={len(nor)} | genera {m} | FDR<0.05 {sum(1 for r in res if r[5]<0.05)}")

for assay in ("WGS", "WXS"):
    try:
        analyze(assay)
    except FileNotFoundError as e:
        print(f"[{assay}] skipped (missing file): {e}")
