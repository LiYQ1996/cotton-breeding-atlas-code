#!/usr/bin/env python3
"""All same-chromosome pairs of detection-event peaks: genotypic r2, maximum over the seven cohorts
with at least 20 accessions genotyped at both SNPs (as in r2_layer1_redo.py of the frozen atlas v3@876).
Run on the compute server. Output: pair_r2.tsv (peak_a, peak_b, r2, cohort)."""
import itertools, os, sys
import numpy as np

ROOT = "/path/to/gwas_cohorts"
COHS = ["1_DXM_1688", "2_FL_258", "3_HZG_486", "4_MAGIC_920", "5_MZY_1081", "6_MZY_419", "7_ZXL_267"]
MIN_N = 20

peaks = sorted({l.split("\t")[3] for l in open("detection_events.tsv").read().splitlines()[1:]})
want = set(peaks)
LUT = np.array([0, np.nan, 1, 2], dtype=float)  # PLINK bed codes 00,01,10,11 -> dosage

dos = {}
for c in COHS:
    d = os.path.join(ROOT, c)
    pre = [f[:-4] for f in os.listdir(d) if f.endswith(".bed")][0]
    n = sum(1 for _ in open(os.path.join(d, pre + ".fam")))
    nb = (n + 3) // 4
    idx = {}
    with open(os.path.join(d, pre + ".bim")) as f:
        for i, line in enumerate(f):
            sid = line.split("\t", 2)[1]
            if sid in want:
                idx[sid] = i
    bed = np.memmap(os.path.join(d, pre + ".bed"), dtype=np.uint8, mode="r")
    g = {}
    for sid, i in idx.items():
        raw = bed[3 + i * nb: 3 + (i + 1) * nb]
        codes = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=1).reshape(-1)[:n]
        g[sid] = LUT[codes]
    dos[c] = g
    print(c, n, "accessions,", len(g), "of", len(want), "peaks", file=sys.stderr)


def r2(x, y):
    m = ~(np.isnan(x) | np.isnan(y))
    if m.sum() < MIN_N:
        return np.nan
    a, b = x[m], y[m]
    if a.std() == 0 or b.std() == 0:
        return np.nan
    return np.corrcoef(a, b)[0, 1] ** 2


bychr = {}
for p in peaks:
    bychr.setdefault(p.split("__")[0], []).append(p)
with open("pair_r2.tsv", "w") as o:
    o.write("peak_a\tpeak_b\tr2\tcohort\n")
    for ch, ps in sorted(bychr.items()):
        for a, b in itertools.combinations(ps, 2):
            best, bc = np.nan, "NA"
            for c in COHS:
                g = dos[c]
                if a in g and b in g:
                    v = r2(g[a], g[b])
                    if not np.isnan(v) and (np.isnan(best) or v > best):
                        best, bc = v, c
            o.write(f"{a}\t{b}\t{best:.4f}\t{bc}\n")
print("DONE", file=sys.stderr)
