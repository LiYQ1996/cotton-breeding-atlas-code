#!/usr/bin/env python3
"""Does the reservoir share depend on k?

For k = 3..10 the 876 x 4 Elite-allele frequency matrix (published values, Figure4_cluster_freq.tsv) is
clustered with k-means (100 starts). A cluster is counted as reservoir when its mean frequency did not
rise from the Ancestral to the Modern pool (G4 - G1 <= 0.05) and stayed below near-fixation (G4 < 0.8).
At k = 6 this rule selects exactly the three published reservoir clusters. The cluster-free definition
(G4 < 0.5) is given for comparison.
"""
import csv
import os

import numpy as np
from sklearn.cluster import KMeans

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
COLS = ["Freq_G1_Wild", "Freq_G2_Founder", "Freq_G3_Mainland", "Freq_G4_Xinjiang"]
rows = list(csv.DictReader(open(os.path.join(os.path.join(ROOT, "data", "assets"), "Figure4_cluster_freq.tsv")), delimiter="\t"))
X = np.array([[float(r[c]) for c in COLS] for r in rows])
L0 = np.array([int(r["cluster"]) for r in rows])
pub = np.array([X[L0 == k].mean(0) for k in range(6)])
rule = lambda c: (c[3] - c[0] <= 0.05) and (c[3] < 0.8)
assert sorted(k for k in range(6) if rule(pub[k])) == [2, 3, 5]

out = []
for k in range(3, 11):
    km = KMeans(n_clusters=k, n_init=100, random_state=0).fit(X)
    res = [j for j in range(k) if rule(km.cluster_centers_[j])]
    n = int(np.isin(km.labels_, res).sum())
    shapes = "; ".join(f"{'R' if j in res else '-'} n={int((km.labels_ == j).sum())} "
                       + "→".join(f"{v:.2f}" for v in km.cluster_centers_[j])
                       for j in np.argsort(-km.cluster_centers_[:, 3]))
    out.append(dict(k=k, reservoir_clusters=len(res), reservoir_QTLs=n, reservoir_pct=f"{100 * n / len(X):.1f}", clusters=shapes))
with open(os.path.join(HERE, "k_sensitivity.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t")
    w.writeheader()
    w.writerows(out)
for r in out:
    print(r["k"], r["reservoir_clusters"], r["reservoir_QTLs"], r["reservoir_pct"])
    print("   ", r["clusters"])
print("cluster-free G4<0.5:", int((X[:, 3] < 0.5).sum()), f"{100 * (X[:, 3] < 0.5).mean():.1f}%")
