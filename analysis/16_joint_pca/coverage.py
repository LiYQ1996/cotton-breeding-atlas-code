#!/usr/bin/env python3
"""Share of each GWAS cohort inside the donor panel's convex hull and 95% normal ellipse, in PC1-PC2 and
PC3-PC4 of the PCA without FL258 (noFL/noFL.pca.eigenvec). Output: coverage.tsv."""
import os
import numpy as np
import pandas as pd
from matplotlib.path import Path
from scipy.spatial import ConvexHull
from scipy.stats import chi2

H = os.path.dirname(os.path.abspath(__file__))
ev = pd.read_csv(os.path.join(H, "noFL", "noFL.pca.eigenvec"), sep="\t").rename(columns={"#FID": "FID", "#IID": "IID"})
panel = set(open(os.path.join(H, "panel_keep.txt")).read().split())
P = {"16R": "MAGIC920", "DXM": "DXM1688", "FL": "FL258", "HZG": "HZG486", "MZY1081": "MZY1081", "ZXL": "ZXL267"}
ev["g"] = ["Donor panel" if i in panel else P[i.split("__")[0]] for i in ev.IID]
pm = (ev.g == "Donor panel").values
rows = []
for a, b in ((1, 2), (3, 4)):
    X = ev[[f"PC{a}", f"PC{b}"]].values
    hull = Path(X[pm][ConvexHull(X[pm]).vertices]).contains_points(X)
    mu, Si = X[pm].mean(0), np.linalg.inv(np.cov(X[pm].T))
    ell = np.einsum("ij,jk,ik->i", X - mu, Si, X - mu) <= chi2.ppf(0.95, 2)
    s = pd.DataFrame({"g": ev.g, "hull": hull, "ell": ell})[~pm]
    for g, d in list(s.groupby("g")) + [("all GWAS", s), ("GWAS without MAGIC920", s[s.g != "MAGIC920"])]:
        rows.append(dict(pcs=f"PC{a}-PC{b}", cohort=g, n=len(d), pct_in_hull=round(100 * d.hull.mean(), 1),
                         pct_in_95pct_ellipse=round(100 * d.ell.mean(), 1)))
pd.DataFrame(rows).to_csv(os.path.join(H, "coverage.tsv"), sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))
