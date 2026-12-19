#!/usr/bin/env python3
"""Basis for k = 6 and stability of the six favorable-allele trajectory clusters (R4).

Input: the 876 x 4 matrix of Elite-allele dosage frequencies in the four era pools (G1 46, G2 34,
G3 75, G4 76 accessions), rebuilt from the per-accession dosage matrix exactly as in the
frequency audit, and the published cluster labels
(data/assets/Figure4_cluster_freq.tsv).

  1. k choice: k-means for k = 2..10 (100 starts each); within-cluster sum of squares and mean silhouette.
  2. QTL bootstrap: resample QTLs with replacement, refit k = 6, match the new centers to the published
     ones (Hungarian assignment) and compare memberships (adjusted Rand index, per-cluster Jaccard).
  3. Accession bootstrap: resample accessions within each era pool (frequencies carry the sampling error
     of only 34 Founder accessions), recompute the matrix, then
       a. assign each QTL to the nearest published center (cluster definitions fixed), and
       b. refit k = 6;
     report membership agreement and the reservoir share (three flat or declining clusters).
"""
import ast
import csv
import os

import numpy as np
from scipy.optimize import linear_sum_assignment
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ASSETS = os.path.join(ROOT, "data", "assets")   # v7: HZG486 lint index correction
UP = os.path.join(ROOT, "analysis", "17_supplementary_analyses", "lint_index_correction", "freq_inputs_corrected")
COLS = ["Freq_G1_Wild", "Freq_G2_Founder", "Freq_G3_Mainland", "Freq_G4_Xinjiang"]
LABELS = {0: "On-selecting", 1: "Inherent backbone", 2: "Temporarily forgotten", 3: "Inherent antagonistic",
          4: "Post-selection fixed", 5: "Unintentionally given-up"}
RESERVOIR = [2, 3, 5]
B = 200
rng = np.random.default_rng(20261110)


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


freq = read_tsv(os.path.join(ASSETS, "Figure4_cluster_freq.tsv"))
numeric = {r["QTL_ID"]: r for r in read_tsv(os.path.join(UP, "panel_876_numeric.tsv"))}
samples = list(next(iter(numeric.values())))[4:]

env = {"range": range}
src = open(os.path.join(ROOT, "data", "upstream", "period_pools", "analysis.py")).read()
for stmt in ast.parse(src).body:
    if (isinstance(stmt, ast.Assign) and len(stmt.targets) == 1 and isinstance(stmt.targets[0], ast.Name)
            and stmt.targets[0].id.startswith("group_g")):
        env[stmt.targets[0].id] = eval(compile(ast.Expression(stmt.value), "groups", "eval"), env)
groups = []
for i in range(1, 5):
    req = [s.removesuffix(".GT").replace("G.h.morillii.T293", "G.h.morrillii.T293") for s in env[f"group_g{i}_cols"]]
    groups.append([s for s in req if s in samples])
assert [len(g) for g in groups] == [46, 34, 75, 76]

qtls = [r["QTL_ID"] for r in freq]
L0 = np.array([int(r["cluster"]) for r in freq])
D = {}  # era -> (n_qtl x n_acc) dosage with NaN
for e, g in enumerate(groups):
    D[e] = np.array([[float(numeric[q][s]) if numeric[q][s] != "NA" else np.nan for s in g] for q in qtls])


def matrix(idx_by_era=None):
    cols = []
    for e in range(4):
        m = D[e] if idx_by_era is None else D[e][:, idx_by_era[e]]
        cols.append(np.nanmean(m, axis=1))
    return np.column_stack(cols)


X = matrix()
pub = np.array([[float(r[c]) for c in COLS] for r in freq])
max_diff = float(np.max(np.abs(X - pub)))
C0 = np.array([X[L0 == k].mean(axis=0) for k in range(6)])


def match(centers):
    cost = ((centers[:, None, :] - C0[None, :, :]) ** 2).sum(-1)
    r, c = linear_sum_assignment(cost)
    m = np.empty(6, int)
    m[r] = c
    return m  # new label -> published label


def jaccard(a, b, k):
    A, Bm = a == k, b == k
    u = (A | Bm).sum()
    return (A & Bm).sum() / u if u else np.nan


# 1. k choice
kchoice = []
for k in range(2, 11):
    km = KMeans(n_clusters=k, n_init=100, random_state=0).fit(X)
    kchoice.append(dict(k=k, wss=round(km.inertia_, 3), silhouette=round(silhouette_score(X, km.labels_), 4)))
km6 = KMeans(n_clusters=6, n_init=100, random_state=0).fit(X)
ari_refit = adjusted_rand_score(L0, km6.labels_)
inits = []
for seed in range(100):
    km = KMeans(n_clusters=6, n_init=1, random_state=seed).fit(X)
    lab = match(km.cluster_centers_)[km.labels_]
    inits.append((km.inertia_, np.isin(lab, RESERVOIR).sum(), adjusted_rand_score(L0, km.labels_)))
inits = np.array(inits)
best_ari = inits[inits[:, 0] <= inits[:, 0].min() * 1.001, 2]

# 2. QTL bootstrap
qb_ari, qb_jac = [], []
for _ in range(B):
    idx = rng.integers(0, len(X), len(X))
    km = KMeans(n_clusters=6, n_init=20, random_state=int(rng.integers(1e9))).fit(X[idx])
    lab = match(km.cluster_centers_)[km.labels_]
    qb_ari.append(adjusted_rand_score(L0[idx], lab))
    qb_jac.append([jaccard(L0[idx], lab, k) for k in range(6)])
qb_jac = np.array(qb_jac)

# 3. accession bootstrap
ab_fixed_agree, ab_fixed_res, ab_refit_ari, ab_refit_res = [], [], [], []
for _ in range(B):
    idx = [rng.integers(0, D[e].shape[1], D[e].shape[1]) for e in range(4)]
    Xb = matrix(idx)
    Xb = np.where(np.isnan(Xb), X, Xb)
    near = ((Xb[:, None, :] - C0[None, :, :]) ** 2).sum(-1).argmin(1)
    ab_fixed_agree.append((near == L0).mean())
    ab_fixed_res.append(np.isin(near, RESERVOIR).mean())
    km = KMeans(n_clusters=6, n_init=20, random_state=int(rng.integers(1e9))).fit(Xb)
    lab = match(km.cluster_centers_)[km.labels_]
    ab_refit_ari.append(adjusted_rand_score(L0, lab))
    ab_refit_res.append(np.isin(lab, RESERVOIR).mean())


def ci(v):
    v = np.asarray(v)
    return f"{np.median(v):.3f} ({np.percentile(v, 2.5):.3f}-{np.percentile(v, 97.5):.3f})"


with open(os.path.join(HERE, "k_choice.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(kchoice[0]), delimiter="\t")
    w.writeheader()
    w.writerows(kchoice)
with open(os.path.join(HERE, "cluster_jaccard.tsv"), "w") as f:
    f.write("cluster\tlabel\tn\tQTL_bootstrap_jaccard_median\tQTL_bootstrap_jaccard_2.5\tQTL_bootstrap_jaccard_97.5\n")
    for k in range(6):
        v = qb_jac[:, k]
        f.write(f"{k}\t{LABELS[k]}\t{(L0 == k).sum()}\t{np.nanmedian(v):.3f}\t{np.nanpercentile(v, 2.5):.3f}\t{np.nanpercentile(v, 97.5):.3f}\n")
summary = {
    "max |rebuilt - published frequency|": f"{max_diff:.2e}",
    "refit k=6 (100 starts) ARI vs published": f"{ari_refit:.3f}",
    "single-start fits: reservoir QTLs min-max": f"{int(inits[:, 1].min())}-{int(inits[:, 1].max())}",
    "single-start fits within 0.1% of best inertia: n, ARI min": f"{len(best_ari)}, {best_ari.min():.3f}",
    "QTL bootstrap ARI median (95% interval)": ci(qb_ari),
    "accession bootstrap, fixed centers: membership agreement": ci(ab_fixed_agree),
    "accession bootstrap, fixed centers: reservoir share": ci(ab_fixed_res),
    "accession bootstrap, refit: ARI": ci(ab_refit_ari),
    "accession bootstrap, refit: reservoir share": ci(ab_refit_res),
    "published reservoir share": f"{np.isin(L0, RESERVOIR).mean():.3f}",
}
with open(os.path.join(HERE, "stability_summary.tsv"), "w") as f:
    f.write("metric\tvalue\n")
    for k, v in summary.items():
        f.write(f"{k}\t{v}\n")
for r in kchoice:
    print(r)
for k, v in summary.items():
    print(k, ":", v)
print(open(os.path.join(HERE, "cluster_jaccard.tsv")).read())
