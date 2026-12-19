#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig. S8. Representative QTLs of the trajectory clusters, choice of k and cluster stability.

Figure contract
  Core conclusion   The six clusters are a descriptive partition: k = 6 is a local, not a global, optimum, yet the
                    partition is reproducible under resampling and the reservoir share changes little with k.
  Archetype         a row of small multiples (a) above three quantitative panels (b-d).
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  one representative QTL per cluster against the cluster mean
    b  mean silhouette width by k
    c  share of QTLs in reservoir clusters by k, with the accession-resampling interval at k = 6
    d  agreement with the reported clusters under resampling: per-cluster Jaccard (QTL resampling) and
       whole-partition measures
  Statistics        medians and 95% intervals of 200 resamples each.

Data: data/assets/Figure4_cluster_freq.tsv; analysis/08_trajectory_cluster_stability/ k_choice.tsv, k_sensitivity.tsv,
cluster_jaccard.tsv and stability_summary.tsv (cluster_stability.py, k_sensitivity.py).
Representatives: QTLs with validated causal genes where a cluster has one, else the stable QTL closest to the cluster
mean. Colours: v5 Figure 3.
"""
import matplotlib
matplotlib.use("Agg")
import os
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 6.5,
    "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.labelpad": 2, "legend.frameon": False,
})

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ASSETS = os.path.join(ROOT, "data", "assets")   # v7 assets: v6 assets with the HZG486 lint index correction
AN = os.path.join(ROOT, "analysis", "08_trajectory_cluster_stability")
OUT = os.path.join(ROOT, "output", "figures", "FigS8")
SRC = os.path.join(ROOT, "output", "source_data")

PSHORT = ["A", "F", "I", "M"]
FCOL = ["Freq_G1_Wild", "Freq_G2_Founder", "Freq_G3_Mainland", "Freq_G4_Xinjiang"]
CLUSTERS = [("Inherent backbone", "#16365C", "GH-A03-FS1", ""),
            ("Post-selection fixed", "#3F7CBF", "GH-D11-FL9", "GhKRP6"),
            ("On-selecting", "#93BDE6", "GH-D05-FL5", ""),
            ("Inherent antagonistic", "#8C510A", "GH-D05-FL2", ""),
            ("Temporarily forgotten", "#D9822B", "GH-A07-SI2", "GhNF-YB3"),
            ("Unintentionally given-up", "#F2C14E", "GH-A10-FS3", "")]
CLUSTER_DISPLAY = {
    "Inherent backbone": "Persistently high",
    "Post-selection fixed": "Founder-enriched",
    "On-selecting": "Steadily rising",
    "Inherent antagonistic": "Gradually declining",
    "Temporarily forgotten": "Persistently rare",
    "Unintentionally given-up": "Founder-depleted",
}
# darker shades for text in the two light cluster colours
TXT = {"#93BDE6": "#4F82B8", "#F2C14E": "#B8860B"}
COL = {c: col for c, col, _, _ in CLUSTERS}
DARK = "#4D4D4D"

# ------------------------------------------------------------------ data
f = pd.read_csv(os.path.join(ASSETS, "Figure4_cluster_freq.tsv"), sep="\t").set_index("QTL_ID")
size = f["cluster_label"].value_counts()
assert len(f) == 872 and [size[c] for c, *_ in CLUSTERS] == [277, 178, 92, 75, 178, 72]
mean_tr = f.groupby("cluster_label")[FCOL].mean()
for c, _, q, _ in CLUSTERS:
    assert f.at[q, "cluster_label"] == c

kc = pd.read_csv(os.path.join(AN, "k_choice.tsv"), sep="\t")
ks = pd.read_csv(os.path.join(AN, "k_sensitivity.tsv"), sep="\t")
jac = pd.read_csv(os.path.join(AN, "cluster_jaccard.tsv"), sep="\t").set_index("label")
st = pd.read_csv(os.path.join(AN, "stability_summary.tsv"), sep="\t").set_index("metric")["value"]
assert kc.silhouette.idxmax() == 0 and round(kc.set_index("k").at[6, "silhouette"], 3) == 0.413
assert ks.set_index("k").at[6, "reservoir_pct"] == 37.3 and st["published reservoir share"] == "0.373"


def ci(key):
    m = re.match(r"([\d.]+) \(([\d.]+)-([\d.]+)\)", st[key])
    return tuple(float(x) for x in m.groups())


res_lo, res_hi = ci("accession bootstrap, refit: reservoir share")[1:]
WHOLE = [("Locus resampling, refit", ci("QTL bootstrap ARI median (95% interval)"), "ARI"),
         ("Accession resampling, refit", ci("accession bootstrap, refit: ARI"), "ARI"),
         ("Accession resampling, fixed centers", ci("accession bootstrap, fixed centers: membership agreement"),
          "Same cluster")]
assert WHOLE[0][1][0] == 0.949
pct_free = 100 * (f[FCOL[3]] < 0.5).mean()
assert round(pct_free, 1) == 37.5

# ------------------------------------------------------------------ layout
FW, FH = 183, 90
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))
RENDERER = fig.canvas.get_renderer()


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


def centred_parts(ax, x, y, parts, **kw):
    """Write text pieces with their own font style side by side, centred at (x, y) in axes coordinates."""
    texts = [ax.text(x, y, s, transform=ax.transAxes, ha="left", va="bottom", fontstyle=sty, **kw)
             for s, sty in parts]
    widths = [t.get_window_extent(RENDERER).width for t in texts]
    inv = ax.transAxes.inverted()
    x0 = ax.transAxes.transform((x, y))[0] - sum(widths) / 2
    for t, w in zip(texts, widths):
        t.set_x(inv.transform((x0, 0))[0])
        x0 += w


# ---- a: representative QTLs
letter(1, FH - 1, "A")
xp = np.arange(4)
CW, CG, CX0 = 22.5, 4.4, 16
for j, (c, col, q, lab) in enumerate(CLUSTERS):
    ax = mm_ax(CX0 + j * (CW + CG), 52, CW, 24)
    ax.plot(xp, mean_tr.loc[c, FCOL].values, color=col, lw=0.8, ls=(0, (2.5, 1.5)), zorder=2)
    ax.plot(xp, f.loc[q, FCOL].values, color=col, lw=1.6, marker="o", ms=2.8, mec="white", mew=0.4, zorder=3)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xlim(-0.3, 3.3)
    ax.set_xticks(xp)
    ax.set_xticklabels(PSHORT)
    ax.set_yticks([0, 0.5, 1])
    if j == 0:
        ax.set_yticklabels(["0", "0.5", "1.0"])
        ax.set_ylabel("Elite-allele frequency")
    else:
        ax.set_yticklabels([])
    ax.text(0.5, 1.2, CLUSTER_DISPLAY[c], transform=ax.transAxes, ha="center", va="bottom", fontsize=5.8, fontweight="bold",
            color=TXT.get(col, col))
    parts = [(q, "normal")] + ([(" (", "normal"), (lab, "italic"), (")", "normal")] if lab else [])
    centred_parts(ax, 0.5, 1.05, parts, fontsize=5.6)

# ---- b: silhouette by k
letter(1, 42, "B")
axb = mm_ax(16, 10, 34, 28)
axb.plot(kc.k, kc.silhouette, color=DARK, lw=0.9, marker="o", ms=3, mec="white", mew=0.4, zorder=2)
axb.scatter([6], [kc.set_index("k").at[6, "silhouette"]], s=22, facecolor="none", edgecolor="#222", lw=0.9,
            zorder=3)
axb.set_xticks(range(2, 11))
axb.set_xlim(1.5, 10.5)
axb.set_ylim(0.3, 0.7)
axb.set_yticks([0.3, 0.4, 0.5, 0.6, 0.7])
axb.set_xlabel("Number of clusters (k)")
axb.set_ylabel("Mean silhouette width")

# ---- c: reservoir share by k
letter(60, 42, "C")
axc = mm_ax(74, 10, 34, 28)
cols_c = ["#808080" if k == 6 else "#C8C8C8" for k in ks.k]
axc.bar(ks.k, ks.reservoir_pct, width=0.66, color=cols_c, lw=0)
R6 = ks.set_index("k").at[6, "reservoir_pct"]
axc.errorbar([6], [R6], yerr=[[R6 - 100 * res_lo], [100 * res_hi - R6]], color="#222", lw=0.7, capsize=1.6,
             capthick=0.7, zorder=3)
for k, v in zip(ks.k, ks.reservoir_pct):
    axc.text(k, v + (2.6 if k == 6 else 0.8), f"{v:.0f}", ha="center", va="bottom", fontsize=5.4)
axc.axhline(pct_free, color="#222", lw=0.6, ls=(0, (3, 2)), zorder=0)
axc.set_xticks(ks.k)
axc.set_xlim(2.4, 10.6)
axc.set_ylim(0, 50)
axc.set_yticks([0, 10, 20, 30, 40, 50])
axc.set_xlabel("Number of clusters (k)")
axc.set_ylabel("Loci in reservoir clusters (%)")

# ---- d: stability
letter(116, 42, "D")
axd = mm_ax(150, 10, 30, 30)
rows = [(c, tuple(jac.loc[c, ["QTL_bootstrap_jaccard_median", "QTL_bootstrap_jaccard_2.5",
                              "QTL_bootstrap_jaccard_97.5"]]), COL[c]) for c, *_ in CLUSTERS]
rows += [(name, v, "#222") for name, v, _ in WHOLE]
ys = list(range(6)) + [6.9, 7.9, 8.9]
for y, (name, (m, lo, hi), col) in zip(ys, rows):
    axd.plot([lo, hi], [y, y], color=col, lw=0.9, solid_capstyle="butt")
    axd.scatter([m], [y], s=12, color=col, zorder=3, lw=0)
axd.axhline(6.45, color="#BDBDBD", lw=0.5)
axd.set_yticks(ys)
axd.set_yticklabels([CLUSTER_DISPLAY.get(r[0], r[0]) for r in rows], fontsize=5.8)
for t, (_, _, col) in zip(axd.get_yticklabels(), rows):
    t.set_color(TXT.get(col, col))
axd.set_ylim(max(ys) + 0.6, -0.6)
axd.set_xlim(0.55, 1.02)
axd.set_xticks([0.6, 0.8, 1.0])
axd.set_xlabel("Agreement with\nreported clusters")

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
rep = []
for c, _, q, _ in CLUSTERS:
    rep.append(dict(cluster=CLUSTER_DISPLAY[c], series=q, **dict(zip(["Ancestral", "Founder", "Improvement", "Modern"],
                                                    f.loc[q, FCOL].astype(float).round(4)))))
    rep.append(dict(cluster=CLUSTER_DISPLAY[c], series="cluster mean", **dict(zip(["Ancestral", "Founder", "Improvement", "Modern"],
                                                                 mean_tr.loc[c, FCOL].round(4)))))
pd.DataFrame(rep).to_csv(os.path.join(SRC, "FigS8a_representatives.csv"), index=False)
kc.to_csv(os.path.join(SRC, "FigS8b_k_choice.csv"), index=False)
ks[["k", "reservoir_clusters", "reservoir_QTLs", "reservoir_pct"]].to_csv(
    os.path.join(SRC, "FigS8c_reservoir_by_k.csv"), index=False)
pd.DataFrame([dict(measure=CLUSTER_DISPLAY.get(n, n), statistic=("Jaccard" if i < 6 else WHOLE[i - 6][2]), median=v[0], low_2_5=v[1],
                   high_97_5=v[2]) for i, (n, v, _) in enumerate(rows)]).to_csv(
    os.path.join(SRC, "FigS8d_stability.csv"), index=False)
print("fig. S8 written; reservoir interval", res_lo, res_hi)
