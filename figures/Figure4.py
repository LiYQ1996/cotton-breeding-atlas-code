#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 4. One-third of Elite alleles remain untapped by breeding.

Figure contract
  Core conclusion   Selection acted mostly at the Founder transition; about one-third of Elite alleles stayed
                    low, concentrated in fiber strength, low micronaire, seed index and disease resistance;
                    lint percentage rose mainly at QTLs without a linked cost.
  Archetype         v5 Figure 3 design (trajectories, donut) plus two quantitative panels.
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  Elite-allele frequency of the 872 QTLs across the four periods, six k-means cluster means
    b  cluster sizes as a donut; the three reservoir clusters marked by an outer arc (325, 37.3%)
    c  share of each trait's Elite alleles below 0.5 in the Modern pool (traits with >= 20 QTLs),
       coloured by trait class as in Figures 1c and 2c
    d  lint percentage QTLs at its antagonistic hubs (23) and elsewhere (54)
  Statistics        two-sided Mann-Whitney U on the Ancestral-to-Modern change (d, exploratory);
                    trait-group permutation test reported in Table S21 (c).
  Representative QTLs per cluster are shown in fig. S8;
  the maturity-micronaire test (13 of 16 hubs) moved to fig. S9.

Data: data/assets/Figure4_cluster_freq.tsv and the Elite-allele hub labels of
analysis/11_hub_direction/recompute.py. Design and colours: v5 Code/Figure3.py.
"""
import matplotlib
matplotlib.use("Agg")
import collections
import importlib.util
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Wedge, Arc, Patch
from scipy import stats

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
OUT = os.path.join(ROOT, "output", "figures", "Figure4")
SRC = os.path.join(ROOT, "output", "source_data")

spec = importlib.util.spec_from_file_location(
    "rc", os.path.join(ROOT, "analysis", "11_hub_direction", "recompute.py"))
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)

PERIODS = ["Ancestral", "Founder", "Improvement", "Modern"]
PERIOD_LABELS = ["Ancestral\n(Wild/landraces)", "Founder\n(1949–1970s)",
                 "Improvement\n(1980–2009)", "Modern\n(2010 onward)"]
FCOL = ["Freq_G1_Wild", "Freq_G2_Founder", "Freq_G3_Mainland", "Freq_G4_Xinjiang"]
# cluster label and colour: blues for raised clusters, warm colours for the reservoir
CLUSTERS = [("Inherent backbone", "#16365C"), ("Post-selection fixed", "#3F7CBF"), ("On-selecting", "#93BDE6"),
            ("Inherent antagonistic", "#8C510A"), ("Temporarily forgotten", "#D9822B"),
            ("Unintentionally given-up", "#F2C14E")]
CLUSTER_DISPLAY = {
    "Inherent backbone": "Persistently high",
    "Post-selection fixed": "Founder-enriched",
    "On-selecting": "Steadily rising",
    "Inherent antagonistic": "Gradually declining",
    "Temporarily forgotten": "Persistently rare",
    "Unintentionally given-up": "Founder-depleted",
}
RESERVOIR = ["Inherent antagonistic", "Temporarily forgotten", "Unintentionally given-up"]
RAISED_T, LEFT_T = ["LP", "FL"], ["FS", "FM", "SI", "VW"]
# trait classes as in Figure 1c
TRAIT_MAP = {
    "FL": "Fiber quality", "FS": "Fiber quality", "FE": "Fiber quality", "FM": "Fiber quality",
    "FU": "Fiber quality", "FR": "Fiber quality", "MAT": "Fiber quality", "SCI": "Fiber quality",
    "LP": "Yield component", "SI": "Yield component", "LI": "Yield component", "BW": "Yield component",
    "BN": "Yield component", "FBN": "Yield component", "FWPB": "Yield component", "YIELD": "Yield component",
    "C18_1": "Seed composition", "C18_2": "Seed composition", "OC": "Seed composition",
    "Protein": "Seed composition", "Oil": "Seed composition",
    "PP": "Growth period", "FT": "Growth period", "OT": "Growth period",
    "PH": "Plant architecture", "FFBP": "Plant architecture", "HFFBF": "Plant architecture",
    "VW": "Disease resistance", "FW": "Disease resistance",
}
CAT_ORDER = ["Fiber quality", "Yield component", "Plant architecture", "Disease resistance", "Growth period",
             "Seed composition"]
CAT_COL = {"Fiber quality": "#E64B35", "Yield component": "#4DBBD5", "Plant architecture": "#00A087",
           "Disease resistance": "#3C5488", "Growth period": "#F39B7F", "Seed composition": "#8491B4"}
C_LPANT, C_LPOTH = "#B64342", "#4D4D4D"

# ------------------------------------------------------------------ data
f = pd.read_csv(os.path.join(ASSETS, "Figure4_cluster_freq.tsv"), sep="\t").set_index("QTL_ID")
size = f["cluster_label"].value_counts()
N = len(f)
assert N == 872 and [size[c] for c, _ in CLUSTERS] == [277, 178, 92, 75, 178, 72]
n_res = sum(size[c] for c in RESERVOIR)
assert n_res == 325
mean_tr = f.groupby("cluster_label")[FCOL].mean()
assert round(mean_tr.at["Inherent backbone", FCOL[0]], 2) == 0.87
assert [round(x, 2) for x in mean_tr.loc["On-selecting", [FCOL[0], FCOL[3]]]] == [0.22, 0.48]
change = f[FCOL[3]] - f[FCOL[0]]

# c: Elite alleles below 0.5 in the Modern pool, per trait
f["low"] = f[FCOL[3]] < 0.5
assert f["low"].sum() == 327
low_n = f.groupby("Trait")["low"].agg(["size", "sum"])
low_n = low_n[low_n["size"] >= 20].assign(pct=lambda d: 100 * d["sum"] / d["size"]).sort_values("pct")
assert len(low_n) == 17
for grp, k, n in ((RAISED_T, 50, 177), (LEFT_T, 130, 190)):
    assert (int(low_n.loc[grp, "sum"].sum()), int(low_n.loc[grp, "size"].sum())) == (k, n)
pct_all = 100 * f["low"].mean()

# d: lint percentage at and away from its antagonistic hubs
res, plabels, _hub_ant, _focal, _c = rc.analyse("allele")
rel = collections.defaultdict(dict)
for h, a, b, ta, tb, lab in plabels:
    k = tuple(sorted((ta, tb)))
    rel[h][k] = rel[h].get(k, False) or lab == "antagonistic"
lp_hubs = [h for h, r in rel.items() if any(x and "LP" in k for k, x in r.items())]
lp_in = sorted({q for h in lp_hubs for q in rc.hubs[h] if rc.T[q]["Trait"] == "LP"})
lp_out = sorted(q for q in f.index[f["Trait"] == "LP"] if q not in lp_in)
assert (len(lp_hubs), len(lp_in), len(lp_out)) == (22, 23, 54)
p_mw = stats.mannwhitneyu(change[lp_in], change[lp_out], alternative="two-sided").pvalue
assert round(p_mw, 4) == 0.0057

# ------------------------------------------------------------------ layout
FW, FH = 183, 120
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


xp = np.arange(4)

# ---- a: trajectories
axA = mm_ax(16, 66, 68, 48)
letter(1, 119, "A")
for c, col in CLUSTERS:
    for row in f[f["cluster_label"] == c][FCOL].values:
        axA.plot(xp, row, color=col, lw=0.22, alpha=0.06, zorder=1)
for c, col in CLUSTERS:
    axA.plot(xp, mean_tr.loc[c, FCOL].values, color=col, lw=1.8, marker="o", ms=3, mec="white", mew=0.4,
             zorder=3, solid_capstyle="round")
axA.set_xticks(xp)
axA.set_xticklabels(PERIOD_LABELS, fontsize=5.6, linespacing=1.15)
axA.set_xlim(-0.28, 3.28)
axA.set_ylim(-0.02, 1.02)
axA.set_ylabel("Elite-allele frequency")

# ---- b: donut with the reservoir marked by an outer arc
letter(92, 119, "B")
axB = mm_ax(94, 60, 52, 58)
start = 90
angles = {}
for c, col in CLUSTERS:
    ext = size[c] / N * 360
    axB.add_patch(Wedge((0, 0), 1, start - ext, start, width=0.5, facecolor=col, edgecolor="white", lw=0.8))
    mid = np.deg2rad(start - ext / 2)
    axB.text(0.75 * np.cos(mid), 0.75 * np.sin(mid), f"{100 * size[c] / N:.0f}%", ha="center", va="center",
             fontsize=6, color="white", fontweight="bold")
    angles[c] = (start - ext, start)
    start -= ext
axB.text(0, 0.07, f"{N}", ha="center", va="center", fontsize=8, fontweight="bold")
axB.text(0, -0.13, "loci", ha="center", va="center", fontsize=6)
t0, t1 = angles[RESERVOIR[-1]][0], angles[RESERVOIR[0]][1]
axB.add_patch(Arc((0, 0), 2.24, 2.24, theta1=t0 + 0.6, theta2=t1 - 0.6, color="#222", lw=1.2))
for t in (t0 + 0.6, t1 - 0.6):
    r = np.deg2rad(t)
    axB.plot([1.07 * np.cos(r), 1.17 * np.cos(r)], [1.07 * np.sin(r), 1.17 * np.sin(r)], color="#222", lw=1.2)
mid = np.deg2rad((t0 + t1) / 2)
axB.text(1.3 * np.cos(mid), 1.3 * np.sin(mid), f"Reservoir\n{n_res} ({100 * n_res / N:.1f}%)", ha="right",
         va="center", fontsize=6, fontweight="bold", linespacing=1.1)
axB.set_xlim(-1.62, 1.22)
axB.set_ylim(-1.25, 1.25)
axB.set_aspect("equal")
axB.axis("off")
axL = mm_ax(148, 66, 34, 46)
axL.set_xlim(0, 1)
axL.set_ylim(0, 1)
axL.axis("off")
ys = [0.86, 0.74, 0.62, 0.36, 0.24, 0.12]
axL.text(0, 0.98, "Raised", fontsize=6, fontweight="bold", va="center")
axL.text(0, 0.48, "Reservoir", fontsize=6, fontweight="bold", va="center")
for (c, col), y in zip(CLUSTERS, ys):
    axL.add_patch(plt.Rectangle((0, y - 0.035), 0.09, 0.07, facecolor=col, lw=0))
    axL.text(0.13, y, f"{CLUSTER_DISPLAY[c]} ({size[c]})", fontsize=5.6, va="center")

# ---- c: Elite alleles below 0.5 in the Modern pool, per trait, coloured by trait class
letter(1, 50, "C")
axC = mm_ax(15, 14, 88, 32)
xd = np.arange(len(low_n))
axC.bar(xd, low_n["pct"], width=0.7, color=[CAT_COL[TRAIT_MAP[t]] for t in low_n.index], lw=0)
axC.axhline(pct_all, color="#222", lw=0.6, ls=(0, (3, 2)), zorder=0)
axC.text(-0.45, pct_all + 1.2, f"All loci, {pct_all:.1f}%", ha="left", va="bottom", fontsize=5.5)
axC.set_xticks(xd)
axC.set_xticklabels(low_n.index, fontsize=5.1)
for x, n in zip(xd, low_n["size"]):
    axC.text(x, -14, f"{n}", ha="center", va="top", fontsize=5.0, clip_on=False)
axC.text(-0.9, -14, "n", ha="right", va="top", fontsize=5.0, clip_on=False)
axC.set_xlim(-0.6, len(low_n) - 0.4)
axC.set_ylim(0, 80)
axC.set_yticks([0, 20, 40, 60, 80])
axC.set_ylabel("Elite alleles below 0.5\nin the Modern pool (%)")
present = [c for c in CAT_ORDER if c in {TRAIT_MAP[t] for t in low_n.index}]
axC.legend(handles=[Patch(color=CAT_COL[c], label=c) for c in present], loc="upper left", ncol=2,
           fontsize=5.4, handlelength=1.0, handleheight=0.8, columnspacing=0.9, borderaxespad=0.1)

# ---- d: lint percentage at and away from its antagonistic hubs
letter(108, 50, "D")
axD = mm_ax(120, 14, 58, 32)
for qs, col in ((lp_out, C_LPOTH), (lp_in, C_LPANT)):
    for q in qs:
        axD.plot(xp, f.loc[q, FCOL].values, color=col, lw=0.3, alpha=0.16, zorder=1)
for qs, col, lab in ((lp_out, C_LPOTH, f"Other LP loci ({len(lp_out)})"),
                     (lp_in, C_LPANT, f"At LP-antagonistic hubs ({len(lp_in)})")):
    m = f.loc[qs, FCOL].mean().values
    axD.plot(xp, m, color=col, lw=1.6, marker="o", ms=2.8, mec="white", mew=0.4, zorder=3, label=lab)
    axD.text(3.12, m[3], f"{m[3]:.2f}", color=col, fontsize=5.5, va="center")
    axD.text(-0.12, m[0], f"{m[0]:.2f}", color=col, fontsize=5.5, va="center", ha="right")
axD.text(0.5, 0.02, f"P = {p_mw:.3f}", transform=axD.transAxes, ha="center", va="bottom", fontsize=5.5)
axD.set_xticks(xp)
axD.set_xticklabels(PERIOD_LABELS, fontsize=5.0, linespacing=1.15)
axD.set_xlim(-0.55, 3.55)
axD.set_ylim(0, 1)
axD.set_yticks([0, 0.5, 1])
axD.set_yticklabels(["0", "0.5", "1.0"])
axD.set_ylabel("Elite-allele frequency")
axD.legend(loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=5.5, handlelength=1.4, borderaxespad=0.1)

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
traj = f.rename(columns=dict(zip(FCOL, PERIODS)))[["Trait", "cluster_label"] + PERIODS].copy()
traj["cluster_label"] = traj["cluster_label"].map(CLUSTER_DISPLAY)
traj.to_csv(os.path.join(SRC, "Figure4a_trajectories.csv"))
pd.DataFrame(dict(QTLs=[size[c] for c, _ in CLUSTERS],
                  percent=[round(100 * size[c] / N, 1) for c, _ in CLUSTERS],
                  reservoir=[c in RESERVOIR for c, _ in CLUSTERS]),
             index=pd.Index([CLUSTER_DISPLAY[c] for c, _ in CLUSTERS], name="cluster")).to_csv(
    os.path.join(SRC, "Figure4b_cluster_sizes.csv"))
low_n.assign(trait_class=[TRAIT_MAP[t] for t in low_n.index]).rename(
    columns={"size": "QTLs", "sum": "below_0.5_Modern", "pct": "percent"}).round(1).to_csv(
    os.path.join(SRC, "Figure4c_trait_below_half.csv"))
pd.DataFrame([dict(QTL_ID=q, group=g, **dict(zip(PERIODS, f.loc[q, FCOL].values)), change=change[q])
              for qs, g in ((lp_in, "LP-antagonistic hub"), (lp_out, "other")) for q in qs]).to_csv(
    os.path.join(SRC, "Figure4d_LP.csv"), index=False)
print(f"Figure 4 written. reservoir {n_res}; below 0.5 {f['low'].sum()}; LP {len(lp_in)}/{len(lp_out)} "
      f"MW P={p_mw:.4f}", file=sys.stderr)
