#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig. S4. Population structure and LD decay of the seven cohorts, with the donor panel.

Figure contract
  Core conclusion   The 600-accession donor panel spans the genetic diversity of the seven GWAS cohorts,
                    and LD decays over a few hundred kilobases in all cohorts.
  Archetype         quantitative grid; a is the main panel.
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  PC1 and PC2 of a joint PCA of 3,953 GWAS genotypes (FL258 excluded) and the donor panel (600)
    b  genome-wide intra-arm LD decay per cohort
  (PC3 and PC4 are not shown: PC4 separated the panel through separate variant calling)
  Notes             GWAS samples are those of the GWAS .fam files; MZY419 is contained in MZY1081 and is
                    counted with it in a and b. FL258 is excluded from a and b because 81% of its genotypes are
                    missing at the joint SNPs; SNPs genotyped in >= 90% of every remaining cohort and of the panel
                    (383,075). 2026-11-23 rerun, replacing the 4,616-sample source-VCF set.

Data: v7 analysis/16_joint_pca/noFL (server 28_core_pop_PCA/work/10_gwas_matched_pca, 02_pca.sh, 04_noFL.sh) and
data/upstream/FigureS3_source_data.csv (LD decay).
"""
import matplotlib
matplotlib.use("Agg")
import os
import sys
from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 6.5,
    "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "legend.frameon": False,
})

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PCA = os.path.join(ROOT, "analysis", "16_joint_pca")
LD = os.path.join(ROOT, "data", "upstream", "FigureS3_source_data.csv")
OUT = os.path.join(ROOT, "output", "figures", "FigS4")
SRC = os.path.join(ROOT, "output", "source_data")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

PREFIX = {"16R": "MAGIC920", "DXM": "DXM1688", "FL": "FL258", "HZG": "HZG486", "MZY1081": "MZY1081", "ZXL": "ZXL267"}
COL = {"MAGIC920": "#D55E00", "DXM1688": "#E69F00", "FL258": "#009E73", "HZG486": "#56B4E9",
       "MZY1081": "#CC79A7", "MZY419": "#8E4F78", "ZXL267": "#0072B2"}
C_PANEL = "#1A1A1A"
ORDER = ["DXM1688", "MZY1081", "MAGIC920", "HZG486", "ZXL267"]  # FL258 excluded from a, b (81% missing)

# ------------------------------------------------------------------ data
ev = pd.read_csv(os.path.join(PCA, "noFL", "noFL.pca.eigenvec"), sep="\t").rename(columns={"#FID": "FID", "#IID": "IID"})
lam = np.array([float(x) for x in open(os.path.join(PCA, "noFL", "noFL.pca.eigenval")).read().split()])
ve = lam / lam.sum()
panel_ids = set(open(os.path.join(PCA, "panel_keep.txt")).read().split())


def group(iid):
    if iid in panel_ids:
        return "Donor panel"
    return PREFIX[iid.split("__")[0]]


ev["group"] = ev["IID"].map(group)
cnt = ev["group"].value_counts()
assert cnt["Donor panel"] == 600 and cnt.drop("Donor panel").sum() == 3953, cnt

curve, half, mode = defaultdict(list), {}, None
for line in open(LD):
    p = line.rstrip("\n").split(",")
    if not p or not p[0]:
        continue
    if p[0] == "cohort":
        mode = "curve" if "distance_kb" in p else "half"
        continue
    if mode == "curve":
        curve[p[0]].append((int(p[1]), float(p[2])))
    else:
        half[p[0]] = int(p[1])
LDNAME = {"MAGIC": "MAGIC920", "HZG": "HZG486", "MZY419": "MZY419", "MZY1081": "MZY1081", "ZXL": "ZXL267",
          "DXM": "DXM1688", "FL258": "FL258"}


def ellipse(ax, x, y, c, ns=2.0):
    cov = np.cov(x, y)
    vals, vecs = np.linalg.eigh(cov)
    o = vals.argsort()[::-1]
    vals, vecs = vals[o], vecs[:, o]
    ang = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2 * ns * np.sqrt(vals)
    ax.add_patch(Ellipse((np.mean(x), np.mean(y)), w, h, angle=ang, fill=False, edgecolor=c, lw=0.9, zorder=5))


def scatter_pcs(ax, i, j):
    ax.axhline(0, color="#EEEEEE", lw=0.5, zorder=0)
    ax.axvline(0, color="#EEEEEE", lw=0.5, zorder=0)
    for g in ORDER:
        d = ev[ev["group"] == g]
        ax.scatter(d[f"PC{i}"], d[f"PC{j}"], s=2.2, color=COL[g], alpha=0.35, lw=0, rasterized=True, zorder=2)
        ellipse(ax, d[f"PC{i}"].values, d[f"PC{j}"].values, COL[g])
    d = ev[ev["group"] == "Donor panel"]
    ax.scatter(d[f"PC{i}"], d[f"PC{j}"], s=4, facecolor="none", edgecolor=C_PANEL, lw=0.35, zorder=4,
               rasterized=True)
    ellipse(ax, d[f"PC{i}"].values, d[f"PC{j}"].values, C_PANEL)
    ax.set_xlabel(f"PC{i} ({100 * ve[i - 1]:.1f}%)")
    ax.set_ylabel(f"PC{j} ({100 * ve[j - 1]:.1f}%)")


FW, FH = 183, 76
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


axA = mm_ax(12, 10, 66, 60)
axC = mm_ax(132, 10, 47, 40)
for x, lab in ((1, "A"), (120, "B")):
    fig.text(x / FW, 1 - 2 / FH, lab, fontsize=10, fontweight="bold", va="top")

scatter_pcs(axA, 1, 2)
handles = [Line2D([0], [0], marker="o", ls="", color=COL[g], markersize=3.5,
                  label=f"{g if g != 'MZY1081' else 'MZY1081 (incl. MZY419)'} ({cnt[g]})") for g in ORDER]
handles.append(Line2D([0], [0], marker="o", ls="", markerfacecolor="none", markeredgecolor=C_PANEL, markersize=3.5,
                      label=f"Donor panel ({cnt['Donor panel']})"))
axA.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.03, 1.0), fontsize=5.4, ncol=1,
           handletextpad=0.2, labelspacing=0.3, borderaxespad=0, frameon=False)

# LD decay: 1-kb bins from PopLDdecay (pair-weighted means), averaged into log-spaced distance bins.
# No zero-padded moving average, which biased the first few kb downward in the v6 figure. Half-decay markers
# are not drawn: their definition (midpoint between mean r2 within 2 kb and background at 1.8-2 Mb) depends on
# the 0-2 kb bins, which are depressed because SNPs were thinned to 8,000 per chromosome.
edges = np.unique(np.round(np.logspace(0, np.log10(2001), 36)).astype(int))
ld_rows = []
for c in ["DXM", "MZY1081", "MZY419", "MAGIC", "HZG", "ZXL", "FL258"]:
    name = LDNAME[c]
    pts = dict(curve[c])
    xs, ys = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        v = [pts[k] for k in range(lo, hi) if k in pts]
        if v:
            xs.append(np.sqrt(lo * max(hi - 1, lo)))
            ys.append(np.mean(v))
            ld_rows.append((name, lo, hi - 1, np.mean(v)))
    axC.plot(xs, ys, color=COL[name], lw=0.9, label=name)
axC.axhline(0.2, color="#999", ls=(0, (2, 2)), lw=0.6)
axC.set_xscale("log")
axC.set_xlim(1, 2000)
axC.set_ylim(0, 0.5)
axC.set_xticks([1, 10, 100, 1000])
axC.set_xticklabels(["1", "10", "100", "1,000"])
axC.set_xlabel("Distance between SNPs (kb)")
axC.set_ylabel("Mean r²")
axC.legend(fontsize=5.2, loc="lower left", bbox_to_anchor=(0.0, 1.02), ncol=2, handlelength=1.2,
           columnspacing=0.8, borderaxespad=0)

for ext, kw in (("svg", {}), ("pdf", {"dpi": 600}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

ev[["IID", "group", "PC1", "PC2"]].to_csv(os.path.join(SRC, "FigS4a_PCA.csv"), index=False)
pd.DataFrame({"PC": [f"PC{k}" for k in range(1, len(ve) + 1)], "eigenvalue": lam,
              "share_of_top20": ve}).to_csv(os.path.join(SRC, "FigS4a_eigenvalues.csv"), index=False)
pd.DataFrame(ld_rows, columns=["cohort", "bin_from_kb", "bin_to_kb", "mean_r2"]).to_csv(
    os.path.join(SRC, "FigS4b_LD_decay.csv"), index=False)
print("fig. S4 written.", dict(cnt), "PC1-2 %:", np.round(100 * ve[:2], 1), file=sys.stderr)
