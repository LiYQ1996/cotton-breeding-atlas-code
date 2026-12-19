#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig. S2. Choice of the merging threshold and the A08 inversion block.

Figure contract
  Core conclusion   Merging at r2 >= 0.5 keeps QTL resolution while linkage clusters rarely join unlinked QTLs;
                    the A08 inversion is the only block kept whole, because r2 stays near 0.96 across 37.8 Mb.
  Archetype         quantitative grid (a-c) above a worked example (d, e).
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  same-trait QTLs after filtering, by merging threshold
    b  pairs of QTLs in the same linkage cluster whose leads are unlinked (r2 < 0.2), by threshold
    c  members of the largest linkage cluster, by threshold
    d  lead-SNP r2 among the 17 A08 QTLs whose peaks lie in the inversion interval
    e  the 47 A08 QTLs by position and trait, by merging outcome, with linkage clusters as bars
  Statistics        counts; r2 is the maximum over cohorts with at least 20 accessions genotyped at both SNPs.

Data: analysis/15_merging_threshold_scan/threshold_scan.tsv (scan.py), data/assets/QTL_atlas_v3_typed.tsv and
cluster_833.pairs.tsv. Base for d and e: v5 Code/FigureS6_merge_case.py.
"""
import matplotlib
matplotlib.use("Agg")
import collections
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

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
OUT = os.path.join(ROOT, "output", "figures", "FigS2")
SRC = os.path.join(ROOT, "output", "source_data")
CORE, EDGE, LINK, INDEP = "#B64342", "#E8A33D", "#7B4FB0", "#9AA0A6"
C_LINE = "#3C5488"

# ------------------------------------------------------------------ data
sc = pd.read_csv(os.path.join(ROOT, "analysis", "15_merging_threshold_scan", "threshold_scan.tsv"), sep="\t")
row = sc.set_index("threshold").loc[0.5]
assert (row.QTLs, row.multi_member_clusters, row.largest_cluster) == (872, 120, 15)
assert sc.set_index("threshold").loc[0.4, "largest_cluster"] == 24

atlas = pd.read_csv(os.path.join(ASSETS, "QTL_atlas_v3_typed.tsv"), sep="\t", low_memory=False)
A08 = atlas[atlas.Chr == "A08"].sort_values("Peak_position").reset_index(drop=True)
assert len(A08) == 47 and (A08.pleiotropy_ID == "PL031").sum() == 12
pairs = pd.read_csv(os.path.join(ASSETS, "cluster_833.pairs.tsv"), sep="\t")
R = {}
for a, b, r in zip(pairs.QTL_a, pairs.QTL_b, pairs.r2):
    R[(a, b)] = R[(b, a)] = r


def cls(r):
    if r.pleiotropy_ID == "PL031":
        return "core"
    if r.linkage_cluster_ID == "LC029":
        return "edge"
    if r.linkage_cluster_ID not in (".", ""):
        return "link"
    return "indep"


COLOF = {"core": CORE, "edge": EDGE, "link": LINK, "indep": INDEP}
A08["cls"] = [cls(r) for r in A08.itertuples()]
INV = A08[(A08.Peak_position >= 27e6) & (A08.Peak_position <= 72.5e6)].reset_index(drop=True)
assert len(INV) == 17
n = len(INV)
M = np.array([[1.0 if i == j else R.get((INV.QTL_ID[i], INV.QTL_ID[j]), np.nan) for j in range(n)]
              for i in range(n)])
core = M[np.ix_(INV.cls == "core", INV.cls == "core")]
lr = np.nanmedian(core[~np.eye(len(core), dtype=bool)])
span = (A08[A08.linkage_cluster_ID == "LC029"].Peak_position.agg(["min", "max"]).diff().iloc[-1]) / 1e6
assert round(span, 1) == 37.8

# ------------------------------------------------------------------ layout
FW, FH = 183, 150
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


# ---- a-c: threshold scan
specs = [("A", "QTLs", "Same-trait\nassociation loci", (700, 1100), [700, 800, 900, 1000, 1100]),
         ("B", "unlinked_pairs_in_clusters", "Locus pairs with r² < 0.2\nin one linkage cluster", (0, 160),
          [0, 40, 80, 120, 160]),
         ("C", "largest_cluster", "Loci in the largest\nlinkage cluster", (0, 28), [0, 7, 14, 21, 28])]
for k, (lab, col, ylab, ylim, yt) in enumerate(specs):
    x0 = 14 + k * 61
    ax = mm_ax(x0, 110, 44, 32)
    letter(x0 - 13, 148, lab)
    ax.axvline(0.5, color="#222", lw=0.6, ls=(0, (3, 2)), zorder=0)
    ax.plot(sc.threshold, sc[col], color=C_LINE, lw=1.2, marker="o", ms=3, mec="white", mew=0.4, zorder=3)
    v = sc.set_index("threshold").loc[0.5, col]
    ax.text(0.49, v, f"{v:.0f} ", ha="right", va="bottom", fontsize=5.8, fontweight="bold")
    ax.set_xlim(0.27, 0.83)
    ax.set_xticks([0.3, 0.4, 0.5, 0.6, 0.7, 0.8])
    ax.set_ylim(*ylim)
    ax.set_yticks(yt)
    ax.set_xlabel("Merging threshold (r²)")
    ax.set_ylabel(ylab)

# ---- d: r2 heatmap across the inversion interval
letter(1, 97, "D")
axd = mm_ax(14, 22, 66, 66)
cmap = LinearSegmentedColormap.from_list("r2", ["#FFFFFF", "#F2C9C3", "#D9776B", "#B64342", "#6E1F1C"])
im = axd.imshow(M, cmap=cmap, vmin=0, vmax=1)
labs = [q.replace("GH-A08-", "") for q in INV.QTL_ID]
axd.set_xticks(range(n))
axd.set_yticks(range(n))
axd.set_xticklabels(labs, rotation=90, fontsize=5.6)
axd.set_yticklabels(labs, fontsize=5.6)
for k, kd in enumerate(INV.cls):
    for t in (axd.get_xticklabels()[k], axd.get_yticklabels()[k]):
        t.set_color("#222" if kd == "indep" else COLOF[kd])
        t.set_fontweight("normal" if kd == "indep" else "bold")
idx = [k for k, kd in enumerate(INV.cls) if kd in ("core", "edge")]
s0, e0 = min(idx), max(idx)
axd.add_patch(Rectangle((s0 - 0.5, s0 - 0.5), e0 - s0 + 1, e0 - s0 + 1, fill=False, ec="#222", lw=0.9))
axd.tick_params(length=0)
for s_ in axd.spines.values():
    s_.set_visible(False)
cax = mm_ax(82, 22, 2, 30)
cb = fig.colorbar(im, cax=cax, ticks=[0, 0.5, 1])
cb.outline.set_visible(False)
cb.ax.tick_params(length=0, labelsize=5.6)
cb.set_label("r²", fontsize=6, labelpad=2)

# ---- e: A08 map by trait and merging outcome, with linkage clusters
letter(96, 97, "E")
axe = mm_ax(108, 34, 73, 52)
axt = mm_ax(108, 16, 73, 12)
traits = sorted(A08.Trait.unique(), reverse=True)
ty = {t: i for i, t in enumerate(traits)}
hub = collections.defaultdict(list)
for r in A08[A08.cls == "core"].itertuples():
    hub[r.Peak_position].append(ty[r.Trait])
for x, ys in hub.items():
    if len(ys) > 1:
        axe.plot([x / 1e6] * 2, [min(ys), max(ys)], color=CORE, lw=0.8, alpha=0.6, zorder=1)
for r in A08.itertuples():
    mk = "x" if r.cls == "indep" else "o"
    axe.scatter(r.Peak_position / 1e6, ty[r.Trait], s=14 if mk == "o" else 12, c=COLOF[r.cls], marker=mk,
                edgecolors="white" if mk == "o" else None, linewidths=0.3 if mk == "o" else 0.9, zorder=3)
axe.set_yticks(range(len(traits)))
axe.set_yticklabels(traits, fontsize=5.4)
axe.set_ylim(-0.7, len(traits) - 0.3)
axe.set_xlim(-3, 132)
axe.tick_params(labelbottom=False)
axe.legend(handles=[Line2D([], [], marker="o", ls="", color=CORE, ms=3.5, label="Hub PL031"),
                    Line2D([], [], marker="o", ls="", color=EDGE, ms=3.5, label="LC029, outside the hub"),
                    Line2D([], [], marker="o", ls="", color=LINK, ms=3.5, label="Other linkage clusters"),
                    Line2D([], [], marker="x", ls="", color=INDEP, ms=3.5, mew=0.9, label="Not merged")],
           loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=5.6, handletextpad=0.2, labelspacing=0.3,
           columnspacing=1.2, borderaxespad=0.3)
lc_range = {}
for r in A08[A08.linkage_cluster_ID != "."].itertuples():
    p = r.Peak_position / 1e6
    lo, hi = lc_range.get(r.linkage_cluster_ID, (p, p))
    lc_range[r.linkage_cluster_ID] = (min(lo, p), max(hi, p))
for lc, (s, e) in lc_range.items():
    axt.broken_barh([(s, max(e - s, 0.7))], (0.2, 0.6), facecolors=CORE if lc == "LC029" else LINK, lw=0)
s, e = lc_range["LC029"]
axt.text((s + e) / 2, 0.98, f"LC029, {e - s:.1f} Mb", ha="center", va="bottom", fontsize=5.6)
axt.set_xlim(-3, 132)
axt.set_ylim(0, 1.6)
axt.set_yticks([])
axt.spines[["left", "right", "top"]].set_visible(False)
axt.set_xlabel("A08 position (Mb)")

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
sc.to_csv(os.path.join(SRC, "FigS2a-c_threshold_scan.csv"), index=False)
pd.DataFrame(M, index=INV.QTL_ID, columns=INV.QTL_ID).round(3).to_csv(os.path.join(SRC, "FigS2d_A08_r2.csv"))
A08[["QTL_ID", "Trait", "Peak_position", "linkage_cluster_ID", "pleiotropy_ID", "cls"]].rename(
    columns={"cls": "outcome"}).to_csv(os.path.join(SRC, "FigS2e_A08_QTLs.csv"), index=False)
print(f"fig. S2 written. PL031 median r2 {lr:.2f}; LC029 span {span:.1f} Mb")
