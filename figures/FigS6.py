#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig. S6. Chromosome D03 carries local linkage blocks, not one locked segment.

Figure contract
  Core conclusion   Within the reported ZM113 inversion on D03, lead-SNP r2 splits into two local blocks and decays
                    within a few megabases, unlike the A08 inversion; D03 is instead a dense region of local
                    clusters that holds 9 of the 22 hubs where lint percentage opposes another trait.
  Archetype         worked example (a, b) above a chromosome map (c).
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  lead-SNP r2 among the 8 D03 QTLs with peaks between 10 and 26 Mb
    b  lead-SNP r2 against distance: A08 cluster LC029 vs the D03 QTLs between 10 and 26 Mb
    c  the 84 D03 QTLs by position and trait: hubs where lint percentage opposes another trait, other hubs,
       QTLs outside hubs; linkage clusters below, loose clusters marked
  Statistics        r2 is the maximum over cohorts with at least 20 accessions genotyped at both SNPs.

Data: data/assets/QTL_atlas_v3_typed.tsv and cluster_833.pairs.tsv; LP-antagonistic hubs from the Elite-allele
labels of analysis/11_hub_direction/recompute.py. Base for a and b: v5 Code/FigureS8_d03_sv.py.
"""
import matplotlib
matplotlib.use("Agg")
import collections
import importlib.util
import itertools
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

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
OUT = os.path.join(ROOT, "output", "figures", "FigS6")
SRC = os.path.join(ROOT, "output", "source_data")
spec = importlib.util.spec_from_file_location(
    "rc", os.path.join(ROOT, "analysis", "11_hub_direction", "recompute.py"))
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)

C_A08, C_D03 = "#B64342", "#7B4FB0"
C_LPHUB, C_HUB, C_NOHUB = "#B64342", "#3775BA", "#9AA0A6"
ZM113 = (12.875082, 23.923701)  # ZM113 inversion on D03 lifted over to TM-1_V2.1_ZJU (Methods)

# ------------------------------------------------------------------ data
atlas = pd.read_csv(os.path.join(ASSETS, "QTL_atlas_v3_typed.tsv"), sep="\t", low_memory=False)
pairs = pd.read_csv(os.path.join(ASSETS, "cluster_833.pairs.tsv"), sep="\t")
R, D = {}, {}
for a, pa, b, pb, r in zip(pairs.QTL_a, pairs.pos_a, pairs.QTL_b, pairs.pos_b, pairs.r2):
    R[(a, b)] = R[(b, a)] = r
    D[(a, b)] = D[(b, a)] = abs(pa - pb) / 1e6
D03 = atlas[atlas.Chr == "D03"].sort_values("Peak_position").reset_index(drop=True)
assert len(D03) == 84
INT = D03[(D03.Peak_position >= 10e6) & (D03.Peak_position <= 26e6)].reset_index(drop=True)
assert list(INT.QTL_ID.str.replace("GH-D03-", "")) == ["SI1", "LP4", "YIELD1", "FL2", "FT1", "LP3", "LI1", "FM1"]
n = len(INT)
M = np.array([[1.0 if i == j else R.get((INT.QTL_ID[i], INT.QTL_ID[j]), np.nan) for j in range(n)]
              for i in range(n)])
A08 = atlas[(atlas.Chr == "A08") & (atlas.linkage_cluster_ID == "LC029")].QTL_ID.tolist()
assert len(A08) == 13


def pair_list(ids):
    out = []
    for a, b in itertools.combinations(ids, 2):
        if (a, b) in R and R[(a, b)] == R[(a, b)]:
            out.append((D[(a, b)], R[(a, b)]))
    return np.array(out)


pa08, pd03 = pair_list(A08), pair_list(INT.QTL_ID.tolist())

res, plabels, hub_ant, _f, _c = rc.analyse("allele")
rel = collections.defaultdict(dict)
for h, a, b, ta, tb, lab in plabels:
    k = tuple(sorted((ta, tb)))
    rel[h][k] = rel[h].get(k, False) or lab == "antagonistic"
lp_hubs = {h for h, r in rel.items() if any(x and "LP" in k for k, x in r.items())}
assert len(lp_hubs) == 22
D03["group"] = ["lp" if h in lp_hubs else ("hub" if h not in (".", "") and pd.notna(h) else "none")
                for h in D03.pleiotropy_ID.fillna(".")]
n_lp_hubs = D03[D03.group == "lp"].pleiotropy_ID.nunique()
assert n_lp_hubs == 9

# ------------------------------------------------------------------ layout
FW, FH = 183, 142
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


# ---- a: heatmap
letter(1, 141, "A")
axa = mm_ax(16, 86, 50, 50)
cmap = LinearSegmentedColormap.from_list("r2", ["#FFFFFF", "#F2C9C3", "#D9776B", "#B64342", "#6E1F1C"])
im = axa.imshow(M, cmap=cmap, vmin=0, vmax=1)
for i in range(n):
    for j in range(n):
        if i != j and not np.isnan(M[i, j]):
            axa.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=5.0,
                     color="white" if M[i, j] > 0.6 else "#222")
labs = list(INT.QTL_ID.str.replace("GH-D03-", ""))
axa.set_xticks(range(n))
axa.set_yticks(range(n))
axa.set_xticklabels(labs, rotation=90, fontsize=5.8)
axa.set_yticklabels(labs, fontsize=5.8)
axa.tick_params(length=0)
for s_ in axa.spines.values():
    s_.set_visible(False)
for lc in ("LC069", "LC070"):
    idx = [k for k, x in enumerate(INT.linkage_cluster_ID) if x == lc]
    s, e = min(idx), max(idx)
    axa.add_patch(Rectangle((s - 0.5, s - 0.5), e - s + 1, e - s + 1, fill=False, ec="#222", lw=0.9))
cax = mm_ax(70, 86, 2, 26)
cb = fig.colorbar(im, cax=cax, ticks=[0, 0.5, 1])
cb.outline.set_visible(False)
cb.ax.tick_params(length=0, labelsize=5.6)
cb.set_label("r²", fontsize=6, labelpad=2)

# ---- b: r2 against distance
letter(84, 141, "B")
axb = mm_ax(98, 88, 80, 48)
axb.axhline(0.8, color="#222", lw=0.6, ls=(0, (3, 2)), zorder=1)
axb.scatter(pa08[:, 0], pa08[:, 1], s=9, color=C_A08, alpha=0.6, lw=0, zorder=3,
            label=f"A08, cluster LC029 ({len(pa08)} pairs)")
axb.scatter(pd03[:, 0], pd03[:, 1], s=11, color=C_D03, marker="s", alpha=0.75, lw=0, zorder=4,
            label=f"D03, 10 to 26 Mb ({len(pd03)} pairs)")
axb.set_xlim(-1, 40)
axb.set_ylim(-0.03, 1.05)
axb.set_xlabel("Distance between lead SNPs (Mb)")
axb.set_ylabel("Lead-SNP r²")
axb.legend(loc="center right", bbox_to_anchor=(1.0, 0.3), fontsize=5.8, handletextpad=0.2, borderaxespad=0.2)

# ---- c: D03 map
letter(1, 72, "C")
axc = mm_ax(18, 24, 162, 40)
axt = mm_ax(18, 10, 162, 8)
traits = sorted(D03.Trait.unique(), key=lambda t: (-(D03.Trait == t).sum(), t))[::-1]
ty = {t: i for i, t in enumerate(traits)}
for ax in (axc, axt):
    ax.axvspan(*ZM113, color="#EFEFEF", lw=0, zorder=0)
STY = {"lp": (C_LPHUB, "o", "Hub where LP opposes another trait"), "hub": (C_HUB, "o", "Other hub"),
       "none": (C_NOHUB, "x", "Not in a hub")}
for g, (col, mk, lab) in STY.items():
    sub = D03[D03.group == g]
    axc.scatter(sub.Peak_position / 1e6, [ty[t] for t in sub.Trait], s=10 if mk == "o" else 9, c=col, marker=mk,
                lw=0.3 if mk == "o" else 0.8, edgecolors="white" if mk == "o" else None, zorder=3, label=lab)
axc.set_yticks(range(len(traits)))
axc.set_yticklabels(traits, fontsize=5.2)
axc.set_ylim(-0.7, len(traits) - 0.3)
axc.set_xlim(-0.5, 52)
axc.tick_params(labelbottom=False)

tight = D03.groupby("linkage_cluster_ID").linkage_tight.first()
for lc, g in D03[D03.linkage_cluster_ID != "."].groupby("linkage_cluster_ID"):
    s, e = g.Peak_position.min() / 1e6, g.Peak_position.max() / 1e6
    loose = tight.get(lc) == "loose"
    axt.broken_barh([(s, max(e - s, 0.25))], (0.2, 0.6), facecolors="white" if loose else C_D03,
                    edgecolors=C_D03, lw=0.6, hatch="////" if loose else None)
axt.set_xlim(-0.5, 52)
axt.set_ylim(0, 1)
axt.set_yticks([])
axt.spines[["left", "right", "top"]].set_visible(False)
axt.set_xlabel("D03 position (Mb)")
hs, ls = axc.get_legend_handles_labels()
hs += [Patch(facecolor=C_D03, edgecolor=C_D03), Patch(facecolor="white", edgecolor=C_D03, hatch="////")]
ls += ["Linkage cluster", "Loose linkage cluster"]
axc.legend(hs, ls, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=5, fontsize=5.8, handletextpad=0.3,
           columnspacing=1.4, handlelength=1.4, handleheight=0.8, borderaxespad=0.2)

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
pd.DataFrame(M, index=INT.QTL_ID, columns=INT.QTL_ID).round(3).to_csv(os.path.join(SRC, "FigS6a_D03_r2.csv"))
pd.DataFrame([dict(region=r, distance_Mb=d, r2=v) for r, arr in (("A08 LC029", pa08), ("D03 10-26 Mb", pd03))
              for d, v in arr]).round(4).to_csv(os.path.join(SRC, "FigS6b_r2_distance.csv"), index=False)
D03[["QTL_ID", "Trait", "Peak_position", "linkage_cluster_ID", "linkage_tight", "pleiotropy_ID", "group"]].to_csv(
    os.path.join(SRC, "FigS6c_D03_QTLs.csv"), index=False)
print(f"fig. S6 written. A08 pairs {len(pa08)}, D03 pairs {len(pd03)}; D03 LP hubs {n_lp_hubs}; "
      f"loose clusters {sorted(tight[tight == 'loose'].index)}", file=sys.stderr)
