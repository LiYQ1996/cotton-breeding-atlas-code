#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig. S3. Detection of atlas QTLs across cohorts.

Figure contract
  Core conclusion   Few QTLs are detected by more than one cohort, and those few were mostly already repeated within
                    one cohort; a cohort-specific signal from one field environment is rarely found again elsewhere.
  Archetype         UpSet (a) beside a pairwise matrix (b) and a rate comparison (c).
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  the 37 QTLs detected by two or more cohorts, by combination of cohorts, split by within-cohort repetition
    b  QTLs detected by both cohorts of each pair, with traits measured in both
    c  cohort detection records also detected by another cohort, by support within the detecting cohort
  Statistics        counts and percentages; no test.

Data: analysis/03_cross_cohort_support/qtl_support_classes.tsv and traits_by_cohort.tsv (cross_study_support.py); the
cohort sets agree with the N_cohorts column of data/assets/QTL_atlas_v3_typed.tsv. Base for a: v5 Figure 1b.
"""
import matplotlib
matplotlib.use("Agg")
import collections
import itertools
import os
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch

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
AN = os.path.join(ROOT, "analysis", "03_cross_cohort_support")
OUT = os.path.join(ROOT, "output", "figures", "FigS3")
SRC = os.path.join(ROOT, "output", "source_data")
FULL = {"DXM": "DXM1688", "FL258": "FL258", "HZG": "HZG486", "MAGIC": "MAGIC920", "MZY1081": "MZY1081",
        "MZY419": "MZY419", "ZXL": "ZXL267"}
COL = {"MAGIC920": "#D55E00", "DXM1688": "#E69F00", "FL258": "#009E73", "HZG486": "#56B4E9",
       "MZY1081": "#CC79A7", "MZY419": "#8E4F78", "ZXL267": "#0072B2"}
C_WITHIN, C_ACROSS = "#3C5488", "#E8A33D"
DARK = "#4D4D4D"

# ------------------------------------------------------------------ data
q = pd.read_csv(os.path.join(AN, "qtl_support_classes.tsv"), sep="\t")
assert len(q) == 872
atlas = pd.read_csv(os.path.join(ASSETS, "QTL_atlas_v3_typed.tsv"), sep="\t", low_memory=False)
assert (q.set_index("QTL_ID").n_cohorts == atlas.set_index("QTL_ID").N_cohorts.reindex(q.QTL_ID)).all()

rec = []
for r in q.itertuples():
    for part in r.cohorts.split(";"):
        c, s = part.split(":")
        rec.append(dict(QTL_ID=r.QTL_ID, Trait=r.Trait, cohort=FULL[c],
                        field_envs=int(re.match(r"(\d+)f", s).group(1)), n_cohorts=r.n_cohorts))
rec = pd.DataFrame(rec)
assert len(rec) == 933
q["set"] = q.cohorts.apply(lambda s: frozenset(FULL[p.split(":")[0]] for p in s.split(";")))
multi = q[q.n_cohorts > 1]
assert len(multi) == 37 and (multi.cls == "within_study_replicated").sum() == 30

# a: combinations
combo = (multi.groupby("set").cls.agg(n="size", within=lambda s: (s == "within_study_replicated").sum())
         .reset_index())
combo["k"] = combo.set.apply(len)
combo = combo.sort_values(["n", "k"], ascending=[False, True]).reset_index(drop=True)
size = collections.Counter(c for s in multi.set for c in s)
ORDER = sorted(FULL.values(), key=lambda c: (-size.get(c, 0), c))

# b: pairs
meas = {FULL[r.cohort]: set(r.traits.split(",")) for r in
        pd.read_csv(os.path.join(AN, "traits_by_cohort.tsv"), sep="\t").itertuples()}
pair = {}
for a, b in itertools.combinations(ORDER, 2):
    nq = sum(1 for s in q.set if a in s and b in s)
    pair[(a, b)] = pair[(b, a)] = (nq, len(meas[a] & meas[b]))

# c: records by support within the detecting cohort
MEAN_ONLY = {"DXM1688", "MZY1081"}  # cohorts analysed only as multi-environment means
assert (rec[rec.cohort.isin(MEAN_ONLY)].field_envs == 0).all()
rec["support"] = np.select(
    [rec.field_envs >= 2, rec.field_envs == 1, ~rec.cohort.isin(MEAN_ONLY)],
    ["Two or more field environments", "One field environment", "Means only, other cohorts"],
    "Means only, DXM1688 or MZY1081")
GROUPS = ["Two or more field environments", "One field environment", "Means only, other cohorts",
          "Means only, DXM1688 or MZY1081"]
cc = (rec.assign(other=rec.n_cohorts > 1).groupby("support").other.agg(records="size", also_other="sum")
      .reindex(GROUPS))
cc["pct"] = 100 * cc.also_other / cc.records
assert tuple(cc.loc["One field environment", ["records", "also_other"]]) == (612, 16)
assert cc.records.sum() == 933

# ------------------------------------------------------------------ layout
FW, FH = 183, 84
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


# ---- a: UpSet
letter(1, FH - 1, "A")
ncol, nrow = len(combo), len(ORDER)
MX, MW, MY, RH = 42, 74, 9, 3.6
axm = mm_ax(MX, MY, MW, RH * nrow)
axi = mm_ax(MX, MY + RH * nrow + 2, MW, 44)
axs = mm_ax(9, MY, 16, RH * nrow)
xs = np.arange(ncol)
axi.bar(xs, combo.within, width=0.62, color=C_WITHIN, lw=0)
axi.bar(xs, combo.n - combo.within, bottom=combo.within, width=0.62, color=C_ACROSS, lw=0)
for x, n in zip(xs, combo.n):
    axi.text(x, n + 0.12, str(n), ha="center", va="bottom", fontsize=5.6)
axi.set_xlim(-0.6, ncol - 0.4)
axi.set_ylim(0, 7)
axi.set_yticks(range(0, 8))
axi.set_ylabel("Association loci")
axi.tick_params(axis="x", bottom=False, labelbottom=False)
axi.spines["bottom"].set_visible(False)
axi.legend(handles=[Patch(color=C_WITHIN, label="Also detected in two or more field environments of one cohort"),
                    Patch(color=C_ACROSS, label="Repeated only across cohorts")],
           loc="upper right", fontsize=5.6, handlelength=1.0, handleheight=0.8, handletextpad=0.4,
           labelspacing=0.3, borderaxespad=0)
for yi in range(nrow):
    axm.scatter(xs, [yi] * ncol, s=9, color="#DCDCDC", lw=0, zorder=1)
    if yi % 2 == 0:
        axm.axhspan(yi - 0.5, yi + 0.5, color="#F4F4F4", lw=0, zorder=0)
for x, s in zip(xs, combo.set):
    m = sorted(ORDER.index(c) for c in s)
    axm.plot([x, x], [m[0], m[-1]], color=DARK, lw=0.9, zorder=2)
    axm.scatter([x] * len(m), m, s=9, color=DARK, lw=0, zorder=3)
axm.set_xlim(-0.6, ncol - 0.4)
axm.set_ylim(nrow - 0.5, -0.5)
axm.set_xticks([])
axm.set_yticks(range(nrow))
axm.set_yticklabels(ORDER)
axm.tick_params(length=0, pad=2)
for s_ in axm.spines.values():
    s_.set_visible(False)
sz = [size.get(c, 0) for c in ORDER]
axs.barh(range(nrow), sz, height=0.62, color=[COL[c] for c in ORDER], lw=0)
for yi, v in enumerate(sz):
    axs.text(v + 0.6, yi, str(v), ha="right", va="center", fontsize=5.6)  # x axis is reversed
axs.set_ylim(nrow - 0.5, -0.5)
axs.set_xlim(26, 0)
axs.set_xticks([0, 10, 20])
axs.set_yticks([])
axs.spines["left"].set_visible(False)
axs.set_xlabel("Loci")

# ---- b: cohort pairs
letter(122, FH - 1, "B")
axb = mm_ax(138, 41, 41, 41)
Mq = np.full((nrow, nrow), np.nan)
for i in range(nrow):
    for j in range(i):
        Mq[i, j] = pair[(ORDER[i], ORDER[j])][0]
cmap = LinearSegmentedColormap.from_list("q", ["#FFFFFF", "#C9D3E8", "#7F92C2", "#3C5488"])
axb.imshow(np.ma.masked_invalid(Mq), cmap=cmap, vmin=0, vmax=14)
for i in range(nrow):
    for j in range(i):
        nq, nt = pair[(ORDER[i], ORDER[j])]
        axb.text(j, i - 0.13, str(nq), ha="center", va="center", fontsize=6, fontweight="bold",
                 color="white" if nq >= 10 else "#222")
        axb.text(j, i + 0.24, f"({nt})", ha="center", va="center", fontsize=5,
                 color="white" if nq >= 10 else "#222")
axb.set_xticks(range(nrow - 1))
axb.set_xticklabels(ORDER[:-1], rotation=90)
axb.set_yticks(range(1, nrow))
axb.set_yticklabels(ORDER[1:])
axb.set_xlim(-0.5, nrow - 1.5)
axb.set_ylim(nrow - 0.5, 0.5)
axb.tick_params(length=0, pad=2)
for s_ in axb.spines.values():
    s_.set_visible(False)

# ---- c: records also detected by another cohort
letter(122, 29, "C")
axc = mm_ax(160, 11, 19, 15)
yy = np.arange(len(GROUPS))
axc.barh(yy, cc.pct, height=0.6, color=DARK, lw=0)
for y, (p, a, n) in enumerate(zip(cc.pct, cc.also_other, cc.records)):
    axc.text(p + 1.5, y, f"{a}/{n}", va="center", ha="left", fontsize=5.6)
axc.set_yticks(yy)
axc.set_yticklabels(GROUPS, fontsize=6)
axc.set_ylim(len(GROUPS) - 0.5, -0.5)
axc.set_xlim(0, 80)
axc.set_xticks([0, 20, 40, 60, 80])
axc.set_xlabel("Also detected by\nanother cohort (%)")

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
pd.DataFrame({"cohorts": [" + ".join(c for c in ORDER if c in s) for s in combo.set], "QTLs": combo.n,
              "also_repeated_within_one_cohort": combo.within,
              "repeated_only_across_cohorts": combo.n - combo.within}).to_csv(
    os.path.join(SRC, "FigS3a_intersections.csv"), index=False)
multi[["QTL_ID", "Trait", "n_cohorts", "cohorts", "cls"]].to_csv(
    os.path.join(SRC, "FigS3a_multi_cohort_QTLs.csv"), index=False)
pd.DataFrame([dict(cohort_a=a, cohort_b=b, QTLs_detected_by_both=pair[(a, b)][0], traits_measured_by_both=pair[(a, b)][1])
              for a, b in itertools.combinations(ORDER, 2)]).to_csv(
    os.path.join(SRC, "FigS3b_cohort_pairs.csv"), index=False)
cc.round(1).to_csv(os.path.join(SRC, "FigS3c_records.csv"))
print(combo[["n", "within", "k"]].assign(set=[" + ".join(c for c in ORDER if c in s) for s in combo.set]))
print(cc)
