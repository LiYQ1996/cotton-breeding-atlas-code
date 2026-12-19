#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig. S1. The seven GWAS cohorts and their phenotypes.

Figure contract
  Core conclusion   The seven cohorts differ widely in size, traits and environments, so each sees part of the
                    atlas; their 523 phenotypes cover 28 traits on comparable scales.
  Archetype         quantitative grid: matrix with aligned bars (a, b), distributions (c), correlation matrix (d).
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  phenotypes (single environments and multi-environment means) per cohort and trait, 523 in total
    b  per cohort: accessions with phenotypes, resequencing data, GWAS detection events
    c  distributions of six core traits per cohort (accession means over environments)
    d  pooled phenotypic correlation among eleven core traits, oriented to the favorable direction
  Statistics        Pearson r within cohorts pooled by Fisher z weighted by n - 3 (d), as Table S12.

Data: analysis/10_phenotype_inventory/environments.tsv (523 phenotypes run by EMMAX), v6 Table S1 (data volume),
data/assets/atlas_v7/detection_events.tsv (2,121 events), data/assets/phenotype (c, d; HZG486 lint index corrected).
Base: v5 Code/FigureS7_data_overview.py and FigureS2_phenotype.py.
"""
import matplotlib
matplotlib.use("Agg")
import collections
import contextlib
import io
import itertools
import os
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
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
OUT = os.path.join(ROOT, "output", "figures", "FigS1")
SRC = os.path.join(ROOT, "output", "source_data")
sys.path.insert(0, os.path.join(ROOT, "atlas_construction"))
with contextlib.redirect_stdout(io.StringIO()):
    import sop_merge as sop  # noqa: E402

# cohorts in order of publication (Table S1); colours as fig. S4
COHORTS = [("FL258", "FL258", "FL_258acc_phenotype.txt", 3.96), ("ZXL267", "ZXL", "ZXL_267acc_phenotype.txt", 6.10),
           ("MZY419", "MZY419", "MZY_419acc_phenotype.txt", 6.35),
           ("MZY1081", "MZY1081", "MZY_1081acc_phenotype.txt", 10.19),
           ("DXM1688", "DXM", "DXM_1202acc_phenotype.txt", 14.26), ("HZG486", "HZG", "HZG_486acc_phenotype.txt", 7.55),
           ("MAGIC920", "MAGIC", "LYQ_920acc_phenotype.txt", 4.40)]
COL = {"MAGIC920": "#D55E00", "DXM1688": "#E69F00", "FL258": "#009E73", "HZG486": "#56B4E9",
       "MZY1081": "#CC79A7", "MZY419": "#8E4F78", "ZXL267": "#0072B2"}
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
CAT_SHORT = {"Fiber quality": "Fiber", "Yield component": "Yield", "Plant architecture": "Arch.",
             "Disease resistance": "Dis.", "Growth period": "Period", "Seed composition": "Seed"}

# ------------------------------------------------------------------ a, b: phenotypes, accessions, data, events
env = pd.read_csv(os.path.join(ROOT, "analysis", "10_phenotype_inventory", "environments.tsv"), sep="\t")
assert len(env) == 523 and env.trait_standard.nunique() == 28
short2full = {s: c for c, s, *_ in COHORTS}
env["cohort"] = env.cohort.map(short2full)
mat = env.groupby(["cohort", "trait_standard"]).size().unstack(fill_value=0)
traits = [t for c in CAT_ORDER for t in sorted(mat.columns, key=lambda x: list(TRAIT_MAP).index(x))
          if TRAIT_MAP[t] == c]
cohorts = [c for c, *_ in COHORTS]
mat = mat.reindex(index=cohorts, columns=traits, fill_value=0)
ev = pd.read_csv(os.path.join(ASSETS, "atlas_v7", "detection_events.tsv"), sep="\t")
assert len(ev) == 2121
events = ev.cohort.map(short2full).value_counts().reindex(cohorts)


def read_table(p):
    enc = "utf-16" if open(p, "rb").read(2) in (b"\xff\xfe", b"\xfe\xff") else "utf-8"
    df = pd.read_csv(p, sep="\t", encoding=enc, na_values=["NA", "", "nan"])
    df.columns = [c.strip() for c in df.columns]
    return df


tables = {c: read_table(os.path.join(ASSETS, "phenotype", fn)) for c, _, fn, _ in COHORTS}
acc = pd.Series({c: len(tables[c]) for c in cohorts})
tb = pd.Series({c: v for c, _, _, v in COHORTS})
assert acc.sum() == 4634 and round(tb.sum(), 2) == 52.81

# ------------------------------------------------------------------ c: distributions of core traits
CORE_C = [("FL", "FL (mm)"), ("FS", "FS (cN/tex)"), ("FM", "FM"), ("FU", "FU (%)"), ("LP", "LP (%)"), ("SI", "SI (g)")]
dist = collections.defaultdict(dict)
for c in cohorts:
    df = tables[c]
    for t, _ in CORE_C:
        cols = [x for x in df.columns[1:] if sop.decode_name(x)[0] == t]
        if not cols:
            continue
        v = df[cols].apply(pd.to_numeric, errors="coerce").mean(axis=1).dropna()
        if t == "LP" and v.median() < 1:  # MAGIC920 records lint percentage as a fraction (Methods)
            v = v * 100
        dist[t][c] = v.values

# ------------------------------------------------------------------ d: pooled phenotypic correlation (as Figure 3)
AVE = re.compile(r"[_\-](AVE|AVG)$", re.I)
LOWER = {"FM", "FT", "OT", "PP", "PH", "VW", "Salt", "Wilt"}
per_cohort = collections.defaultdict(list)
for c in cohorts:
    df = tables[c]
    cols = [x for x in df.columns if AVE.search(x)] or [x for x in df.columns[1:]
                                                        if pd.api.types.is_numeric_dtype(df[x])]
    sub = df[cols].apply(pd.to_numeric, errors="coerce")
    names = []
    for x in cols:
        s = AVE.sub("", x)
        if s in LOWER or any(k in s for k in ("_DP", "_DI", "VW_LX", "VW_Vd991")):
            sub[x] = -sub[x]
        names.append(s)
    sub.columns = names
    for a, b in itertools.combinations(sorted(set(names)), 2):
        pa = sub[[a, b]].dropna()
        if len(pa) < 10 or pa.iloc[:, 0].nunique() < 2 or pa.iloc[:, 1].nunique() < 2:
            continue
        per_cohort[(a, b)].append((stats.pearsonr(pa.iloc[:, 0], pa.iloc[:, 1])[0], len(pa)))
pooled = {k: np.tanh(np.average([np.arctanh(np.clip(r, -0.999, 0.999)) for r, n in v], weights=[n - 3 for r, n in v]))
          for k, v in per_cohort.items()}
CORE_D = ["FL", "FU", "FE", "FS", "FM", "LP", "LI", "SI", "BW", "BN", "PH"]
nD = len(CORE_D)
R = np.full((nD, nD), np.nan)
for i, a in enumerate(CORE_D):
    for j, b in enumerate(CORE_D):
        if i > j:
            R[i, j] = pooled.get(tuple(sorted((a, b))), np.nan)

# ------------------------------------------------------------------ layout
FW, FH = 183, 150
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


# ---- a: phenotype matrix
letter(1, 149, "A")
nT, nC = len(traits), len(cohorts)
axa = mm_ax(18, 100, 100, 34)
cmap = LinearSegmentedColormap.from_list("n", ["#F2F2F2", "#9E9E9E", "#1A1A1A"])
M = mat.values.astype(float)
for i in range(nC):
    for j in range(nT):
        v = M[i, j]
        if v == 0:
            continue
        axa.add_patch(plt.Rectangle((j - 0.45, i - 0.45), 0.9, 0.9, color=cmap(min(v, 20) / 20), lw=0))
        axa.text(j, i, f"{int(v)}", ha="center", va="center", fontsize=5.0, color="white" if v > 9 else "#222")
axa.set_xlim(-0.5, nT - 0.5)
axa.set_ylim(nC - 0.5, -0.5)
axa.set_xticks(range(nT))
axa.set_xticklabels(traits, rotation=90, fontsize=5.4)
axa.set_yticks(range(nC))
axa.set_yticklabels(cohorts, fontsize=5.8)
axa.tick_params(length=0)
for s_ in axa.spines.values():
    s_.set_visible(False)
# class bar above the matrix
j0 = 0
for c in CAT_ORDER:
    k = sum(TRAIT_MAP[t] == c for t in traits)
    if not k:
        continue
    axa.add_patch(plt.Rectangle((j0 - 0.45, -0.95), k - 0.1, 0.32, color=CAT_COL[c], lw=0, clip_on=False))
    axa.text(j0 - 0.45 + (k - 0.1) / 2, -1.05, CAT_SHORT[c], ha="center", va="bottom", fontsize=5.4,
             clip_on=False)
    j0 += k
for i, c in enumerate(cohorts):
    axa.text(nT - 0.2, i, f"{int(M[i].sum())}", ha="left", va="center", fontsize=5.6, fontweight="bold")
axa.text(nT - 0.2, nC - 0.1 + 0.6, f"{int(M.sum())}", ha="left", va="center", fontsize=5.6, fontweight="bold")

# ---- b: per-cohort bars aligned with the matrix rows
letter(124, 149, "B")
for k, (ser, lab, xmax, fmt) in enumerate([(acc, "Accessions", 1400, "{:,.0f}"), (tb, "Data (Tb)", 16, "{:.1f}"),
                                           (events, "Association\nsignals", 1000, "{:,.0f}")]):
    ax = mm_ax(128 + k * 18.5, 100, 12, 34)
    ax.barh(range(nC), ser.reindex(cohorts).values, color=[COL[c] for c in cohorts], height=0.7, lw=0)
    for i, v in enumerate(ser.reindex(cohorts).values):
        ax.text(v + xmax * 0.03, i, fmt.format(v), va="center", fontsize=5.0)
    ax.set_ylim(nC - 0.5, -0.5)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, xmax)
    ax.set_xticks([0, xmax // 2 if xmax > 20 else xmax / 2])
    ax.tick_params(axis="x", labelsize=5.4)
    ax.set_title(lab, fontsize=6, pad=3)

# ---- c: distributions
letter(1, 84, "C")
for k, (t, lab) in enumerate(CORE_C):
    r, cidx = divmod(k, 3)
    ax = mm_ax(14 + cidx * 33, 46 - r * 34, 26, 24)
    cs = [c for c in cohorts if c in dist[t]]
    pos = [cohorts.index(c) for c in cs]
    parts = ax.violinplot([dist[t][c] for c in cs], positions=pos, widths=0.8, showextrema=False)
    for body, c in zip(parts["bodies"], cs):
        body.set_facecolor(COL[c])
        body.set_edgecolor("none")
        body.set_alpha(0.75)
    for i, c in zip(pos, cs):
        q1, med, q3 = np.percentile(dist[t][c], [25, 50, 75])
        ax.plot([i, i], [q1, q3], color="#222", lw=1.2, solid_capstyle="butt")
        ax.scatter([i], [med], s=5, color="white", edgecolor="#222", lw=0.4, zorder=3)
    ax.set_xticks([])
    ax.set_xlim(-0.6, len(cohorts) - 0.4)
    ax.tick_params(axis="y", labelsize=5.4)
    ax.set_title(lab, fontsize=6, pad=2)

fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=COL[c]) for c in cohorts], labels=cohorts,
           loc="upper left", bbox_to_anchor=(12 / FW, 81 / FH), ncol=7, fontsize=5.6, handlelength=1.0,
           handleheight=0.8, columnspacing=0.9, handletextpad=0.3, borderaxespad=0)

# ---- d: correlation matrix
letter(112, 84, "D")
axd = mm_ax(120, 12, 58, 58)
cm = LinearSegmentedColormap.from_list("rb", ["#B64342", "#FFFFFF", "#3775BA"])
im = axd.imshow(np.ma.masked_invalid(R), cmap=cm, vmin=-1, vmax=1)
for i in range(nD):
    for j in range(i):
        v = R[i, j]
        if not np.isnan(v):
            axd.text(j, i, f"{v:.2f}".replace("-", "−"), ha="center", va="center", fontsize=5.0,
                     color="white" if abs(v) > 0.55 else "#222")
axd.set_xticks(range(nD))
axd.set_yticks(range(nD))
axd.set_xticklabels(CORE_D, fontsize=5.6)
axd.set_yticklabels(CORE_D, fontsize=5.6)
axd.tick_params(length=0)
for s_ in axd.spines.values():
    s_.set_visible(False)
cax = mm_ax(152, 62, 24, 2)
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-1, 0, 1])
cb.outline.set_visible(False)
cb.ax.tick_params(length=0, labelsize=5.4)
cb.set_label("Phenotypic correlation", fontsize=5.8, labelpad=1)

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
mat.to_csv(os.path.join(SRC, "FigS1a_phenotypes.csv"))
pd.DataFrame({"accessions_with_phenotypes": acc, "resequencing_Tb": tb, "detection_events": events}).to_csv(
    os.path.join(SRC, "FigS1b_cohorts.csv"))
pd.DataFrame([dict(trait=t, cohort=c, value=x) for t in dist for c in dist[t] for x in dist[t][c]]).round(4).to_csv(
    os.path.join(SRC, "FigS1c_distributions.csv"), index=False)
pd.DataFrame(R, index=CORE_D, columns=CORE_D).round(3).to_csv(os.path.join(SRC, "FigS1d_correlation.csv"))
print("fig. S1 written.", int(M.sum()), "phenotypes;", acc.sum(), "accessions;", events.sum(), "events", file=sys.stderr)
