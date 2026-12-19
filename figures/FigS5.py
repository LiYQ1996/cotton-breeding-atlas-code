#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig. S5. Single-variant and multi-variant colocalization of QTL pairs in hubs.

Figure contract
  Core conclusion   Allowing more than one causal variant per trait keeps most single-variant calls (155 of 179
                    shared or distinct pairs); distinct calls are few and change with the method, so they are not used
                    to type hubs. Multi-environment means make no shared pair distinct.
  Archetype         two call matrices (a, d) around a posterior scatter (b) and a trait-pair summary (c).
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  single-variant (coloc.abf) by multi-variant (coloc.susie) call, the 240 pairs with credible sets for both traits
    b  PP.H4 of the two tests for the same 240 pairs, by Elite-allele direction of the pair
    c  hubs where LP-SI, LP-FM or FM-MAT are antagonistic, outside the A08 inversion, by hub call in each test
    d  single-variant call with the primary phenotype by call with the multi-environment mean phenotype, 337 pairs
  Statistics        counts; agreement = pairs keeping a shared or distinct single-variant call.

Data: data/assets/revision/pairs_coloc.tsv (coloc.abf) and revision/ng_checks/pair_calls_compared.tsv,
pairs_susie_{magic,mzy419,other}.tsv (SuSiE); pair directions and hub calls by the Elite-allele rule from
analysis/11_hub_direction/recompute.py, as in Figure 3c. Base: v6 Code/FigureS7_coloc_breakable.py, whose
separable/locked typing is not used.
"""
import matplotlib
matplotlib.use("Agg")
import collections
import importlib.util
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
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
REV = os.path.join(ROOT, "data", "assets", "revision")
OUT = os.path.join(ROOT, "output", "figures", "FigS5")
SRC = os.path.join(ROOT, "output", "source_data")
C_SYN, C_ANT = "#3775BA", "#B64342"
C_CALL = {"shared": "#4D4D4D", "distinct": "#E8A33D", "unresolved": "#D0D0D0"}

spec = importlib.util.spec_from_file_location(
    "rc", os.path.join(ROOT, "analysis", "11_hub_direction", "recompute.py"))
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)

# ------------------------------------------------------------------ data
INC = {"weak_signal": "inconclusive"}  # one trait without a clear signal; reported as inconclusive
CALLS = ["shared", "distinct", "inconclusive"]
abf = pd.read_csv(os.path.join(REV, "pairs_coloc.tsv"), sep="\t")
cmp_ = pd.read_csv(os.path.join(REV, "ng_checks", "pair_calls_compared.tsv"), sep="\t")
sus = pd.concat([pd.read_csv(os.path.join(REV, "ng_checks", f"pairs_susie_{s}.tsv"), sep="\t")
                 for s in ("magic", "mzy419", "other")])
assert len(abf) == 339 and len(cmp_) == 339 and len(sus) == 337

# a: pairs with a SuSiE call
S = cmp_[cmp_.source == "susie"].copy()
assert len(S) == 240 and (cmp_.source.str.startswith("abf_kept")).sum() == 97
S["single"] = S.abf_call.replace(INC)
S["multi"] = S.final_call.replace(INC)
Ma = np.array([[((S.single == r) & (S.multi == c)).sum() for c in CALLS] for r in CALLS])
inf = cmp_[cmp_.abf_call.isin(["shared", "distinct"]) & (cmp_.source == "susie")]
kept = (inf.abf_call == inf.final_call).sum()
assert (kept, len(inf)) == (155, 179)

# b: posteriors and direction
pdir = {}
res, plabels, hub_ant, focal, coupling = rc.analyse("allele")
for h, a, b, ta, tb, lab in plabels:
    pid = rc.pair_id(h, a, b)
    if pid:
        pdir[pid] = lab
B = S[["pair_id"]].merge(sus[["pair_id", "abf_PP.H4", "max_PP.H4"]], on="pair_id", how="left")
B["direction"] = B.pair_id.map(pdir)
assert B["max_PP.H4"].notna().all() and B.direction.notna().all()

# c: trait pairs at hub level (outside PL031)
TP = [("LP", "SI"), ("FM", "LP"), ("FM", "MAT")]
TPLAB = {("LP", "SI"): "LP–SI", ("FM", "LP"): "LP–FM", ("FM", "MAT"): "FM–MAT"}
tp = collections.defaultdict(lambda: collections.defaultdict(list))
for h, a, b, ta, tb, lab in plabels:
    if lab == "antagonistic" and h != "PL031":
        pid = rc.pair_id(h, a, b)
        if pid:
            tp[tuple(sorted((ta, tb)))][h].append(pid)
C = []
for k in TP:
    for h, ps in sorted(tp[k].items()):
        C.append(dict(trait_pair=TPLAB[k], hub=h, single=rc.hub_class([rc.calls[p]["abf_call"] for p in ps]),
                      multi=rc.hub_class([rc.calls[p]["final_call"] for p in ps])))
C = pd.DataFrame(C)
assert C.groupby("trait_pair").size().to_dict() == {"LP–SI": 12, "LP–FM": 12, "FM–MAT": 16}
assert sorted(C[(C.trait_pair == "LP–FM") & (C.multi == "distinct")].hub) == ["PL068", "PL070"]

# d: primary vs multi-environment mean phenotype, single-variant test
D = abf[abf.call != "not_run"].copy()
D["primary"] = D.call.replace(INC)
D["mean"] = D.mean_call.fillna("not_run").replace(INC).replace({"not_run": "not tested"})
DCOL = CALLS + ["not tested"]
Md = np.array([[((D.primary == r) & (D["mean"] == c)).sum() for c in DCOL] for r in CALLS])
assert len(D) == 337 and Md[0, 1] == 0
n_sh = (abf.call == "shared").sum()
n_p12 = ((abf.call == "shared") & (abf["PP.H4_p12_5e6"] >= 0.8)).sum()
assert (n_sh, n_p12) == (204, 182)

# ------------------------------------------------------------------ layout
FW, FH = 183, 52
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


def call_matrix(ax, M, cols, xlabel, ylabel):
    ax.imshow(M, cmap="Greys", vmin=0, vmax=M.max() * 1.25, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, str(M[i, j]), ha="center", va="center", fontsize=6,
                    color="white" if M[i, j] > M.max() * 0.5 else "#222")
    ax.set_xticks(range(M.shape[1]))
    ax.set_xticklabels([c.capitalize() for c in cols], rotation=90)
    ax.set_yticks(range(M.shape[0]))
    ax.set_yticklabels([c.capitalize() for c in CALLS])
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_xticks(np.arange(-0.5, M.shape[1]), minor=True)
    ax.set_yticks(np.arange(-0.5, M.shape[0]), minor=True)
    ax.grid(which="minor", color="#D0D0D0", lw=0.5)
    ax.tick_params(which="both", length=0)
    for s_ in ax.spines.values():
        s_.set_visible(False)


TOP, Y0 = FH - 1, 12
CELL = 7

# ---- a
letter(1, TOP, "A")
axa = mm_ax(22, Y0 + 32 - 3 * CELL, 3 * CELL, 3 * CELL)
call_matrix(axa, Ma, CALLS, "Multi-variant (SuSiE)", "Single-variant (coloc)")

# ---- b
letter(50, TOP, "B")
axb = mm_ax(60, Y0, 32, 32)
for lab, col, z in (("synergistic", C_SYN, 2), ("antagonistic", C_ANT, 3)):
    g = B[B.direction == lab]
    axb.scatter(g["abf_PP.H4"], g["max_PP.H4"], s=7, color=col, alpha=0.75, lw=0, zorder=z)
for v in (0.8,):
    axb.axvline(v, color="#222", lw=0.5, ls=(0, (3, 2)), zorder=1)
    axb.axhline(v, color="#222", lw=0.5, ls=(0, (3, 2)), zorder=1)
axb.set_xlim(-0.03, 1.03)
axb.set_ylim(-0.03, 1.03)
axb.set_xticks([0, 0.5, 1])
axb.set_yticks([0, 0.5, 1])
axb.set_xlabel("PP.H4, single-variant")
axb.set_ylabel("Largest PP.H4, multi-variant")
nb = B.direction.value_counts()
axb.legend(handles=[Line2D([], [], marker="o", ls="", color=C_ANT, ms=3, label=f"Antagonistic ({nb['antagonistic']})"),
                    Line2D([], [], marker="o", ls="", color=C_SYN, ms=3, label=f"Synergistic ({nb['synergistic']})")],
           loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=5.6, handletextpad=0.1, columnspacing=0.8,
           borderaxespad=0.3)

# ---- c
letter(101, TOP, "C")
axc = mm_ax(110, Y0, 27, 32)
xpos, xt, xl = [], [], []
for g, k in enumerate(TP):
    sub = C[C.trait_pair == TPLAB[k]]
    for o, (col, name) in enumerate((("single", "coloc"), ("multi", "SuSiE"))):
        x = g * 2.6 + o * 1.05
        bottom = 0
        for cl in ("shared", "distinct", "unresolved"):
            v = (sub[col] == cl).sum()
            if v:
                axc.bar(x, v, bottom=bottom, width=0.85, color=C_CALL[cl], lw=0)
                if cl == "distinct":
                    axc.text(x, bottom + v / 2, str(v), ha="center", va="center", fontsize=5.4)
            bottom += v
        xt.append(x)
        xl.append(name)
    axc.annotate(TPLAB[k], xy=(g * 2.6 + 0.525, 0), xycoords=("data", "axes fraction"), xytext=(0, -23),
                 textcoords="offset points", ha="center", va="top", fontsize=6.5)
axc.set_xticks(xt)
axc.set_xticklabels(xl, rotation=90, fontsize=5.6)
axc.tick_params(axis="x", length=0)
axc.set_xlim(-0.7, 2 * 2.6 + 1.75)
axc.set_ylim(0, 16)
axc.set_yticks([0, 4, 8, 12, 16])
axc.set_ylabel("Antagonistic hubs")
axc.legend(handles=[Patch(color=C_CALL[c], label=c.capitalize()) for c in ("shared", "distinct", "unresolved")],
           loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, fontsize=5.6, handlelength=0.9, handleheight=0.8,
           handletextpad=0.3, columnspacing=0.6, borderaxespad=0.3)

# ---- d
letter(143, TOP, "D")
axd = mm_ax(157, Y0 + 32 - 3 * CELL, 4 * CELL - 4, 3 * CELL)
call_matrix(axd, Md, DCOL, "Multi-environment mean", "Primary phenotype")

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
S[["pair_id", "hub", "abf_call", "final_call", "single", "multi"]].to_csv(
    os.path.join(SRC, "FigS5a_pair_calls.csv"), index=False)
B.to_csv(os.path.join(SRC, "FigS5b_posteriors.csv"), index=False)
C.to_csv(os.path.join(SRC, "FigS5c_trait_pair_hubs.csv"), index=False)
D[["pair_id", "hub", "call", "mean_call", "primary", "mean", "PP.H4", "mean_PP.H4", "PP.H4_p12_5e6"]].to_csv(
    os.path.join(SRC, "FigS5d_mean_phenotype.csv"), index=False)
print(f"a kept {kept}/{len(inf)}\n{Ma}\nb {dict(nb)}\nc\n{C.groupby(['trait_pair', 'single', 'multi']).size()}\n"
      f"d\n{Md}\np12: {n_p12}/{n_sh}")
