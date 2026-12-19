#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig. S9. Frequency tests that do not rely on the trajectory clusters, and focal-trait tests.

Figure contract
  Core conclusion   Statements drawn from the clusters hold on the per-QTL frequencies: about one-third of Elite
                    alleles stay below 0.5, frequencies changed most at the Founder transition, and the alleles left
                    behind are concentrated in fiber strength, micronaire, seed index and wilt resistance. At
                    antagonistic hubs lint percentage was not favored, whereas the maturity allele rose more than the
                    micronaire allele.
  Archetype         quantitative grid, two rows of three.
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  fraction of Elite alleles below a threshold in the Modern pool, three QTL sets, bootstrap intervals
    b  mean absolute change per period transition against its expectation under permutation of accessions
    c  fraction below 0.5 in two trait groups under three groupings, bootstrap intervals and permutation P
    d  trajectory clusters by frequency class in the Modern pool
    e  lint percentage focal test: change of the LP allele against the mean change of its antagonistic partners
    f  fiber maturity focal test: change of the maturity allele against that of the micronaire allele
  Statistics        bootstrap 2,000 resamples of accessions within periods; permutation P (2,000 or 10,000);
                    one-sided exact binomial tests.

Data: data/upstream/Table_S21_frequency_without_clusters.xlsx (a-d); data/assets/Figure4_cluster_freq.tsv and the
Elite-allele hub labels of analysis/11_hub_direction/recompute.py (e, f), as in Figure 4d.
"""
import matplotlib
matplotlib.use("Agg")
import collections
import importlib.util
import os

import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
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
OUT = os.path.join(ROOT, "output", "figures", "FigS9")
SRC = os.path.join(ROOT, "output", "source_data")
FCOL = ["Freq_G1_Wild", "Freq_G2_Founder", "Freq_G3_Mainland", "Freq_G4_Xinjiang"]
CLU = [("Inherent backbone", "#16365C"), ("Post-selection fixed", "#3F7CBF"), ("On-selecting", "#93BDE6"),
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
# darker shades for text in the two light cluster colours
TXT = {"#93BDE6": "#4F82B8", "#F2C14E": "#B8860B"}
DARK, MID, LIGHT = "#4D4D4D", "#9E9E9E", "#D9D9D9"

spec = importlib.util.spec_from_file_location(
    "rc", os.path.join(ROOT, "analysis", "11_hub_direction", "recompute.py"))
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)

# ------------------------------------------------------------------ data: Table S21
wb = openpyxl.load_workbook(os.path.join(ROOT, "data", "upstream", "Table_S21_frequency_without_clusters.xlsx"), read_only=True,
                            data_only=True)


def sheet(name, first):
    rows = [r for r in wb[name].iter_rows(values_only=True) if any(v is not None for v in r)]
    i = next(k for k, r in enumerate(rows) if r[0] == first)
    return pd.DataFrame(rows[i + 1:], columns=rows[i])


s21a = sheet("Table S21a", "QTL_set")
s21b = sheet("Table S21b", "statistic").set_index("statistic")
s21d = sheet("Table S21d", "cluster").set_index("cluster")
SETS = [("all QTLs", "All 872 loci", "#222222"),
        ("without the 123 QTLs lacking a ranked favorable homozygote", "Without 123 unranked", "#3C5488"),
        ("without the 138 heterozygous-Elite QTLs", "Without 138 heterozygous", "#8491B4")]
assert s21a[(s21a.QTL_set == "all QTLs") & (s21a.threshold == 0.5)].n_below.iloc[0] == 327
TRANS = [("A to F", "Mean absolute change, G1 to G2"), ("F to I", "Mean absolute change, G2 to G3"),
         ("I to M", "Mean absolute change, G3 to G4")]
assert round(s21b.loc[TRANS[0][1], "excess"], 2) == 0.12
GROUPS = [("Main", "Below 0.5 in G4, FS, FM, SI, and VW", "Below 0.5 in G4, LP and FL",
           "Difference in fraction below 0.5, FS, FM, SI, and VW minus LP and FL"),
          ("With MAT", "Below 0.5 in G4, FS, FM, SI, and VW",
           "Pre-specified grouping with MAT: below 0.5 in G4, LP, MAT, and FL",
           "Pre-specified grouping with MAT: difference in fraction below 0.5, FS, FM, SI, and VW minus LP, MAT, and FL"),
          ("Without\nMAT, FM", "Without MAT and FM: below 0.5 in G4, FS, SI, and VW", "Below 0.5 in G4, LP and FL",
           "Without MAT and FM: difference in fraction below 0.5, FS, SI, and VW minus LP and FL")]
assert (s21b.loc[GROUPS[0][1], "numerator"], s21b.loc[GROUPS[0][2], "numerator"]) == (130, 50)
assert list(s21d.n_QTLs) == [277, 178, 92, 75, 178, 72]

# ------------------------------------------------------------------ data: focal tests
f = pd.read_csv(os.path.join(ASSETS, "Figure4_cluster_freq.tsv"), sep="\t").set_index("QTL_ID")
change = f[FCOL[3]] - f[FCOL[0]]
res, plabels, _hub_ant, focal, _c = rc.analyse("allele")
LP = pd.DataFrame(focal, columns=["hub", "focal", "partners", "win", "partner_traits"])
assert len(LP) == 22 and (LP.win == 1).sum() == 10 and (LP.win != 0).sum() == 21
p_lp = stats.binomtest(10, 21, 0.5, alternative="greater").pvalue
assert round(p_lp, 2) == 0.67
rel = collections.defaultdict(dict)
for h, a, b, ta, tb, lab in plabels:
    k = tuple(sorted((ta, tb)))
    rel[h][k] = rel[h].get(k, False) or lab == "antagonistic"
MAT = []
for h in sorted(h for h, r in rel.items() if r.get(("FM", "MAT"))):
    qm = [q for q in rc.hubs[h] if rc.T[q]["Trait"] == "MAT"]
    qf = [q for q in rc.hubs[h] if rc.T[q]["Trait"] == "FM"]
    MAT.append(dict(hub=h, focal=np.mean([change[q] for q in qm]), partners=np.mean([change[q] for q in qf])))
MAT = pd.DataFrame(MAT)
MAT["win"] = np.where(MAT.focal > MAT.partners, 1, -1)
MAT["equal_and_opposite"] = np.isclose(MAT.focal, -MAT.partners, atol=1e-4)
p_mat = stats.binomtest(int((MAT.win == 1).sum()), len(MAT), 0.5, alternative="greater").pvalue
assert ((MAT.win == 1).sum(), len(MAT), round(p_mat, 3)) == (13, 16, 0.011)
assert MAT.equal_and_opposite.sum() == 10

# ------------------------------------------------------------------ layout
FW, FH = 183, 107
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


R1, R2, H = 66, 11, 34
# ---- a: threshold curves
letter(1, FH - 1, "A")
axa = mm_ax(15, R1, 40, H)
for key, lab, col in SETS:
    g = s21a[s21a.QTL_set == key].sort_values("threshold")
    axa.fill_between(g.threshold, 100 * g["bootstrap_2.5%"], 100 * g["bootstrap_97.5%"], color=col, alpha=0.18, lw=0)
    axa.plot(g.threshold, 100 * g.fraction_below, color=col, lw=0.9, marker="o", ms=2.2, label=lab)
axa.axvline(0.5, color="#222", lw=0.5, ls=(0, (3, 2)), zorder=0)
axa.set_xlim(0.05, 0.95)
axa.set_xticks([0.1, 0.3, 0.5, 0.7, 0.9])
axa.set_ylim(0, 70)
axa.set_yticks([0, 20, 40, 60])
axa.set_xlabel("Frequency threshold, Modern pool")
axa.set_ylabel("Elite alleles below threshold (%)")
axa.legend(loc="upper left", fontsize=5.4, handlelength=1.4, labelspacing=0.25, borderaxespad=0.1)

# ---- b: period transitions
letter(62, FH - 1, "B")
axb = mm_ax(76, R1, 34, H)
xb = np.arange(3)
obs = [s21b.loc[k, "value"] for _, k in TRANS]
exp_ = [s21b.loc[k, "expectation_under_permutation"] for _, k in TRANS]
axb.bar(xb - 0.19, obs, width=0.36, color=DARK, lw=0, label="Observed")
axb.bar(xb + 0.19, exp_, width=0.36, color=LIGHT, lw=0, label="Permuted accessions")
for x, o, e in zip(xb, obs, exp_):
    axb.text(x - 0.19, o + 0.004, f"+{o - e:.2f}", ha="center", va="bottom", fontsize=5.4)
axb.set_xticks(xb)
axb.set_xticklabels([t for t, _ in TRANS])
axb.set_xlim(-0.6, 2.6)
axb.set_ylim(0, 0.2)
axb.set_yticks([0, 0.05, 0.1, 0.15, 0.2])
axb.set_xlabel("Period transition")
axb.set_ylabel("Mean absolute change")
axb.legend(loc="upper right", fontsize=5.4, handlelength=0.9, handleheight=0.8, labelspacing=0.25, borderaxespad=0.1)

# ---- c: trait contrast under three groupings
letter(118, FH - 1, "C")
axc = mm_ax(132, R1, 46, H)
xc = np.arange(3)
for j, (lab, kl, kr, kd) in enumerate(GROUPS):
    for off, key, col in ((-0.19, kl, DARK), (0.19, kr, LIGHT)):
        r = s21b.loc[key]
        v = 100 * r["value"]
        axc.bar(j + off, v, width=0.36, color=col, lw=0)
        axc.errorbar(j + off, v, yerr=[[v - 100 * r["bootstrap_2.5%"]], [100 * r["bootstrap_97.5%"] - v]],
                     color="#222" if col == LIGHT else "#9E9E9E", lw=0.6, capsize=1.2, capthick=0.6)
        axc.text(j + off, 100 * r["bootstrap_97.5%"] + 1.5, f"{int(r['numerator'])}/{int(r['denominator'])}",
                 ha="center", va="bottom", fontsize=5, rotation=90)
    p = s21b.loc[kd, "P_one_sided"]
    axc.text(j, 96, "P < 0.001" if p <= 0.001 else f"P = {p:.3f}", ha="center", va="top", fontsize=5.4)
axc.set_xticks(xc)
axc.set_xticklabels([g[0] for g in GROUPS])
axc.set_xlim(-0.6, 2.6)
axc.set_ylim(0, 100)
axc.set_yticks([0, 25, 50, 75, 100])
axc.set_xlabel("Grouping")
axc.set_ylabel("Elite alleles below 0.5,\nModern pool (%)")
axc.legend(handles=[Patch(color=DARK, label="FS, FM, SI, VW"), Patch(color=LIGHT, label="LP, FL")],
           loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=5.4, handlelength=0.9, handleheight=0.8,
           columnspacing=0.8, borderaxespad=0.3)

# ---- d: clusters by frequency class
letter(1, R2 + H + 7, "D")
axd = mm_ax(34, R2, 30, H)
cls_cols = [("below_0.5", "< 0.5", DARK), ("0.5_to_0.8", "0.5–0.8", MID), ("at_or_above_0.8", "≥ 0.8", LIGHT)]
yd = np.arange(6)
for i, (c, col) in enumerate(CLU):
    left = 0
    n = s21d.loc[c, "n_QTLs"]
    for key, _, cc in cls_cols:
        v = 100 * s21d.loc[c, key] / n
        axd.barh(i, v, left=left, height=0.66, color=cc, lw=0)
        left += v
axd.set_yticks(yd)
axd.set_yticklabels([f"{CLUSTER_DISPLAY[c]} ({s21d.loc[c, 'n_QTLs']})" for c, _ in CLU], fontsize=5.6)
for t, (_, col) in zip(axd.get_yticklabels(), CLU):
    t.set_color(TXT.get(col, col))
axd.set_ylim(5.6, -0.6)
axd.set_xlim(0, 100)
axd.set_xticks([0, 50, 100])
axd.set_xlabel("Association loci (%)")
axd.tick_params(axis="y", length=0)
axd.spines["left"].set_visible(False)
axd.legend(handles=[Patch(color=cc, label=l) for _, l, cc in cls_cols], title="Modern pool", title_fontsize=5.4,
           loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, fontsize=5.4, handlelength=0.9, handleheight=0.8,
           columnspacing=0.6, handletextpad=0.3, borderaxespad=0.3)


def focal_panel(ax, D, xlab, ylab, p, ntxt):
    lim = 0.9
    ax.plot([-lim, lim], [-lim, lim], color="#222", lw=0.5, ls=(0, (3, 2)), zorder=1)
    ax.axhline(0, color="#E2E2E2", lw=0.5, zorder=0)
    ax.axvline(0, color="#E2E2E2", lw=0.5, zorder=0)
    w = D.win == 1
    ax.scatter(D.partners[w], D.focal[w], s=14, color=DARK, lw=0, zorder=3)
    ax.scatter(D.partners[~w], D.focal[~w], s=14, facecolor="white", edgecolor=DARK, lw=0.7, zorder=3)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xticks([-0.8, -0.4, 0, 0.4, 0.8])
    ax.set_yticks([-0.8, -0.4, 0, 0.4, 0.8])
    ax.set_aspect("equal")
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.text(0.97, 0.03, f"{ntxt}\none-sided P = {p:.2g}" if p >= 0.05 else f"{ntxt}\none-sided P = {p:.3f}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.4)


# ---- e, f: focal tests
letter(80, R2 + H + 7, "E")
axe = mm_ax(94, R2, H, H)
focal_panel(axe, LP[LP.win != 0], "Change, antagonistic partners", "Change, lint percentage",
            p_lp, f"{(LP.win == 1).sum()} of {(LP.win != 0).sum()} hubs")
axe.scatter(LP[LP.win == 0].partners, LP[LP.win == 0].focal, s=14, marker="x", color=MID, lw=0.7, zorder=3)
letter(136, R2 + H + 7, "F")
axf = mm_ax(146, R2, H, H)
focal_panel(axf, MAT, "Change, micronaire", "Change, fiber maturity", p_mat,
            f"{(MAT.win == 1).sum()} of {len(MAT)} hubs")
axf.legend(handles=[Line2D([], [], marker="o", ls="", color=DARK, ms=3, label="Focal rose more"),
                    Line2D([], [], marker="o", ls="", mfc="white", mec=DARK, mew=0.7, ms=3, label="Partner rose more")],
           loc="lower left", bbox_to_anchor=(-1.32, 1.0), ncol=2, fontsize=5.4, handletextpad=0.1, columnspacing=0.8,
           borderaxespad=0.3)

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
s21a.to_csv(os.path.join(SRC, "FigS9a_threshold.csv"), index=False)
s21b.loc[[k for _, k in TRANS]].to_csv(os.path.join(SRC, "FigS9b_transitions.csv"))
s21b.loc[list(dict.fromkeys(k for g in GROUPS for k in g[1:]))].to_csv(os.path.join(SRC, "FigS9c_contrast.csv"))
s21d.rename(index=CLUSTER_DISPLAY).to_csv(os.path.join(SRC, "FigS9d_clusters_by_class.csv"))
LP.rename(columns={"focal": "change_LP", "partners": "mean_change_partners"}).to_csv(
    os.path.join(SRC, "FigS9e_LP_focal.csv"), index=False)
MAT.rename(columns={"focal": "change_MAT", "partners": "change_FM"}).to_csv(
    os.path.join(SRC, "FigS9f_MAT_focal.csv"), index=False)
print(f"fig. S9 written. LP 10/21 P={p_lp:.3f}; MAT 13/16 P={p_mat:.4f}; equal and opposite {MAT.equal_and_opposite.sum()}")
