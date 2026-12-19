#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 2. Elite alleles show consistent effects in new field trials of a seed-matched donor panel.

Figure contract
  Core conclusion   Elite alleles of the atlas are available as seed-matched donors, and most keep their
                    favorable direction in field trials not used to build the atlas, more so where the
                    atlas evidence is repeated.
  Archetype         quantitative grid; b is the primary evidence, c and d break it down.
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  QTLs ranked by the number of Elite donors in the 600-accession panel (840 of 872 with a donor,
       median 440, 32 without)
    b  overall directional consistency, all accessions and genotypes not found in the GWAS cohorts
    c  directional consistency per trait (FFBP, one testable QTL, not shown)
    d  directional consistency by atlas evidence class
  Statistics        proportions with exact (Clopper-Pearson) 95% intervals; two-sided exact binomial
                    tests against 50%; Fisher's exact test for single-environment vs stable QTLs.

Data: analysis/17_supplementary_analyses/validation_lmm/perqtl.tsv and summary.txt (mixed model M2: panel kinship and three
principal components; random-SNP baseline matched on frequency and principal-component correlation; 2026-11-24,
replacing the raw-mean test of v6 05_validation) and data/assets/donor_core600_samples_876.tsv (all 600 panel accessions).

Usage: python3 Figure2.py                      figure with panel d as D_STYLE below
       python3 Figure2.py --d-options OUTPNG   sheet comparing the candidate styles of panel d
"""
import matplotlib
matplotlib.use("Agg")
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from scipy import stats
import matplotlib.transforms as mtrans

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 6.5,
    "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "legend.frameon": False,
})

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ASSETS = os.path.join(ROOT, "data", "assets")   # v7 assets: v6 assets with the HZG486 lint index correction
OUT = os.path.join(ROOT, "output", "figures", "Figure2")
SRC = os.path.join(ROOT, "output", "source_data")
os.makedirs(os.path.dirname(OUT), exist_ok=True)
os.makedirs(SRC, exist_ok=True)
D_STYLE = "mosaic"

# shared visual vocabulary with Figure 1
CAT_COL = {"Fiber quality": "#E64B35", "Yield component": "#4DBBD5", "Plant architecture": "#00A087",
           "Disease resistance": "#3C5488", "Growth period": "#F39B7F"}
GROUPS = [("Fiber quality", ["FL", "FS", "FE", "FM", "FU"]), ("Yield component", ["LP", "BW", "BN"]),
          ("Plant architecture", ["PH", "HFFBF"]), ("Growth period", ["FT"]), ("Disease resistance", ["VW"])]
C_MAIN, C_ALT, C_NEUT, C_REF = "#4D4D4D", "#A3A3A3", "#DADADA", "#9A9A9A"
# Harmonized colorblind-safe colors for panels b and d (consistent with Figures 4 and 5)
C_B_ALL, C_B_UNSEEN, C_B_RAND = "#2B5C8F", "#5B9A8B", "#6E7781"
C_D_BG = "#EAECEF"


def prop(k, n):
    ci = stats.binomtest(int(k), int(n)).proportion_ci(method="exact")
    return 100 * k / n, 100 * ci.low, 100 * ci.high


def sci(p):
    m, e = f"{p:.1e}".split("e")
    return m, int(e)


def p_sci(ax, x, y, mant, exp, prefix="P = ", fs=5.3, efs=5.0, ha="center", va="bottom", transform=None, dy=0.0):
    """Write 'P = m × 10^e' with the exponent as its own text of efs pt, so no character is smaller than 5 pt.
    Centered labels are shifted left by half the exponent width; dy moves the label in points."""
    ex = ("\u2212" if exp < 0 else "") + str(abs(int(exp)))
    dx = -0.28 * efs * len(ex) if ha == "center" else 0.0
    tr = mtrans.offset_copy(transform or ax.transData, fig=ax.figure, x=dx, y=dy, units="points")
    t = ax.text(x, y, f"{prefix}{mant} × 10", fontsize=fs, ha=ha, va=va, transform=tr)
    ax.annotate(ex, xy=(1, 0.42), xycoords=t, xytext=(0.3, 0), textcoords="offset points", fontsize=efs,
                ha="left", va="bottom")
    return t


# ------------------------------------------------------------------ data
VAL = os.path.join(ROOT, "analysis", "17_supplementary_analyses", "validation_lmm")
v = pd.read_csv(os.path.join(VAL, "perqtl.tsv"), sep="\t")
v = v[v["M2_consistent"].notna()].copy()
k_all, n_all = int(v["M2_consistent"].sum()), len(v)
u = v[v["M2_unseen_consistent"].notna()]
k_un, n_un = int(u["M2_unseen_consistent"].sum()), len(u)
assert (k_all, n_all, k_un, n_un) == (368, 532, 355, 526)
p_all = stats.binomtest(k_all, n_all).pvalue
p_un = stats.binomtest(k_un, n_un).pvalue
import re
_bl = next(l for l in open(os.path.join(VAL, "summary.txt"), encoding="utf-8") if "matched on freq+PC, M2" in l)
BASE, BASE_LO, BASE_HI = (float(x) for x in re.search(r"random consistent ([\d.]+)% \(95% of draws ([\d.]+)%-([\d.]+)%", _bl).groups())
assert (BASE, BASE_LO, BASE_HI) == (52.4, 48.7, 56.6)

CLASSES = [("≥ 2 cohorts", v["evidence_class"] == "two or more cohorts"),
           ("1 cohort,\n≥ 2 field\nenvironments", v["evidence_class"] == "several environments, one cohort"),
           ("1 field\nenvironment", v["evidence_class"] == "single environment"),
           ("Mean\nphenotype\nonly", v["evidence_class"] == "mean phenotypes only")]
cls_kn = [(int(v.loc[m, "M2_consistent"].sum()), int(m.sum())) for _, m in CLASSES]
assert cls_kn == [(31, 33), (78, 98), (219, 350), (40, 51)]
ks, ns = cls_kn[2]
kst, nst = cls_kn[0][0] + cls_kn[1][0], cls_kn[0][1] + cls_kn[1][1]
p_fisher = stats.fisher_exact([[ks, ns - ks], [kst, nst - kst]])[1]
assert round(p_fisher, 7) == 0.0000096

trait_kn = {t: (int(g["M2_consistent"].sum()), len(g)) for t, g in v.groupby("trait")}
assert trait_kn["FFBP"] == (0, 1)

don = pd.read_csv(os.path.join(ASSETS, "donor_core600_samples_876.tsv"), sep="\t")
atlas = pd.read_csv(os.path.join(ASSETS, "QTL_atlas_v3_typed.tsv"), sep="\t", usecols=["QTL_ID"])
n_elite = don[don["LVL"] == "Elite"].groupby("QTL_ID").size().reindex(atlas["QTL_ID"], fill_value=0)
assert len(n_elite) == 872 and (n_elite > 0).sum() == 840 and n_elite[n_elite > 0].median() == 440

FW, FH = 183, 112


def new_fig(w=FW, h=FH):
    f = plt.figure(figsize=(w / 25.4, h / 25.4))

    def mm_ax(x, y, ww, hh, **kw):
        return f.add_axes([x / w, y / h, ww / w, hh / h], **kw)
    return f, mm_ax


def letter(f, x, y, s, w=FW, h=FH):
    f.text(x / w, y / h, s, fontsize=10, fontweight="bold", va="top", ha="left")


# ------------------------------------------------------------------ panel d candidates
# short class names, matching R2: two or more cohorts / several field environments of one cohort /
# a single field environment / significant only in multi-environment mean phenotypes
D_LABELS = ["Multi-\ncohort", "Multi-\nenvironment", "Single\nenvironment", "Mean\nonly"]
D_COL = ["#1D4E7A", "#3F7CBF", "#D48B4B", "#5B9A8B"]


def fisher_bracket(ax, x0, x1, x2, y, h, fs=5.3):
    """bracket joining classes x0 and x1 (stable), then their midpoint to x2."""
    xm = (x0 + x1) / 2
    ax.plot([x0, x0, x1, x1], [y - h, y, y, y - h], color="#333", lw=0.6, clip_on=False)
    ax.plot([xm, xm, x2, x2], [y, y + h * 1.6, y + h * 1.6, y - h], color="#333", lw=0.6, clip_on=False)
    p_sci(ax, (xm + x2) / 2, y + h * 1.9, *sci(p_fisher), prefix="Fisher's exact P = ", fs=fs)


def d_mosaic(ax):
    """Column width proportional to the number of testable QTLs, height = share consistent."""
    gap, x = 10, 0
    total = sum(n for _, n in cls_kn) + gap * 3
    xs = []
    for i, (k, n) in enumerate(cls_kn):
        m = 100 * k / n
        ax.add_patch(Rectangle((x, 0), n, m, color=D_COL[i], lw=0))
        ax.add_patch(Rectangle((x, m), n, 100 - m, color=C_D_BG, lw=0))
        xs.append(x + n / 2)
        if n >= 90:
            ax.text(x + n / 2, m - 4, f"{m:.1f}%", ha="center", va="top", fontsize=5.6, color="white")
        elif n >= 40:
            ax.text(x + n / 2, m - 4, f"{m:.1f}%", ha="center", va="top", fontsize=5.6, color="white",
                    rotation=90)
        x += n + gap
    ax.axhline(50, color="white", lw=0.6, ls=(0, (3, 2)), zorder=3)
    # labels under the columns; the narrow first column gets a leader line
    lab_x = [xs[0] - 14, xs[1] + 14, xs[2], xs[3]]
    for i, (k, n) in enumerate(cls_kn):
        ax.text(lab_x[i], -5, f"{D_LABELS[i]}\n{k}/{n}", ha="center", va="top", fontsize=5.4, linespacing=1.1,
                clip_on=False)
    ax.text(xs[0], 101, f"{100 * cls_kn[0][0] / cls_kn[0][1]:.1f}%", ha="center", va="bottom", fontsize=5.2)
    ax.set_xlim(0, total)
    ax.set_ylim(0, 100)
    ax.set_xticks([])
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("Directionally consistent loci (%)")
    ax.spines["bottom"].set_visible(False)
    fisher_bracket(ax, xs[0], xs[1], xs[2], 118, 3)


def d_waffle(ax):
    """One square per testable QTL, ten per row, consistent QTLs filled first from the bottom."""
    ncol, gap = 10, 3
    for i, (k, n) in enumerate(cls_kn):
        x0 = i * (ncol + gap)
        for j in range(n):
            r, c = divmod(j, ncol)
            ax.add_patch(Rectangle((x0 + c, r), 0.82, 0.82, color=D_COL[i] if j < k else C_NEUT, lw=0))
        top = int(np.ceil(n / ncol))
        ax.text(x0 + ncol / 2, top + 0.7, f"{100 * k / n:.1f}%", ha="center", va="bottom", fontsize=5.6,
                fontweight="bold", color=D_COL[i] if i < 2 else "#555")
        ax.text(x0 + ncol / 2, -1.2, f"{D_LABELS[i]}\n{k}/{n}", ha="center", va="top", fontsize=5.4,
                linespacing=1.1)
    ax.set_xlim(-0.5, 4 * ncol + 3 * gap)
    ax.set_ylim(0, 37)
    ax.set_aspect("equal", adjustable="box", anchor="S")
    ax.set_axis_off()
    fisher_bracket(ax, ncol / 2, ncol + gap + ncol / 2, 2 * (ncol + gap) + ncol / 2, 39, 1.0)


def d_donut(ax):
    """One ring per class, share consistent as the filled arc, ring area by n."""
    rmax = 0.46
    for i, (k, n) in enumerate(cls_kn):
        m = k / n
        r = 0.14 + (rmax - 0.14) * np.sqrt(n / 350)
        w = min(0.15, r * 0.45)
        ax.pie([m, 1 - m], radius=r, center=(i, 0), startangle=90, counterclock=False,
               colors=[D_COL[i], C_NEUT], wedgeprops=dict(width=w, edgecolor="white", linewidth=0.4))
        ax.text(i, 0, f"{100 * m:.0f}%", ha="center", va="center", fontsize=5.6, fontweight="bold")
        ax.text(i, -0.5, f"{D_LABELS[i]}\n{k}/{n}", ha="center", va="top", fontsize=5.4, linespacing=1.1)
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(-0.95, 0.8)
    ax.set_aspect("equal", adjustable="box", anchor="S")
    ax.set_axis_off()
    fisher_bracket(ax, 0, 1, 2, 0.56, 0.05)


D_DRAW = {"mosaic": d_mosaic, "waffle": d_waffle, "donut": d_donut}

if len(sys.argv) == 3 and sys.argv[1] == "--d-options":
    f, mm_ax = new_fig(183, 66)
    for i, (name, title) in enumerate([("mosaic", "Option 1  mosaic, column width = n"),
                                       ("waffle", "Option 2  one square per QTL"),
                                       ("donut", "Option 3  rings, size by n")]):
        ax = mm_ax(10 + i * 62, 14, 48, 36)
        D_DRAW[name](ax)
        f.text((4 + i * 62) / 183, 64 / 66, title, fontsize=6.5, fontweight="bold", va="top")
    f.savefig(sys.argv[2], dpi=300)
    sys.exit(0)

# ------------------------------------------------------------------ figure
fig, mm_ax = new_fig()
axA = mm_ax(14, 66, 86, 38)
axB = mm_ax(129, 66, 48, 38)
axC = mm_ax(14, 16, 96, 36)
axD = mm_ax(129, 16, 48, 31)
letter(fig, 1, 111, "A")
letter(fig, 114, 111, "B")
letter(fig, 1, 60, "C")
letter(fig, 114, 60, "D")

# ---- a: QTLs ranked by number of Elite donors
ranked = np.sort(n_elite.values)[::-1]
xr = np.arange(1, len(ranked) + 1)
n_pos = int((ranked > 0).sum())
axA.fill_between(xr, ranked, step="mid", color=C_NEUT, lw=0)
axA.plot(xr, ranked, drawstyle="steps-mid", color=C_MAIN, lw=0.7)
axA.axvspan(n_pos + 0.5, len(ranked) + 0.5, color="#F2C4B8", lw=0, zorder=0)
axA.axhline(n_elite[n_elite > 0].median(), color=C_MAIN, lw=0.6, ls=(0, (3, 2)))
axA.text(0.985, 0.97, f"{n_pos} of {len(n_elite)} association loci with ≥ 1 Elite donor", transform=axA.transAxes, fontsize=5.6,
         ha="right", va="top")
axA.annotate(f"{len(ranked) - n_pos} loci\nwithout donor", xy=(len(ranked) - 16, 8), xytext=(800, 220),
             fontsize=5.6, ha="center", va="bottom", color="#B5462F",
             arrowprops=dict(arrowstyle="-", color="#B5462F", lw=0.5))
axA.set_xlim(0, len(ranked) + 1)
axA.set_ylim(0, 620)
axA.set_xticks([1, 200, 400, 600, len(n_elite)])
axA.set_xlabel("Association loci ranked by number of donors")
axA.set_ylabel("Elite donors in the panel")

# ---- b: overall directional consistency
bars = [("All\naccessions", k_all, n_all, p_all, C_B_ALL), ("Accessions\nnot in GWAS\ncohorts", k_un, n_un, p_un, C_B_UNSEEN)]
for i, (lab, k, n, p, col) in enumerate(bars):
    m, lo, hi = prop(k, n)
    axB.bar(i, m, 0.62, color=col)
    axB.errorbar(i, m, yerr=[[m - lo], [hi - m]], color="#222", lw=0.7, capsize=2, capthick=0.7)
    p_sci(axB, i, hi + 2, *sci(p), fs=5.3)
    axB.annotate(f"{k}/{n}", xy=(i, hi + 2), xytext=(0, 6.6), textcoords="offset points", ha="center", va="bottom",
                 fontsize=5.3)
axB.bar(2, BASE, 0.62, color="white", edgecolor=C_B_RAND, lw=0.7, hatch="////")
axB.errorbar(2, BASE, yerr=[[BASE - BASE_LO], [BASE_HI - BASE]], color="#222", lw=0.7, capsize=2, capthick=0.7)
axB.text(2, BASE_HI + 2, f"{BASE:.1f}%", ha="center", va="bottom", fontsize=5.3)
axB.axhline(50, color=C_REF, lw=0.7, ls=(0, (3, 2)), zorder=0)
axB.set_xticks([0, 1, 2])
axB.set_xticklabels([b[0] for b in bars] + ["Random\nSNPs"], fontsize=5.8)
axB.tick_params(axis="x", length=0)
axB.set_xlim(-0.6, 2.6)
axB.set_ylim(0, 115)
axB.set_yticks([0, 25, 50, 75, 100])
axB.set_ylabel("Directionally consistent loci (%)")

# ---- c: per trait
xt, x, xpos, order = axC.get_xaxis_transform(), 0.0, [], []
for g, ts in GROUPS:
    for t in ts:
        order.append(t)
        xpos.append(x)
        x += 1
    x += 0.6
src_c = []
for t, xx in zip(order, xpos):
    k, n = trait_kn[t]
    m, lo, hi = prop(k, n)
    col = next(CAT_COL[g] for g, ts in GROUPS if t in ts)
    axC.bar(xx, m, 0.66, color=col, alpha=1.0 if n >= 10 else 0.45)
    axC.errorbar(xx, m, yerr=[[m - lo], [hi - m]], color="#222", lw=0.6, capsize=1.5, capthick=0.6)
    src_c.append(dict(trait=t, n_tested=n, n_consistent=k, pct=round(m, 1), ci_low=round(lo, 1), ci_high=round(hi, 1),
                      binomial_P=stats.binomtest(k, n).pvalue))
axC.axhline(50, color=C_REF, lw=0.7, ls=(0, (3, 2)), zorder=0)
axC.set_xticks(xpos)
axC.set_xticklabels([f"{t}\n{trait_kn[t][1]}" for t in order], fontsize=5.8, linespacing=1.25)
axC.tick_params(axis="x", length=0)
axC.set_xlim(xpos[0] - 0.7, xpos[-1] + 0.7)
axC.set_ylim(0, 105)
axC.set_yticks([0, 25, 50, 75, 100])
axC.set_ylabel("Directionally consistent loci (%)")
k0 = 0
for g, ts in GROUPS:
    xl, xr_ = xpos[k0] - 0.4, xpos[k0 + len(ts) - 1] + 0.4
    k0 += len(ts)
    axC.plot([xl, xr_], [-0.25, -0.25], transform=xt, color=CAT_COL[g], lw=1.0, clip_on=False)
    axC.text((xl + xr_) / 2, -0.28, g.replace(" ", "\n", 1) if len(ts) < 3 else g, transform=xt, ha="center",
             va="top", fontsize=5.4, linespacing=1.1)

# ---- d: by atlas evidence class
D_DRAW[D_STYLE](axD)
src_d = [dict(evidence_class=lab.replace("\n", " "), n_tested=n, n_consistent=k,
              pct=round(prop(k, n)[0], 1), ci_low=round(prop(k, n)[1], 1), ci_high=round(prop(k, n)[2], 1))
         for (lab, _), (k, n) in zip(CLASSES, cls_kn)]

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
pd.DataFrame({"QTL_ID": n_elite.index, "n_Elite_donors": n_elite.values}).to_csv(
    os.path.join(SRC, "Figure2a_Elite_donors_per_QTL.csv"), index=False)
pd.DataFrame([dict(set=b[0].replace("\n", " "), n_tested=b[2], n_consistent=b[1], pct=round(prop(b[1], b[2])[0], 1),
                   ci_low=round(prop(b[1], b[2])[1], 1), ci_high=round(prop(b[1], b[2])[2], 1), binomial_P=b[3])
              for b in bars] + [dict(set="Random SNPs matched on frequency and principal-component correlation",
                                     n_tested=None, n_consistent=None, pct=BASE, ci_low=BASE_LO, ci_high=BASE_HI,
                                     binomial_P=None)]).to_csv(os.path.join(SRC, "Figure2b_overall.csv"), index=False)
pd.DataFrame(src_c).to_csv(os.path.join(SRC, "Figure2c_per_trait.csv"), index=False)
pd.DataFrame(src_d).to_csv(os.path.join(SRC, "Figure2d_evidence_class.csv"), index=False)
v[["QTL_ID", "trait", "evidence_class", "M2_nElite", "M2_nBad", "M2_delta", "M2_delta_std", "M2_z", "M2_consistent",
   "M2_significant", "M2_unseen_consistent", "M0_delta", "M0_consistent"]].to_csv(os.path.join(SRC, "Figure2_per_QTL.csv"), index=False)

print(f"Figure 2 written (d = {D_STYLE}). overall {k_all}/{n_all}; unseen {k_un}/{n_un}; Fisher P={p_fisher:.2g}",
      file=sys.stderr)
