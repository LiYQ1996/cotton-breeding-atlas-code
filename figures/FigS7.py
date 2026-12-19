#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig. S7. The trade-off and reservoir results do not depend on the six traits with intermediate optima.

Figure contract
  Core conclusion   Lower micronaire moves most accessions toward grade A; without micronaire, plant height,
                    flowering time, boll opening time, growth period and height of the first fruiting branch,
                    antagonistic hubs fall from 45 to 21, but most still share a signal, lint percentage stays the
                    most connected trait, coupling still tracks phenotypic correlation, and about one-third of
                    Elite alleles stay in the reservoir.
  Archetype         quantitative grid, five panels.
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  micronaire of the 4,591 accessions of the seven cohorts (mean over environments), grade A band
    b  colocalization class of antagonistic hubs, both tests, with all traits and without the six
    c  antagonistic partner traits of each trait, with all traits and without the six
    d  genetic coupling vs pooled phenotypic correlation without the six (as Figure 3a)
    e  composition of the six trajectory clusters, with all traits and without the six
  Statistics        Spearman correlation (d).

Data: Elite-allele hub labels of analysis/11_hub_direction/recompute.py (analyse with drop = six traits),
data/assets/phenotype (a, d), data/assets/Figure4_cluster_freq.tsv (e).
Analysis outputs: analysis/06_intermediate_optimum_sensitivity (genotype-class labels) and
analysis/11_hub_direction/summary.tsv (Elite-allele labels).
"""
import matplotlib
matplotlib.use("Agg")
import collections
import importlib.util
import itertools
import os
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats
import matplotlib.transforms as mtrans

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 6.5,
    "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.labelpad": 2, "legend.frameon": False,
})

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


HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ASSETS = os.path.join(ROOT, "data", "assets")   # v7 assets: v6 assets with the HZG486 lint index correction
OUT = os.path.join(ROOT, "output", "figures", "FigS7")
SRC = os.path.join(ROOT, "output", "source_data")

spec = importlib.util.spec_from_file_location(
    "rc", os.path.join(ROOT, "analysis", "11_hub_direction", "recompute.py"))
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)
sys.path.insert(0, os.path.join(ROOT, "atlas_construction"))
import contextlib, io  # noqa: E401,E402
with contextlib.redirect_stdout(io.StringIO()):
    import sop_merge as sop  # noqa: E402

SIX = frozenset(rc.SIX)
C_SYN, C_ANT, C_ZERO = "#3775BA", "#B64342", "#A0A0A0"
C_CLS = {"shared": "#4D4D4D", "distinct": "#E8A33D", "unresolved": "#C8C8C8", "inversion": "#7B4FB0"}  # as in figs. S5C, S2 and S6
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
RESERVOIR = {"Inherent antagonistic", "Temporarily forgotten", "Unintentionally given-up"}

# ------------------------------------------------------------------ hub labels, all traits and without the six
runs = {}
for name, drop in (("all", frozenset()), ("without", SIX)):
    res, plabels, hub_ant, _f, coupling = rc.analyse("allele", drop=drop)
    trait_rel = collections.defaultdict(dict)
    ant_pairs = collections.defaultdict(list)
    for h, a, b, ta, tb, lab in plabels:
        k = tuple(sorted((ta, tb)))
        trait_rel[h][k] = trait_rel[h].get(k, False) or lab == "antagonistic"
        if lab == "antagonistic":
            ant_pairs[h].append((a, b))
    cls = {"single": collections.Counter(), "multi": collections.Counter()}
    for h, is_ant in hub_ant.items():
        if not is_ant:
            continue
        if h == "PL031":
            cls["single"]["inversion"] += 1
            cls["multi"]["inversion"] += 1
            continue
        pids = [p for p in (rc.pair_id(h, a, b) for a, b in ant_pairs[h]) if p]
        cls["single"][rc.hub_class([rc.calls[p]["abf_call"] for p in pids])] += 1
        cls["multi"][rc.hub_class([rc.calls[p]["final_call"] for p in pids])] += 1
    partners = collections.defaultdict(set)
    for h, rel in trait_rel.items():
        for (t1, t2), x in rel.items():
            if x:
                partners[t1].add(t2)
                partners[t2].add(t1)
    syn, ant = collections.Counter(), collections.Counter()
    for h, rel in trait_rel.items():
        for k, x in rel.items():
            (ant if x else syn)[k] += 1
    runs[name] = dict(res=res, cls=cls, partners=partners, coupling=coupling, syn=syn, ant=ant)
A, W = runs["all"], runs["without"]
assert (A["res"]["antagonistic_hubs"], W["res"]["antagonistic_hubs"]) == (45, 21)
assert [A["cls"]["single"][k] for k in C_CLS] == [37, 4, 3, 1] and [W["cls"]["single"][k] for k in C_CLS] == [14, 4, 2, 1]
assert [A["cls"]["multi"][k] for k in C_CLS] == [34, 8, 2, 1] and [W["cls"]["multi"][k] for k in C_CLS] == [14, 5, 1, 1]
assert len(A["partners"]["LP"]) == 15 and len(W["partners"]["LP"]) == 12
assert max(len(v) for t, v in W["partners"].items()) == len(W["partners"]["LP"])

# ------------------------------------------------------------------ phenotypes (as Figure 3)
PHE = os.path.join(ASSETS, "phenotype")
COHORT_FILES = {"FL258": "FL_258acc_phenotype.txt", "ZXL267": "ZXL_267acc_phenotype.txt",
                "MZY419": "MZY_419acc_phenotype.txt", "MZY1081": "MZY_1081acc_phenotype.txt",
                "DXM1688": "DXM_1202acc_phenotype.txt", "HZG486": "HZG_486acc_phenotype.txt",
                "MAGIC920": "LYQ_920acc_phenotype.txt"}
AVE = re.compile(r"[_\-](AVE|AVG)$", re.I)
LOWER = {"FM", "FT", "OT", "PP", "PH", "VW", "Salt", "Wilt"}


def lower_better(t):
    return t in LOWER or any(s in t for s in ("_DP", "_DI", "VW_LX", "VW_Vd991"))


def read_table(p):
    enc = "utf-16" if open(p, "rb").read(2) in (b"\xff\xfe", b"\xfe\xff") else "utf-8"
    df = pd.read_csv(p, sep="\t", encoding=enc, na_values=["NA", "", "nan"])
    df.columns = [c.strip() for c in df.columns]
    return df


per_cohort = collections.defaultdict(list)
fm = []
for coh, fn in COHORT_FILES.items():
    df = read_table(os.path.join(PHE, fn))
    # micronaire: mean over all FM columns of each accession (as analysis/06)
    fcols = [c for c in df.columns[1:] if sop.decode_name(c)[0] == "FM"]
    v = df[fcols].apply(pd.to_numeric, errors="coerce").mean(axis=1).dropna()
    fm += [(coh, x) for x in v]
    cols = [c for c in df.columns if AVE.search(c)] or [c for c in df.columns[1:]
                                                        if pd.api.types.is_numeric_dtype(df[c])]
    sub = df[cols].apply(pd.to_numeric, errors="coerce")
    names = []
    for c in cols:
        s = AVE.sub("", c)
        if lower_better(s):
            sub[c] = -sub[c]
        names.append(s)
    sub.columns = names
    for a, b in itertools.combinations(sorted(set(names)), 2):
        pa = sub[[a, b]].dropna()
        if len(pa) < 10 or pa.iloc[:, 0].nunique() < 2 or pa.iloc[:, 1].nunique() < 2:
            continue
        per_cohort[(a, b)].append((stats.pearsonr(pa.iloc[:, 0], pa.iloc[:, 1])[0], len(pa)))
pheno_r = {k: np.tanh(np.average([np.arctanh(np.clip(r, -0.999, 0.999)) for r, n in v], weights=[n - 3 for r, n in v]))
           for k, v in per_cohort.items()}
assert all(abs(round(pheno_r[k], 3) - rc.pheno_r[k]) < 1e-9 for k in rc.pheno_r)
fm = pd.DataFrame(fm, columns=["cohort", "micronaire"])
above = 100 * (fm.micronaire > 4.2).mean()
assert len(fm) == 4591 and round(above, 1) == 83.2
keys = sorted(W["coupling"])
xd = np.array([W["coupling"][k] for k in keys])
yd = np.array([pheno_r[k] for k in keys])
tot = np.array([W["syn"][k] + W["ant"][k] for k in keys])
rho, p_rho = stats.spearmanr(xd, yd)
assert len(keys) == 71

# ------------------------------------------------------------------ reservoir
f = pd.read_csv(os.path.join(ASSETS, "Figure4_cluster_freq.tsv"), sep="\t")
comp = {"all": f.cluster_label.value_counts(), "without": f[~f.Trait.isin(SIX)].cluster_label.value_counts()}
n_all, n_wo = len(f), int((~f.Trait.isin(SIX)).sum())
r_all = sum(comp["all"][c] for c in RESERVOIR)
r_wo = sum(comp["without"][c] for c in RESERVOIR)
assert (r_all, n_all, r_wo, n_wo) == (325, 872, 233, 720)

# ------------------------------------------------------------------ layout
FW, FH = 183, 124
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


# ---- a: micronaire
letter(1, 123, "A")
axa = mm_ax(14, 82, 50, 34)
axa.axvspan(3.7, 4.2, color="#E6E6E6", lw=0, zorder=0)
bins = np.arange(2.5, 6.61, 0.1)
axa.hist(fm.micronaire, bins=bins, color="#4D4D4D", lw=0, zorder=2)
axa.axvline(4.2, color="#222", lw=0.6, ls=(0, (3, 2)), zorder=3)
axa.text(5.15, axa.get_ylim()[1] * 0.92, f"{above:.1f}% above 4.2", ha="left", va="top", fontsize=5.8)
axa.set_xlim(2.5, 6.6)
axa.set_xlabel("Micronaire (mean over environments)")
axa.set_ylabel("Accessions")

# ---- b: colocalization class of antagonistic hubs
letter(80, 123, "B")
axb = mm_ax(122, 84, 56, 30)
rows = [("Single-variant, all traits", A["cls"]["single"]), ("Single-variant, without six", W["cls"]["single"]),
        ("Multi-variant, all traits", A["cls"]["multi"]), ("Multi-variant, without six", W["cls"]["multi"])]
yb = [3.3, 2.3, 1.0, 0.0]
for (lab, c), y in zip(rows, yb):
    left = 0
    for k, col in C_CLS.items():
        if c[k]:
            axb.barh(y, c[k], left=left, height=0.7, color=col, lw=0)
            if c[k] >= 3:
                axb.text(left + c[k] / 2, y, str(c[k]), ha="center", va="center", fontsize=5.6,
                         color="white" if k in ("shared", "distinct") else "#222")
            left += c[k]
    axb.text(left + 0.6, y, str(left), va="center", fontsize=5.6)
axb.set_yticks(yb)
axb.set_yticklabels([r[0] for r in rows])
axb.tick_params(axis="y", length=0)
axb.spines["left"].set_visible(False)
axb.set_xlim(0, 50)
axb.set_xlabel("Antagonistic hubs")
axb.legend(handles=[Patch(color=c, label={"inversion": "A08 inversion"}.get(k, k.capitalize())) for k, c in C_CLS.items()],
           loc="lower left", bbox_to_anchor=(-0.02, 1.02), ncol=4, fontsize=5.6, handlelength=1.0, handleheight=0.8,
           columnspacing=0.9, handletextpad=0.3, borderaxespad=0)

# ---- c: antagonistic partners per trait
letter(1, 66, "C")
axc = mm_ax(14, 12, 34, 50)
traits = sorted(A["partners"], key=lambda t: (len(W["partners"].get(t, ())), len(A["partners"][t])))
yc = np.arange(len(traits))
for y, t in zip(yc, traits):
    a_, w_ = len(A["partners"][t]), len(W["partners"].get(t, ()))
    if t in SIX:
        axc.scatter(a_, y, s=10, facecolor="white", edgecolor="#4D4D4D", lw=0.7, zorder=3)
    else:
        axc.plot([w_, a_], [y, y], color="#BDBDBD", lw=0.8, zorder=1)
        axc.scatter(a_, y, s=10, facecolor="white", edgecolor="#4D4D4D", lw=0.7, zorder=3)
        axc.scatter(w_, y, s=10, color=C_ANT if t == "LP" else "#222", lw=0, zorder=4)
axc.set_yticks(yc)
axc.set_yticklabels(traits, fontsize=5.4)
for lab in axc.get_yticklabels():
    if lab.get_text() == "LP":
        lab.set_color(C_ANT)
        lab.set_fontweight("bold")
    if lab.get_text() in SIX:
        lab.set_fontstyle("italic")
axc.set_ylim(-0.7, len(traits) - 0.3)
axc.set_xlim(-0.5, 16.5)
axc.set_xticks([0, 5, 10, 15])
axc.set_xlabel("Antagonistic partner traits")
axc.legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", mec="#4D4D4D", ms=3.2, label="All traits"),
                    Line2D([], [], marker="o", ls="", color="#222", ms=3.2, label="Without six")],
           loc="lower right", fontsize=5.6, handletextpad=0.2, borderaxespad=0.2)

# ---- d: concordance without the six
letter(58, 66, "D")
axd = mm_ax(70, 12, 44, 46)
col = np.where(xd > 0, C_SYN, np.where(xd < 0, C_ANT, C_ZERO))
axd.axhline(0, color="#DDDDDD", lw=0.5, zorder=0)
axd.axvline(0, color="#DDDDDD", lw=0.5, zorder=0)
axd.scatter(xd, yd, s=6 + 9 * np.sqrt(tot), c=col, alpha=0.75, edgecolor="white", lw=0.4, zorder=3)
m = 10 ** np.floor(np.log10(p_rho))
for i_, txt_ in enumerate((f"Spearman ρ = {rho:.2f}", None, f"n = {len(keys)} trait pairs")):
    if txt_ is None:
        p_sci(axd, 0.03, 0.97, f"{p_rho / m:.1f}", int(np.log10(m)), fs=5.8, efs=5.0, ha="left", va="top",
              transform=axd.transAxes, dy=-7.3 * i_)
    else:
        axd.annotate(txt_, xy=(0.03, 0.97), xycoords="axes fraction", xytext=(0, -7.3 * i_), textcoords="offset points",
                    va="top", ha="left", fontsize=5.8)
axd.set_ylim(-1, 1)
axd.set_xlabel("Genetic coupling")
axd.set_ylabel("Phenotypic correlation")
axd.legend(handles=[Line2D([0], [0], marker="o", ls="", color=C_SYN, markersize=3.5, label="Mostly synergistic"),
                    Line2D([0], [0], marker="o", ls="", color=C_ANT, markersize=3.5, label="Mostly antagonistic"),
                    Line2D([0], [0], marker="o", ls="", color=C_ZERO, markersize=3.5, label="Balanced")],
           loc="lower right", fontsize=5.4, handletextpad=0.2, labelspacing=0.3, borderaxespad=0.2)

# ---- e: cluster composition and reservoir
letter(126, 66, "E")
axe = mm_ax(146, 30, 27, 20)
for y, key, n_, r_ in ((1, "all", n_all, r_all), (0, "without", n_wo, r_wo)):
    left = 0
    for c, colr in CLUSTERS:
        v = 100 * comp[key][c] / n_
        axe.barh(y, v, left=left, height=0.6, color=colr, lw=0)
        left += v
    axe.text(101, y, f"{100 * r_ / n_:.1f}%", va="center", fontsize=5.6)
x0 = 100 * sum(comp["all"][c] for c, _ in CLUSTERS[:3]) / n_all
axe.annotate("", xy=(x0, 1.45), xytext=(100, 1.45), arrowprops=dict(arrowstyle="-", color="#222", lw=0.8))
axe.text((x0 + 100) / 2, 1.55, "Reservoir", ha="center", va="bottom", fontsize=5.8, fontweight="bold")
axe.set_yticks([1, 0])
axe.set_yticklabels([f"All traits ({n_all})", f"Without six ({n_wo})"])
axe.tick_params(axis="y", length=0)
axe.spines["left"].set_visible(False)
axe.set_xlim(0, 100)
axe.set_ylim(-0.5, 1.9)
axe.set_xticks([0, 50, 100])
axe.set_xlabel("Association loci (%)")
axe.legend(handles=[Patch(color=c, label=CLUSTER_DISPLAY[n]) for n, c in CLUSTERS], loc="upper left",
           bbox_to_anchor=(-0.78, -0.72), ncol=2, fontsize=5.4, handlelength=1.0, handleheight=0.8,
           columnspacing=0.8, labelspacing=0.3, borderaxespad=0)

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
fm.to_csv(os.path.join(SRC, "FigS7a_micronaire.csv"), index=False)
pd.DataFrame([dict(test=t, traits=s, **{k: runs[s]["cls"][t][k] for k in C_CLS})
              for t in ("single", "multi") for s in ("all", "without")]).to_csv(
    os.path.join(SRC, "FigS7b_colocalization.csv"), index=False)
pd.DataFrame([dict(trait=t, partners_all=len(A["partners"][t]), partners_without_six=len(W["partners"].get(t, ())),
                   one_of_six=t in SIX) for t in traits]).to_csv(
    os.path.join(SRC, "FigS7c_partners.csv"), index=False)
pd.DataFrame([dict(trait_1=k[0], trait_2=k[1], coupling=W["coupling"][k], pooled_phenotypic_r=pheno_r[k])
              for k in keys]).round(4).to_csv(os.path.join(SRC, "FigS7d_concordance.csv"), index=False)
pd.DataFrame({"all_traits": comp["all"], "without_six": comp["without"]}).rename(index=CLUSTER_DISPLAY).to_csv(
    os.path.join(SRC, "FigS7e_clusters.csv"))
print(f"fig. S7 written. rho {rho:.3f} P {p_rho:.2e} n {len(keys)}; reservoir {r_wo}/{n_wo}", file=sys.stderr)
