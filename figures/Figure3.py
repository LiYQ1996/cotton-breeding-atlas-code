#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 3. Most yield-fiber trade-offs center on lint percentage and rest on shared association signals.

Figure contract
  Core conclusion   Genetic coupling within co-localized hubs tracks phenotypic correlation; lint percentage
                    is the hub of the antagonistic network; antagonistic hubs mostly share one association
                    signal, so each hub is treated as one unit; gains in lint percentage at its antagonistic
                    hubs come with linked costs, mainly in seed index and micronaire.
  Archetype         quantitative grid with an asymmetric network panel (b).
  Output            183 mm wide, Python/matplotlib, SVG/PDF/TIFF/PNG, source data per panel.
  Panels
    a  genetic coupling (synergistic minus antagonistic hubs) vs pooled phenotypic correlation, 106 trait pairs
    b  colocalization calls of the 44 antagonistic hubs outside the A08 inversion, single-variant test
       (coloc.abf) by multi-variant test (SuSiE)
    c  trait coupling network: all antagonistic edges, synergistic edges in >= 3 hubs
    d  the 22 hubs where lint percentage opposes another trait: partner traits and their relation to LP
  Statistics        Spearman correlation (a); counts (b to d).
  Labels            Elite-allele rule (analysis/11_hub_direction/recompute.py): a pair is synergistic when
                    both QTLs have the same Elite allele; a heterozygous Elite genotype points to the allele
                    opposite the Bad homozygote.

Data: v6 Code/assets (T1, atlas, revision/ng_checks/pair_calls_compared.tsv, phenotype/) through recompute.py.
Phenotypic correlations are recomputed without rounding, as in v6 Code/FigureS_pheno_genetic_concordance.py.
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
from matplotlib.patches import PathPatch, Wedge
from matplotlib.path import Path
from scipy import stats
import matplotlib.transforms as mtrans

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 6.5,
    "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "legend.frameon": False,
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
OUT = os.path.join(ROOT, "output", "figures", "Figure3")
SRC = os.path.join(ROOT, "output", "source_data")

spec = importlib.util.spec_from_file_location(
    "rc", os.path.join(ROOT, "analysis", "11_hub_direction", "recompute.py"))
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)

C_SYN, C_ANT, C_ZERO = "#3775BA", "#B64342", "#A0A0A0"
CAT_COL = {"Fiber quality": "#E64B35", "Yield component": "#4DBBD5", "Plant architecture": "#00A087",
           "Disease resistance": "#3C5488", "Growth period": "#F39B7F", "Seed composition": "#8491B4"}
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
CAT_ORDER = ["Fiber quality", "Yield component", "Seed composition", "Growth period", "Plant architecture",
             "Disease resistance"]

# ------------------------------------------------------------------ hub labels (Elite-allele rule)
res, plabels, hub_ant, _focal, coupling = rc.analyse("allele")
assert (res["antagonistic_hubs"], res["synergistic_hubs"]) == (45, 58)
assert res["LP_opposed_traits"] == 15 and res["LP_SI_hubs"] == 13 and res["LP_FM_hubs"] == 12
assert res["shared_in_both_tests"] == 34 and res["testable_antagonistic_hubs"] == 44
assert res["LP_antagonistic_hubs"] == 22 and res["LP_antagonistic_hubs_D03"] == 9 and res["FM_MAT_hubs"] == 16

trait_rel = collections.defaultdict(dict)  # hub -> (t1, t2) -> antagonistic?
ant_pairs = collections.defaultdict(list)
for h, a, b, ta, tb, lab in plabels:
    k = tuple(sorted((ta, tb)))
    trait_rel[h][k] = trait_rel[h].get(k, False) or lab == "antagonistic"
    if lab == "antagonistic":
        ant_pairs[h].append((a, b))
syn, ant = collections.Counter(), collections.Counter()
for h, rel in trait_rel.items():
    for k, x in rel.items():
        (ant if x else syn)[k] += 1

# ------------------------------------------------------------------ phenotypic correlations (unrounded)
PHE = os.path.join(ASSETS, "phenotype")
COHORT_FILES = ["FL_258acc_phenotype.txt", "ZXL_267acc_phenotype.txt", "MZY_419acc_phenotype.txt",
                "MZY_1081acc_phenotype.txt", "DXM_1202acc_phenotype.txt", "HZG_486acc_phenotype.txt",
                "LYQ_920acc_phenotype.txt"]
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
for fn in COHORT_FILES:
    df = read_table(os.path.join(PHE, fn))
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
assert all(abs(round(pheno_r[k], 3) - rc.pheno_r[k]) < 1e-9 for k in rc.pheno_r)  # matches Table S12
keys = sorted(coupling)
xa = np.array([coupling[k] for k in keys])
ya = np.array([pheno_r[k] for k in keys])
tot = np.array([syn[k] + ant[k] for k in keys])
rho, p_rho = stats.spearmanr(xa, ya)
assert len(keys) == 106 and round(rho, 3) == 0.603

# ------------------------------------------------------------------ colocalization calls of antagonistic hubs
cross = collections.Counter()
hub_calls = []
for h, is_ant in sorted(hub_ant.items()):
    if not is_ant or h == "PL031":
        continue
    pids = [p for p in (rc.pair_id(h, a, b) for a, b in ant_pairs[h]) if p]
    s = rc.hub_class([rc.calls[p]["abf_call"] for p in pids])
    m = rc.hub_class([rc.calls[p]["final_call"] for p in pids])
    cross[(s, m)] += 1
    hub_calls.append(dict(hub=h, single_variant=s, multi_variant=m))
assert sum(cross.values()) == 44 and cross[("shared", "shared")] == 34

# ------------------------------------------------------------------ LP antagonistic hubs
atlas = pd.read_csv(os.path.join(ASSETS, "QTL_atlas_v3_typed.tsv"), sep="\t", low_memory=False)
hub_chr = atlas[atlas["pleiotropy_ID"].fillna(".") != "."].groupby("pleiotropy_ID").agg(
    chr=("Chr", "first"), pos=("Peak_position", "median"))
lp_hubs = sorted([h for h, rel in trait_rel.items() if any(x and "LP" in k for k, x in rel.items())],
                 key=lambda h: (hub_chr.at[h, "chr"] != "D03", hub_chr.at[h, "chr"], hub_chr.at[h, "pos"]))
assert len(lp_hubs) == 22
lp_rel = {h: {(k[0] if k[1] == "LP" else k[1]): x for k, x in trait_rel[h].items() if "LP" in k} for h in lp_hubs}
partner_count = collections.Counter(t for h in lp_hubs for t, x in lp_rel[h].items() if x)
cols_d = [t for t, _ in partner_count.most_common()]
cols_d += sorted({t for h in lp_hubs for t in lp_rel[h]} - set(cols_d))

# ------------------------------------------------------------------ layout
FW, FH = 183, 160
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def mm_ax(x, y, w, h, **kw):
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH], **kw)


def letter(x, y, s):
    fig.text(x / FW, y / FH, s, fontsize=10, fontweight="bold", va="top", ha="left")


# 2 x 2 grid: top row a (scatter) & b (coloc matrix); bottom row c (coupling network) & d (LP hubs)
axA = mm_ax(22, 95, 62, 56)
axB = mm_ax(116, 98, 56, 50)
axC = mm_ax(4, 6, 86, 74)
axD = mm_ax(109, 13, 72, 57)
letter(1, 159, "A")
letter(94, 159, "B")
letter(1, 83, "C")
letter(92, 83, "D")

# ---- a: concordance
col = np.where(xa > 0, C_SYN, np.where(xa < 0, C_ANT, C_ZERO))
axA.axhline(0, color="#DDDDDD", lw=0.5, zorder=0)
axA.axvline(0, color="#DDDDDD", lw=0.5, zorder=0)
axA.scatter(xa, ya, s=6 + 9 * np.sqrt(tot), c=col, alpha=0.75, edgecolor="white", lw=0.4, zorder=3)
LABELED = {("LP", "SI"), ("FM", "MAT"), ("FL", "FS"), ("FM", "LP"), ("FE", "FL"), ("LI", "LP")}
for k, x, y in zip(keys, xa, ya):
    if k in LABELED:
        axA.annotate(f"{k[0]}–{k[1]}", (x, y), xytext=(3, 3), textcoords="offset points", fontsize=5.3)
m = 10 ** np.floor(np.log10(p_rho))
for i_, txt_ in enumerate((f"Spearman ρ = {rho:.2f}", None, f"n = {len(keys)} trait pairs")):
    if txt_ is None:
        p_sci(axA, 0.03, 0.97, f"{p_rho / m:.1f}", int(np.log10(m)), fs=5.8, efs=5.0, ha="left", va="top",
              transform=axA.transAxes, dy=-7.3 * i_)
    else:
        axA.annotate(txt_, xy=(0.03, 0.97), xycoords="axes fraction", xytext=(0, -7.3 * i_), textcoords="offset points",
                    va="top", ha="left", fontsize=5.8)
axA.set_xlabel("Genetic coupling (synergistic minus antagonistic hubs)")
axA.set_ylabel("Phenotypic correlation (favorable direction)")
axA.set_ylim(-1.0, 1.0)
axA.legend(handles=[Line2D([0], [0], marker="o", ls="", color=C_SYN, markersize=4, label="Mostly synergistic"),
                    Line2D([0], [0], marker="o", ls="", color=C_ANT, markersize=4, label="Mostly antagonistic"),
                    Line2D([0], [0], marker="o", ls="", color=C_ZERO, markersize=4, label="Balanced")],
           loc="lower right", fontsize=5.4, handletextpad=0.2, labelspacing=0.3, borderaxespad=0.2)

# ---- b: colocalization calls
CALLS = ["shared", "distinct", "unresolved"]
M = np.array([[cross[(s, m_)] for m_ in CALLS] for s in CALLS])
axB.imshow(M, cmap="Greys", vmin=0, vmax=M.max() * 1.25, aspect="auto")
for i in range(3):
    for j in range(3):
        axB.text(j, i, str(M[i, j]), ha="center", va="center", fontsize=6.4,
                 color="white" if M[i, j] > M.max() * 0.5 else "#222", fontweight="bold" if i == j == 0 else None)
axB.set_xticks(range(3))
axB.set_xticklabels([c.capitalize() for c in CALLS])
axB.set_yticks(range(3))
axB.set_yticklabels([c.capitalize() for c in CALLS])
axB.set_xlabel("Multi-variant test (SuSiE)")
axB.set_ylabel("Single-variant test (coloc)")
axB.tick_params(length=0)
axB.set_xticks(np.arange(-0.5, 3), minor=True)
axB.set_yticks(np.arange(-0.5, 3), minor=True)
axB.grid(which="minor", color="#D0D0D0", lw=0.5)
axB.tick_params(which="minor", length=0)
for s in axB.spines.values():
    s.set_visible(False)

# ---- c: coupling network
traits = sorted({t for k in list(syn) + list(ant) for t in k},
                key=lambda t: (CAT_ORDER.index(TRAIT_MAP[t]), t))
n_t = len(traits)
gap = 0.35  # radians between classes
cls_counts = collections.Counter(TRAIT_MAP[t] for t in traits)
span = 2 * np.pi - gap * len(cls_counts)
step = span / n_t
ang, a0 = {}, np.pi / 2
cls_span = {}
for c in CAT_ORDER:
    ts = [t for t in traits if TRAIT_MAP[t] == c]
    if not ts:
        continue
    start = a0
    for t in ts:
        ang[t] = a0 - step / 2
        a0 -= step
    cls_span[c] = (a0, start)
    a0 -= gap
R = 1.0
pos = {t: (R * np.cos(ang[t]), R * np.sin(ang[t])) for t in traits}
ant_deg = collections.Counter()  # antagonistic links: partner traits weighted by the hubs they share
for k, v in ant.items():
    ant_deg[k[0]] += v
    ant_deg[k[1]] += v
assert ant_deg.most_common(1)[0] == ("LP", 50)


def edge(ax, a, b, w, c, alpha):
    (x0, y0), (x1, y1) = pos[a], pos[b]
    ctrl = (0.15 * (x0 + x1), 0.15 * (y0 + y1))
    p = Path([(x0, y0), ctrl, (x1, y1)], [Path.MOVETO, Path.CURVE3, Path.CURVE3])
    ax.add_patch(PathPatch(p, fc="none", ec=c, lw=w, alpha=alpha, capstyle="round", zorder=2))


SYN_MIN = 3
for k, v in sorted(syn.items(), key=lambda kv: kv[1]):
    if v >= SYN_MIN:
        edge(axC, k[0], k[1], 0.35 + 0.32 * v, C_SYN, 0.45)
for k, v in sorted(ant.items(), key=lambda kv: kv[1]):
    if v:
        lp = "LP" in k
        edge(axC, k[0], k[1], 0.35 + 0.32 * v, C_ANT, 0.85 if lp else 0.45)
# trait classes: grey arcs just outside the nodes, named directly (no colour, so red stays "antagonistic")
CLS_LAB = {"Fiber quality": "Fiber quality", "Yield component": "Yield component",
           "Seed composition": "Seed\ncomposition", "Growth period": "Growth\nperiod",
           "Plant architecture": "Plant\narchitecture", "Disease resistance": "Disease\nresistance"}
for c, (lo, hi) in cls_span.items():
    axC.add_patch(Wedge((0, 0), 1.145, np.degrees(lo + step * 0.1), np.degrees(hi - step * 0.1), width=0.03,
                        color="#9E9E9E", lw=0))
    mid = (lo + hi) / 2
    longest = max(len(t) for t in traits if TRAIT_MAP[t] == c)
    rr = 1.21 + 0.045 * longest + 0.07
    cx, cy = rr * np.cos(mid), rr * np.sin(mid)
    axC.text(cx, cy, CLS_LAB[c], fontsize=5.3, color="#555555", style="italic", linespacing=1.1,
             ha="left" if np.cos(mid) > 0.25 else ("right" if np.cos(mid) < -0.25 else "center"),
             va="bottom" if np.sin(mid) > 0.25 else ("top" if np.sin(mid) < -0.25 else "center"))
for t in traits:
    x, y = pos[t]
    s = 8 + 2.6 * ant_deg[t]
    axC.scatter(x, y, s=s, color="#4D4D4D" if t != "LP" else C_ANT, edgecolor="white", lw=0.6, zorder=4)
    lx, ly = 1.21 * np.cos(ang[t]), 1.21 * np.sin(ang[t])
    rot = np.degrees(ang[t])
    ha = "left" if np.cos(ang[t]) >= 0 else "right"
    if np.cos(ang[t]) < 0:
        rot += 180
    axC.text(lx, ly, t.replace("_", ":"), fontsize=5.3, rotation=rot, rotation_mode="anchor", ha=ha, va="center",
             fontweight="bold" if t == "LP" else "normal")
axC.set_xlim(-1.62, 1.62)
axC.set_ylim(-1.48, 1.52)
axC.set_aspect("equal")
axC.set_axis_off()
leg_c = [Line2D([0], [0], color=C_ANT, lw=1.6, label="Antagonistic, all pairs"),
         Line2D([0], [0], color=C_SYN, lw=1.6, alpha=0.6, label=f"Synergistic, ≥ {SYN_MIN} hubs"),
         Line2D([0], [0], color="#888", lw=0.67, label="1 hub"),
         Line2D([0], [0], color="#888", lw=0.35 + 0.32 * 10, label="10 hubs")]
axC.legend(handles=leg_c, loc="upper right", bbox_to_anchor=(1.02, 1.03), ncol=2, fontsize=5.1, handlelength=1.4,
           labelspacing=0.35, columnspacing=0.8, borderaxespad=0)

# ---- d: lint percentage antagonistic hubs
for i, h in enumerate(lp_hubs):
    for j, t in enumerate(cols_d):
        if t in lp_rel[h]:
            a_ = lp_rel[h][t]
            axD.scatter(j, i, s=20, marker="o", color=C_ANT if a_ else "white", edgecolor=C_ANT if a_ else C_SYN,
                        lw=0.8, zorder=3)
    axD.axhline(i, color="#F0F0F0", lw=0.5, zorder=0)
axD.set_xticks(range(len(cols_d)))
axD.set_xticklabels([t.replace("_", ":") for t in cols_d], rotation=90, fontsize=5.6)
axD.xaxis.tick_top()
axD.set_yticks(range(len(lp_hubs)))
axD.set_yticklabels([f"{h}  {hub_chr.at[h, 'chr']}" for h in lp_hubs], fontsize=5.3)
axD.set_xlim(-0.6, len(cols_d) - 0.4)
axD.set_ylim(len(lp_hubs) - 0.5, -0.5)
axD.tick_params(length=0)
for s in axD.spines.values():
    s.set_visible(False)
n_d03 = sum(hub_chr.at[h, "chr"] == "D03" for h in lp_hubs)
axD.axhline(n_d03 - 0.5, color="#888", lw=0.6, ls=(0, (2, 2)))
axD.legend(handles=[Line2D([0], [0], marker="o", ls="", markerfacecolor=C_ANT, markeredgecolor=C_ANT, markersize=4,
                           label="Opposes lint percentage"),
                    Line2D([0], [0], marker="o", ls="", markerfacecolor="white", markeredgecolor=C_SYN, markersize=4,
                           label="Same Elite allele as lint percentage")],
           loc="upper left", bbox_to_anchor=(-0.22, -0.005), ncol=2, fontsize=5.4, handletextpad=0.2, columnspacing=1.2)

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
    fig.savefig(f"{OUT}.{ext}", **kw)

# ------------------------------------------------------------------ source data
pd.DataFrame([dict(trait_1=k[0], trait_2=k[1], synergistic_hubs=syn[k], antagonistic_hubs=ant[k],
                   coupling=coupling[k], pooled_phenotypic_r=pheno_r[k]) for k in keys]).to_csv(
    os.path.join(SRC, "Figure3a_concordance.csv"), index=False)
pd.DataFrame(hub_calls).to_csv(os.path.join(SRC, "Figure3b_coloc_calls.csv"), index=False)
pd.DataFrame([dict(trait_1=k[0], trait_2=k[1], synergistic_hubs=syn[k], antagonistic_hubs=ant[k])
              for k in sorted(set(syn) | set(ant))]).to_csv(os.path.join(SRC, "Figure3c_network.csv"), index=False)
pd.DataFrame([dict(hub=h, chromosome=hub_chr.at[h, "chr"], partner_trait=t,
                   relation="antagonistic" if x else "synergistic") for h in lp_hubs for t, x in lp_rel[h].items()]
             ).to_csv(os.path.join(SRC, "Figure3d_LP_hubs.csv"), index=False)

print(f"Figure 3 written. rho={rho:.4f} P={p_rho:.3e} n={len(keys)}; coloc cross {dict(cross)}; "
      f"LP hubs {len(lp_hubs)} (D03 {n_d03}); partners {dict(partner_count)}", file=sys.stderr)
