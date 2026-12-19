#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 1. Seven re-analyzed cohorts and the LD-merged 872-QTL atlas.

  A  field-trial sites of the seven cohorts
  B  lead-SNP r2 of cross-trait QTL pairs joined by physical
     interval overlap versus pairs within atlas hubs
  C  the 872 QTLs on 26 chromosomes, by trait class
  D  coverage of the atlas by the best k cohorts
  E  QTLs detected by each cohort, alone or also by another

Panels b, d and e read the outputs of analysis/02_merge_rule_comparison and analysis/05_single_cohort_coverage.
"""
import matplotlib
matplotlib.use("Agg")
import csv
import itertools
import json
import math
import os
import sys

import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon as MplPoly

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
A02 = os.path.join(ROOT, "analysis", "02_merge_rule_comparison")
A03 = os.path.join(ROOT, "analysis", "03_cross_cohort_support")
A05 = os.path.join(ROOT, "analysis", "05_single_cohort_coverage")
OUT_DIR = os.path.join(ROOT, "output", "figures")
SRC_DIR = os.path.join(ROOT, "output", "source_data")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(SRC_DIR, exist_ok=True)
OUT = os.path.join(OUT_DIR, "Figure1")


def panel_label(ax, lab, x=-0.08, y=1.0):
    ax.text(x, y, lab, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="bottom")


COH_DISP = {"DXM": "DXM1688", "FL258": "FL258", "HZG": "HZG486", "MAGIC": "MAGIC920",
            "MZY1081": "MZY1081", "MZY419": "MZY419", "ZXL": "ZXL267"}

# ------------------------------------------------------------------ data: atlas
atlas = pd.read_csv(os.path.join(ASSETS, "QTL_atlas_v3_typed.tsv"), sep="\t", low_memory=False)
assert len(atlas) == 872 and atlas["Trait"].nunique() == 28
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
atlas["Category"] = atlas["Trait"].map(TRAIT_MAP)
assert atlas["Category"].notna().all()
cat_n = atlas["Category"].value_counts()
assert cat_n["Fiber quality"] == 470 and cat_n["Yield component"] == 251
atlas["Pos_Mb"] = pd.to_numeric(atlas["Peak_position"]) / 1e6
atlas["Start_Mb"] = pd.to_numeric(atlas["Start_clump_orig"], errors="coerce").fillna(atlas["Peak_position"]) / 1e6
atlas["End_Mb"] = pd.to_numeric(atlas["End_clump_orig"], errors="coerce").fillna(atlas["Peak_position"]) / 1e6
CASES = {"GH-D11-FL9": "GhKRP6", "GH-A07-SI2": "GhNF-YB3"}
for q in CASES:
    assert q in set(atlas["QTL_ID"]), q

# ------------------------------------------------------------------ data: panel B (r2 of joined pairs)
# Pairs joined by interval overlap: the de-duplicated union of cross-trait atlas-QTL pairs within each
# physical hub (analysis 02, rule P1). Reproduces 5,536 pairs, 5,511 with r2, 78.3% below 0.2.
aidx = atlas.set_index("QTL_ID")
pr = pd.read_csv(os.path.join(ASSETS, "cluster_833.pairs.tsv"), sep="\t")
R2 = {frozenset((a, b)): r for a, b, r in zip(pr["QTL_a"], pr["QTL_b"], pr["r2"])}


def lead_r2(a, b):
    if aidx.at[a, "Peak_variant"] == aidx.at[b, "Peak_variant"]:
        return 1.0
    return R2.get(frozenset((a, b)), np.nan)


hd = pd.read_csv(os.path.join(A02, "hub_detail.tsv"), sep="\t")
phys = set()
for s in hd.loc[hd["rule"] == "P1_interval_overlap", "atlas_QTLs"].dropna():
    for a, b in itertools.combinations(sorted(s.split(";")), 2):
        if aidx.at[a, "Trait"] != aidx.at[b, "Trait"]:
            phys.add(frozenset((a, b)))
hub_pairs = set()
for _, g in atlas[atlas["pleiotropy_ID"].fillna(".") != "."].groupby("pleiotropy_ID"):
    for a, b in itertools.combinations(sorted(g["QTL_ID"]), 2):
        if aidx.at[a, "Trait"] != aidx.at[b, "Trait"]:
            hub_pairs.add(frozenset((a, b)))
r_phys = np.array([lead_r2(*sorted(p)) for p in phys])
r_hub = np.array([lead_r2(*sorted(p)) for p in hub_pairs])
r_phys_m = r_phys[~np.isnan(r_phys)]
assert len(phys) == 5536 and len(r_phys_m) == 5511 and (r_phys_m < 0.2).sum() == 4314
assert len(hub_pairs) == 405 and not np.isnan(r_hub).any()
frac_phys_low = (r_phys_m < 0.2).mean()

# ------------------------------------------------------------------ data: panel D (coverage)
rows = list(csv.DictReader(open(os.path.join(A03, "qtl_support_classes.tsv")), delimiter="\t"))
det = {r["QTL_ID"]: {x.split(":")[0] for x in r["cohorts"].split(";")} for r in rows}
qtrait = {r["QTL_ID"]: r["Trait"] for r in rows}
measured = {r["cohort"]: set(r["traits"].split(","))
            for r in csv.DictReader(open(os.path.join(A03, "traits_by_cohort.tsv")), delimiter="\t")}
cohorts = sorted(measured)


def cover(subset, pool):
    s = set(subset)
    return sum(1 for q in pool if det[q] & s)


ks = list(range(1, 8))
cov_all = [max(cover(c, det) for c in itertools.combinations(cohorts, k)) / len(det) * 100 for k in ks]
by_trait = {}
for q, t in qtrait.items():
    by_trait.setdefault(t, []).append(q)
pool_traits = {t: qs for t, qs in by_trait.items() if sum(t in measured[c] for c in cohorts) >= 2}
n_pool = sum(len(qs) for qs in pool_traits.values())
cov_trait = []
for k in ks:
    n = 0
    for t, qs in pool_traits.items():
        st = [c for c in cohorts if t in measured[c]]
        n += max(cover(c, qs) for c in itertools.combinations(st, min(k, len(st))))
    cov_trait.append(n / n_pool * 100)
assert round(cov_all[0], 1) == 38.3 and round(cov_all[1], 1) == 67.7
assert round(cov_trait[0], 1) == 43.5 and round(cov_trait[1], 1) == 73.5
per = pd.read_csv(os.path.join(A05, "per_study.tsv"), sep="\t").sort_values("QTL_detected")

# ------------------------------------------------------------------ data: panel A (sites, v5)
ECO_COL = {"Northwest": "#E28E2C", "Yellow River": "#7BAA5B", "Yangtze River": "#5B8FD6", "Hainan": "#8E6BB5"}
SITES = [
    ("DXM1688", "Shihezi", 86.16, 44.40, "Northwest"), ("DXM1688", "Kuche", 83.22, 41.82, "Northwest"),
    ("DXM1688", "Alaer", 81.33, 40.61, "Northwest"), ("DXM1688", "Shijiazhuang", 114.32, 38.22, "Yellow River"),
    ("DXM1688", "Anyang", 114.50, 36.07, "Yellow River"), ("DXM1688", "Yancheng", 120.46, 33.34, "Yangtze River"),
    ("DXM1688", "Changsha", 113.42, 28.38, "Yangtze River"),
    ("MZY419", "Cangzhou", 116.84, 38.30, "Yellow River"), ("MZY419", "Anyang", 114.50, 36.07, "Yellow River"),
    ("MZY419", "Yancheng", 120.46, 33.34, "Yangtze River"), ("MZY419", "Jingzhou", 112.24, 30.35, "Yangtze River"),
    ("MZY419", "Dunhuang", 94.66, 40.14, "Northwest"), ("MZY419", "Alaer", 81.33, 40.61, "Northwest"),
    ("MZY1081", "Hainan nursery", 109.50, 18.30, "Hainan"), ("MZY1081", "Qingxian", 116.80, 38.58, "Yellow River"),
    ("HZG486", "Korla", 86.15, 41.76, "Northwest"), ("HZG486", "Shihezi", 86.04, 44.30, "Northwest"),
    ("MAGIC920", "Dangtu", 118.50, 31.57, "Yangtze River"), ("MAGIC920", "Tiemenguan", 85.67, 41.83, "Northwest"),
    ("MAGIC920", "Kuitun", 84.90, 44.43, "Northwest"),
    ("FL258", "Anyang", 114.50, 36.07, "Yellow River"), ("FL258", "Kuche", 83.22, 41.82, "Northwest"),
    ("FL258", "Nanjing", 118.80, 32.06, "Yangtze River"),
    ("ZXL267", "Shihezi", 86.04, 44.30, "Northwest"), ("ZXL267", "Yuanyang", 113.94, 35.05, "Yellow River"),
    ("ZXL267", "Huanggang", 114.87, 30.45, "Yangtze River"),
]
geo = json.load(open(os.path.join(ASSETS, "china_provinces.geojson")))


def geo_patches():
    P, L = [], []
    for f in geo["features"]:
        g = f["geometry"]
        if not g:
            continue
        if g["type"] in ("Polygon", "MultiPolygon"):
            for poly in (g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]):
                P.append(MplPoly(np.array(poly[0]), closed=True))
        elif g["type"] in ("LineString", "MultiLineString"):
            L.extend(g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]])
    return P, L


# ------------------------------------------------------------------ layout (183 mm wide after tight cropping)
fig = plt.figure(figsize=(7.2, 8.9))
outer = fig.add_gridspec(3, 1, height_ratios=[3.1, 3.35, 1.75], hspace=0.31, left=0.114, right=0.99)
g0 = outer[0].subgridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.24)
axA = fig.add_subplot(g0[0])
axB = fig.add_subplot(g0[1])
g1 = outer[1].subgridspec(2, 1, hspace=0.38)
ax_at = fig.add_subplot(g1[0])
ax_dt = fig.add_subplot(g1[1])
g2 = outer[2].subgridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.45)
axD1 = fig.add_subplot(g2[0])
axD2 = fig.add_subplot(g2[1])

# ---- A: map ----
P, LINES = geo_patches()
axA.add_collection(PatchCollection(P, facecolor="#F2F2F2", edgecolor="#9AA0A6", linewidths=0.25, zorder=1))
agg = {}
for coh, name, lon, lat, eco in SITES:
    a = agg.setdefault(name, {"c": set(), "eco": eco, "lon": lon, "lat": lat})
    a["c"].add(coh)
# site labels placed by hand (lon, lat of the label, alignment, leader line); automatic placement put several
# labels on the wrong dots where sites lie close together
LABEL_POS = {
    "Kuitun": (83.6, 46.6, "right", True), "Shihezi": (87.6, 46.4, "left", True),
    "Kuche": (81.6, 43.6, "right", True), "Alaer": (80.2, 38.8, "right", True),
    "Korla": (87.7, 42.6, "left", True), "Tiemenguan": (86.3, 38.7, "left", True),
    "Dunhuang": (96.0, 40.1, "left", False),
    "Shijiazhuang": (112.9, 39.9, "right", True), "Qingxian": (117.9, 40.7, "left", True),
    "Cangzhou": (118.3, 38.3, "left", False), "Anyang": (112.7, 36.4, "right", False),
    "Yuanyang": (112.6, 34.3, "right", True),
    "Yancheng": (121.9, 34.4, "left", False), "Nanjing": (121.0, 32.7, "left", True),
    "Dangtu": (121.0, 31.0, "left", True), "Huanggang": (115.9, 29.1, "left", True),
    "Jingzhou": (110.9, 30.35, "right", False), "Changsha": (113.42, 26.6, "center", False),
    "Hainan nursery": (111.1, 18.6, "left", False),   # clear of the South China Sea inset
}
for name, a in agg.items():
    axA.scatter(a["lon"], a["lat"], s=8 + len(a["c"]) * 14, c=ECO_COL[a["eco"]], edgecolor="white",
                linewidth=0.4, alpha=0.95, zorder=3)
    lx, ly, ha, leader = LABEL_POS[name]
    axA.annotate(name, xy=(a["lon"], a["lat"]), xytext=(lx, ly), fontsize=5.0, color="#222", zorder=5, ha=ha,
                 va="center", arrowprops=dict(arrowstyle="-", color="#999", lw=0.3, shrinkA=0.5, shrinkB=2.5)
                 if leader else None)
axA.set_aspect(1 / math.cos(math.radians(35)))
axA.set_xlim(73, 136)
axA.set_ylim(14.5, 54)
axA.set_xlabel("Longitude (°E)")
axA.set_ylabel("Latitude (°N)")
eco_h = [Line2D([0], [0], marker="o", color="w", label=k, markerfacecolor=v, markersize=4.5) for k, v in ECO_COL.items()]
size_h = [Line2D([0], [0], marker="o", color="w", label=str(n), markerfacecolor="#BBBBBB",
                 markersize=math.sqrt(8 + n * 14)) for n in (1, 2, 3)]
leg1 = axA.legend(handles=eco_h, title="Region", loc="lower left", fontsize=5, title_fontsize=5.3,
                  frameon=True, framealpha=0.92, edgecolor="#ccc", borderpad=0.4, handletextpad=0.2,
                  bbox_to_anchor=(0.0, 0.0))
leg1._legend_box.align = "left"
axA.add_artist(leg1)
leg2 = axA.legend(handles=size_h, title="Cohorts", loc="lower left", fontsize=5, title_fontsize=5.3,
                  frameon=False, ncol=3, handletextpad=0.2, columnspacing=0.8, borderpad=0.2,
                  bbox_to_anchor=(0.30, 0.0))   # in the sea area south of Yunnan, outside the land
leg2._legend_box.align = "left"
axn = axA.inset_axes([0.83, 0.0, 0.17, 0.27])
axn.add_collection(PatchCollection(P, facecolor="#F2F2F2", edgecolor="#9AA0A6", linewidths=0.2, zorder=1))
for ln in LINES:
    ln = np.array(ln)
    axn.plot(ln[:, 0], ln[:, 1], color="#555", lw=0.6, zorder=2)
axn.set_aspect(1 / math.cos(math.radians(15)))
axn.set_xlim(105, 123)
axn.set_ylim(3, 24)
axn.set_xticks([])
axn.set_yticks([])
for s in axn.spines.values():
    s.set_visible(True)
    s.set_linewidth(0.5)
    s.set_color("#777")
panel_label(axA, "A", x=-0.14, y=1.0)

# ---- B: r2 of joined cross-trait pairs ----
bins = np.linspace(0, 1, 21)
w = 0.05
hp = np.histogram(r_phys_m, bins)[0] / len(r_phys_m) * 100
hh = np.histogram(r_hub, bins)[0] / len(r_hub) * 100
COL_PHYS, COL_HUB = "#BDBDBD", "#3A3A3A"
axB.axvspan(0, 0.2, color="#F3F3F3", zorder=0, lw=0)
axB.bar(bins[:-1] + w * 0.25, hp, width=w * 0.48, color=COL_PHYS, align="edge", zorder=2,
        label=f"Joined by interval overlap ({len(phys):,} pairs)")
axB.bar(bins[:-1] + w * 0.27 + w * 0.48, hh, width=w * 0.48, color=COL_HUB, align="edge", zorder=2,
        label=f"Within atlas hubs ({len(hub_pairs)} pairs)")
axB.set_xlim(0, 1)
axB.set_ylim(0, 100)
axB.set_xlabel("Lead-SNP r² between loci of different traits")
axB.set_ylabel("Pairs (%)")
axB.legend(loc="upper center", fontsize=5.5, handlelength=1.0, handletextpad=0.4, bbox_to_anchor=(0.52, 1.0))
panel_label(axB, "B", x=-0.2, y=1.0)

# ---- C: atlas painting (v5) ----
len_A = {"A01": 118174371, "A02": 108272889, "A03": 111586618, "A04": 87703368, "A05": 110845161,
         "A06": 126488190, "A07": 96598283, "A08": 125056055, "A09": 83216487, "A10": 115096118,
         "A11": 121376521, "A12": 107588319, "A13": 110367549}
len_D = {"D01": 64698102, "D02": 69777850, "D03": 53896199, "D04": 56935404, "D05": 63929679,
         "D06": 65459843, "D07": 58417686, "D08": 69080421, "D09": 52000373, "D10": 66881427,
         "D11": 71358197, "D12": 61693100, "D13": 64447585}
chr_width = 0.62
max_len_mb = max(max(len_A.values()), max(len_D.values())) / 1e6


def draw_subg(ax, sub, len_dict, label):
    nums = [f"{sub}{str(i).zfill(2)}" for i in range(1, 14)]
    ax.set_ylim(-2, max_len_mb * 1.06)
    ax.set_xlim(-0.6, 12.6)
    n_lane = len(CAT_ORDER)
    pad = chr_width * 0.05
    lane_w = (chr_width - pad * 2) / n_lane
    for i, ch in enumerate(nums):
        c_len = len_dict[ch] / 1e6
        xl = i - chr_width / 2
        bg = patches.FancyBboxPatch((xl, 0), chr_width, c_len, boxstyle="round,pad=0,rounding_size=0.08",
                                    ec="#666666", fc="#F5F5F5", lw=0.4, zorder=1)
        ax.add_patch(bg)
        for _, r in atlas[atlas["Chr"] == ch].iterrows():
            ci = CAT_ORDER.index(r["Category"])
            col = CAT_COL[r["Category"]]
            lx = xl + pad + ci * lane_w + lane_w / 2
            h = r["End_Mb"] - r["Start_Mb"]
            if h > 0.1:
                rc = patches.Rectangle((lx - lane_w * 0.47, r["Start_Mb"]), lane_w * 0.94, max(h, 0.1), linewidth=0,
                                       facecolor=col, alpha=0.30, zorder=2)
                rc.set_clip_path(bg)
                ax.add_patch(rc)
            ax.scatter(lx, r["Pos_Mb"], s=5, c=col, marker="D", edgecolor="white", linewidth=0.12, zorder=3,
                       alpha=0.9)
            if r["QTL_ID"] in CASES:
                # label above the chromosome, arrow to the QTL diamond
                ax.scatter(lx, r["Pos_Mb"], s=11, c=col, marker="D", edgecolor="#111", linewidth=0.5, zorder=4)
                ax.text(i + 0.05, c_len + 14 + 7.5, CASES[r["QTL_ID"]], fontsize=5, style="italic",
                        ha="center", va="bottom", zorder=6)
                ax.annotate(r["QTL_ID"],
                            xy=(lx + lane_w * 0.6, r["Pos_Mb"]), xytext=(i + 0.05, c_len + 14),
                            fontsize=5, va="bottom", ha="center", zorder=6, linespacing=1.0,
                            arrowprops=dict(arrowstyle="-|>", color="#222", lw=0.45, mutation_scale=4,
                                            shrinkA=1, shrinkB=1.5,
                                            connectionstyle="angle,angleA=-90,angleB=0,rad=0"))
    ax.set_xticks(range(13))
    ax.set_xticklabels(nums, fontsize=5.8, fontweight="bold")
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Position (Mb)")
    ax.set_title(label, loc="left", fontsize=6.5, fontweight="bold", pad=3)


draw_subg(ax_at, "A", len_A, "At subgenome")
draw_subg(ax_dt, "D", len_D, "Dt subgenome")
leg = [Line2D([0], [0], marker="D", color="w", label=f"{t} ({cat_n[t]})", markerfacecolor=CAT_COL[t], markersize=4)
       for t in CAT_ORDER]
ax_at.legend(handles=leg, loc="lower left", bbox_to_anchor=(0.0, 1.12), ncol=6, fontsize=5.6, handletextpad=0.15,
             columnspacing=0.9, borderaxespad=0)
panel_label(ax_at, "C", x=-0.075, y=1.12)

# ---- D: coverage ----
COL_ALL, COL_TR = "#3A3A3A", "#8C8C8C"
axD1.plot(ks, cov_all, "-o", color=COL_ALL, ms=2.8, lw=1.0, label=f"All association loci (n = {len(det)})")
axD1.plot(ks, cov_trait, "-s", color=COL_TR, ms=2.6, lw=1.0,
          label=f"Traits measured in ≥ 2 cohorts\n(n = {n_pool}, best cohorts per trait)")
for k in (1, 2):
    axD1.text(k + 0.15, cov_all[k - 1] - 2.0, f"{cov_all[k - 1]:.1f}%", fontsize=5.2, color=COL_ALL, va="top")
    axD1.text(k - 0.12, cov_trait[k - 1] + 1.0, f"{cov_trait[k - 1]:.1f}%", fontsize=5.2, color=COL_TR,
              ha="right", va="bottom")
axD1.set_xticks(ks)
axD1.set_xlim(0.2, 7.5)
axD1.set_ylim(0, 105)
axD1.set_xlabel("Number of cohorts combined (best set)")
axD1.set_ylabel("Association loci detected (%)")
axD1.legend(loc="lower right", fontsize=5.2, handlelength=1.4, handletextpad=0.4)
panel_label(axD1, "D", x=-0.25, y=1.0)

yy = np.arange(len(per))
shared = per["QTL_detected"] - per["QTL_only_this"]
axD2.barh(yy, per["QTL_only_this"], height=0.62, color="#4D4D4D", label="Detected by this cohort only")
axD2.barh(yy, shared, left=per["QTL_only_this"], height=0.62, color="#C8C8C8", label="Also detected by another cohort")
for y, n in zip(yy, per["QTL_detected"]):
    axD2.text(n + 5, y, str(n), va="center", fontsize=5.2)
axD2.set_yticks(yy)
axD2.set_yticklabels([COH_DISP[c] for c in per["cohort"]])
axD2.tick_params(axis="y", length=0)
axD2.set_xlim(0, 380)
axD2.set_xlabel("Association loci detected")
axD2.legend(loc="lower right", fontsize=5.2, handlelength=1.0, handletextpad=0.4)
panel_label(axD2, "E", x=-0.25, y=1.0)

fig.savefig(OUT + ".svg", bbox_inches="tight")
fig.savefig(OUT + ".pdf", bbox_inches="tight")
fig.savefig(OUT + ".tiff", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(OUT + ".png", dpi=300, bbox_inches="tight")

# ------------------------------------------------------------------ source data
with open(os.path.join(SRC_DIR, "Figure1a_sites.csv"), "w", newline="") as f:
    wr = csv.writer(f)
    wr.writerow(["cohort", "site", "longitude", "latitude", "region"])
    wr.writerows(SITES)
pd.DataFrame(
    [("interval_overlap", *sorted(p), lead_r2(*sorted(p))) for p in sorted(phys, key=sorted)]
    + [("atlas_hub", *sorted(p), lead_r2(*sorted(p))) for p in sorted(hub_pairs, key=sorted)],
    columns=["set", "QTL_a", "QTL_b", "lead_r2"]).to_csv(os.path.join(SRC_DIR, "Figure1b_pair_r2.csv"), index=False)
atlas.assign(
    GWAS_cohort_detecting=atlas["GWAS_cohort_detecting"].apply(
        lambda s: ",".join(COH_DISP.get(c.strip(), c.strip()) for c in str(s).split(",") if c.strip())
    )
)[["QTL_ID", "Trait", "Category", "Chr", "Peak_position", "Start_clump_orig", "End_clump_orig",
   "GWAS_cohort_detecting", "pleiotropy_ID"]].to_csv(os.path.join(SRC_DIR, "Figure1c_atlas.csv"), index=False)
pd.DataFrame({"k": ks, "all_QTLs_pct": np.round(cov_all, 1), "per_trait_pct": np.round(cov_trait, 1)}).to_csv(
    os.path.join(SRC_DIR, "Figure1d_coverage.csv"), index=False)
per.assign(cohort=per["cohort"].map(COH_DISP)).drop(
    columns=["n_traits", "reproduced_detected", "reproduced_only_this"]
).to_csv(os.path.join(SRC_DIR, "Figure1e_per_cohort.csv"), index=False)

print("Figure 1 written.", f"B: {len(phys)} pairs, {len(r_phys_m)} with r2, {frac_phys_low:.3f} < 0.2;",
      f"hubs {len(hub_pairs)} pairs, r2>=0.8 {(r_hub >= 0.8).sum()}", file=sys.stderr)
print("D: all", [round(x, 1) for x in cov_all], "per-trait", [round(x, 1) for x in cov_trait], file=sys.stderr)
