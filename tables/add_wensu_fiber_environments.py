#!/usr/bin/env python3
"""Add the Wensu 2025 fiber quality environments to tables S12a to S12d.

Starts from the workbook written by make_supplementary_tables.py with the two-site mixed-model results
(never modified) and writes a new workbook, together with a cell-level change log. Mixed-model columns come
from analysis/17_supplementary_analyses/validation_lmm (perqtl.tsv and summary.txt of the three-site run;
the two-site run is kept in validation_lmm/two_sites for the consistency checks). Raw columns are recomputed
by raw_validation.py after it reproduced the existing tables.
"""
import copy, os, re, csv
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import binomtest
import raw_validation as rv

HERE = os.path.dirname(os.path.abspath(__file__))
VAL = os.path.join(rv.ROOT, "analysis", "17_supplementary_analyses", "validation_lmm")
OLDVAL = os.path.join(VAL, "two_sites")
OUT = os.path.join(rv.ROOT, "output", "tables", "Supplementary_Tables_three_sites.xlsx")
LOG = os.path.join(rv.ROOT, "output", "tables", "field_validation_changes.tsv")
YN = {True: "yes", False: "no"}
FIBER = ["FL", "FS", "FE", "FM", "FU"]

g, unseen, higher, t12a, t12b, ph = rv.load()
loci = list(zip(t12a.QTL_ID, t12a.Trait))
lmm = pd.read_csv(os.path.join(VAL, "perqtl.tsv"), sep="\t").set_index("QTL_ID")
lmm_old = pd.read_csv(os.path.join(OLDVAL, "perqtl.tsv"), sep="\t").set_index("QTL_ID")
summ = open(os.path.join(VAL, "summary.txt"), encoding="utf-8").read()

wb = openpyxl.load_workbook(rv.BASE_XLSX)
log = []


def num(x):
    """Plain int for whole numbers, as in the existing sheets."""
    if isinstance(x, (float, np.floating)) and float(x).is_integer():
        return int(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        return float(x)
    return x


def same(a, b):
    if a is None or b is None:
        return a is None and b is None
    try:
        a_, b_ = float(a), float(b)
        return a_ == b_ or abs(a_ - b_) <= 1e-9 * max(abs(a_), abs(b_))
    except (TypeError, ValueError):
        return str(a) == str(b)


def put(ws, r, c, v, style_from=None):
    v = num(v)
    cell = ws.cell(r, c)
    if style_from is not None:
        src = ws.cell(style_from, c)
        cell.font, cell.alignment, cell.border = copy.copy(src.font), copy.copy(src.alignment), copy.copy(src.border)
        cell.fill, cell.number_format = copy.copy(src.fill), src.number_format
    if not same(cell.value, v):
        log.append((ws.title, cell.coordinate, cell.value, v))
        cell.value = v


def header(ws):
    return {ws.cell(4, c).value: c for c in range(1, ws.max_column + 1)}


def pval(k, n):
    return float(f"{binomtest(int(k), int(n)).pvalue:.3g}")


# ------------------------------------------------------------------ raw statistics, new environment set
pe = rv.per_env(g, ph, higher, loci, rv.ENV_NEW)
pl = rv.per_locus(pe, higher)
pu = rv.per_locus(rv.per_env(g, ph, higher, loci, rv.ENV_NEW, keep=unseen), higher)
assert (pl.consistent.reindex(lmm.index) == lmm.M0_consistent.astype(bool)).all()
uu = lmm[lmm.M0_unseen_consistent.notna()]
assert set(uu.index) == set(pu.index) and (pu.consistent.reindex(uu.index) == uu.M0_unseen_consistent.astype(bool)).all()
# loci of traits without a new environment must be unchanged in the rerun
other = [q for q, t in loci if t not in FIBER]
for col in ("M2_delta_std", "M2_z", "M2_consistent", "M2_significant", "M2_unseen_consistent", "M0_delta"):
    a, b = lmm.loc[other, col], lmm_old.loc[other, col]
    assert ((a == b) | (a.isna() & b.isna())).all(), col

# ------------------------------------------------------------------ 12a
ws = wb["Supplementary Table 12a"]
H = header(ws)
EFF, ZED = lmm.M2_delta_std.round(4), lmm.M2_z.round(2)      # same rounding as make_supplementary_tables.py
for r in range(5, ws.max_row + 1):
    q = ws.cell(r, 1).value
    if q is None:
        continue
    L, P = lmm.loc[q], pl.loc[q]
    put(ws, r, H["environments"], P.environments)
    assert ws.cell(r, H["n_Elite"]).value == P.n_Elite and ws.cell(r, H["n_Bad"]).value == P.n_Bad
    put(ws, r, H["lmm_effect_SD"], float(EFF[q]))
    put(ws, r, H["lmm_z"], float(ZED[q]))
    put(ws, r, H["lmm_consistent"], YN[bool(L.M2_consistent)])
    put(ws, r, H["lmm_significant"], YN[bool(L.M2_significant)])
    put(ws, r, H["raw_mean_delta"], round(float(P.mean_delta), 4))
    put(ws, r, H["raw_t_max"], round(float(P.t_max), 2))
    put(ws, r, H["raw_consistent"], YN[bool(P.consistent)])
    put(ws, r, H["raw_significant"], YN[bool(P.significant)])
    if q in pu.index:
        U = pu.loc[q]
        assert ws.cell(r, H["unseen_n_Elite"]).value == U.n_Elite and ws.cell(r, H["unseen_n_Bad"]).value == U.n_Bad
        put(ws, r, H["lmm_unseen_consistent"], YN[bool(L.M2_unseen_consistent)])
        put(ws, r, H["raw_unseen_mean_delta"], round(float(U.mean_delta), 4))
        put(ws, r, H["raw_unseen_consistent"], YN[bool(U.consistent)])
    else:
        assert ws.cell(r, H["raw_unseen_consistent"]).value is None
col = lambda name: [ws.cell(r, H[name]).value for r in range(5, ws.max_row + 1) if ws.cell(r, 1).value]
assert col("lmm_consistent").count("yes") == 368 and col("lmm_significant").count("yes") == 146
assert col("lmm_unseen_consistent").count("yes") == 355 and col("raw_consistent").count("yes") == 397
touched = {ws.cell(int(re.sub(r"\D", "", c)), 2).value for s, c, _, _ in log if s == ws.title}
assert touched <= set(FIBER), touched          # only fiber quality loci changed

# ------------------------------------------------------------------ 12b
ws = wb["Supplementary Table 12b"]
n_old = sum(1 for r in range(5, ws.max_row + 1) if ws.cell(r, 1).value)
for i, row in enumerate(pe.itertuples(index=False)):
    r = 5 + i
    vals = [row.QTL_ID, row.Trait, row.environment, row.n_Elite, row.n_Bad, round(float(row.delta), 4),
            round(float(row.t), 2), YN[row.consistent], YN[row.significant]]
    for c, v in enumerate(vals, 1):
        cell = ws.cell(r, c)
        if r > 4 + n_old or not same(cell.value, num(v)):
            src = ws.cell(5, c)
            cell.font, cell.alignment, cell.border = copy.copy(src.font), copy.copy(src.alignment), copy.copy(src.border)
            cell.fill, cell.number_format = copy.copy(src.fill), src.number_format
            cell.value = num(v)
assert ws.max_row == 4 + len(pe)
log.append((ws.title, "A5:I%d" % ws.max_row, f"{n_old} rows", f"{len(pe)} rows; {len(pe) - n_old} Wensu 2025 rows added "
            "for FL, FS, FE, FM and FU, after the Yazhou and Shihezi rows of each locus; existing rows unchanged"))
old_b = t12b.set_index(["QTL_ID", "environment"])
new_b = pe.set_index(["QTL_ID", "environment"])
assert (new_b.loc[old_b.index].delta.round(4).values == old_b.raw_delta.astype(float).values).all()

# ------------------------------------------------------------------ 12c
ws = wb["Supplementary Table 12c"]
H = header(ws)
LAB = {"FT": "Yazhou; Shihezi; Wensu"}


def corr_text(t):
    e = rv.ENV_NEW[t]
    if len(e) < 2:
        return None
    out = []
    for i in range(len(e)):
        for j in range(i + 1, len(e)):
            r = ph[[e[i][0], e[j][0]]].corr().iloc[0, 1]
            out.append(f"{e[i][1]} vs {e[j][1]}: {r:.2f}".replace("-", "−"))
    return "; ".join(out)


def crow(sel_l, sel_p, sel_u, sel_lu):
    n = len(sel_l); k = int(sel_l.M2_consistent.sum())
    rk = int(sel_p.consistent.sum()); rs = int(sel_p.significant.sum()); rcs = int((sel_p.consistent & sel_p.significant).sum())
    ut = len(sel_u); uk = int(sel_u.consistent.sum())
    return dict(n_tested=n, lmm_n_consistent=k, lmm_pct_consistent=round(100 * k / n, 1), lmm_binomial_P=pval(k, n),
                lmm_n_significant=int(sel_l.M2_significant.sum()), lmm_unseen_n_consistent=int(sel_lu.M2_unseen_consistent.sum()),
                lmm_unseen_n_tested=len(sel_lu), raw_n_consistent=rk, raw_pct_consistent=round(100 * rk / n, 1),
                raw_binomial_P=pval(rk, n), raw_n_significant=rs, raw_n_consistent_significant=rcs,
                raw_pct_consistent_significant=round(100 * rcs / rs, 1) if rs else None, raw_unseen_n_tested=ut,
                raw_unseen_n_consistent=uk, raw_unseen_pct_consistent=round(100 * uk / ut, 1) if ut else None)


lu = lmm[lmm.M2_unseen_consistent.notna()]
for r in range(5, ws.max_row + 1):
    t = ws.cell(r, 1).value
    if t is None:
        continue
    if t == "All traits":
        vals = crow(lmm, pl, pu, lu)
    else:
        vals = crow(lmm[lmm.trait == t], pl[pl.Trait == t], pu[pu.Trait == t], lu[lu.trait == t])
        vals["environments"] = LAB.get(t, "; ".join(n for _, n in rv.ENV_NEW[t]))
        vals["cross_environment_r"] = corr_text(t) if t != "FT" else ws.cell(r, H["cross_environment_r"]).value
    for k, v in vals.items():
        put(ws, r, H[k], v)
touched = {ws.cell(int(re.sub(r"\D", "", c)), 1).value for s, c, _, _ in log if s == ws.title}
assert touched <= set(FIBER) | {"All traits"}, touched

# ------------------------------------------------------------------ 12d
ws = wb["Supplementary Table 12d"]
H = header(ws)
MODEL = {"raw group means": "M0", "linear model with three principal components": "M1",
         "mixed model, kinship and three principal components": "M2"}
CLS = {"two or more cohorts": "two or more cohorts", "two or more field environments of one cohort": "several environments, one cohort",
       "one field environment": "single environment", "multi-environment mean only": "mean phenotypes only"}
for r in range(5, ws.max_row + 1):
    an, model, acc = (ws.cell(r, c).value for c in (1, 2, 3))
    if an is None:
        continue
    pre = MODEL[model]
    if an.startswith("random SNPs"):
        key = "freq\\+PC" if "principal-component" in an else "freq"
        m = re.search(rf"matched on {key}, {pre}: random consistent ([\d.]+)% \(95% of draws ([\d.]+)%-([\d.]+)%; "
                      rf"(\d+) tests over (\d+) QTLs\), random significant ([\d.]+)%", summ)
        pc, lo, hi, nt, nq, sg = m.groups()
        vals = dict(n_tested=int(nt), pct_consistent=float(pc), pct_significant=float(sg), baseline_95pct_low=float(lo),
                    baseline_95pct_high=float(hi))
    else:
        suf = "_unseen" if acc.startswith("279") else ""
        d = lmm if an == "atlas loci" else lmm[lmm.evidence_class == CLS[an.split("support: ")[1]]]
        d = d[d[f"{pre}{suf}_consistent"].notna()]
        k, n = int(d[f"{pre}{suf}_consistent"].sum()), len(d)
        vals = dict(n_tested=n, n_consistent=k, pct_consistent=round(100 * k / n, 1), binomial_P=pval(k, n),
                    pct_significant=round(100 * d[f"{pre}{suf}_significant"].sum() / n, 1))
    for k_, v in vals.items():
        put(ws, r, H[k_], v)

# ------------------------------------------------------------------ other sheets: any number of the old validation left?
for w in wb:
    for row in w.iter_rows(min_row=1, max_row=2):
        for c in row:
            if isinstance(c.value, str) and re.search(r"70\.1|\b373\b|71\.4%|64\.0%|78\.6%", c.value):
                print("CHECK note:", w.title, c.coordinate, c.value[:160])

wb.save(OUT)
with open(LOG, "w", newline="", encoding="utf-8") as f:
    wr = csv.writer(f, delimiter="\t")
    wr.writerow(["sheet", "cell", "old", "new"])
    wr.writerows(log)
by = pd.Series([s for s, *_ in log]).value_counts()
print(by.to_string())
print("saved", OUT)
