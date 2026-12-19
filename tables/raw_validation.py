#!/usr/bin/env python3
"""Raw Elite-minus-Bad statistics per association locus and environment in the 600-accession CDP.

Reproduces the raw_ columns of tables S12a to S12c as written by make_supplementary_tables.py, which hold
fiber quality at two sites, from the phenotype table and the genotype labels (tables S11a and S11b), then
repeats them with the Wensu 2025 fiber quality environments added. Read only; imported by
add_wensu_fiber_environments.py.
"""
import os
import numpy as np
import pandas as pd
import openpyxl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE_XLSX = os.path.join(ROOT, "output", "tables", "Supplementary_Tables_S1-S19.xlsx")
PHENO = os.path.join(ROOT, "data", "assets", "phenotype", "donor_panel_field_phenotypes.csv")

ENV_OLD = {"FL": [("FL_YZ_2024", "Yazhou 2024"), ("FL_SHZ_2025", "Shihezi 2025")],
           "FS": [("FS_YZ_2024", "Yazhou 2024"), ("FS_SHZ_2025", "Shihezi 2025")],
           "FE": [("FE_YZ_2024", "Yazhou 2024"), ("FE_SHZ_2025", "Shihezi 2025")],
           "FM": [("FM_YZ_2024", "Yazhou 2024"), ("FM_SHZ_2025", "Shihezi 2025")],
           "FU": [("FU_YZ_2024", "Yazhou 2024"), ("FU_SHZ_2025", "Shihezi 2025")],
           "LP": [("LP_YZ_2024", "Yazhou 2024"), ("LP_SHZ_2025", "Shihezi 2025")],
           "BW": [("BW_SHZ_2025", "Shihezi 2025")], "BN": [("BN_WS_2025", "Wensu 2025")],
           "PH": [("PH_WS_2025", "Wensu 2025")], "FFBP": [("FFBP_WS_2025", "Wensu 2025")],
           "HFFBF": [("HFFBP_WS_2025", "Wensu 2025")],
           "FT": [("FT_Avg_YZ", "Yazhou"), ("FT_Avg_SHZ", "Shihezi"), ("FT_Avg_WS", "Wensu")],
           "VW": [("VW_DI_2025", "Verticillium wilt nursery 2025")]}
ENV_NEW = {t: list(v) for t, v in ENV_OLD.items()}
for _t in ("FL", "FS", "FE", "FM", "FU"):
    ENV_NEW[_t].append((f"{_t}_WS_2025", "Wensu 2025"))


def sheet(wb, name):
    R = list(wb[name].iter_rows(values_only=True))
    return pd.DataFrame(R[4:], columns=R[3]).dropna(subset=[R[3][0]])


def load():
    wb = openpyxl.load_workbook(BASE_XLSX, read_only=True)
    g = sheet(wb, "Supplementary Table 11b").set_index("Accession")
    g.index = [s.replace("DONOR-", "") for s in g.index]
    s11a = sheet(wb, "Supplementary Table 11a").set_index("Accession")
    s11a.index = [s.replace("DONOR-", "") for s in s11a.index]
    unseen = set(s11a.index[s11a.unseen_vs_GWAS == "yes"])
    s10 = sheet(wb, "Supplementary Table 10")
    higher = set(s10.Trait_code[s10.Favorable_direction == "Higher"])
    t12a = sheet(wb, "Supplementary Table 12a")
    t12b = sheet(wb, "Supplementary Table 12b")
    ph = pd.read_csv(PHENO).set_index("Sample")
    return g, unseen, higher, t12a, t12b, ph


def per_env(g, ph, higher, loci, envs, keep=None):
    """One row per locus and environment with at least five Elite and five Bad phenotyped accessions."""
    rows = []
    for q, t in loci:
        lab = g[q].astype(str).str.upper()
        if keep is not None:
            lab = lab[lab.index.isin(keep)]
        for col, name in envs[t]:
            y = ph[col].reindex(lab.index)
            e = y[lab == "ELITE"].dropna().values
            b = y[lab == "BAD"].dropna().values
            if len(e) < 5 or len(b) < 5:
                continue
            d = e.mean() - b.mean()
            tt = d / np.sqrt(e.var(ddof=1) / len(e) + b.var(ddof=1) / len(b))
            fav = d > 0 if t in higher else d < 0
            rows.append(dict(QTL_ID=q, Trait=t, environment=name, n_Elite=len(e), n_Bad=len(b), delta=d, t=tt,
                             consistent=bool(fav), significant=bool(abs(tt) >= 1.96)))
    return pd.DataFrame(rows)


def per_locus(pe, higher):
    """Mean difference over environments (not oriented), t of the largest |t|, direction of the mean, any |t| >= 1.96."""
    out = []
    for q, d in pe.groupby("QTL_ID", sort=False):
        t = d.Trait.iloc[0]
        m = d.delta.mean()
        out.append(dict(QTL_ID=q, Trait=t, environments="; ".join(d.environment), n_Elite=int(d.n_Elite.max()),
                        n_Bad=int(d.n_Bad.max()), mean_delta=m, t_max=d.t.loc[d.t.abs().idxmax()],
                        consistent=bool(m > 0 if t in higher else m < 0), significant=bool(d.significant.any())))
    return pd.DataFrame(out).set_index("QTL_ID")


if __name__ == "__main__":
    g, unseen, higher, t12a, t12b, ph = load()
    print("unseen accessions:", len(unseen))
    loci = list(zip(t12a.QTL_ID, t12a.Trait))
    YN = {"yes": True, "no": False}
    pe = per_env(g, ph, higher, loci, ENV_OLD)
    print("old per-environment rows:", len(pe), "table:", len(t12b))
    m = pe.merge(t12b, on=["QTL_ID", "environment"], how="outer", indicator=True)
    print("  merge:", m._merge.value_counts().to_dict())
    print("  max |delta diff|", (m.delta - m.raw_delta.astype(float)).abs().max(),
          " max |t diff|", (m.t - m.raw_t.astype(float)).abs().max(),
          " flags equal:", (m.consistent == m.raw_consistent.map(YN)).all(), (m.significant == m.raw_significant.map(YN)).all(),
          " n equal:", (m.n_Elite_x == m.n_Elite_y.astype(int)).all(), (m.n_Bad_x == m.n_Bad_y.astype(int)).all())
    pl = per_locus(pe, higher).reindex(t12a.QTL_ID)
    a = t12a.set_index("QTL_ID")
    print("old per-locus: max |mean_delta diff|", (pl.mean_delta - a.raw_mean_delta.astype(float)).abs().max(),
          " max |t_max diff|", (pl.t_max - a.raw_t_max.astype(float)).abs().max(),
          " consistent equal:", (pl.consistent == a.raw_consistent.map(YN)).all(),
          " significant equal:", (pl.significant == a.raw_significant.map(YN)).all(),
          " environments equal:", (pl.environments == a.environments).all(),
          " n equal:", (pl.n_Elite == a.n_Elite.astype(int)).all(), (pl.n_Bad == a.n_Bad.astype(int)).all())
    pu = per_locus(per_env(g, ph, higher, loci, ENV_OLD, keep=unseen), higher)
    au = a[a.raw_unseen_consistent.notna()]
    print("old unseen: tested", len(pu), "table", len(au), "same loci:", set(pu.index) == set(au.index))
    pu = pu.reindex(au.index)
    print("  max |mean_delta diff|", (pu.mean_delta - au.raw_unseen_mean_delta.astype(float)).abs().max(),
          " consistent equal:", (pu.consistent == au.raw_unseen_consistent.map(YN)).all(),
          " n equal:", (pu.n_Elite == au.unseen_n_Elite.astype(int)).all(), (pu.n_Bad == au.unseen_n_Bad.astype(int)).all())
