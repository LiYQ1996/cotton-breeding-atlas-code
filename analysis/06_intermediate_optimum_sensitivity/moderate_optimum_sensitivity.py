#!/usr/bin/env python3
"""Sensitivity of the trade-off (R3) and frequency (R4) results to traits whose optimum is intermediate.

Six traits are scored with a one-sided favorable direction although their agronomic optimum is
intermediate: FM (micronaire), PH, FT, OT, PP and HFFBF (Table S17). Two checks:

  A. Micronaire distribution in the seven cohorts relative to the Chinese grading bands
     (GB 1103: grade A 3.7-4.2, grade B 3.5-3.6 and 4.3-4.9, grade C <= 3.4 and >= 5.0).
     If most accessions lie above 4.2, "lower is better" holds over the range the populations occupy.
  B. Every pair, hub and test that involves one of the six traits is removed, and the R3 and R4
     summaries are recomputed from the v6 supplementary tables:
       hub coordination (synergistic / antagonistic), LP's antagonistic partners,
       breakability of antagonistic hubs under single-variant and fine-mapping calls (rules of Table S10a),
       genetic-phenotypic concordance (Spearman, Table S12),
       reservoir share of the trajectory clusters (Table S14).
"""
import collections
import contextlib
import csv
import io
import os
import statistics
import sys

import openpyxl
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
V6 = os.path.join(ROOT, "data", "upstream")
sys.path.insert(0, os.path.join(ROOT, "atlas_construction"))
with contextlib.redirect_stdout(io.StringIO()):
    import sop_merge as sop  # noqa: E402

MODERATE = {"FM", "PH", "FT", "OT", "PP", "HFFBF"}
RESERVOIR = {"Inherent antagonistic", "Temporarily forgotten", "Unintentionally given-up"}


def sheet(path, name, first_col):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = list(wb[name].iter_rows(values_only=True))
    i = next(k for k, r in enumerate(rows) if r and r[0] == first_col)
    hdr = list(rows[i])
    return [dict(zip(hdr, r)) for r in rows[i + 1:] if r and r[0]]


out = {}

# ---------- A. micronaire distribution ----------
PH = os.path.join(V6, "assets", "phenotype")
FILES = {"DXM": "DXM_1202acc_phenotype.txt", "FL258": "FL_258acc_phenotype.txt", "HZG": "HZG_486acc_phenotype.txt",
         "MAGIC": "LYQ_920acc_phenotype.txt", "MZY1081": "MZY_1081acc_phenotype.txt",
         "MZY419": "MZY_419acc_phenotype.txt", "ZXL": "ZXL_267acc_phenotype.txt"}


def read_table(path):
    raw = open(path, "rb").read()
    for enc in ("utf-16", "utf-8-sig", "utf-8", "latin-1"):
        try:
            t = raw.decode(enc)
            if "Sample" in t.splitlines()[0]:
                return [line.split("\t") for line in t.splitlines() if line.strip()]
        except (UnicodeDecodeError, IndexError):
            continue
    raise ValueError(path)


fm_rows = []
allv = []
for coh, fn in FILES.items():
    tab = read_table(os.path.join(PH, fn))
    hdr = [x.strip() for x in tab[0]]
    cols = [i for i, x in enumerate(hdr) if sop.decode_name(x)[0] == "FM"]
    vals = []
    for r in tab[1:]:
        v = []
        for i in cols:
            try:
                v.append(float(r[i]))
            except (ValueError, IndexError):
                pass
        if v:
            vals.append(sum(v) / len(v))
    allv += vals
    fm_rows.append((coh, vals))


def fm_summary(name, vals):
    n = len(vals)
    return dict(cohort=name, n=n, median=f"{statistics.median(vals):.2f}", mean=f"{statistics.mean(vals):.2f}",
                pct_below_3_7=f"{100 * sum(v < 3.7 for v in vals) / n:.1f}",
                pct_3_7_to_4_2=f"{100 * sum(3.7 <= v <= 4.2 for v in vals) / n:.1f}",
                pct_above_4_2=f"{100 * sum(v > 4.2 for v in vals) / n:.1f}",
                pct_5_0_or_above=f"{100 * sum(v >= 5.0 for v in vals) / n:.1f}")


fm_table = [fm_summary(c, v) for c, v in fm_rows] + [fm_summary("all (accession means)", allv)]

# ---------- B. R3 recomputation ----------
S10 = os.path.join(ROOT, "data", "assets", "Supplementary_Tables_S1-S21_LIfix.xlsx")   # v7: same S10a/S10b sheets, corrected
hubs = {d["pleiotropy_ID"]: d for d in sheet(S10, "Table S10a", "pleiotropy_ID")}
pairs = sheet(S10, "Table S10b", "pair_id")
assert len(hubs) == 103 and len(pairs) == 339


def classify(calls):
    if "distinct" in calls:
        return "separable"
    if "shared" in calls:
        return "shared signal"
    return "unresolved"


def r3(drop):
    keep = [p for p in pairs if p["trait_1"] not in drop and p["trait_2"] not in drop]
    by_hub = collections.defaultdict(list)
    for p in keep:
        by_hub[p["pleiotropy_ID"]].append(p)
    coord = {}
    for h, ps in by_hub.items():
        coord[h] = "Antagonistic" if any(p["direction"] == "antagonistic" for p in ps) else "Synergistic"
    # PL031 (A08 inversion) has no tested pairs; it stays antagonistic when a non-dropped LP partner remains
    pl031_traits = set(hubs["PL031"]["traits"].replace(" ", "").split(",")) - drop
    if "PL031" not in coord and len(pl031_traits) >= 2:
        coord["PL031"] = hubs["PL031"]["coordination"]
    ant = [h for h, c in coord.items() if c == "Antagonistic"]
    single, fine = collections.Counter(), collections.Counter()
    for h in ant:
        if h == "PL031":
            single["recombination-suppressed"] += 1
            fine["recombination-suppressed"] += 1
            continue
        ap = [p for p in by_hub[h] if p["direction"] == "antagonistic"]
        single[classify([p["call"] for p in ap])] += 1
        fine[classify([p["call_used_with_fine_mapping"] for p in ap])] += 1
    lp_partner = collections.Counter()
    pair_hubs = collections.defaultdict(set)
    for p in keep:
        if p["direction"] == "antagonistic":
            a, b = sorted((p["trait_1"], p["trait_2"]))
            pair_hubs[(a, b)].add(p["pleiotropy_ID"])
    for (a, b), hs in pair_hubs.items():
        if "LP" in (a, b):
            lp_partner[b if a == "LP" else a] = len(hs)
    partners = collections.Counter()
    for (a, b) in pair_hubs:
        partners[a] += 1
        partners[b] += 1
    top_pairs = sorted(((len(hs), a, b) for (a, b), hs in pair_hubs.items()), reverse=True)[:5]
    return dict(n_hubs=len(coord), synergistic=sum(c == "Synergistic" for c in coord.values()), antagonistic=len(ant),
                single=dict(single), fine=dict(fine), lp_partners=len(lp_partner),
                lp_top=lp_partner.most_common(3), most_partners=partners.most_common(3), top_pairs=top_pairs)


full, reduced = r3(set()), r3(MODERATE)

S1_21 = os.path.join(ROOT, "data", "assets", "Supplementary_Tables_S1-S21_LIfix.xlsx")
s12 = sheet(S1_21, "Table S12", "Trait_1")


def concord(drop):
    rows = [r for r in s12 if r["Trait_1"] not in drop and r["Trait_2"] not in drop]
    rho, p = spearmanr([float(r["genetic_coupling"]) for r in rows], [float(r["pooled_phenotypic_r"]) for r in rows])
    return len(rows), rho, p


c_full, c_red = concord(set()), concord(MODERATE)

# ---------- B2. R4 reservoir ----------
s14 = sheet(S1_21, "Table S14", "QTL_ID")
assert len(s14) == 872


def reservoir(drop):
    rows = [r for r in s14 if r["Trait"] not in drop]
    n = sum(r["Cluster_label"] in RESERVOIR for r in rows)
    return len(rows), n


res_full, res_red = reservoir(set()), reservoir(MODERATE)
clusters = collections.Counter(r["Cluster_label"] for r in s14)

# ---------- write ----------
with open(os.path.join(HERE, "fm_distribution.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(fm_table[0]), delimiter="\t")
    w.writeheader()
    w.writerows(fm_table)
with open(os.path.join(HERE, "r3_r4_sensitivity.tsv"), "w") as f:
    f.write("metric\tall_traits\twithout_moderate_optimum\n")
    for k in ["n_hubs", "synergistic", "antagonistic", "lp_partners"]:
        f.write(f"{k}\t{full[k]}\t{reduced[k]}\n")
    for lab in ["shared signal", "separable", "unresolved", "recombination-suppressed"]:
        f.write(f"antagonistic_hubs_single_variant_{lab}\t{full['single'].get(lab, 0)}\t{reduced['single'].get(lab, 0)}\n")
        f.write(f"antagonistic_hubs_fine_mapping_{lab}\t{full['fine'].get(lab, 0)}\t{reduced['fine'].get(lab, 0)}\n")
    f.write(f"concordance_n_pairs\t{c_full[0]}\t{c_red[0]}\n")
    f.write(f"concordance_spearman_rho\t{c_full[1]:.3f}\t{c_red[1]:.3f}\n")
    f.write(f"concordance_P\t{c_full[2]:.2e}\t{c_red[2]:.2e}\n")
    f.write(f"reservoir_QTLs\t{res_full[1]}/{res_full[0]}\t{res_red[1]}/{res_red[0]}\n")

for r in fm_table:
    print(r)
print("full   ", full)
print("reduced", reduced)
print("concordance", c_full, c_red)
print("reservoir", res_full, res_red, clusters)
