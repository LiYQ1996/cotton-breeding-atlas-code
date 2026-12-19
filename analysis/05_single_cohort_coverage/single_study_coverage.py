#!/usr/bin/env python3
"""How much of the atlas would a breeder see using only one, two or three of the seven studies?

Input: qtl_support_classes.tsv from analysis 03 (detecting cohorts per atlas QTL, built from the 2,126
detection events) and Table S19a of v6 (field reproduction in trials not used to build the atlas).

  A. Best-k subsets: for k = 1..7, the subset of studies that detects the most atlas QTLs, and the most
     field-reproduced QTLs.
  B. Per trait (fair to studies that did not measure a trait): for each trait measured in >= 2 studies,
     the share of its QTLs detected by the single best study for that trait, and by the best two.
"""
import collections
import csv
import itertools
import os

import openpyxl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
A03 = os.path.join(ROOT, "analysis", "03_cross_cohort_support")
S19 = os.path.join(ROOT, "data", "upstream", "Table_S19_independent_validation.xlsx")

rows = list(csv.DictReader(open(os.path.join(A03, "qtl_support_classes.tsv")), delimiter="\t"))
assert len(rows) == 872
det = {r["QTL_ID"]: {x.split(":")[0] for x in r["cohorts"].split(";")} for r in rows}
trait = {r["QTL_ID"]: r["Trait"] for r in rows}
cls = {r["QTL_ID"]: r["cls"] for r in rows}
measured = {}
for r in csv.DictReader(open(os.path.join(A03, "traits_by_cohort.tsv")), delimiter="\t"):
    measured[r["cohort"]] = set(r["traits"].split(","))
cohorts = sorted(measured)

wb = openpyxl.load_workbook(S19, read_only=True, data_only=True)
it = wb["Table S19a"].iter_rows(values_only=True)
for row in it:
    if row and row[0] == "QTL_ID":
        hdr = list(row)
        break
repro = set()
tested = set()
for row in it:
    if row and row[0]:
        d = dict(zip(hdr, row))
        tested.add(d["QTL_ID"])
        if d["reproduced"] == "yes":
            repro.add(d["QTL_ID"])


def cover(subset, pool):
    s = set(subset)
    return sum(1 for q in pool if det[q] & s)


# A. best-k subsets
out_a = []
for pool_name, pool in [("all_872", list(det)), ("field_reproduced", sorted(repro))]:
    for k in range(1, len(cohorts) + 1):
        best = max(itertools.combinations(cohorts, k), key=lambda s: cover(s, pool))
        n = cover(best, pool)
        out_a.append(dict(pool=pool_name, k=k, best_subset="+".join(best), covered=n, total=len(pool),
                          pct=f"{100 * n / len(pool):.1f}"))
single = {c: dict(all=cover([c], det), reproduced=cover([c], repro), only_this=sum(1 for q in det if det[q] == {c}),
                  only_this_reproduced=sum(1 for q in repro if det[q] == {c})) for c in cohorts}

# B. per trait, among traits measured in >= 2 studies
by_trait = collections.defaultdict(list)
for q in det:
    by_trait[trait[q]].append(q)
out_b = []
tot = collections.Counter()
for t, qs in sorted(by_trait.items(), key=lambda x: -len(x[1])):
    studies = [c for c in cohorts if t in measured[c]]
    if len(studies) < 2:
        continue
    b1 = max(studies, key=lambda c: cover([c], qs))
    b2 = max(itertools.combinations(studies, 2), key=lambda s: cover(s, qs))
    rq = [q for q in qs if q in repro]
    out_b.append(dict(trait=t, n_studies_measured=len(studies), n_QTL=len(qs),
                      best_single=b1, best_single_covered=cover([b1], qs),
                      best_single_pct=f"{100 * cover([b1], qs) / len(qs):.1f}",
                      best_two="+".join(b2), best_two_covered=cover(b2, qs),
                      best_two_pct=f"{100 * cover(b2, qs) / len(qs):.1f}",
                      n_reproduced=len(rq), best_single_reproduced=cover([b1], rq)))
    tot["n"] += len(qs)
    tot["b1"] += cover([b1], qs)
    tot["b2"] += cover(b2, qs)
    tot["r"] += len(rq)
    tot["b1r"] += cover([b1], rq)

for name, data in [("best_k_subsets.tsv", out_a), ("per_trait_best_study.tsv", out_b)]:
    with open(os.path.join(HERE, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t")
        w.writeheader()
        w.writerows(data)
with open(os.path.join(HERE, "per_study.tsv"), "w") as f:
    f.write("cohort\tn_traits\tQTL_detected\treproduced_detected\tQTL_only_this\treproduced_only_this\n")
    for c in cohorts:
        s = single[c]
        f.write(f"{c}\t{len(measured[c])}\t{s['all']}\t{s['reproduced']}\t{s['only_this']}\t{s['only_this_reproduced']}\n")

print("field-tested", len(tested), "reproduced", len(repro))
for c in cohorts:
    print(c, single[c])
for r in out_a:
    print(r)
print("per-trait totals over traits measured in >=2 studies:", dict(tot),
      f"best single {100 * tot['b1'] / tot['n']:.1f}%  best two {100 * tot['b2'] / tot['n']:.1f}%  "
      f"best single of reproduced {100 * tot['b1r'] / tot['r']:.1f}%")
for r in out_b:
    print(r)
