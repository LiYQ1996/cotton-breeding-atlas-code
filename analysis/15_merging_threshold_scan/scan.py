#!/usr/bin/env python3
"""Threshold scan of the frozen atlas v3@876 merging rule.

For each threshold t, the 2,126 detection events are merged exactly as in the frozen atlas, with t in place of 0.5:
  Layer 1   peaks of the same trait and chromosome joined by single linkage at lead r2 >= t; the lead of a QTL is
            the peak with the smallest P; the interval spans the clump intervals of its events.
  Filter    QTLs from a single event whose clump interval is the peak itself (no linked significant SNP) removed.
  Layer 2a  leads of different traits on a chromosome joined by single linkage at r2 >= t into linkage clusters.
Reported per threshold: QTLs, multi-member linkage clusters, members of the largest cluster, and QTL pairs in
the same cluster whose leads are unlinked (r2 < 0.2), the direct measure of chaining.

Inputs: detection_events.tsv, layer1_pairs.tsv, cluster_833.pairs.tsv, cluster_833.qtl.tsv (frozen snapshot);
pair_r2.tsv (pair_r2.py on the compute server) for all other same-chromosome peak pairs.
At t = 0.5 the QTLs must equal layer1_r2_final.tsv of the frozen snapshot.
"""
import collections
import itertools
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
# v7: HZG486 lint index correction. Build files from data/assets/atlas_v7 (corrected_inputs.py); r2 of the new lead
# A09__77399593 with every A09 event peak from 17_supplementary_analyses/lint_index_correction/pair_r2_newlead.tsv.
FIX = os.path.join(HERE, "..", "17_supplementary_analyses", "lint_index_correction")
A7 = os.path.join(HERE, "..", "..", "data", "assets", "atlas_v7")
ev = pd.read_csv(os.path.join(A7, "detection_events.tsv"), sep="\t")
assert len(ev) == 2121
pr = pd.concat([pd.read_csv(os.path.join(HERE, "pair_r2.tsv"), sep="\t"),
                pd.read_csv(os.path.join(FIX, "pair_r2_newlead.tsv"), sep="\t")], ignore_index=True)
R = {}
for a, b, r in zip(pr.peak_a, pr.peak_b, pr.r2):
    if r == r:
        R[(a, b)] = R[(b, a)] = r
# r2 already in the frozen snapshot takes precedence: same-trait peak pairs (Layer 1) and pairs of atlas leads
# (Layer 2a). The genotype files behind them are no longer on the server; the count of frozen values that are
# missing or different among the server values is printed below.
n_server = len(R) // 2
fz1 = pd.read_csv(os.path.join(A7, "layer1_pairs.tsv"), sep="\t")
fzq = pd.read_csv(os.path.join(A7, "cluster_833.qtl.tsv"), sep="\t")
lead = dict(zip(fzq.QTL_ID, fzq.Chr + "__" + fzq.lead_pos.astype(str)))
fz2 = pd.read_csv(os.path.join(A7, "cluster_833.pairs.tsv"), sep="\t")
n_over = 0
for a, b, r in list(zip(fz1.peak_a, fz1.peak_b, fz1.r2)) + [(lead[x], lead[y], r) for x, y, r in
                                                             zip(fz2.QTL_a, fz2.QTL_b, fz2.r2)]:
    if a == b:
        continue
    old = R.get((a, b))
    if r == r:
        R[(a, b)] = R[(b, a)] = r
    else:
        R.pop((a, b), None)
        R.pop((b, a), None)
    n_over += old is None or old != old or r != r or abs(old - r) > 0.002
print(f"server pairs {n_server}; frozen values replacing a different server value: {n_over}")


def r2(a, b):
    return 1.0 if a == b else R.get((a, b), float("nan"))


def components(items, t):
    parent = {x: x for x in items}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in itertools.combinations(items, 2):
        v = r2(a, b)
        if v == v and v >= t:
            parent[find(a)] = find(b)
    comp = collections.defaultdict(list)
    for x in items:
        comp[find(x)].append(x)
    return list(comp.values())


def layer1(t):
    out = []
    for (trait, ch), g in ev.groupby(["trait", "chr"]):
        for comp in components(sorted(set(g.peak)), t):
            m = g[g.peak.isin(comp)]
            best = m.loc[m.p.idxmin()]
            out.append(dict(trait=trait, chr=ch, peak=best.peak, p=best.p, start=m.m_min.min(), end=m.m_max.max(),
                            n_events=len(m), member_peaks=";".join(sorted(comp))))
    q = pd.DataFrame(out)
    return q[~((q.n_events == 1) & (q.start == q.end))].reset_index(drop=True)


def scan(t):
    q = layer1(t)
    n_multi, biggest, unlinked, within = 0, 0, 0, 0
    for ch, g in q.groupby("chr"):
        for comp in components(list(g.peak), t):  # leads of different traits; same-trait leads never reach t
            if len(comp) < 2:
                continue
            n_multi += 1
            biggest = max(biggest, len(comp))
            for a, b in itertools.combinations(comp, 2):
                v = r2(a, b)
                within += 1
                unlinked += v == v and v < 0.2
    return dict(threshold=t, QTLs=len(q), multi_member_clusters=n_multi, largest_cluster=biggest,
                pairs_in_clusters=within, unlinked_pairs_in_clusters=unlinked), q


if __name__ == "__main__":
    rows = []
    for t in [0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.8]:
        row, q = scan(t)
        rows.append(row)
        print(row)
        if t == 0.5:
            fz = pd.read_csv(os.path.join(A7, "layer1_r2_final.tsv"), sep="\t")
            same = set(zip(q.trait, q.peak, q.member_peaks)) == set(zip(fz.trait, fz.peak, fz.member_peaks))
            print("t = 0.5 reproduces frozen Layer 1:", same, len(q), len(fz))
            lc = fzq[fzq.linkage_cluster != "."].linkage_cluster.value_counts()
            print("frozen Layer 2a: multi-member clusters", len(lc), "largest", lc.max())
    pd.DataFrame(rows).to_csv(os.path.join(HERE, "threshold_scan.tsv"), sep="\t", index=False)
