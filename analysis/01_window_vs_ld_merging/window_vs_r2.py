#!/usr/bin/env python3
"""Physical-window merging versus measured linkage for cross-trait co-localization.

Same 876 atlas QTL leads, two merging rules:
  window rule  - QTLs of different traits whose lead SNPs lie within W of each other are co-localized
                 (single-linkage across all QTLs on a chromosome gives window hubs);
  atlas rule   - co-localization requires measured r2 between leads (hub: same SNP or r2 >= 0.8;
                 linkage cluster: r2 >= 0.5), r2 taken as the maximum over cohorts with >= 20 shared genotypes.

Inputs (read-only): data/atlas_frozen/
  QTL_atlas_v3_typed.tsv   876 QTLs with lead position and pleiotropy_ID (atlas hub)
  cluster_833.pairs.tsv    lead-to-lead r2 for same-chromosome QTL pairs (dist, best cohort, r2)

Outputs (this directory): window_pairs_summary.tsv, window_hubs_summary.tsv, missed_atlas_pairs.tsv,
  window_hubs_detail_<W>.tsv
"""
import csv
import collections
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
R = os.path.join(ROOT, "data", "atlas_frozen")
import sys
sys.path.insert(0, os.path.join(ROOT, "analysis", "17_supplementary_analyses", "lint_index_correction"))
import corrected_inputs  # noqa: E402  v7: HZG486 lint index correction (events and atlas build files)
R = str(corrected_inputs.ATLAS_DIR)
WINDOWS = [50_000, 100_000, 200_000, 500_000, 1_000_000, 2_000_000]
BINS = [("lt0.2", 0.0, 0.2), ("0.2-0.5", 0.2, 0.5), ("0.5-0.8", 0.5, 0.8), ("ge0.8", 0.8, 1.01)]


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


atlas = read_tsv(os.path.join(R, "QTL_atlas_v3_typed.tsv"))
assert len(atlas) == 872, len(atlas)
Q = {r["QTL_ID"]: dict(trait=r["Trait"], chr=r["Chr"], pos=int(r["Peak_position"]),
                       snp=r["Peak_variant"], pl=r["pleiotropy_ID"]) for r in atlas}

R2 = {}
for r in read_tsv(os.path.join(R, "cluster_833.pairs.tsv")):
    v = r["r2"]
    R2[frozenset((r["QTL_a"], r["QTL_b"]))] = (float(v) if v not in ("", "nan", "NA") else math.nan,
                                              int(r["dist"]), r["ref_cohort"])


def r2_of(a, b):
    if Q[a]["snp"] == Q[b]["snp"]:
        return 1.0
    k = frozenset((a, b))
    if k not in R2:
        sys.exit(f"missing r2 for {a} {b}")
    return R2[k][0]


def bin_of(x):
    if math.isnan(x):
        return "NA"
    for name, lo, hi in BINS:
        if lo <= x < hi:
            return name
    raise ValueError(x)


bychr = collections.defaultdict(list)
for q, d in Q.items():
    bychr[d["chr"]].append(q)
for c in bychr:
    bychr[c].sort(key=lambda q: Q[q]["pos"])

# atlas hub pairs: different traits, same pleiotropy_ID
atlas_pairs = []
for c, L in bychr.items():
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            a, b = L[i], L[j]
            if Q[a]["trait"] != Q[b]["trait"] and Q[a]["pl"] not in (".", "") and Q[a]["pl"] == Q[b]["pl"]:
                atlas_pairs.append((a, b, abs(Q[a]["pos"] - Q[b]["pos"])))
n_atlas_hubs = len({Q[q]["pl"] for q in Q if Q[q]["pl"] not in (".", "")})
assert n_atlas_hubs == 103, n_atlas_hubs

pair_rows, hub_rows, missed_rows = [], [], []
for W in WINDOWS:
    # ---- pair level: cross-trait lead pairs within W
    cnt = collections.Counter()
    in_atlas_hub = 0
    for c, L in bychr.items():
        for i in range(len(L)):
            for j in range(i + 1, len(L)):
                a, b = L[i], L[j]
                if Q[b]["pos"] - Q[a]["pos"] > W:
                    break
                if Q[a]["trait"] == Q[b]["trait"]:
                    continue
                cnt[bin_of(r2_of(a, b))] += 1
                if Q[a]["pl"] not in (".", "") and Q[a]["pl"] == Q[b]["pl"]:
                    in_atlas_hub += 1
    n = sum(cnt.values())
    n_meas = n - cnt["NA"]
    pair_rows.append(dict(window_kb=W // 1000, cross_trait_pairs=n, r2_NA=cnt["NA"],
                          **{f"r2_{k}": cnt[k] for k, _, _ in BINS},
                          frac_lt0_2_of_measured=f"{cnt['lt0.2'] / n_meas:.3f}",
                          frac_lt0_5_of_measured=f"{(cnt['lt0.2'] + cnt['0.2-0.5']) / n_meas:.3f}",
                          pairs_in_atlas_hubs=in_atlas_hub))

    # ---- hub level: single-linkage of all QTLs with consecutive leads within W; keep >= 2 traits
    comps = []
    for c, L in bychr.items():
        cur = [L[0]]
        for q in L[1:]:
            if Q[q]["pos"] - Q[cur[-1]]["pos"] <= W:
                cur.append(q)
            else:
                comps.append(cur); cur = [q]
        comps.append(cur)
    whubs = [m for m in comps if len({Q[q]["trait"] for q in m}) >= 2]
    n_false = n_partial = n_supported = n_unmeasured = 0
    merged_multi_atlas = 0
    detail = []
    for m in whubs:
        xs = [r2_of(a, b) for i, a in enumerate(m) for b in m[i + 1:] if Q[a]["trait"] != Q[b]["trait"]]
        meas = [x for x in xs if not math.isnan(x)]
        if not meas:
            status = "unmeasured"; n_unmeasured += 1
        elif max(meas) < 0.2:
            status = "false"; n_false += 1          # no cross-trait pair is even weakly linked
        elif max(meas) >= 0.8:
            # supported, but some QTLs may be attached only by distance
            orphan = [q for q in m if all(math.isnan(r2_of(q, o)) or r2_of(q, o) < 0.2
                                          for o in m if o != q and Q[o]["trait"] != Q[q]["trait"])]
            if orphan:
                status = "supported_with_unlinked_members"; n_partial += 1
            else:
                status = "supported"; n_supported += 1
        else:
            orphan = []
            status = "linked_below_hub_threshold"
        pls = {Q[q]["pl"] for q in m if Q[q]["pl"] not in (".", "")}
        if len(pls) > 1:
            merged_multi_atlas += 1
        detail.append(dict(chr=Q[m[0]]["chr"], start=Q[m[0]]["pos"], end=Q[m[-1]]["pos"],
                           span_kb=(Q[m[-1]]["pos"] - Q[m[0]]["pos"]) // 1000,
                           n_qtl=len(m), n_traits=len({Q[q]["trait"] for q in m}),
                           max_cross_r2="nan" if not meas else f"{max(meas):.3f}",
                           status=status, atlas_hubs=";".join(sorted(pls)) or ".",
                           members=";".join(m)))
    n_linked_below = sum(d["status"] == "linked_below_hub_threshold" for d in detail)
    atlas_hubs_hit = len({p for d in detail for p in d["atlas_hubs"].split(";") if p != "."})
    hub_rows.append(dict(window_kb=W // 1000, window_hubs=len(whubs), false_no_pair_r2_ge0_2=n_false,
                         linked_r2_0_2_to_0_8=n_linked_below, supported_r2_ge0_8=n_supported,
                         supported_but_with_unlinked_members=n_partial, unmeasured=n_unmeasured,
                         frac_false=f"{n_false / len(whubs):.3f}",
                         window_hubs_spanning_multiple_atlas_hubs=merged_multi_atlas,
                         atlas_hubs_touched=atlas_hubs_hit, atlas_hubs_total=n_atlas_hubs))
    with open(os.path.join(HERE, f"window_hubs_detail_{W // 1000}kb.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(detail[0]), delimiter="\t"); w.writeheader(); w.writerows(detail)

    # ---- atlas hub pairs a window of this size would miss
    miss = [(a, b, d) for a, b, d in atlas_pairs if d > W]
    missed_rows.append(dict(window_kb=W // 1000, atlas_cross_trait_hub_pairs=len(atlas_pairs),
                            missed_beyond_window=len(miss),
                            missed_hubs=len({Q[a]["pl"] for a, _, _ in miss}),
                            missed_hub_ids=";".join(sorted({Q[a]["pl"] for a, _, _ in miss}))))


def write(name, rows):
    with open(os.path.join(HERE, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)


write("window_pairs_summary.tsv", pair_rows)
write("window_hubs_summary.tsv", hub_rows)
write("missed_atlas_pairs.tsv", missed_rows)
for rows in (pair_rows, hub_rows, missed_rows):
    for r in rows:
        print("\t".join(f"{k}={v}" for k, v in r.items() if k != "missed_hub_ids"))
    print()
