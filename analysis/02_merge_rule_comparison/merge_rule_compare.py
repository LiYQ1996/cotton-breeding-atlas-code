#!/usr/bin/env python3
"""Physical-overlap merging (legacy rules) versus measured-LD merging (atlas v3@876), same detection events.

Input units: the 2,126 detection events (PLINK clumps with SP2 member sets) parsed from the archived
.clumped files with the atlas pipeline's own parser and trait normalization (sop_merge.py, export_events.py).

Physical rules, as used before the r2 method:
  Layer 1 (same trait)  shared clump member SNP >= 1, or one clump interval contained in the other
  Hubs (cross trait)    P1  QTL intervals overlap            (legacy "merged by physical overlap")
                        P2  QTL peaks within 200 kb           (v1 section 11.9 pleiotropy_ID)
Measured-LD rules (frozen v3@876): Layer 1 lead r2 >= 0.5 with isolated-point filtering; linkage
cluster r2 >= 0.5; hub = shared member / lead in member set or r2 >= 0.8; r2 boundaries.

Measured r2 comes from the atlas construction tables (cross-cohort maximum, >= 20 shared genotypes):
  layer1_pairs.tsv     all same-trait event-peak pairs on a chromosome (Layer 1)
  cluster_833.pairs.tsv lead-to-lead r2 of atlas QTLs on a chromosome (cross trait)
Cross-trait comparisons are expressed on atlas QTLs, the LD-defined signal units.
"""
import collections
import contextlib
import csv
import io
import math
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PILOT = os.path.join(ROOT, "atlas_construction")
R = os.path.join(ROOT, "data", "atlas_frozen")
sys.path.insert(0, os.path.join(ROOT, "analysis", "17_supplementary_analyses", "lint_index_correction"))
import corrected_inputs  # noqa: E402  v7: HZG486 lint index correction (events and atlas build files)
R = str(corrected_inputs.ATLAS_DIR)
sys.path.insert(0, PILOT)
with contextlib.redirect_stdout(io.StringIO()):
    import sop_merge as sop  # noqa: E402

# ------------------------------------------------------------------ events (same normalization as export_events.py)
TRAIT_REMAP = {"HUANG_index": "VW", "HUANG_rate": "VW", "KU_index": "FW", "KU_rate": "FW"}
events = []
for c in sop.COHORTS:
    with contextlib.redirect_stdout(io.StringIO()):
        evs, _ = sop.load_cohort(c)
    events.extend(evs)
events = [e for e in events if not (e["cohort"] == "FL258" and e["trait"] == "VW")]
for e in events:
    e["trait"] = TRAIT_REMAP.get(e["trait"], e["trait"])
events = corrected_inputs.fix_events(events)
assert len(events) == 2121, len(events)


def read_tsv(name):
    with open(os.path.join(R, name), newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


# ------------------------------------------------------------------ v3 atlas
atlas = {r["QTL_ID"]: r for r in read_tsv("QTL_atlas_v3_typed.tsv")}
assert len(atlas) == 872
peak2qtl = {(r["Trait"], r["Peak_variant"]): q for q, r in atlas.items()}
ev2v3 = {}
for r in read_tsv("layer1_r2_final.tsv"):
    q = peak2qtl[(r["trait"], r["peak"])]
    for pk in r["member_peaks"].split(";"):
        ev2v3[(r["trait"], pk)] = q
for e in events:
    e["v3"] = ev2v3.get((e["trait"], e["peak"]))           # None = isolated point removed by v3

L1R2 = {}
for r in read_tsv("layer1_pairs.tsv"):
    v = r["r2"]
    L1R2[(r["trait"], frozenset((r["peak_a"], r["peak_b"])))] = float(v) if v not in ("", "nan", "NA") else math.nan
QR2 = {}
for r in read_tsv("cluster_833.pairs.tsv"):
    v = r["r2"]
    QR2[frozenset((r["QTL_a"], r["QTL_b"]))] = float(v) if v not in ("", "nan", "NA") else math.nan


def qr2(a, b):
    if atlas[a]["Peak_variant"] == atlas[b]["Peak_variant"]:
        return 1.0
    return QR2[frozenset((a, b))]


def same(field, a, b):
    x, y = atlas[a][field], atlas[b][field]
    return x not in (".", "", "NA") and x == y


# ------------------------------------------------------------------ physical Layer 1 (legacy rule, run_atlas.py)
by_trait = collections.defaultdict(list)
for e in events:
    by_trait[e["trait"]].append(e)
with contextlib.redirect_stdout(io.StringIO()):
    import run_atlas  # noqa: E402
pq = []
for t, evs in by_trait.items():
    for chrom_qtls in [run_atlas.merge_trait_crosspop(evs)]:
        pq.extend(chrom_qtls)
# re-attach event lists (finalize keeps members, not events): rebuild by member identity
for q in pq:
    q["events"] = [e for e in by_trait[q["trait"]] if e["chr"] == q["chr"] and e["peak"] in q["members"]
                   and e["members"] <= q["members"]]
    assert q["events"], q["peak"]
assert sum(len(q["events"]) for q in pq) == len(events), "event assignment not a partition"
for i, q in enumerate(pq):
    q["id"] = f"P{i:04d}"
    q["v3set"] = {e["v3"] for e in q["events"] if e["v3"]}
ev_pq = {id(e): q for q in pq for e in q["events"]}

out = collections.OrderedDict()
out["events"] = len(events)
out["physical_L1_QTLs"] = len(pq)
out["v3_QTLs"] = len(atlas)
out["v3_isolated_events_removed"] = sum(e["v3"] is None for e in events)

# over-merge: one physical QTL holding several LD-separate atlas QTLs
over = [q for q in pq if len(q["v3set"]) >= 2]
out["physical_QTLs_split_by_r2"] = len(over)
out["atlas_QTLs_inside_split_physical_QTLs"] = sum(len(q["v3set"]) for q in over)
over_r2 = []
for q in over:
    vs = sorted(q["v3set"])
    over_r2.extend(qr2(a, b) for i, a in enumerate(vs) for b in vs[i + 1:])
meas = [x for x in over_r2 if not math.isnan(x)]
out["split_pairs_lead_r2_lt0.2"] = sum(x < 0.2 for x in meas)
out["split_pairs_lead_r2_0.2_0.5"] = sum(0.2 <= x < 0.5 for x in meas)
out["split_pairs_measured"] = len(meas)
out["largest_physical_QTL_atlas_QTLs"] = max(len(q["v3set"]) for q in pq)

# under-merge: one atlas QTL spread over several physical QTLs
v3_to_pq = collections.defaultdict(set)
for q in pq:
    for v in q["v3set"]:
        v3_to_pq[v].add(q["id"])
under = {v: s for v, s in v3_to_pq.items() if len(s) >= 2}
out["atlas_QTLs_split_by_physical"] = len(under)
out["physical_QTLs_involved_in_under_merge"] = sum(len(s) for s in under.values())
pqid = {q["id"]: q for q in pq}
under_r2 = []
for v, s in under.items():
    leads = [pqid[i]["peak"] for i in s]
    t = atlas[v]["Trait"]
    under_r2.extend(L1R2.get((t, frozenset((a, b))), math.nan) for i, a in enumerate(leads) for b in leads[i + 1:]
                    if a != b)
um = [x for x in under_r2 if not math.isnan(x)]
out["under_merge_lead_pairs_r2_ge0.5"] = sum(x >= 0.5 for x in um)
out["under_merge_lead_pairs_measured"] = len(um)

# isolated points kept by the physical rule
out["physical_QTLs_made_only_of_isolated_points"] = sum(1 for q in pq if not q["v3set"])

# boundaries on 1:1 matches (same event set)
ratios, wider2, narrower2 = [], 0, 0
n11 = 0
v3_events = collections.defaultdict(set)
for e in events:
    if e["v3"]:
        v3_events[e["v3"]].add(id(e))
for q in pq:
    if len(q["v3set"]) == 1:
        v = next(iter(q["v3set"]))
        if {id(e) for e in q["events"]} == v3_events[v]:
            n11 += 1
            ps = q["end"] - q["start"]
            vs = int(atlas[v]["End"]) - int(atlas[v]["Start"])
            if ps > 0 and vs > 0:
                r = ps / vs
                ratios.append(r)
                wider2 += r >= 2
                narrower2 += r <= 0.5
out["one_to_one_matched"] = n11
out["boundary_ratio_physical_over_r2_median"] = f"{statistics.median(ratios):.2f}"
out["boundary_physical_ge2x_wider"] = int(wider2)
out["boundary_physical_le_half"] = int(narrower2)
out["boundary_pairs_compared"] = len(ratios)
span_p = sum(q["end"] - q["start"] for q in pq) / 1e6
span_v = sum(int(r["End"]) - int(r["Start"]) for r in atlas.values()) / 1e6
out["total_span_physical_Mb"] = f"{span_p:.0f}"
out["total_span_v3_Mb"] = f"{span_v:.0f}"


# ------------------------------------------------------------------ cross-trait hubs
def components(nodes, linked):
    """single-linkage over nodes sorted by chr; linked(a, b) -> bool. returns list of lists."""
    dsu = {n["id"]: n["id"] for n in nodes}

    def find(x):
        while dsu[x] != x:
            dsu[x] = dsu[dsu[x]]
            x = dsu[x]
        return x
    bychr = collections.defaultdict(list)
    for n in nodes:
        bychr[n["chr"]].append(n)
    for L in bychr.values():
        L.sort(key=lambda n: n["start"])
        for i in range(len(L)):
            for j in range(i + 1, len(L)):
                if linked(L[i], L[j]):
                    a, b = find(L[i]["id"]), find(L[j]["id"])
                    if a != b:
                        dsu[a] = b
    comp = collections.defaultdict(list)
    for n in nodes:
        comp[find(n["id"])].append(n)
    return list(comp.values())


nodes = [dict(id=q["id"], chr=q["chr"], start=q["start"], end=q["end"], bp=sop.snp_pos(q["peak"]),
              trait=q["trait"], q=q) for q in pq]
rules = {
    "P1_interval_overlap": lambda a, b: a["trait"] != b["trait"] and a["start"] <= b["end"] and b["start"] <= a["end"],
    "P2_peak_within_200kb": lambda a, b: a["trait"] != b["trait"] and abs(a["bp"] - b["bp"]) < 200_000,
}
v3_hub_pairs = {frozenset((a, b)) for a in atlas for b in atlas
                if a < b and atlas[a]["Chr"] == atlas[b]["Chr"] and atlas[a]["Trait"] != atlas[b]["Trait"]
                and same("pleiotropy_ID", a, b)}
v3_link_pairs = {frozenset((a, b)) for a in atlas for b in atlas
                 if a < b and atlas[a]["Chr"] == atlas[b]["Chr"] and atlas[a]["Trait"] != atlas[b]["Trait"]
                 and same("linkage_cluster_ID", a, b)}
out["v3_hubs"] = len({r["pleiotropy_ID"] for r in atlas.values() if r["pleiotropy_ID"] not in (".", "")})
out["v3_hub_cross_trait_pairs"] = len(v3_hub_pairs)
out["v3_linkage_cross_trait_pairs"] = len(v3_link_pairs)

hub_rows, detail_rows = [], []
for name, rule in rules.items():
    comps = [c for c in components(nodes, rule) if len({n["trait"] for n in c}) >= 2]
    joined = set()
    n_false = n_supported = n_weak = n_multi = 0
    for c in comps:
        vs = sorted({v for n in c for v in n["q"]["v3set"]})
        pairs = [frozenset((a, b)) for i, a in enumerate(vs) for b in vs[i + 1:]
                 if atlas[a]["Trait"] != atlas[b]["Trait"]]
        joined.update(pairs)
        rs = [qr2(*tuple(p)) for p in pairs]
        rm = [x for x in rs if not math.isnan(x)]
        in_hub = sum(p in v3_hub_pairs for p in pairs)
        in_link = sum(p in v3_link_pairs for p in pairs)
        pls = {atlas[v]["pleiotropy_ID"] for v in vs if atlas[v]["pleiotropy_ID"] not in (".", "")}
        if in_hub:                          # atlas hub = member-set inclusion or r2 >= 0.8
            status = "contains_atlas_hub"; n_supported += 1
        elif rm and max(rm) >= 0.2:
            status = "linked_but_no_atlas_hub"; n_weak += 1
        else:
            status = "no_linkage_evidence"; n_false += 1
        n_multi += len(pls) >= 2
        detail_rows.append(dict(rule=name, chr=c[0]["chr"], start=min(n["start"] for n in c),
                                end=max(n["end"] for n in c),
                                span_Mb=f"{(max(n['end'] for n in c) - min(n['start'] for n in c)) / 1e6:.2f}",
                                n_physical_QTLs=len(c), n_atlas_QTLs=len(vs),
                                n_traits=len({n["trait"] for n in c}), cross_trait_pairs=len(pairs),
                                pairs_r2_lt0_2=sum(x < 0.2 for x in rm), pairs_in_atlas_hub=in_hub,
                                pairs_in_atlas_linkage=in_link, atlas_hubs=";".join(sorted(pls)) or ".",
                                status=status, atlas_QTLs=";".join(vs)))
    rj = [qr2(*tuple(p)) for p in joined]
    rjm = [x for x in rj if not math.isnan(x)]
    miss_hub = v3_hub_pairs - joined
    miss_link = v3_link_pairs - joined
    hubs_missed = {atlas[next(iter(p))]["pleiotropy_ID"] for p in miss_hub}
    split_hubs = 0
    for pl in {r["pleiotropy_ID"] for r in atlas.values() if r["pleiotropy_ID"] not in (".", "")}:
        mem = [q for q, r in atlas.items() if r["pleiotropy_ID"] == pl]
        if any(frozenset((a, b)) in miss_hub for i, a in enumerate(mem) for b in mem[i + 1:]):
            split_hubs += 1
    hub_rows.append(collections.OrderedDict(
        rule=name, physical_hubs=len(comps),
        hubs_no_linkage_evidence=n_false, hubs_containing_atlas_hub=n_supported,
        hubs_linked_but_no_atlas_hub=n_weak, hubs_merging_ge2_atlas_hubs=n_multi,
        max_atlas_QTLs_in_one_hub=max(int(d["n_atlas_QTLs"]) for d in detail_rows if d["rule"] == name),
        joined_cross_trait_pairs=len(joined), joined_pairs_measured=len(rjm),
        joined_r2_lt0_2=sum(x < 0.2 for x in rjm), frac_joined_r2_lt0_2=f"{sum(x < 0.2 for x in rjm) / len(rjm):.3f}",
        joined_r2_ge0_5=sum(x >= 0.5 for x in rjm),
        joined_pairs_in_atlas_hub=len(joined & v3_hub_pairs),
        joined_pairs_in_atlas_hub_or_linkage=len(joined & (v3_hub_pairs | v3_link_pairs)),
        atlas_hub_pairs_missed=len(miss_hub), atlas_hubs_split_or_missed=split_hubs,
        atlas_linkage_pairs_missed=len(miss_link)))


def write(name, rows):
    with open(os.path.join(HERE, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


write("layer1_summary.tsv", [dict(metric=k, value=v) for k, v in out.items()])
write("hub_summary.tsv", hub_rows)
write("hub_detail.tsv", detail_rows)
write("physical_layer1_qtls.tsv", [dict(id=q["id"], trait=q["trait"], chr=q["chr"], start=q["start"], end=q["end"],
                                        peak=q["peak"], n_events=len(q["events"]),
                                        atlas_QTLs=";".join(sorted(q["v3set"])) or ".") for q in pq])
for k, v in out.items():
    print(f"{k}\t{v}")
print()
for r in hub_rows:
    print("\t".join(f"{k}={v}" for k, v in r.items()))
