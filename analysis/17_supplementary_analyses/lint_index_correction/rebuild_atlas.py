#!/usr/bin/env python3
"""Rebuild the QTL atlas after correcting the HZG486 lint index phenotypes (LI_2017_KRL, LI_AVE).

LI_2017_KRL had been computed as SI x (1 - LP) instead of SI x LP / (1 - LP); LI_AVE averaged it with 2016.
The corrected phenotypes were re-run with EMMAX (BN kinship) and clumped as in the original pipeline
(run2.sh, clump.sh). The original phenotypes reproduce the published HZG LI clumps exactly.

Delta applied to the frozen atlas v3@876 (data/atlas_frozen):
  removed events: the 3 LI_2017_KRL and 3 LI_AVE events of HZG486 (corrected scans give none of them)
  added event:    LI, A09, HZG486, LI__MEAN, A09__77399593 (corrected LI_AVE)
Layer1 for LI is redone on the affected chromosomes; the new lead has r2 < 0.5 with every A09 lead and no
other LI event on A09, so it forms its own QTL. Bounds of the new QTL are the r2 >= 0.2 extension in HZG486
(r2/win_new.raw), with the rule of extend_bounds_all.py (window 2 Mb, gap 300 kb, n >= 20).
Layer2a (linkage clusters), Layer2b (hubs) and the type columns are then recomputed for the whole atlas from
the frozen cross-trait r2 pairs (cluster_833.pairs.tsv) plus the new pairs, with the frozen algorithms
(r2_cluster_833.py, l2b_833.py, add_type_columns.py) and contiguous numbering. QTL IDs are renumbered within
chromosome and trait by clump start, as in build_v3_layer1.py.

The script first runs the same recomputation without the delta and asserts that it reproduces every ID and
every linkage, hub and type column of the frozen atlas.

Outputs (this folder): QTL_atlas_v3_LIfix.tsv, id_map.tsv, rebuild_atlas.log
"""
import itertools
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FZ = HERE.parents[2] / "data" / "atlas_frozen"
COHMAP = {"1_DXM_1688": "DXM", "2_FL_258": "FL258", "3_HZG_486": "HZG", "4_MAGIC_920": "MAGIC",
          "5_MZY_1081": "MZY1081", "6_MZY_419": "MZY419", "7_ZXL_267": "ZXL"}
R2_CLUSTER, R2_SV, SV_SPAN, PLEIO_R2 = 0.5, 0.8, 2_000_000, 0.8
log_lines = []
def log(*a):
    s = " ".join(str(x) for x in a); log_lines.append(s); print(s)

atlas0 = pd.read_csv(FZ / "QTL_atlas_v3_typed.tsv", sep="\t", dtype=str, keep_default_na=False)
pairs0 = pd.read_csv(FZ / "cluster_833.pairs.tsv", sep="\t", dtype=str, keep_default_na=False)
assert len(atlas0) == 876

# ------------------------------------------------------------------ recomputation (frozen algorithms)
def fnum(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")

def layer2(atlas, pairs):
    """Layer1 IDs, Layer2a, Layer2b and type columns. atlas rows carry a provisional key 'key'."""
    a = atlas.copy()
    a["_s"] = a.Start_clump_orig.astype(int)
    a = a.sort_values(["Chr", "Trait", "_s"], kind="stable").reset_index(drop=True)
    cnt = defaultdict(int); ids = []
    for _, r in a.iterrows():
        cnt[(r.Chr, r.Trait)] += 1; ids.append(f"GH-{r.Chr}-{r.Trait}{cnt[(r.Chr, r.Trait)]}")
    a["QTL_ID"] = ids
    k2id = dict(zip(a.key, a.QTL_ID))
    pr = {}
    for _, p in pairs.iterrows():
        if p.QTL_a in k2id and p.QTL_b in k2id:
            pr[frozenset((k2id[p.QTL_a], k2id[p.QTL_b]))] = (fnum(p.r2), p.ref_cohort)
    pos = dict(zip(a.QTL_ID, a.Peak_position.astype(int)))
    # Layer2a
    lc = {}; gcid = 0
    for chrom in sorted(a.Chr.unique()):
        qs = sorted(a[a.Chr == chrom].QTL_ID, key=lambda q: pos[q])
        parent = {q: q for q in qs}
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]; x = parent[x]
            return x
        for x, y in itertools.combinations(qs, 2):
            rr = pr.get(frozenset((x, y)), (float("nan"), "NA"))[0]
            if rr == rr and rr >= R2_CLUSTER:
                parent[find(x)] = find(y)
        sub = defaultdict(list)
        for q in qs:
            sub[find(q)].append(q)
        for mem in sub.values():
            if len(mem) == 1:
                lc[mem[0]] = dict(lc=".", n="1", minr2="nan", lr="nan", span="0.00", ref="NA", sv="."); continue
            gcid += 1
            rs, lr, coh = [], [], defaultdict(int)
            for x, y in itertools.combinations(mem, 2):
                rr, bc = pr.get(frozenset((x, y)), (float("nan"), "NA"))
                if rr == rr:
                    rs.append(rr); coh[bc] += 1
                    if abs(pos[x] - pos[y]) > SV_SPAN:
                        lr.append(rr)
            minr = min(rs) if rs else float("nan")
            span = max(pos[m] for m in mem) - min(pos[m] for m in mem)
            lrmed = sorted(lr)[len(lr) // 2] if lr else float("nan")
            sv = "SV_nondecay" if (span > SV_SPAN and lr and lrmed >= R2_SV) else "."
            ref = max(coh, key=coh.get) if coh else "NA"
            for m in mem:
                lc[m] = dict(lc=f"LC{gcid:03d}", n=str(len(mem)), minr2=f"{minr:.3f}", lr=f"{lrmed:.3f}",
                             span=f"{span / 1e6:.2f}", ref=ref, sv=sv)
    # Layer2b
    trait = dict(zip(a.QTL_ID, a.Trait)); peak = dict(zip(a.QTL_ID, a.Peak_variant))
    order = list(a.QTL_ID)
    parent = {q: q for q in order}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for key, (rr, _) in pr.items():
        x, y = tuple(key)
        if trait[x] == trait[y]:
            continue
        if peak[x] == peak[y] or (rr == rr and rr >= PLEIO_R2):
            parent[find(x)] = find(y)
    groups = defaultdict(list)
    for q in order:
        groups[find(q)].append(q)
    plid, pln = {}, 0
    for g in sorted(groups.values(), key=lambda g: peak[g[0]]):
        if len({trait[q] for q in g}) >= 2:
            pln += 1
            for q in g:
                plid[q] = f"PL{pln:03d}"
    hub = defaultdict(list)
    for q, p in plid.items():
        hub[p].append(q)
    a["linkage_cluster_ID"] = [lc[q]["lc"] for q in a.QTL_ID]
    a["linkage_n_members"] = [lc[q]["n"] for q in a.QTL_ID]
    a["linkage_min_r2"] = [lc[q]["minr2"] for q in a.QTL_ID]
    a["linkage_lr_median_r2"] = [lc[q]["lr"] for q in a.QTL_ID]
    a["linkage_span_Mb"] = [lc[q]["span"] for q in a.QTL_ID]
    a["linkage_ref_cohort"] = [lc[q]["ref"] for q in a.QTL_ID]
    a["linkage_sv_flag"] = [lc[q]["sv"] for q in a.QTL_ID]
    a["In_SV_block"] = ["yes" if lc[q]["sv"] == "SV_nondecay" else "no" for q in a.QTL_ID]
    a["pleiotropy_ID"] = [plid.get(q, ".") for q in a.QTL_ID]
    a["pleiotropy_n_traits"] = [str(len({trait[m] for m in hub[plid[q]]})) if q in plid else "." for q in a.QTL_ID]
    a["pleiotropy_candidate"] = [("candidate(LD-inseparable)" if lc[q]["sv"] == "SV_nondecay" else "confident")
                                 if q in plid else "." for q in a.QTL_ID]
    ptype, pshared = {}, {}
    for p, mem in hub.items():
        pk = [pos[m] for m in mem]; sp = max(pk) - min(pk)
        insv = any(lc[m]["sv"] == "SV_nondecay" for m in mem)
        pshared[p] = "yes" if len(set(pk)) == 1 else "no"
        ptype[p] = "C_locked_multigene" if (insv or sp >= 1_000_000) else ("A_one_variant" if sp < 10_000 else "B_tight_linkage")
    a["pleiotropy_type"] = [ptype.get(plid.get(q), ".") for q in a.QTL_ID]
    a["pleio_shared_SNP"] = [pshared.get(plid.get(q), ".") for q in a.QTL_ID]
    a["linkage_tight"] = ["." if lc[q]["minr2"] in ("nan",) else ("tight" if float(lc[q]["minr2"]) >= 0.5 else "loose")
                          for q in a.QTL_ID]
    return a.drop(columns="_s"), k2id

COLS = ["QTL_ID", "linkage_cluster_ID", "linkage_n_members", "linkage_min_r2", "linkage_lr_median_r2",
        "linkage_span_Mb", "linkage_ref_cohort", "linkage_sv_flag", "In_SV_block", "pleiotropy_ID",
        "pleiotropy_n_traits", "pleiotropy_candidate", "pleiotropy_type", "pleio_shared_SNP", "linkage_tight"]

# ------------------------------------------------------------------ sanity: no delta reproduces the frozen atlas
base = atlas0.copy(); base["key"] = base.QTL_ID
chk, _ = layer2(base, pairs0)
f = atlas0.set_index("QTL_ID"); c = chk.set_index("key")
assert list(c.QTL_ID) == list(c.index) or set(c.QTL_ID) == set(f.index)
assert (c.QTL_ID == c.index).all(), "Layer1 numbering does not reproduce the frozen IDs"
bad = {col: int((c[col] != f.loc[c.index, col]).sum()) for col in COLS[1:]}
log("sanity check against frozen atlas, mismatching rows per column:", bad)
assert all(v == 0 for v in bad.values()), bad

# ------------------------------------------------------------------ delta
REMOVE = ["GH-A02-LI1", "GH-A07-LI5", "GH-A07-LI6", "GH-D05-LI1", "GH-D07-LI1"]
ev = pd.read_csv(FZ / "detection_events.tsv", sep="\t", dtype=str)
hzg_li = ev[(ev.trait == "LI") & (ev.cohort == "HZG")]
log("HZG486 LI events in the frozen atlas:", len(hzg_li), list(hzg_li.peak))
for q in REMOVE:   # every event of these QTLs is one of the six erroneous HZG events
    row = f.loc[q]
    assert row.GWAS_cohort_detecting == "HZG" and set(row.Environments.split(",")) <= {"2017_KRL", "LI__MEAN"}, q
assert f.loc["GH-A11-LI1"].Environments == "2016_KRL"

new = dict(QTL_ID="NEW-A09-LI", Trait="LI", Chr="A09", Start="76625130", End="77806970", Span_Mb="1.182",
           Peak_variant="A09__77399593", Peak_position="77399593", P_value="1.50e-07", N_sub_peaks="0",
           Sub_peaks="", ENV_NUM="1", ENV_NUM_real_field="0", Environments="LI__MEAN", N_cohorts="1",
           GWAS_cohort_detecting="HZG", N_member_SNPs="415", SV_reported="", SV_type="", SV_papers="",
           SV_source_coords="", Start_clump_orig="76918728", End_clump_orig="77806970")
atl = atlas0[~atlas0.QTL_ID.isin(REMOVE)].copy()
atl = pd.concat([atl, pd.DataFrame([new])], ignore_index=True).fillna("")
atl["key"] = atl.QTL_ID

# new pairs: the new lead against every A09 lead (r2/a09_*.raw, max over cohorts with n >= 20)
G = {}
for fn in sorted((HERE / "r2").glob("a09_*.raw")):
    d = pd.read_csv(fn, sep=r"\s+").iloc[:, 6:]
    d.columns = [x.rsplit("_", 1)[0] for x in d.columns]
    G[COHMAP[fn.stem[4:]]] = d
def r2(x, y):
    m = x.notna() & y.notna()
    if m.sum() < 20 or x[m].var() == 0 or y[m].var() == 0:
        return float("nan")
    return float(np.corrcoef(x[m], y[m])[0, 1] ** 2)
newp = []
for _, r in atlas0[atlas0.Chr == "A09"].iterrows():
    best, bc = float("nan"), "NA"
    for coh, d in G.items():
        if new["Peak_variant"] in d and r.Peak_variant in d:
            v = r2(d[new["Peak_variant"]], d[r.Peak_variant])
            if v == v and (best != best or v > best):
                best, bc = v, coh
    newp.append(dict(QTL_a="NEW-A09-LI", pos_a=new["Peak_position"], QTL_b=r.QTL_ID, pos_b=r.Peak_position,
                     dist=str(abs(int(r.Peak_position) - int(new["Peak_position"]))), ref_cohort=bc, r2=f"{best:.6f}"))
log("max r2 of the new lead with an A09 lead:", max(float(p["r2"]) for p in newp))
pairs = pd.concat([pairs0[~pairs0.QTL_a.isin(REMOVE) & ~pairs0.QTL_b.isin(REMOVE)], pd.DataFrame(newp)], ignore_index=True)

out, k2id = layer2(atl, pairs)
out = out.drop(columns="key")[atlas0.columns]
out.to_csv(HERE / "QTL_atlas_v3_LIfix.tsv", sep="\t", index=False)
log(f"QTLs: {len(atlas0)} -> {len(out)}")

# v7 assets: the v6 assets atlas equals the frozen atlas except that v6 renamed the label
# C_locked_multigene -> C_recombination_suppressed (asserted here); pair table with the new IDs
V6A = HERE.parents[2] / "data" / "upstream" / "assets"
V7A = HERE.parents[2] / "data" / "assets"
v6 = pd.read_csv(V6A / "QTL_atlas_v3_typed.tsv", sep="\t", dtype=str, keep_default_na=False)
d = (v6 != atlas0)
assert list(d.columns[d.any()]) == ["pleiotropy_type"]
assert set(zip(atlas0.pleiotropy_type[d.pleiotropy_type], v6.pleiotropy_type[d.pleiotropy_type])) == \
    {("C_locked_multigene", "C_recombination_suppressed")}
out7 = out.copy()
out7["pleiotropy_type"] = out7.pleiotropy_type.replace("C_locked_multigene", "C_recombination_suppressed")
out7.to_csv(V7A / "QTL_atlas_v3_typed.tsv", sep="\t", index=False)
p7 = pairs.copy()
p7["QTL_a"] = p7.QTL_a.map(k2id); p7["QTL_b"] = p7.QTL_b.map(k2id)
assert p7.QTL_a.notna().all() and p7.QTL_b.notna().all()
p7.to_csv(V7A / "cluster_833.pairs.tsv", sep="\t", index=False)
log(f"v7 assets written: atlas {len(out7)} rows, pairs {len(p7)} rows")

# ------------------------------------------------------------------ ID map (QTL, hub, linkage cluster)
rows = []
for old in atlas0.QTL_ID:
    rows.append(dict(kind="QTL", old=old, new=k2id.get(old, "removed")))
rows.append(dict(kind="QTL", old="(new)", new=k2id["NEW-A09-LI"]))
o = out.set_index("QTL_ID"); fz = atlas0.set_index("QTL_ID")
for col, kind in (("pleiotropy_ID", "hub"), ("linkage_cluster_ID", "linkage_cluster")):
    m = defaultdict(set)
    for old_q in fz.index:
        ov = fz.at[old_q, col]
        if ov == ".":
            continue
        nq = k2id.get(old_q)
        m[ov].add(o.at[nq, col] if nq in o.index else "removed")
    for ov in sorted(m):
        nv = sorted(m[ov] - {"removed"}) or ["dissolved"]
        rows.append(dict(kind=kind, old=ov, new=";".join(nv)))
idm = pd.DataFrame(rows)
idm.to_csv(HERE / "id_map.tsv", sep="\t", index=False)
chg = idm[(idm.old != idm.new)]
log("changed or removed identifiers:", len(chg))
for kind, g in chg.groupby("kind"):
    log(f"  {kind}: " + ", ".join(f"{a}->{b}" for a, b in zip(g.old, g.new)))
for col in ("pleiotropy_ID", "linkage_cluster_ID"):
    log(f"{col}: {fz[col].replace('.', np.nan).nunique()} -> {o[col].replace('.', np.nan).nunique()}")
log("QTLs in hubs:", int((fz.pleiotropy_ID != ".").sum()), "->", int((o.pleiotropy_ID != ".").sum()))
log("pleiotropy_type per QTL:", dict(Counter(o.pleiotropy_type)))
log("linkage_tight:", dict(Counter(o.linkage_tight)))
(HERE / "rebuild_atlas.log").write_text("\n".join(log_lines) + "\n", encoding="utf-8")
