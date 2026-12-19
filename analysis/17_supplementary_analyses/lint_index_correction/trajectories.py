#!/usr/bin/env python3
"""Trajectory frequencies and k-means clusters for the corrected atlas (872 QTLs) -> data/assets/Figure4_cluster_freq.tsv.

1. Codes of the 249 trajectory accessions at the new lead A09__77399593 come from the merged VCF (newlead.tsv),
   with each accession taken from its original source extract (server_extract/geno_*). The mapping is validated
   by reproducing the published row of an existing A09 lead, A09__77714712, in panel_lead_class.tsv.
2. Elite-allele dosage (1 / 0.5 / 0) and group means over the 231 accessions of G1-G4 (sample_groups.tsv) follow
   the frequency audit, which reproduces every published
   frequency; this is re-checked here for all 871 kept QTLs.
3. K-means (k = 6) with the audit's procedure: Lloyd's algorithm from the published centers plus 100 k-means++
   starts, the solution of least inertia, labels matched to the published centers. On the 876 QTLs this procedure
   reproduces the published clusters exactly (audit_summary.json, refit_changed_membership = 0); this is asserted.
"""
import itertools
from pathlib import Path
import numpy as np
import pandas as pd
from idmap import QMAP, REMOVED, NEW_QTL

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
UP = ROOT / "data" / "upstream" / "freq_trajectory"
V6A = ROOT / "data" / "upstream" / "assets"; A7 = ROOT / "data" / "assets"
COLS = ["Freq_G1_Wild", "Freq_G2_Founder", "Freq_G3_Mainland", "Freq_G4_Xinjiang"]
LABELS = {0: "On-selecting", 1: "Inherent backbone", 2: "Temporarily forgotten", 3: "Inherent antagonistic",
          4: "Post-selection fixed", 5: "Unintentionally given-up"}
RES = {2, 3, 5}

lc = pd.read_csv(UP / "panel_lead_class.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("lead")
num = pd.read_csv(UP / "panel_876_numeric.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("QTL_ID")
samples = list(lc.columns[2:])
grp = pd.read_csv(ROOT / "data" / "upstream" / "frequency_audit" / "frequency" / "sample_groups.tsv", sep="\t")
groups = {g: list(s) for g, s in grp.groupby("group")["sample"]}
assert [len(groups[f"G{i}"]) for i in range(1, 5)] == [46, 34, 75, 76]

# ---------------------------------------------------------------- 1. codes at a lead from the merged VCF
PREFIX = {"WILD": "WILD__", "JFY": "JFY__", "YMJFY_104": "JFY__", "HZG": "HZG__", "DXM": "DXM__", "ZXL": "ZXL__",
          "MZY": "MZY1081__", "CORE600": ""}
src_of = {}
for f in sorted((UP / "server_extract").glob("geno_*.hdr")):
    h = f.read_text().strip(); h = h.split("\t") if "\t" in h else h.split()
    for s in (h[4:] if h[0] == "CHROM" else h):
        src_of.setdefault(s, []).append(f.stem[5:])
def vcf(fn):
    rows = [l.rstrip("\n").split("\t") for l in open(HERE / fn) if l.strip()]
    return {s: rows[1][i].split(":")[0].replace("|", "/") for i, s in enumerate(rows[0]) if i >= 9}
CODE = {"0/0": "2", "0/1": "H", "1/0": "H", "1/1": "1"}
def codes(gts):
    out = {}
    for s in samples:
        vals = {CODE.get(gts.get(PREFIX[src] + s), "NA") for src in src_of.get(s, []) if src != "CORE600"}
        vals.discard("NA")
        out[s] = vals.pop() if len(vals) == 1 else ("NA" if not vals else "CONFLICT")
    return out
chk = codes(vcf("checklead_all.vcf"))
pub = lc.loc["A09__77714712", samples]
agree = sum(chk[s] == pub[s] for s in samples); comparable = sum(pub[s] != "NA" and chk[s] != "NA" for s in samples)
mism = [(s, pub[s], chk[s]) for s in samples if pub[s] != "NA" and chk[s] != "NA" and pub[s] != chk[s]]
print(f"validation at A09__77714712: {agree}/{len(samples)} identical codes; called in both {comparable}; mismatches {mism}")
assert not mism and "CONFLICT" not in chk.values()
new = codes(vcf("newlead.tsv"))

# ---------------------------------------------------------------- 2. dosage and group frequencies
atl = pd.read_csv(A7 / "QTL_atlas_v3_typed.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("QTL_ID")
t1 = pd.read_csv(A7 / "T1_qtl_haplotype.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("QTL_ID")
fr6 = pd.read_csv(V6A / "Figure4_cluster_freq.tsv", sep="\t", dtype=str).set_index("QTL_ID")
dos = {"2": 0.0, "H": 0.5, "1": 1.0}
def gfreq(row):
    return [float(np.mean([float(row[s]) for s in groups[f"G{i}"] if row[s] != "NA"])) for i in range(1, 5)]
X, ids, fav, orig = [], [], [], []
for q in fr6.index:
    if q in REMOVED:
        continue
    f = gfreq(num.loc[q])
    assert all(abs(a - float(b)) < 5.1e-5 for a, b in zip(f, fr6.loc[q, COLS])), q
    X.append(f); ids.append(QMAP.get(q, q)); fav.append(fr6.at[q, "fav_allele"]); orig.append(int(fr6.at[q, "cluster"]))
elite = t1.at[NEW_QTL, "lead_Elite"]; assert elite == "REF"
newrow = {s: ("NA" if new[s] == "NA" else str(dos[new[s]] if elite == "ALT" else 1 - dos[new[s]])) for s in samples}
fnew = gfreq(newrow)
X.append(fnew); ids.append(NEW_QTL); fav.append(elite); orig.append(-1)
X = np.array(X); orig = np.array(orig)
print(f"{NEW_QTL}: Elite allele {elite}; frequencies G1-G4 " + ", ".join(f"{v:.3f}" for v in fnew) +
      f"; accessions called per group " + ", ".join(str(sum(newrow[s] != 'NA' for s in groups[f'G{i}'])) for i in range(1, 5)))

# ---------------------------------------------------------------- 3. k-means as in the audit
X6 = np.array([[float(v) for v in fr6.loc[q, COLS]] for q in fr6.index])
o6 = fr6.cluster.astype(int).values
centers = np.array([X6[o6 == k].mean(axis=0) for k in range(6)])
def lloyd(d, init, it=1000):
    c = init.copy()
    for _ in range(it):
        lab = ((d[:, None, :] - c[None]) ** 2).sum(2).argmin(1)
        n = np.array([d[lab == k].mean(0) if np.any(lab == k) else c[k] for k in range(6)])
        if np.max(abs(n - c)) < 1e-12:
            break
        c = n
    return lab, c, float(((d - c[lab]) ** 2).sum())
def kpp(d, seed):
    rng = np.random.default_rng(seed); c = [d[rng.integers(len(d))]]
    for _ in range(5):
        dd = ((d[:, None, :] - np.array(c)[None]) ** 2).sum(2).min(1)
        c.append(d[rng.choice(len(d), p=dd / dd.sum())])
    return np.array(c)
def align(nc):
    return np.array(min(itertools.permutations(range(6)), key=lambda p: sum(float(((nc[i] - centers[p[i]]) ** 2).sum()) for i in range(6))))
def refit(d):
    runs = [lloyd(d, centers)] + [lloyd(d, kpp(d, i)) for i in range(100)]
    best = min(runs, key=lambda t: t[2])
    return align(best[1])[best[0]], best[2], runs
lab6, _, _ = refit(X6)
assert (lab6 == o6).all(), "the audit procedure no longer reproduces the published clusters"
lab, inertia, runs = refit(X)
kept = orig >= 0
moved = [(ids[i], LABELS[orig[i]], LABELS[lab[i]]) for i in np.where(kept & (lab != orig))[0]]
print(f"872 QTLs: inertia {inertia:.4f}; kept QTLs that changed cluster: {len(moved)} {moved}")
print(f"{NEW_QTL} -> cluster {lab[-1]} ({LABELS[lab[-1]]})")
cnt = {LABELS[k]: int((lab == k).sum()) for k in range(6)}
print("cluster sizes:", cnt, "| reservoir", int(np.isin(lab, list(RES)).sum()), f"({100 * np.isin(lab, list(RES)).mean():.1f}%)")

out = pd.DataFrame({"QTL_ID": ids, "Trait": [atl.at[q, "Trait"] for q in ids], "fav_allele": fav, "cluster": lab,
                    "cluster_label": [LABELS[k] for k in lab]})
for j, c in enumerate(COLS):
    out[c] = [f"{v:.4f}" for v in X[:, j]]
# keep the published 4-decimal values for the kept QTLs (identical within rounding, asserted above)
for c in COLS:
    out.loc[kept, c] = [fr6.loc[q, c] for q in fr6.index if q not in REMOVED]
assert set(out.QTL_ID) == set(atl.index)
out.to_csv(A7 / "Figure4_cluster_freq.tsv", sep="\t", index=False)
pd.DataFrame({"sample": samples, "code_A09__77399593": [new[s] for s in samples],
              "Elite_dosage": [newrow[s] for s in samples]}).to_csv(HERE / "trajectory_codes_new_lead.tsv", sep="\t", index=False)
