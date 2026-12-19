#!/usr/bin/env python3
"""How often does a signal that a single study saw only once gain support from another study after merging?

Input units: the 2,126 detection events (cohort x trait x environment clumps) parsed from the archived
.clumped files with the atlas pipeline's own parser and trait normalization, assigned to atlas v3@876
QTLs through layer1_r2_final.tsv (member peaks). Multi-environment means (BLUP/AVE/MEAN) are not counted
as field environments.

Per QTL and detecting cohort, the number of distinct field environments is counted. Classes:
  within-study replicated   >= 2 field environments in at least one cohort
  cross-study only          no cohort has >= 2 field environments, but >= 2 cohorts detected it
  single study, single env  one cohort, <= 1 field environment (mean-only detections listed separately)
Field reproduction (Table S19a, 600-accession panel, trials not used to build the atlas) is tabulated by class.
"""
import collections
import contextlib
import csv
import io
import math
import os
import sys

import openpyxl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PILOT = os.path.join(ROOT, "atlas_construction")
R = os.path.join(ROOT, "data", "atlas_frozen")
sys.path.insert(0, os.path.join(ROOT, "analysis", "17_supplementary_analyses", "lint_index_correction"))
import corrected_inputs  # noqa: E402  v7: HZG486 lint index correction (events and atlas build files)
R = str(corrected_inputs.ATLAS_DIR)
S19 = os.path.join(ROOT, "data", "upstream", "Table_S19_independent_validation.xlsx")
sys.path.insert(0, PILOT)
with contextlib.redirect_stdout(io.StringIO()):
    import sop_merge as sop  # noqa: E402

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
assert len(events) == 2121


def read_tsv(name):
    with open(os.path.join(R, name), newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


atlas = {r["QTL_ID"]: r for r in read_tsv("QTL_atlas_v3_typed.tsv")}
peak2qtl = {(r["Trait"], r["Peak_variant"]): q for q, r in atlas.items()}
ev2q = {}
for r in read_tsv("layer1_r2_final.tsv"):
    q = peak2qtl[(r["trait"], r["peak"])]
    for pk in r["member_peaks"].split(";"):
        ev2q[(r["trait"], pk)] = q

per = collections.defaultdict(lambda: collections.defaultdict(set))   # qtl -> cohort -> envs (incl. MEAN)
for e in events:
    q = ev2q.get((e["trait"], e["peak"]))
    if q:
        per[q][e["cohort"]].add(e["env"])
assert len(per) == 872, len(per)


def field(envs):
    return {x for x in envs if not x.endswith("__MEAN")}


rows = []
for q, bc in per.items():
    nf = {c: len(field(v)) for c, v in bc.items()}
    n_coh = len(bc)
    if max(nf.values()) >= 2:
        cls = "within_study_replicated"
    elif n_coh >= 2:
        cls = "cross_study_only"
    elif max(nf.values()) == 1:
        cls = "single_study_single_env"
    else:
        cls = "single_study_mean_only"
    rows.append(dict(QTL_ID=q, Trait=atlas[q]["Trait"], n_cohorts=n_coh,
                     cohorts=";".join(f"{c}:{nf[c]}f{'+M' if len(bc[c]) > nf[c] else ''}" for c in sorted(bc)),
                     max_field_envs_one_cohort=max(nf.values()),
                     total_field_envs=sum(nf.values()), cls=cls))

# cross-check against the atlas columns
mismatch = sum(int(atlas[r["QTL_ID"]]["N_cohorts"]) != r["n_cohorts"] for r in rows)

# cohort-level view: QTL x cohort records that the cohort alone saw in <= 1 field environment
rec = [(q, c, len(field(v))) for q, bc in per.items() for c, v in bc.items()]
single_rec = [(q, c) for q, c, n in rec if n <= 1]
rescued = [(q, c) for q, c in single_rec if len(per[q]) >= 2]

# field reproduction by class
wb = openpyxl.load_workbook(S19, read_only=True, data_only=True)
ws = wb["Table S19a"]
it = ws.iter_rows(values_only=True)
for row in it:
    if row and row[0] == "QTL_ID":
        hdr = list(row)
        break
s19 = {}
for row in it:
    if row and row[0]:
        d = dict(zip(hdr, row))
        s19[d["QTL_ID"]] = d
cls_of = {r["QTL_ID"]: r["cls"] for r in rows}
repro = collections.defaultdict(lambda: [0, 0, 0, 0])   # tested, reproduced, significant, reproduced&sig
for q, d in s19.items():
    k = cls_of[q]
    repro[k][0] += 1
    repro[k][1] += d["reproduced"] == "yes"
    repro[k][2] += d["significant"] == "yes"
    repro[k][3] += d["reproduced"] == "yes" and d["significant"] == "yes"

# opportunity: was the QTL's trait analysed in another cohort at all? (phenotype file headers)
PHENO = os.path.join(ROOT, "data", "assets", "phenotype")
PHENO_FILES = {"DXM": "DXM_1202acc_phenotype.txt", "FL258": "FL_258acc_phenotype.txt",
               "HZG": "HZG_486acc_phenotype.txt", "MAGIC": "LYQ_920acc_phenotype.txt",
               "MZY1081": "MZY_1081acc_phenotype.txt", "MZY419": "MZY_419acc_phenotype.txt",
               "ZXL": "ZXL_267acc_phenotype.txt"}


def header(path):
    raw = open(path, "rb").read(200_000)
    for enc in ("utf-16", "utf-8-sig", "utf-8", "latin-1"):
        try:
            txt = raw.decode(enc)
            if "Sample" in txt.splitlines()[0]:
                return txt.splitlines()[0].split("\t")
        except (UnicodeDecodeError, IndexError):
            continue
    raise ValueError(path)


measured = {}
for coh, fn in PHENO_FILES.items():
    ts = set()
    for col in header(os.path.join(PHENO, fn))[1:]:
        t, _ = sop.decode_name(col.strip())
        if t:
            ts.add(TRAIT_REMAP.get(t, t))
    if coh == "FL258":
        ts.discard("VW")                      # excluded from the atlas events as well
    measured[coh] = ts
opp_rec = [(q, c) for q, c in single_rec
           if any(atlas[q]["Trait"] in measured[o] for o in measured if o != c)]
opp_rescued = [(q, c) for q, c in opp_rec if len(per[q]) >= 2]
opp_qtl = [q for q in per if sum(atlas[q]["Trait"] in measured[o] for o in measured) >= 2]
opp_qtl_multi = [q for q in opp_qtl if len(per[q]) >= 2]
with open(os.path.join(HERE, "traits_by_cohort.tsv"), "w") as f:
    f.write("cohort\ttraits\n")
    for c in sorted(measured):
        f.write(f"{c}\t{','.join(sorted(measured[c]))}\n")

# cohort pairs behind cross-study-only QTLs
pairs = collections.Counter()
for r in rows:
    if r["cls"] == "cross_study_only":
        cs = sorted(per[r["QTL_ID"]])
        pairs["+".join(cs)] += 1

order = ["within_study_replicated", "cross_study_only", "single_study_single_env", "single_study_mean_only"]
cnt = collections.Counter(r["cls"] for r in rows)
summary = []
for k in order:
    t, rp, sg, rs = repro[k]
    summary.append(dict(cls=k, n_QTL=cnt[k], frac=f"{cnt[k] / 872:.3f}", field_tested=t, field_reproduced=rp,
                        pct_reproduced=f"{100 * rp / t:.1f}" if t else "",
                        significant=sg, pct_reproduced_of_significant=f"{100 * rs / sg:.1f}" if sg else ""))

with open(os.path.join(HERE, "qtl_support_classes.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
with open(os.path.join(HERE, "class_summary.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0]), delimiter="\t"); w.writeheader(); w.writerows(summary)
with open(os.path.join(HERE, "cross_study_cohort_pairs.tsv"), "w", newline="") as f:
    f.write("cohorts\tn_QTL\n")
    for k, v in pairs.most_common():
        f.write(f"{k}\t{v}\n")

print("N_cohorts mismatches vs atlas:", mismatch)
print("QTL x cohort records:", len(rec), "| single-env in that cohort:", len(single_rec),
      "| of these, QTL also detected in another cohort:", len(rescued),
      f"({100 * len(rescued) / len(single_rec):.1f}%)")
print("QTLs detected in >=2 cohorts:", sum(r["n_cohorts"] >= 2 for r in rows))
print("single-env records whose trait was analysed in another cohort:", len(opp_rec),
      "| detected there:", len(opp_rescued), f"({100 * len(opp_rescued) / len(opp_rec):.1f}%)")
print("QTLs whose trait was analysed in >=2 cohorts:", len(opp_qtl), "| detected in >=2:", len(opp_qtl_multi),
      f"({100 * len(opp_qtl_multi) / len(opp_qtl):.1f}%)")
print({c: len(t) for c, t in measured.items()})
for s in summary:
    print(s)
print(pairs.most_common(12))
