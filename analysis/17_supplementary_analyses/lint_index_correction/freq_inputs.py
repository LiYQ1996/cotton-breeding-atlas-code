#!/usr/bin/env python3
"""v7 copies of the trajectory inputs used by the server frequency tests,
after the HZG486 lint index correction: removed QTLs dropped, GH-A02-LI2 renamed, GH-A09-LI1 added from
trajectory_codes_new_lead.tsv (trajectories.py). Output: freq_inputs_corrected/.
The new era-frequency row is checked against data/assets/Figure4_cluster_freq.tsv.
"""
from pathlib import Path
import pandas as pd
from idmap import QMAP, REMOVED, NEW_QTL

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
UP = ROOT / "data" / "upstream" / "freq_trajectory"
A7 = HERE.parents[2] / "data" / "assets"
OUT = HERE / "freq_inputs_corrected"; OUT.mkdir(exist_ok=True)
LEAD = "A09__77399593"
tc = pd.read_csv(HERE / "trajectory_codes_new_lead.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
grp = pd.read_csv(ROOT / "data" / "upstream" / "frequency_audit" / "frequency" / "sample_groups.tsv", sep="\t")
fr7 = pd.read_csv(A7 / "Figure4_cluster_freq.tsv", sep="\t", dtype=str).set_index("QTL_ID")
rd = lambda f: pd.read_csv(UP / f, sep="\t", dtype=str, keep_default_na=False)

def fix(df, col="QTL_ID"):
    df = df[~df[col].isin(REMOVED)].copy(); df[col] = df[col].map(lambda q: QMAP.get(q, q)); return df

num = fix(rd("panel_876_numeric.tsv"))
samples = list(num.columns[4:])
num = pd.concat([num, pd.DataFrame([{"QTL_ID": NEW_QTL, "Trait": "LI", "lead_snp": LEAD, "fav_allele": "REF",
                                     **{s: tc.at[s, "Elite_dosage"] for s in samples}}])], ignore_index=True)
num.to_csv(OUT / "panel_876_numeric.tsv", sep="\t", index=False)

era = fix(rd("panel_876_era_freq.tsv"))
row = {"QTL_ID": NEW_QTL, "Trait": "LI", "lead_snp": LEAD, "fav_allele": "REF"}
for i, nm in enumerate(["Wild", "Founder", "Mainland", "Xinjiang"], 1):
    v = [float(tc.at[s, "Elite_dosage"]) for s in grp[grp.group == f"G{i}"]["sample"] if tc.at[s, "Elite_dosage"] != "NA"]
    row[f"Freq_G{i}_{nm}"] = f"{sum(v) / len(v):.4f}"; row[f"n_G{i}_{nm}"] = str(len(v))
    assert row[f"Freq_G{i}_{nm}"] == fr7.at[NEW_QTL, f"Freq_G{i}_{nm}"]
era = pd.concat([era, pd.DataFrame([row])], ignore_index=True)
era.to_csv(OUT / "panel_876_era_freq.tsv", sep="\t", index=False)

lc = rd("panel_lead_class.tsv")
assert LEAD not in set(lc.lead)
lc = pd.concat([lc, pd.DataFrame([{"lead": LEAD, "REF": "T", "ALT": "C", **{s: tc.at[s, "code_A09__77399593"] for s in lc.columns[3:]}}])],
               ignore_index=True)
lc.to_csv(OUT / "panel_lead_class.tsv", sep="\t", index=False)

lm = fix(rd("lead_map_876.tsv"))
lm = pd.concat([lm, pd.DataFrame([{"QTL_ID": NEW_QTL, "Trait": "LI", "direction": "higher", "lead_snp": LEAD, "CHR": "A09",
                                   "POS": "77399593", "lead_Elite": "REF", "lead_Mid": "het", "lead_Bad": "ALT"}])], ignore_index=True)
lm.to_csv(OUT / "lead_map_876.tsv", sep="\t", index=False)
for d, n in ((num, "numeric"), (era, "era"), (lm, "lead_map")):
    assert len(d) == 872 and set(d.QTL_ID) == set(fr7.index), n
print("written", OUT, "| new era row", {k: v for k, v in row.items() if k.startswith(("Freq", "n_"))})
