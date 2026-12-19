#!/usr/bin/env python3
"""Within-environment relation of fiber maturity (MAT) to micronaire and other HFT9000 readings, MZY419.
Reads data/assets/phenotype/MZY_419acc_phenotype.txt (read only). Prints per-environment r(MAT, FM)
and R² of MAT on FM, FS, FE, FL, FU (ordinary least squares with intercept)."""
import os, numpy as np, pandas as pd
P = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "assets", "phenotype", "MZY_419acc_phenotype.txt")
d = pd.read_csv(P, sep="\t")
envs = sorted({c.split("-", 1)[1] for c in d.columns if c.startswith("MAT-") and "AVE" not in c})
rows = []
for e in envs:
    cols = {t: f"{t}-{e}" for t in ["MAT", "FM", "FS", "FE", "FL", "FU"]}
    if not all(c in d for c in cols.values()):
        continue
    x = d[list(cols.values())].apply(pd.to_numeric, errors="coerce").dropna()
    y = x[cols["MAT"]].values
    X = np.column_stack([np.ones(len(x))] + [x[cols[t]].values for t in ["FM", "FS", "FE", "FL", "FU"]])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r2 = 1 - ((y - X @ beta) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    rows.append((e, len(x), np.corrcoef(y, x[cols["FM"]])[0, 1], r2))
out = pd.DataFrame(rows, columns=["env", "n", "r_MAT_FM", "R2_five_readings"])
print(out.round(3).to_string(index=False))
print("r range", out.r_MAT_FM.min().round(2), out.r_MAT_FM.max().round(2), "| R2 range", out.R2_five_readings.min().round(2), out.R2_five_readings.max().round(2))
out.to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mat_fm_by_env.tsv"), sep="\t", index=False)
