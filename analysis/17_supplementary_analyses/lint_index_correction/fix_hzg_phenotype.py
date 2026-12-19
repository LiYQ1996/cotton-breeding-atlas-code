#!/usr/bin/env python3
"""Corrected copy of the HZG486 phenotype table for v7 (data/assets/phenotype/HZG_486acc_phenotype.txt).

LI_2017_KRL = SI_2017_KRL x LP_2017_KRL / (100 - LP_2017_KRL); LI_AVE = mean of LI_2016_KRL and the corrected
LI_2017_KRL over the available years (the original LI_AVE used the same rule, checked below).
All other columns, the UTF-16 encoding and the CRLF line ends are kept. Source: the v6 assets copy.
"""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "data" / "upstream" / "assets" / "phenotype" / "HZG_486acc_phenotype.txt"
DST = ROOT / "data" / "assets" / "phenotype" / "HZG_486acc_phenotype.txt"
raw = SRC.read_bytes().decode("utf-16")
lines = raw.split("\r\n")
hdr = lines[0].split("\t"); ix = {h: i for i, h in enumerate(hdr)}
def num(x):
    try:
        return float(x)
    except ValueError:
        return None
out = [lines[0]]; n_fix = 0; ave_checked = 0
for ln in lines[1:]:
    if not ln:
        out.append(ln); continue
    f = ln.split("\t")
    lp, si, li16, li17, ave = (num(f[ix[k]]) for k in ("LP_2017_KRL", "SI_2017_KRL", "LI_2016_KRL", "LI_2017_KRL", "LI_AVE"))
    if li17 is not None and ave is not None:      # the original average rule
        exp = li17 if li16 is None else (li16 + li17) / 2
        assert abs(exp - ave) < 1e-6, (f[0], exp, ave); ave_checked += 1
    if lp is not None and si is not None:
        new17 = si * lp / (100 - lp)
        f[ix["LI_2017_KRL"]] = f"{new17:.10g}"
        f[ix["LI_AVE"]] = f"{(new17 if li16 is None else (li16 + new17) / 2):.10g}"
        n_fix += 1
    out.append("\t".join(f))
DST.write_bytes("\r\n".join(out).encode("utf-16"))
print(f"rows corrected {n_fix}; original LI_AVE rule confirmed on {ave_checked} rows; written {DST}")
