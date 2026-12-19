#!/usr/bin/env python3
"""Genotypes at the new lead A09__77399593 for the trajectory accessions and the 600-accession panel.

Source: the merged VCF 28_core_pop_PCA/work/03_merge/by_chr/all_samples.A09.vcf.gz (tabix extract newlead.tsv).
The original extracts (data/upstream/freq_trajectory/server_extract/geno_*.tsv) have no
record at this SNP, so each source sample is matched to its merged-VCF column, and the match is validated at an
existing atlas lead, A09__77714712 (checklead_all.vcf), against every original extract.
Output: new_lead_genotypes.tsv (source, sample, GT).
"""
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
EX = HERE.parents[2] / "data" / "upstream" / "freq_trajectory" / "server_extract"
def vcf(fn):
    rows = [l.rstrip("\n").split("\t") for l in open(HERE / fn) if l.strip()]
    hdr, rec = rows[0], rows[1]
    return {s: rec[i].split(":")[0] for i, s in enumerate(hdr) if i >= 9}, rec[3], rec[4]
chk, cref, calt = vcf("checklead_all.vcf"); new, nref, nalt = vcf("newlead.tsv")
names = list(chk)
PREFIX = {"CORE600": "", "WILD": "WILD__", "JFY": "JFY__", "YMJFY_104": "JFY__", "HZG": "HZG__", "DXM": "DXM__",
          "ZXL": "ZXL__", "MZY": "MZY1081__"}      # explicit, because sample names recur across sources
def match(src, s):
    v = PREFIX[src] + s
    return v if v in chk else None
norm = {"0|0": "0/0", "0|1": "0/1", "1|0": "0/1", "1|1": "1/1"}
out = []; report = []
for f in sorted(EX.glob("geno_*.tsv")):
    src = f.stem[5:]
    h = open(EX / f"geno_{src}.hdr").read().strip()
    hdr = h.split("\t") if "\t" in h else ["CHROM", "POS", "REF", "ALT"] + h.split()
    hdr = hdr if hdr[0] == "CHROM" else ["CHROM", "POS", "REF", "ALT"] + hdr
    d = pd.read_csv(f, sep="\t", header=None, names=hdr, dtype=str)
    row = d[d.POS == "77714712"]
    assert len(row) == 1 and row.REF.iloc[0] == cref and row.ALT.iloc[0] == calt
    samples = hdr[4:]
    agree = tot = miss = 0
    for s in samples:
        v = match(src, s)
        if v is None:
            miss += 1; continue
        a, b = norm.get(row[s].iloc[0], row[s].iloc[0]), norm.get(chk[v], chk[v])
        if "." not in a and "." not in b:
            tot += 1; agree += a == b
        out.append(dict(source=src, sample=s, vcf_sample=v, GT=norm.get(new[v], new[v])))
    report.append(f"{src}: {len(samples)} samples, unmatched {miss}, concordance at A09__77714712 {agree}/{tot}")
    assert agree == tot, report[-1]
print("\n".join(report)); print("new lead REF/ALT:", nref, nalt)
pd.DataFrame(out).to_csv(HERE / "new_lead_genotypes.tsv", sep="\t", index=False)
