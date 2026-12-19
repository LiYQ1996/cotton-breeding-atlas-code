#!/usr/bin/env python3
"""At/Dt distribution of the 876 atlas QTLs against two neutral expectations.

Expectations are taken from the TM-1 V2.1 (ZJU) reference, chromosomes A01-A13 and D01-D13 only
(chrom_stats.tsv: chromosome, length in bp, number of mRNA models):
  physical length  - QTLs scale with sequence length
  gene models      - QTLs scale with the number of genes
Each test is an exact two-sided binomial test of the At count; per trait class, P values are
Bonferroni-corrected over the six classes. The trait-to-class map is the one used for Figure 1 in v6.
"""
import collections
import csv
import os

from scipy.stats import binomtest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ATLAS = os.path.join(ROOT, "data", "assets", "QTL_atlas_v3_typed.tsv")   # v7: HZG486 lint index correction

TRAIT_MAP = {
    "FL": "Fiber Quality", "FS": "Fiber Quality", "FE": "Fiber Quality", "FM": "Fiber Quality",
    "FU": "Fiber Quality", "FR": "Fiber Quality", "MAT": "Fiber Quality", "SCI": "Fiber Quality",
    "LP": "Yield Component", "SI": "Yield Component", "LI": "Yield Component", "BW": "Yield Component",
    "BN": "Yield Component", "FBN": "Yield Component", "FWPB": "Yield Component", "YIELD": "Yield Component",
    "C18_1": "Seed Composition", "C18_2": "Seed Composition", "OC": "Seed Composition",
    "Protein": "Seed Composition", "Oil": "Seed Composition", "PP": "Maturity Related", "FT": "Maturity Related",
    "OT": "Maturity Related", "PH": "Plant Architecture", "FFBP": "Plant Architecture", "HFFBF": "Plant Architecture",
    "VW": "Biotic Stress", "FW": "Biotic Stress"}
ORDER = ["Fiber Quality", "Yield Component", "Plant Architecture", "Biotic Stress", "Maturity Related",
         "Seed Composition"]

length, genes = collections.Counter(), collections.Counter()
with open(os.path.join(HERE, "chrom_stats.tsv")) as f:
    for chrom, bp, n in csv.reader(f, delimiter="\t"):
        if len(chrom) == 3 and chrom[0] in "AD" and chrom[1:].isdigit():
            length[chrom[0]] += int(bp)
            genes[chrom[0]] += int(n)
p_len = length["A"] / (length["A"] + length["D"])
p_gene = genes["A"] / (genes["A"] + genes["D"])

with open(ATLAS, newline="") as f:
    atlas = list(csv.DictReader(f, delimiter="\t"))
assert len(atlas) == 872
unmapped = sorted({r["Trait"] for r in atlas} - set(TRAIT_MAP))
assert not unmapped, unmapped

groups = collections.defaultdict(lambda: collections.Counter())
for r in atlas:
    sg = r["Chr"][0]
    groups["All"][sg] += 1
    groups[TRAIT_MAP[r["Trait"]]][sg] += 1

rows = []
for g in ["All"] + ORDER:
    a, d = groups[g]["A"], groups[g]["D"]
    n = a + d
    pl = binomtest(a, n, p_len).pvalue
    pg = binomtest(a, n, p_gene).pvalue
    k = 1 if g == "All" else len(ORDER)
    rows.append(dict(group=g, At=a, Dt=d, At_frac=f"{a / n:.3f}",
                     exp_At_length=f"{n * p_len:.1f}", P_length=f"{pl:.2e}", P_length_bonf=f"{min(1, pl * k):.2e}",
                     exp_At_genes=f"{n * p_gene:.1f}", P_genes=f"{pg:.2e}", P_genes_bonf=f"{min(1, pg * k):.2e}",
                     QTL_per_100Mb_At=f"{a / length['A'] * 1e8:.1f}", QTL_per_100Mb_Dt=f"{d / length['D'] * 1e8:.1f}",
                     QTL_per_1k_genes_At=f"{a / genes['A'] * 1e3:.2f}", QTL_per_1k_genes_Dt=f"{d / genes['D'] * 1e3:.2f}"))

with open(os.path.join(HERE, "subgenome_summary.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)

# Leave-one-chromosome-out on the gene-number expectation: which chromosome drives the Dt excess?
chrom_genes = {}
with open(os.path.join(HERE, "chrom_stats.tsv")) as f:
    for chrom, bp, n in csv.reader(f, delimiter="\t"):
        if len(chrom) == 3 and chrom[0] in "AD" and chrom[1:].isdigit():
            chrom_genes[chrom] = int(n)
per_chrom = collections.Counter(r["Chr"] for r in atlas)
loo = []
for c in sorted(chrom_genes):
    ga = genes["A"] - (chrom_genes[c] if c[0] == "A" else 0)
    gd = genes["D"] - (chrom_genes[c] if c[0] == "D" else 0)
    a = groups["All"]["A"] - (per_chrom[c] if c[0] == "A" else 0)
    d = groups["All"]["D"] - (per_chrom[c] if c[0] == "D" else 0)
    loo.append(dict(dropped=c, QTL_on_chrom=per_chrom[c], At=a, Dt=d, exp_At_genes=f"{(a + d) * ga / (ga + gd):.1f}",
                    P_genes=f"{binomtest(a, a + d, ga / (ga + gd)).pvalue:.2e}"))
with open(os.path.join(HERE, "leave_one_chrom_out.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(loo[0]), delimiter="\t")
    w.writeheader()
    w.writerows(loo)

print(f"At length {length['A']:,} bp, Dt {length['D']:,} bp, At share {p_len:.3f}")
print(f"At genes {genes['A']:,}, Dt {genes['D']:,}, At share {p_gene:.3f}")
for r in rows:
    print(r)
