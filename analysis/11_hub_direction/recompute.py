#!/usr/bin/env python3
"""Recompute hub synergy/antagonism with the Elite-allele rule (2026-11-15).

The v6 labels compared lead-SNP Elite genotype classes (REF / ALT / het) directly.
The manuscript defines a pair as
synergistic when the same allele is Elite for both traits. The Elite allele is the allele
that the Elite genotype carries in more copies than the Bad genotype, so a heterozygous
Elite genotype points to the allele opposite the Bad homozygote.

Every number is computed under both rules. The "class" rule must reproduce the v6 / R3 values
before the "allele" values are used.

Inputs (read only): data/assets/{T1_qtl_haplotype.tsv, QTL_atlas_v3_typed.tsv,
Figure4_cluster_freq.tsv, revision/hub_retyping.tsv, revision/ng_checks/*}, and Table S12 of
data/assets/Supplementary_Tables_S1-S21_LIfix.xlsx.
Outputs: summary.tsv, pair_labels.tsv, hub_labels.tsv, lp_focal_hubs.tsv, coupling.tsv in this folder.
"""
import csv, itertools, collections, os, sys
from scipy.stats import spearmanr, binomtest, mannwhitneyu
import openpyxl

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
A = os.path.join(ROOT, "data", "assets") + os.sep   # v7: HZG486 lint index correction
OUT = os.path.dirname(os.path.abspath(__file__))
SIX = {"FM", "PH", "FT", "OT", "PP", "HFFBF"}

def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))

T = {r["QTL_ID"]: r for r in tsv(A + "T1_qtl_haplotype.tsv")}
atlas = tsv(A + "QTL_atlas_v3_typed.tsv")
chrom = {r["QTL_ID"]: r["Chr"] for r in atlas}
hubs = collections.defaultdict(list)
for r in atlas:
    if r["pleiotropy_ID"] not in (".", ""):
        hubs[r["pleiotropy_ID"]].append(r["QTL_ID"])
retype = {r["pleiotropy_ID"]: r for r in tsv(A + "revision/hub_retyping.tsv")}
calls = {r["pair_id"]: r for r in tsv(A + "revision/ng_checks/pair_calls_compared.tsv")}
freq = {r["QTL_ID"]: r for r in tsv(A + "Figure4_cluster_freq.tsv")}
d14 = {q: float(r["Freq_G4_Xinjiang"]) - float(r["Freq_G1_Wild"]) for q, r in freq.items()}

wb = openpyxl.load_workbook(A + "Supplementary_Tables_S1-S21_LIfix.xlsx", read_only=True, data_only=True)
rows = list(wb["Table S12"].iter_rows(values_only=True))
hdr = next(i for i, r in enumerate(rows) if r and r[0] == "Trait_1")
s12 = [dict(zip(rows[hdr], r)) for r in rows[hdr + 1:] if r and r[0]]
pheno_r = {tuple(sorted((r["Trait_1"], r["Trait_2"]))): float(r["pooled_phenotypic_r"]) for r in s12}

def elite_allele(q):
    e, b = T[q]["lead_Elite"], T[q]["lead_Bad"]
    if e in ("REF", "ALT"):
        return e
    return {"REF": "ALT", "ALT": "REF"}.get(b)

def antagonistic(a, b, rule):
    if rule == "class":
        return T[a]["lead_Elite"] != T[b]["lead_Elite"]
    xa, xb = elite_allele(a), elite_allele(b)
    if xa is None or xb is None:
        sys.exit(f"undefined Elite allele: {a} {b}")
    return xa != xb

def pair_id(h, a, b):
    k1, k2 = f"{h}:{a}|{b}", f"{h}:{b}|{a}"
    return k1 if k1 in calls else (k2 if k2 in calls else None)

def hub_class(call_list):
    if any(c == "distinct" for c in call_list):
        return "distinct"
    if any(c == "shared" for c in call_list):
        return "shared"
    return "unresolved"

def analyse(rule, drop=frozenset()):
    res = {}
    plabels = []
    hub_ant = {}
    ant_pairs = collections.defaultdict(list)
    trait_rel = collections.defaultdict(dict)  # hub -> (t1,t2) -> antagonistic?
    for h, qs in sorted(hubs.items()):
        any_ant = False
        for a, b in itertools.combinations(sorted(qs), 2):
            ta, tb = T[a]["Trait"], T[b]["Trait"]
            if ta == tb or ta in drop or tb in drop:
                continue
            ant = antagonistic(a, b, rule)
            any_ant |= ant
            key = tuple(sorted((ta, tb)))
            trait_rel[h][key] = trait_rel[h].get(key, False) or ant
            plabels.append((h, a, b, ta, tb, "antagonistic" if ant else "synergistic"))
            if ant:
                ant_pairs[h].append((a, b))
        if trait_rel[h]:
            hub_ant[h] = any_ant
    res["hubs"] = len(hub_ant)
    res["antagonistic_hubs"] = sum(hub_ant.values())
    res["synergistic_hubs"] = res["hubs"] - res["antagonistic_hubs"]
    # colocalization class of antagonistic hubs, judged on antagonistic pairs
    single, multi = collections.Counter(), collections.Counter()
    both_shared = 0
    for h, ant in hub_ant.items():
        if not ant:
            continue
        if h == "PL031":
            single["inversion"] += 1; multi["inversion"] += 1
            continue
        pids = [pair_id(h, a, b) for a, b in ant_pairs[h]]
        pids = [p for p in pids if p]
        s = hub_class([calls[p]["abf_call"] for p in pids])
        m = hub_class([calls[p]["final_call"] for p in pids])
        single[s] += 1; multi[m] += 1
        both_shared += (s == "shared" and m == "shared")
    res["single_shared/distinct/unresolved/inv"] = f'{single["shared"]}/{single["distinct"]}/{single["unresolved"]}/{single["inversion"]}'
    res["multi_shared/distinct/unresolved/inv"] = f'{multi["shared"]}/{multi["distinct"]}/{multi["unresolved"]}/{multi["inversion"]}'
    res["testable_antagonistic_hubs"] = res["antagonistic_hubs"] - (1 if hub_ant.get("PL031") else 0)
    res["shared_in_both_tests"] = both_shared
    # lint percentage
    lp_partner_hubs = collections.defaultdict(set)
    for h, rel in trait_rel.items():
        for (t1, t2), ant in rel.items():
            if ant and "LP" in (t1, t2):
                lp_partner_hubs[t2 if t1 == "LP" else t1].add(h)
    lp_hubs = set().union(*lp_partner_hubs.values()) if lp_partner_hubs else set()
    res["LP_opposed_traits"] = len(lp_partner_hubs)
    res["LP_opposed_traits_list"] = ",".join(sorted(lp_partner_hubs))
    res["LP_SI_hubs"] = len(lp_partner_hubs.get("SI", ()))
    res["LP_FM_hubs"] = len(lp_partner_hubs.get("FM", ()))
    res["LP_antagonistic_hubs"] = len(lp_hubs)
    res["LP_antagonistic_hubs_D03"] = sum(1 for h in lp_hubs if any(chrom[q] == "D03" for q in hubs[h]))
    res["LP_hubs_with_SI_or_FM"] = len(lp_partner_hubs.get("SI", set()) | lp_partner_hubs.get("FM", set()))
    res["FM_MAT_hubs"] = sum(1 for h, rel in trait_rel.items() if rel.get(("FM", "MAT")))
    lp_q_ant = sorted({q for h in lp_hubs for q in hubs[h] if T[q]["Trait"] == "LP"})
    res["LP_QTLs_in_LP_antagonistic_hubs"] = len(lp_q_ant)
    # concordance with phenotypic correlation (Table S12 phenotypes)
    syn, ant = collections.Counter(), collections.Counter()
    for h, rel in trait_rel.items():
        for k, a in rel.items():
            (ant if a else syn)[k] += 1
    keys = [k for k in pheno_r if (syn[k] + ant[k]) > 0 and not (set(k) & drop)]
    coupling = {k: syn[k] - ant[k] for k in keys}
    rho, p = spearmanr([coupling[k] for k in keys], [pheno_r[k] for k in keys])
    res["spearman_rho"] = round(rho, 3); res["spearman_P"] = f"{p:.2e}"; res["spearman_n"] = len(keys)
    # pre-specified LP focal test: LP-favorable change vs mean change of antagonistic partners
    focal = []
    for h in sorted(lp_hubs):
        lpq = [q for q in hubs[h] if T[q]["Trait"] == "LP"]
        partners = sorted(t for (t1, t2), a in trait_rel[h].items() if a and "LP" in (t1, t2) for t in (t1, t2) if t != "LP")
        pq = [q for q in hubs[h] if T[q]["Trait"] in partners]
        f = sum(d14[q] for q in lpq) / len(lpq)
        pm = sum(d14[q] for q in pq) / len(pq)
        win = 1 if f > pm + 1e-9 else (-1 if f < pm - 1e-9 else 0)
        focal.append((h, round(f, 4), round(pm, 4), win, ",".join(partners)))
    wins = sum(1 for x in focal if x[3] == 1); scored = sum(1 for x in focal if x[3] != 0)
    res["LP_focal_wins/scored"] = f"{wins}/{scored}"
    res["LP_focal_binomial_P_one_sided"] = round(binomtest(wins, scored, 0.5, alternative="greater").pvalue, 3)
    others = [q for q in T if T[q]["Trait"] == "LP" and q not in lp_q_ant]
    mw = mannwhitneyu([d14[q] for q in lp_q_ant], [d14[q] for q in others], alternative="two-sided")
    res["LP_MW_P"] = round(mw.pvalue, 4)
    return res, plabels, hub_ant, focal, coupling

if __name__ == "__main__":
    out = {}
    for rule in ("class", "allele"):
        out[rule], pl, ha, fo, co = analyse(rule)
        out[rule + "_without_six"], *_ = analyse(rule, drop=frozenset(SIX))
        if rule == "allele":
            with open(f"{OUT}/pair_labels.tsv", "w") as f:
                f.write("hub\tqtl1\tqtl2\ttrait1\ttrait2\tallele_rule\tclass_rule\n")
                cl = {(h, a, b): lab for h, a, b, *_x, lab in analyse("class")[1]}
                for h, a, b, t1, t2, lab in pl:
                    f.write(f"{h}\t{a}\t{b}\t{t1}\t{t2}\t{lab}\t{cl[(h, a, b)]}\n")
            with open(f"{OUT}/hub_labels.tsv", "w") as f:
                f.write("hub\tallele_rule\tclass_rule\tv6_coordination\n")
                hc = analyse("class")[2]
                for h in sorted(ha):
                    f.write(f"{h}\t{'Antagonistic' if ha[h] else 'Synergistic'}\t{'Antagonistic' if hc[h] else 'Synergistic'}\t{retype[h]['coordination']}\n")
            with open(f"{OUT}/lp_focal_hubs.tsv", "w") as f:
                f.write("hub\tfocal_d14\tpartners_mean_d14\twin\tpartners\n")
                for x in fo:
                    f.write("\t".join(map(str, x)) + "\n")
    keys = list(out["class"].keys())
    with open(f"{OUT}/summary.tsv", "w") as f:
        f.write("metric\tclass_rule\tallele_rule\tclass_without_six\tallele_without_six\n")
        for k in keys:
            f.write(f"{k}\t{out['class'][k]}\t{out['allele'][k]}\t{out['class_without_six'][k]}\t{out['allele_without_six'][k]}\n")
    for k in keys:
        print(f"{k:38s}{str(out['class'][k]):>26s}{str(out['allele'][k]):>26s}{str(out['class_without_six'][k]):>22s}{str(out['allele_without_six'][k]):>22s}")
