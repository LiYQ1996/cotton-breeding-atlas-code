#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Supplementary Tables 1-19.

Tables S20 to S22 describe CottonBreeders and are not written here.

Base: the upstream workbook Supplementary_Tables_S1-S21_LIfix.xlsx (read only), which carries an earlier
table numbering; identifiers containing v6 refer to that workbook. Tables are numbered by first citation in the text.
Every sheet has a title (row 1), a note (row 2) and a header (row 4); internal file paths are not written.
Output: output/tables/Supplementary_Tables_S1-S19.xlsx.
"""
import collections
import importlib.util
import json
import os
import re

import numpy as np
import openpyxl
import pandas as pd
from openpyxl.styles import Alignment, Font

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
V6 = os.path.join(ROOT, "data", "upstream")
ASSETS = os.path.join(ROOT, "data", "assets")   # v7 assets: v6 assets with the HZG486 lint index correction
AN = os.path.join(ROOT, "analysis")
OUT = os.path.join(ROOT, "output", "tables", "Supplementary_Tables_S1-S19.xlsx")

WB6 = openpyxl.load_workbook(os.path.join(ASSETS, "Supplementary_Tables_S1-S21_LIfix.xlsx"), read_only=True, data_only=True)  # v6 workbook with the HZG486 lint index correction

COHORT = {"DXM": "DXM1688", "DXM_1202": "DXM1688", "1_DXM_1688": "DXM1688", "DXM_1688": "DXM1688",
          "FL258": "FL258", "FL_258": "FL258", "2_FL_258": "FL258",
          "HZG": "HZG486", "HZG_486": "HZG486", "3_HZG_486": "HZG486",
          "MAGIC": "MAGIC920", "LYQ_920": "MAGIC920", "MAGIC_920": "MAGIC920", "9_MAGIC_920": "MAGIC920",
          "4_MAGIC_920": "MAGIC920",
          "MZY1081": "MZY1081", "MZY_1081": "MZY1081", "5_MZY_1081": "MZY1081",
          "MZY419": "MZY419", "MZY_419": "MZY419", "6_MZY_419": "MZY419",
          "ZXL": "ZXL267", "ZXL_267": "ZXL267", "7_ZXL_267": "ZXL267"}
PERIOD = {"G1": "Ancestral", "G2": "Founder", "G3": "Improvement", "G4": "Modern"}
FCOL6 = {"Freq_G1_Wild": "freq_Ancestral", "Freq_G2_Founder": "freq_Founder",
         "Freq_G3_Mainland": "freq_Improvement", "Freq_G4_Xinjiang": "freq_Modern"}
NOT_GENOTYPED = {"GH1614", "GH1644", "GH1657", "M567"}

spec = importlib.util.spec_from_file_location("rc", os.path.join(AN, "11_hub_direction", "recompute.py"))
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)


def v6(name):
    """Header and data rows of a v6 sheet; the header is the first row with at least two filled cells."""
    rows = [list(r) for r in WB6[name].iter_rows(values_only=True)]
    h = next(i for i, r in enumerate(rows) if sum(v is not None for v in r) >= 2)
    hdr = rows[h]
    while hdr and hdr[-1] is None:
        hdr.pop()
    data = [r[:len(hdr)] for r in rows[h + 1:] if any(v is not None for v in r)]
    return pd.DataFrame(data, columns=hdr)


def cohort(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return x
    return ",".join(COHORT.get(c.strip(), c.strip()) for c in str(x).split(","))


TABLES = []


ED_REMAP = {"4": "1", "1": "2", "6": "3", "2": "4", "7": "5", "5": "6", "3": "7", "8": "8", "9": "9"}


def norm_ng_text(txt):
    if not txt:
        return txt
    # 1. Table references: Tables Sx and Sy -> Supplementary Tables x and y; Table Sx -> Supplementary Table x
    txt = re.sub(r"\bTables S(\d+[a-z]?)\s+and\s+S(\d+[a-z]?)\b", r"Supplementary Tables \1 and \2", txt)
    txt = re.sub(r"\bTable S(\d+[a-z]?)\b", r"Supplementary Table \1", txt)
    # 2. Extended Data Figure N -> Extended Data Fig. <remapped N> (single-pass regex avoids chain collisions)
    txt = re.sub(
        r"\bExtended Data Figure (\d+)([a-z](?:[-–][a-z])?)?\b",
        lambda m: f"Extended Data Fig. {ED_REMAP[m.group(1)]}{(m.group(2) or '').replace('-', '–')}",
        txt,
    )
    # 3. Main Figure N -> Fig. N (with en-dash for panel ranges)
    txt = re.sub(
        r"(?<!Extended Data )\bFigure (\d+)([a-z](?:[-–][a-z])?)?\b",
        lambda m: f"Fig. {m.group(1)}{(m.group(2) or '').replace('-', '–')}",
        txt,
    )
    # 4. Terminology alignment with v9
    txt = txt.replace("re-analyzed", "reanalyzed").replace("re-sequenced", "resequenced")
    txt = txt.replace("core donor panel", "Core Donor Panel")
    txt = txt.replace("desensitized code", "de-identified code")
    txt = txt.replace("decision database", "CottonBreeders database")
    txt = txt.replace("decision tools", "CottonBreeders tools")
    txt = txt.replace("Elite, Mid and Bad", "Elite, Mid, and Bad")
    return txt


def add(sheet, title, note, df):
    df = df.copy()
    df = df.replace({np.nan: None})
    sheet_out = re.sub(r"^Table S(\d+[a-z]?)$", r"Supplementary Table \1", sheet)
    assert len(sheet_out) <= 31, f"Sheet name too long: {sheet_out}"
    TABLES.append((sheet_out, norm_ng_text(title), norm_ng_text(note), df))


# ================================================================== S1 cohorts
s1 = v6("Table S1")
ph = {"Q1": 258, "Q2": 267, "Q3": 419, "Q4": 1082, "Q5": 1202, "Q6": 486, "Q7": 920}
gt = {"Q1": 258, "Q2": 267, "Q3": 419, "Q4": 1081, "Q5": 1199, "Q6": 486, "Q7": 920}
NAME = {"Q1": "FL258", "Q2": "ZXL267", "Q3": "MZY419", "Q4": "MZY1081", "Q5": "DXM1688", "Q6": "HZG486",
        "Q7": "MAGIC920"}
assert sum(ph.values()) == 4634 and sum(gt.values()) == 4630
assert [int(x) for x in s1.Population_Size] == [ph[q] for q in s1.Cohort_ID]
s1.insert(1, "Cohort", s1.Cohort_ID.map(NAME))
s1 = s1.drop(columns="Population_Size")
s1.insert(3, "Samples_with_phenotypes", s1.Cohort_ID.map(ph))
s1.insert(4, "Genotyped_samples", s1.Cohort_ID.map(gt))
s1["Data_Size"] = s1.Data_Size.str.replace(r"^([\d.]+)TB$", r"\1 Tb", regex=True)
assert s1.Data_Size.str.fullmatch(r"[\d.]+ Tb").all()
REF1 = ("[1] Fang L, et al. Genomic analyses in cotton identify signatures of selection and loci associated with fiber "
        "quality and yield traits. Nat. Genet. 49, 1089-1098 (2017). [2] Wang M, et al. Asymmetric subgenome selection "
        "and cis-regulatory divergence during cotton domestication. Nat. Genet. 49, 579-587 (2017). [3] Ma Z, et al. "
        "Resequencing a core collection of upland cotton identifies genomic variation and loci influencing fiber quality "
        "and yield. Nat. Genet. 50, 803-813 (2018). [4] Ma Z, et al. High-quality genome assembly and resequencing of "
        "modern cotton cultivars provide resources for crop improvement. Nat. Genet. 53, 1385-1391 (2021). [5] He S, et "
        "al. The genomic basis of geographic differentiation and fiber improvement in cultivated cotton. Nat. Genet. 53, "
        "916-924 (2021). [6] Han Z, et al. Genomic insights into genetic improvement of upland cotton in the world's "
        "largest growing region. Ind. Crops Prod. 183, 114929 (2022). [7] Li Y, et al. Genomic insights into the genetic "
        "basis of cotton breeding in China. Mol. Plant 16, 662-677 (2023).")
add("Table S1", "Table S1. The seven GWAS cohorts re-analyzed in this study",
    "Cohort_ID gives the identifier used in Table S3. Samples_with_phenotypes counts the samples in the phenotype file "
    "of each cohort (4,634 in total), and Genotyped_samples the samples with genotypes that entered the association "
    "analyses (4,630). Three DXM1688 samples and one MZY1081 sample had phenotypes but no sequencing data. The published "
    "studies report the number of samples originally sequenced, which can be larger. Data_Size is the "
    "sequencing data volume in terabases (Tb) reported by the published study for the samples sequenced there. The cohorts were analyzed as independent studies. References: " + REF1, s1)

# ================================================================== S2 phenotypes
mat = pd.read_csv(os.path.join(ROOT, "output", "source_data", "FigS1a_phenotypes.csv")).set_index("cohort")
assert int(mat.values.sum()) == 523 and (mat.sum() > 0).sum() == 28
CLASS = [("Fiber quality", ["FL", "FS", "FE", "FM", "FU", "FR", "MAT", "SCI"]),
         ("Yield components", ["LP", "SI", "LI", "BW", "BN", "FBN", "FWPB", "YIELD"]),
         ("Plant architecture", ["PH", "FFBP", "HFFBF"]),
         ("Disease resistance", ["VW", "FW"]),
         ("Growth period", ["PP", "FT", "OT"]),
         ("Seed composition", ["C18_1", "C18_2", "OC", "Protein"])]
s2v6 = v6("Table S2").set_index("Cohort_ID")
TRIALS = {"Q1": "3 years x 3 locations", "Q2": "2 years x 3 locations", "Q3": "2 years x 6 locations",
          "Q4": "multi-environment means only", "Q5": "multi-environment means only", "Q6": "2 years x 2 locations",
          "Q7": "2 years x 3 locations"}
rows = []
for q in ["Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7"]:
    m = mat.loc[NAME[q]]
    parts = []
    for cl, ts in CLASS:
        got = [t for t in ts if m.get(t, 0) > 0]
        if got:
            parts.append(f"{cl}: {', '.join(t.replace('_', ':') for t in got)}")
    rows.append(dict(Cohort_ID=q, Cohort=NAME[q], Research_Institution=s2v6.at[q, "Research_Institution"],
                     Samples_with_phenotypes=ph[q], Traits=int((m > 0).sum()), Trait_list="; ".join(parts),
                     Phenotypes_analyzed=int(m.sum()), Field_trials=TRIALS[q],
                     Reference=str(s2v6.at[q, "Reference"]).replace("\n", ", ")))
s2 = pd.DataFrame(rows)
assert s2.Phenotypes_analyzed.sum() == 523
REF2 = ("[1] Fang L, et al. Nat. Genet. 49, 1089-1098 (2017). [2] Wang M, et al. Nat. Genet. 49, 579-587 (2017). "
        "[3] Ma Z, et al. Nat. Genet. 50, 803-813 (2018). [4] Zhang Y, et al. A large-scale genomic association analysis "
        "identifies a fragment in Dt11 chromosome conferring cotton Verticillium wilt resistance. Plant Biotechnol. J. "
        "19, 2126-2138 (2021). [5] Zhang Y, et al. Genome-wide association analysis reveals a novel pathway mediated by "
        "a dual-TIR domain protein for pathogen resistance in cotton. Genome Biol. 24, 111 (2023). [6] Ma Z, et al. Nat. "
        "Genet. 53, 1385-1391 (2021). [7] He S, et al. Nat. Genet. 53, 916-924 (2021). [8] Han Z, et al. Ind. Crops "
        "Prod. 183, 114929 (2022). [9] Li Y, et al. Mol. Plant 16, 662-677 (2023).")
TRAITS = ("Trait codes. Fiber quality: FL, fiber length; FS, fiber strength; FE, fiber elongation; FM, micronaire; FU, "
          "fiber uniformity; FR, fuzz rate; MAT, fiber maturity; SCI, spinning consistency index. Yield components: LP, "
          "lint percentage; SI, seed index; LI, lint index; BW, boll weight; BN, boll number per plant; FBN, fruiting "
          "branch number; FWPB, fiber weight per boll; YIELD, seed-cotton yield. Plant architecture: PH, plant height; "
          "FFBP, first fruiting branch position; HFFBF, height of the first fruiting branch. Disease resistance: VW, "
          "Verticillium wilt; FW, Fusarium wilt. Growth period: PP, growth period; FT, flowering time; OT, boll opening "
          "time. Seed composition: C18:1 (coded C18_1), oleic acid; C18:2 (coded C18_2), linoleic acid; OC, oil content; Protein, protein content.")
add("Table S2", "Table S2. Phenotypes of the seven GWAS cohorts",
    "The 28 traits analyzed in each cohort, grouped by trait class. Phenotypes_analyzed counts the single-environment "
    "measurements and multi-environment means analyzed by GWAS, 523 in total (Extended Data Fig. 1a). Field_trials "
    "gives the years and locations of the field trials reported in the original studies. For MZY1081 and DXM1688, only "
    "multi-environment means were available and analyzed. " + TRAITS + " References: "
    + REF2, s2)

# ================================================================== S3 samples
s3 = v6("Table S3")
assert len(s3) == 4634
s3["Cohort_Name"] = s3.Cohort_Name.map(cohort)
s3 = s3.rename(columns={"Cohort_Name": "Cohort"})
s3.insert(3, "Genotyped", np.where(s3.Sample_ID.isin(NOT_GENOTYPED), "no", "yes"))
assert (s3.Genotyped == "yes").sum() == 4630
s3["Notes"] = np.where(s3.Sample_ID.isin(NOT_GENOTYPED), "phenotyped, no sequencing data", None)
# Per-sample additions and corrections: SRA runs and names from the BioProject records, MZY419 origin from MZY1081,
# and names that had lost a Chinese prefix or had been converted to dates in the source spreadsheet.
upd = pd.read_csv(os.path.join(ASSETS, "sample_table_updates.tsv"), sep="\t", dtype=str, keep_default_na=False)
s3 = s3.astype(object)
pos = {(c, str(i)): n for n, (c, i) in zip(s3.index, zip(s3.Cohort, s3.Sample_ID))}
assert len(pos) == len(s3)
for c, i, f, v in zip(upd.Cohort, upd.Sample_ID, upd.Field, upd.Value):
    s3.at[pos[(c, i)], f] = v
assert s3.loc[s3.Cohort.isin(["MZY419", "MAGIC920"]),
              ["VCF_ID", "SRA_Run", "Accession_Name", "Country_of_Origin", "Region"]].notna().all().all()
add("Table S3", "Table S3. Samples of the seven GWAS cohorts",
    "One row per sample in the phenotype files of the seven cohorts (4,634 rows), in the order of Table S1. Genotyped "
    "marks the 4,630 samples with sequencing data that entered the association analyses. Sample IDs are those of the "
    "phenotype files. MZY419 and MZY1081 share sample IDs because MZY1081 re-sequenced the 419 MZY419 accessions at "
    "higher depth. Other IDs that recur between cohorts, such as those of FL258 and MZY1081, denote different "
    "accessions. Accession names, country and region "
    "were taken from the sequencing project records. For MZY419, country and region are those of the same accession "
    "in MZY1081. The MAGIC920 samples are lines of a multi-parent population and are named by their line IDs. The "
    "genotype files of MZY419 and MAGIC920 carry the Sample_ID, which is given as VCF_ID. SRA_Run is blank where no "
    "run of the sample was found under the BioProject, and all sequence fields are blank for the samples without "
    "sequencing data.", s3)

# ================================================================== S4 atlas
s4 = v6("Table S4")
assert len(s4) == 872
SVTYPE = {"大倒位 large inversion": "large inversion", "纤维品质 LD 块(非倒位)": "fiber-quality LD block, not an inversion",
          "臂内倒位 pericentric inversion": "pericentric inversion",
          "G.arboreum渐渗 introgression": "introgression from G. arboreum"}
SVCOORD = {"A07:88,391,473-88,557,465(Du2021 FL5/FS1=纤维品质LD块,非倒位;真Lc1/GhTT2色泽倒位在近端~2.3M,待liftover补)":
           "A07:88,391,473-88,557,465",
           "ICR_TM-1 A08:~22.5-92.5Mb(Du2021)": "A08: about 22.5-92.5 Mb",
           "A09:61,835,562-62,123,785(Du2021)": "A09:61,835,562-62,123,785",
           "ZM113 D03:12,875,082-23,923,701(liftover核对,仅FT1/LP4/YIELD1重叠)": "D03:12,875,082-23,923,701 (ZM113)"}
PAPERS = {"Du2021": "He et al., 2021", "Yang2025": "Yang et al., 2026", "Ma2025": "Hu et al., 2025"}
assert set(s4.SV_type.dropna()) <= set(SVTYPE) and set(s4.SV_source_coords.dropna()) <= set(SVCOORD)
s4["SV_type"] = s4.SV_type.map(SVTYPE)
s4["SV_source_coords"] = s4.SV_source_coords.map(SVCOORD)
s4["SV_papers"] = s4.SV_papers.map(lambda x: None if x is None else "; ".join(PAPERS[p] for p in x.split(";")))
s4["SV_reported"] = s4.SV_reported.map({"是": "yes"})
s4["GWAS_cohort_detecting"] = s4.GWAS_cohort_detecting.map(cohort)
s4["linkage_ref_cohort"] = s4.linkage_ref_cohort.map(cohort)
s4["donor_status"] = s4.actionability.map({"actionable": "actionable", "locked": "locked", "dead": "no donor"})
assert s4.donor_status.value_counts().to_dict() == {"actionable": 827, "no donor": 32, "locked": 13}


def hub_call(h, which):
    """Single- or multi-variant colocalization class of a hub over all its pairs (as Table S13a)."""
    if h in (".", None) or h not in rc.hubs:
        return None
    if h == "PL031":
        return "not tested (A08 inversion)"
    pids = [p for p in (rc.pair_id(h, a, b) for a, b in itertools_pairs(h)) if p]
    return rc.hub_class([rc.calls[p][which] for p in pids])


def itertools_pairs(h):
    qs = sorted(rc.hubs[h])
    return [(a, b) for i, a in enumerate(qs) for b in qs[i + 1:] if rc.T[a]["Trait"] != rc.T[b]["Trait"]]


s4["hub_colocalization"] = s4.pleiotropy_ID.map(lambda h: hub_call(h, "abf_call"))
s4 = s4.rename(columns={"ENV_NUM_real_field": "ENV_NUM_field", "linkage_tight": "linkage_class",
                        "pleio_shared_SNP": "hub_shared_peak", "n_elite_donors": "n_Elite_donors"})
s4 = s4.drop(columns=["pleiotropy_candidate", "linkage_sv_flag", "hub_architecture", "actionability"])
add("Table S4", "Table S4. The atlas of 872 association loci",
    "One row per association locus (indexed by QTL_ID matching the CottonBreeders database). Start and End delimit the locus interval and Peak_variant is the lead SNP, the most significant "
    "variant across the cohort-level association signals of the locus. Sub_peaks lists further lead SNPs merged into the locus with their P and "
    "number of environments. ENV_NUM counts the environments in which the locus was detected, with the multi-environment "
    "mean of a cohort counted as one environment, and ENV_NUM_field counts field environments only. Environments lists "
    "them. pleiotropy_ID identifies the co-localized association hub and linkage_cluster_ID the linkage cluster (Methods). "
    "linkage_min_r2 is the smallest lead-SNP r² within the cluster, and linkage_class is loose when it is below 0.5. "
    "In_SV_block marks the 13 loci in the A08 inversion; SV_reported, SV_type, SV_papers and SV_source_coords record "
    "structural variants reported at the locus in earlier studies, with coordinates on the TM-1 reference. "
    "Start_clump_orig and End_clump_orig give the interval before merging. hub_colocalization is the single-variant "
    "colocalization class of the hub (Table S13a), and hub_shared_peak whether hub members share a lead SNP. "
    "n_Elite_donors counts the panel accessions that carry the Elite genotype (Table S11b). donor_status is locked for "
    "loci in the A08 inversion, no donor when no panel accession carries the Elite genotype, and actionable otherwise. "
    "Cohort and trait codes follow Tables S1 and S2.", s4)

# ================================================================== S5-S7 merging
s5 = v6("Table S5")
assert len(s5) == 2121
s5["Trait"] = s5["Trait"].replace({"Wilt": "VW"})
assert s5["Trait"].nunique() == 28
s5["Cohort"] = s5.Cohort.map(cohort)
add("Table S5", "Table S5. Cohort-level association signals before merging",
    "The 2,121 cohort-level association signals (lead SNPs and clump intervals) called across cohort-environment GWAS "
    "runs before LD-based merging into the 872 association loci of Table S4 (Methods; Tables S6 and S7).",
    s5)
s6 = v6("Table S6")
assert len(s6) == 10543
s6 = s6.rename(columns={"Merged(r2>=0.5)": "Merged"})
add("Table S6", "Table S6. Lead-SNP r² between cohort-level association signals of the same trait",
    "All 10,543 pairs of cohort-level lead SNPs of the same trait on the same chromosome. r² is the maximum over cohorts with at least 20 "
    "accessions genotyped at both SNPs. Lead SNPs joined at r² ≥ 0.5, directly or through other lead SNPs, were merged into one "
    "association locus (Merged = yes).", s6)
s7 = v6("Table S7").drop(columns="Pleiotropy_type").rename(columns={"Pleiotropy_ID": "pleiotropy_ID"})
assert len(s7) == 872
_l1 = pd.read_csv(os.path.join(ASSETS, "atlas_v7", "layer1_r2_final.tsv"), sep="\t")
assert len(_l1) == 872 and int(_l1["n_events"].sum()) == 2037
_l1_map = {(r.trait, r.peak): (int(r.n_events), str(r.member_peaks)) for r in _l1.itertuples(index=False)}
assert all((t, p) in _l1_map for t, p in zip(s7["Trait"], s7["Peak_variant"]))
s7["N_merged_peaks"] = [_l1_map[(t, p)][0] for t, p in zip(s7["Trait"], s7["Peak_variant"])]
s7["Merged_peaks"] = [_l1_map[(t, p)][1] for t, p in zip(s7["Trait"], s7["Peak_variant"])]
assert int(s7["N_merged_peaks"].sum()) == 2037
s7["Linkage_min_r2"] = pd.to_numeric(s7.Linkage_min_r2, errors="coerce")
add("Table S7", "Table S7. Cohort-level association signals merged into each association locus",
    "For each of the 872 association loci, the cohort-level association signals merged into it (Table S6), its linkage cluster and the smallest lead-SNP r² "
    "within that cluster, and its co-localized association hub (pleiotropy_ID; Methods). N_merged_peaks counts the "
    "cohort-level association signals merged into the locus, and Merged_peaks lists their distinct lead SNPs. The counts "
    "sum to 2,037. The other 84 of the 2,121 signals in Table S5 were removed as isolated points, each detected once "
    "and with no linked significant SNP (Methods).", s7)

# ================================================================== S8 stable QTLs
sup = pd.read_csv(os.path.join(AN, "03_cross_cohort_support", "qtl_support_classes.tsv"), sep="\t")
stable = sup[sup.cls.isin(["within_study_replicated", "cross_study_only"])].copy()
assert len(stable) == 204
a4 = s4.set_index("QTL_ID")
s9v6 = v6("Table S9").set_index("QTL_ID")


def fmt_cohorts(s):
    out = []
    for part in s.split(";"):
        c, v = part.split(":")
        f = int(re.match(r"(\d+)f", v).group(1))
        if f == 0:
            out.append(f"{COHORT[c]} (mean only)")
        else:
            out.append(f"{COHORT[c]} ({f} field environment{'' if f == 1 else 's'}{', mean' if 'M' in v else ''})")
    return "; ".join(out)


s8 = pd.DataFrame(dict(
    QTL_ID=stable.QTL_ID, Trait=stable.Trait, Chr=stable.QTL_ID.map(a4.Chr),
    Peak_position=stable.QTL_ID.map(a4.Peak_position), P_value=stable.QTL_ID.map(a4.P_value),
    N_cohorts=stable.n_cohorts, Detecting_cohorts=stable.cohorts.map(fmt_cohorts),
    Max_field_environments_one_cohort=stable.max_field_envs_one_cohort, ENV_NUM_field=stable.total_field_envs,
    Support=stable.cls.map({"within_study_replicated": "two or more field environments of one cohort",
                            "cross_study_only": "two or more cohorts only"}),
    lead_Elite=stable.QTL_ID.map(s9v6.lead_Elite), SE_1_std=stable.QTL_ID.map(s9v6.SE_1_std),
    SE_2_std=stable.QTL_ID.map(s9v6.SE_2_std), pleiotropy_ID=stable.QTL_ID.map(a4.pleiotropy_ID)))
s8 = s8.sort_values(["N_cohorts", "ENV_NUM_field"], ascending=False).reset_index(drop=True)
assert (s8.N_cohorts >= 2).sum() == 37 and (s8.ENV_NUM_field >= 2).sum() == 198
add("Table S8", "Table S8. The 204 stable association loci",
    "Association loci detected in two or more cohorts, or in two or more field environments of one cohort. Multi-environment means "
    "are not counted as field environments. Detecting_cohorts gives the field environments in which each cohort "
    "detected the locus and whether it was significant in the multi-environment mean. Of the 204 loci, 197 were detected "
    "in two or more field environments of one cohort, 30 of them also in another cohort, and seven only in two or more "
    "cohorts. Overall, 198 were detected in two or more field environments and 37 in more than one cohort. lead_Elite, "
    "SE_1_std and SE_2_std follow Table S9. Sorted by the number of cohorts and then of field environments.", s8)

# ================================================================== S9 genotypes and effects
s9 = v6("Table S9").drop(columns=["concordance", "intra_QTL_tradeoff"])  # both compared the lead SNP only
assert len(s9) == 872
s9["main_cohort"] = s9.main_cohort.map(cohort)
add("Table S9", "Table S9. Elite, Mid and Bad genotypes and substitution effects of the 872 association loci",
    "For each association locus, the genotypes at the lead SNP (REF, ALT or het) classed as Elite, Mid and Bad by the favorable "
    "direction of the trait (Table S10; Methods). SE_1 is the substitution effect from Mid to Elite and SE_2 from Bad "
    "to Elite, in within-environment standard deviations (std) and in trait units (raw). Effects were estimated in "
    "main_cohort over n_env environments, and I2 is their between-environment heterogeneity. dominance_d is the degree "
    "of dominance of the heterozygote for loci with homozygous Elite and Bad genotypes. Raw-unit effects follow the recording scale of each cohort. MAGIC920 records "
    "lint percentage as a fraction, so its lint percentage was multiplied by 100 before effects were computed. DXM1688 "
    "records fiber elongation on a different scale from the other cohorts. For Verticillium wilt and Fusarium wilt, the "
    "phenotype is a composite disease z-score, and raw-unit effects are in z-score units. Standardized effects do not "
    "depend on the recording scale and are used to rank loci.", s9)

# ================================================================== S10 favorable directions (v6 S17)
s10 = v6("Table S17").rename(columns={"Trait code": "Trait_code", "Trait name": "Trait_name",
                                      "Favorable direction": "Favorable_direction"})
assert len(s10) == 28
NAMES = {"BN": "Boll number per plant", "BW": "Boll weight", "C18_1": "Oleic acid (C18:1)",
         "C18_2": "Linoleic acid (C18:2)", "FBN": "Fruiting branch number", "FE": "Fiber elongation",
         "FFBP": "First fruiting branch position", "FL": "Fiber length", "FM": "Micronaire", "FR": "Fuzz rate",
         "FS": "Fiber strength", "FT": "Flowering time", "FU": "Fiber uniformity", "FW": "Fusarium wilt",
         "FWPB": "Fiber weight per boll", "HFFBF": "Height of the first fruiting branch", "LI": "Lint index",
         "LP": "Lint percentage", "MAT": "Fiber maturity", "OC": "Oil content", "OT": "Boll opening time",
         "PH": "Plant height", "PP": "Growth period", "Protein": "Protein content", "SCI": "Spinning consistency index",
         "SI": "Seed index", "VW": "Verticillium wilt", "YIELD": "Seed-cotton yield"}
SIX = {"FM", "PH", "FT", "OT", "PP", "HFFBF"}
s10["Trait_name"] = s10.Trait_code.map(NAMES)
s10.insert(3, "Intermediate_optimum", np.where(s10.Trait_code.isin(SIX), "yes", "no"))
NOTE10 = {"FM": "83.2% of accessions in the seven cohorts exceed 4.2, the upper limit of grade A (Methods).",
          "FT": "Earlier flowering suits short-season cultivation.",
          "PH": "Shorter plants suit mechanized harvest.",
          "VW": "Disease severity; the most resistant genotype is Elite.",
          "FW": "Disease severity; the most resistant genotype is Elite."}
s10["Note"] = s10.Trait_code.map(NOTE10)
add("Table S10", "Table S10. Favorable direction of each trait",
    "The direction that defines the Elite genotype of each of the 28 atlas traits (Table S9; Methods). Higher means "
    "that the genotype with the highest phenotype is Elite, and Lower the reverse. Six traits have an intermediate "
    "agronomic optimum. Each of them was scored in one direction, and the decision tools return no result for them "
    "unless the user states a direction (Methods).", s10)

# ================================================================== S11a-b core donor panel metadata & genotypes (v6 S18)
s11 = v6("Table S18")
assert s11.shape == (600, 873)
s11 = s11.rename(columns={s11.columns[0]: "Accession"})
raw_ids = s11.Accession.astype(str).tolist()
qtl_cols = list(s11.columns[1:])
assert len(qtl_cols) == 872

# Reservoir QTL set (325 QTLs in the three reservoir clusters)
_fr_s11 = pd.read_csv(os.path.join(ASSETS, "Figure4_cluster_freq.tsv"), sep="\t")
_res_qtls = [q for q in qtl_cols if q in set(_fr_s11[_fr_s11.cluster_label.isin(
    {"Inherent antagonistic", "Temporarily forgotten", "Unintentionally given-up"})].QTL_ID)]
assert len(_res_qtls) == 325

# Pairwise identity to the seven GWAS cohorts & intra-panel deduplication (analysis/13_donor_panel_identity)
IDD = os.path.join(AN, "13_donor_panel_identity")
_cbm = pd.concat([
    pd.read_csv(os.path.join(IDD, "core_best_match.tsv"), sep="\t")[["core", "cohort", "identity"]],
    pd.read_csv(os.path.join(IDD, "core_best_match_FL258.tsv"), sep="\t")[["core", "cohort", "identity"]],
], ignore_index=True)
_cbm["core_id"] = _cbm.core.str.replace("^CORE__", "", regex=True)
_COH_ID = {"16R": "MAGIC920", "DXM": "DXM1688", "HZG": "HZG486", "MZY1081": "MZY1081", "ZXL": "ZXL267", "FL258": "FL258"}
_best = _cbm.sort_values("identity", ascending=False).drop_duplicates("core_id").set_index("core_id")
_pairs = pd.read_csv(os.path.join(IDD, "identity_pairs.tsv"), sep="\t")
_par = {c: c for c in raw_ids}
def _find(x):
    while _par[x] != x:
        _par[x] = _par[_par[x]]
        x = _par[x]
    return x
for _a, _b, _idv in zip(_pairs.sample1, _pairs.sample2, _pairs.identity):
    if str(_a).startswith("CORE__") and str(_b).startswith("CORE__") and float(_idv) >= 0.98:
        _ca, _cb = str(_a).replace("CORE__", ""), str(_b).replace("CORE__", "")
        if _ca in _par and _cb in _par:
            _ra, _rb = _find(_ca), _find(_cb)
            if _ra != _rb:
                if _ra < _rb:
                    _par[_rb] = _ra
                else:
                    _par[_ra] = _rb

# Joint PCA coordinates (Extended Data Fig. 4a)
_pca = pd.read_csv(os.path.join(ROOT, "output", "source_data", "FigS4a_PCA.csv"))
_pca_cdp = _pca[_pca.group == "Donor panel"].set_index("IID")
assert set(raw_ids) == set(_pca_cdp.index)

_mat = s11[qtl_cols]
_n_elite = (_mat == "Elite").sum(axis=1).values
_n_mid = (_mat == "Mid").sum(axis=1).values
_n_bad = (_mat == "Bad").sum(axis=1).values
_n_geno = _n_elite + _n_mid + _n_bad
_n_res_elite = (s11[_res_qtls] == "Elite").sum(axis=1).values

s11a_rows = []
for idx, cid in enumerate(raw_ids):
    rep = _find(cid)
    is_rep = (rep == cid)
    max_id = round(float(_best.at[cid, "identity"]), 4)
    closest = _COH_ID[_best.at[cid, "cohort"]]
    unseen = is_rep and (max_id < 0.95)
    s11a_rows.append(dict(
        Accession=f"DONOR-{cid}",
        n_QTLs_genotyped=int(_n_geno[idx]),
        n_Elite=int(_n_elite[idx]),
        n_Mid=int(_n_mid[idx]),
        n_Bad=int(_n_bad[idx]),
        pct_Elite=round(100.0 * int(_n_elite[idx]) / int(_n_geno[idx]), 2) if _n_geno[idx] else None,
        n_reservoir_Elite=int(_n_res_elite[idx]),
        dedup_group_representative="yes" if is_rep else "no",
        dedup_group_id=f"DONOR-{rep}",
        max_identity_to_GWAS=max_id,
        closest_GWAS_cohort=closest,
        unseen_vs_GWAS="yes" if unseen else "no",
        joint_PC1=round(float(_pca_cdp.at[cid, "PC1"]), 6),
        joint_PC2=round(float(_pca_cdp.at[cid, "PC2"]), 6),
    ))
s11a = pd.DataFrame(s11a_rows).sort_values("Accession").reset_index(drop=True)
assert len(s11a) == 600
assert (s11a.dedup_group_representative == "yes").sum() == 522
assert (s11a.unseen_vs_GWAS == "yes").sum() == 279
add("Table S11a", "Table S11a. Sample metadata of the 600-accession core donor panel (CDP)",
    "One row per accession of the 600-accession core donor panel (CDP), identified by its desensitized code matching "
    "Table S11b and the CottonBreeders database. n_QTLs_genotyped, n_Elite, n_Mid and n_Bad count ranked genotypes "
    "across the 872 association loci (Table S11b), pct_Elite is the Elite share among genotyped loci, and n_reservoir_Elite "
    "counts Elite genotypes among the 325 reservoir loci (Table S17). Pairwise genetic identity within the panel and "
    "against all seven GWAS cohorts was computed across shared genome-wide SNPs (Methods). Pairs within the panel with "
    "identity >= 0.98 were collapsed by single linkage into 522 genetically distinct accessions (dedup_group_representative = yes, "
    "group leader in dedup_group_id). max_identity_to_GWAS and closest_GWAS_cohort report the closest match across all "
    "seven GWAS cohorts (MZY419 is included in MZY1081). unseen_vs_GWAS marks the 279 genetically distinct accessions with "
    "max_identity_to_GWAS < 0.95 used in Figure 2b. joint_PC1 and joint_PC2 give coordinates from the joint PCA with "
    "GWAS cohorts (Extended Data Fig. 4a).", s11a)

s11["Accession"] = "DONOR-" + s11.Accession.astype(str)
add("Table S11b", "Table S11b. Elite, Mid and Bad genotypes of the 600 CDP accessions at the 872 association loci",
    "One row per accession of the 600-accession core donor panel (CDP), identified by its code matching Table S11a and "
    "the decision database, and one column per association locus (Table S4). Blank cells are accessions without a ranked genotype at "
    "the lead SNP of that locus (Methods).", s11)

# ================================================================== S12 field validation (v6 S19; mixed model 2026-11-24)
# Main test: mixed model with the panel kinship and three principal components (lmm_ columns); the v6 raw-mean test
# is kept as raw_ columns. Source: analysis/17_supplementary_analyses/validation_lmm/ (validation_lmm.py, perqtl.tsv, summary.txt).
from scipy import stats
# the two-site run; add_wensu_fiber_environments.py then adds the Wensu fiber environments
VALD = os.path.join(AN, "17_supplementary_analyses", "validation_lmm", "two_sites")
lmm = pd.read_csv(os.path.join(VALD, "perqtl.tsv"), sep="\t").set_index("QTL_ID")
SUPPORT = {1: "two or more cohorts", 2: "two or more field environments of one cohort"}
s12a = v6("Table S19a")
assert len(s12a) == 532
s12a["support"] = [SUPPORT.get(t, "one field environment" if f == 1 else "multi-environment mean only")
                   for t, f in zip(s12a.evidence_tier, s12a.ENV_NUM_real_field)]
assert s12a.support.value_counts().to_dict() == {"one field environment": 350, "two or more field environments of one cohort": 98,
                                                 "multi-environment mean only": 51, "two or more cohorts": 33}
s12a = s12a.drop(columns="evidence_tier").rename(columns={"reproduced": "consistent", "ENV_NUM_real_field": "ENV_NUM_field",
                                                          "unseen_reproduced": "unseen_consistent"})
YN = {1: "yes", 0: "no", 1.0: "yes", 0.0: "no"}
L = lmm.reindex(s12a.QTL_ID)
assert (L.M0_consistent.map(YN).values == s12a.consistent.values).all()   # raw columns are the same test
s12a = s12a.rename(columns={c: "raw_" + c for c in ["mean_delta", "t_max", "consistent", "significant",
                                                   "unseen_mean_delta", "unseen_consistent"]})
pos = s12a.columns.get_loc("n_Bad") + 1
for i, (col, val) in enumerate([("lmm_effect_SD", L.M2_delta_std.round(4).values), ("lmm_z", L.M2_z.round(2).values),
                                ("lmm_consistent", L.M2_consistent.map(YN).values),
                                ("lmm_significant", L.M2_significant.map(YN).values),
                                ("lmm_unseen_consistent", L.M2_unseen_consistent.map(YN).values)]):
    s12a.insert(pos + i, col, val)
assert (s12a.lmm_consistent == "yes").sum() == 373 and (s12a.lmm_significant == "yes").sum() == 133
add("Table S12a", "Table S12a. Field validation of Elite genotypes, per association locus",
    "Each association locus testable in the 600-accession CDP, with the Elite, Mid and Bad genotypes of the atlas (Table S11b). "
    "Phenotypes came from field trials at Yazhou in 2024 and at Shihezi and Wensu in 2025, and from a 2025 Verticillium "
    "wilt nursery, none of them used to build the atlas. A locus was tested in an environment when at least five accessions with the Elite genotype and "
    "five with the Bad genotype had phenotypes there. lmm_ columns give the main test (Figure 2b-d): in each environment the "
    "Elite-minus-Bad contrast was estimated in a mixed model with the panel kinship matrix and three principal "
    "components, with Mid and missing genotypes as indicators (Methods). lmm_effect_SD is the contrast in phenotypic "
    "standard deviations, averaged over environments and oriented so that positive is favorable; lmm_z is the "
    "inverse-variance combined z over environments, oriented the same way. lmm_consistent marks a favorable average "
    "contrast and lmm_significant a combined z of at least 1.96. lmm_unseen_consistent repeats the test in the 279 "
    "unique panel accessions with identity below 0.95 to every accession of the seven GWAS cohorts. raw_ columns give the "
    "earlier test on raw Elite and Bad group means in trait units (raw_mean_delta, not oriented), with raw_significant "
    "marking |t| ≥ 1.96 (Welch) in at least one environment. support gives the evidence for the locus in the atlas "
    "(Figure 2d).", s12a)
s12b = v6("Table S19b").drop(columns="phenotype_file").rename(columns={"reproduced": "consistent"})
assert len(s12b) == 985
s12b = s12b.rename(columns={c: "raw_" + c for c in s12b.columns if c in ("delta", "t", "consistent", "significant")})
add("Table S12b", "Table S12b. Raw Elite-minus-Bad differences, per association locus and environment",
    "One row per association locus of Table S12a and environment in which it was tested, for the raw-mean test. raw_delta is the "
    "Elite-minus-Bad difference in trait units, raw_consistent marks a raw_delta in the favorable direction, and "
    "raw_significant marks |t| ≥ 1.96 (Welch). The mixed-model results are given per locus in Table S12a.", s12b)
s12c = v6("Table S19c").rename(columns={"n_reproduced": "n_consistent", "pct_reproduced": "pct_consistent",
                                        "n_reproduced_significant": "n_consistent_significant",
                                        "pct_reproduced_significant": "pct_consistent_significant",
                                        "unseen_n_reproduced": "unseen_n_consistent",
                                        "unseen_pct_reproduced": "unseen_pct_consistent"})
assert s12c.iloc[-1].tolist()[3:5] == [532, 398]
keep_raw = ["n_consistent", "pct_consistent", "binomial_P", "n_significant", "n_consistent_significant",
            "pct_consistent_significant", "unseen_n_tested", "unseen_n_consistent", "unseen_pct_consistent"]
s12c = s12c.rename(columns={c: "raw_" + c for c in keep_raw})
la = lmm[lmm.M2_consistent.notna()]
def lrow(g):
    k, n = int(g.M2_consistent.sum()), len(g)
    gu = g[g.M2_unseen_consistent.notna()]
    return [k, round(100 * k / n, 1), float(f"{stats.binomtest(k, n).pvalue:.3g}"), int(g.M2_significant.sum()),
            int(gu.M2_unseen_consistent.sum()), len(gu)]
LCOLS = ["lmm_n_consistent", "lmm_pct_consistent", "lmm_binomial_P", "lmm_n_significant", "lmm_unseen_n_consistent",
         "lmm_unseen_n_tested"]
rows_l = [lrow(la[la.trait == t]) if t != "All traits" else lrow(la) for t in s12c.Trait]
for i, c in enumerate(LCOLS):
    s12c.insert(s12c.columns.get_loc("n_tested") + 1 + i, c, [r[i] for r in rows_l])
assert s12c.iloc[-1].lmm_n_consistent == 373
add("Table S12c", "Table S12c. Field validation of Elite genotypes, per trait",
    "Counts of Table S12a by trait. lmm_ columns give the mixed-model test (Figure 2c) and raw_ columns the raw-mean "
    "test. lmm_n_significant counts loci with a favorable combined z of at least 1.96. Binomial P values are two-sided "
    "exact tests against 50%. They treat loci as independent and are therefore anticonservative for linked loci. "
    "cross_environment_r is the Pearson correlation of accession phenotypes between environments of the same trait.",
    s12c)
# S12d: model comparison, random-SNP baseline and evidence classes
summ = open(os.path.join(VALD, "summary.txt"), encoding="utf-8").read()
def frac(col, sel=None):
    g = lmm if sel is None else lmm[sel]
    g = g[g[col].notna()]
    return int(g[col].sum()), len(g)
rows_d = []
for model, pre in (("raw group means", "M0"), ("linear model with three principal components", "M1"),
                   ("mixed model, kinship and three principal components", "M2")):
    for acc, suf in (("all 600 accessions", ""), ("279 accessions not in the GWAS cohorts", "_unseen")):
        col = f"{pre}{suf}_consistent"
        if col not in lmm:
            continue
        k, n = frac(col); ks_, _ = frac(f"{pre}{suf}_significant")
        rows_d.append(dict(analysis="atlas loci", model=model, accessions=acc, n_tested=n, n_consistent=k,
                           pct_consistent=round(100 * k / n, 1), binomial_P=float(f"{stats.binomtest(k, n).pvalue:.3g}"),
                           pct_significant=round(100 * ks_ / n, 1), baseline_95pct_low=None, baseline_95pct_high=None))
import re as _re
for match, mlabel in (("freq", "frequency"), ("freq\\+PC", "frequency and principal-component correlation")):
    for pre, model in (("M0", "raw group means"), ("M2", "mixed model, kinship and three principal components")):
        mm = _re.search(rf"matched on {match}, {pre}: random consistent ([\d.]+)% \(95% of draws ([\d.]+)%-([\d.]+)%; "
                        rf"(\d+) tests over (\d+) QTLs\), random significant ([\d.]+)%", summ)
        pc, lo, hi, nt, nq, sg = mm.groups()
        rows_d.append(dict(analysis=f"random SNPs matched on {mlabel}, 20 per locus", model=model,
                           accessions="all 600 accessions", n_tested=int(nt), n_consistent=None, pct_consistent=float(pc),
                           binomial_P=None, pct_significant=float(sg), baseline_95pct_low=float(lo),
                           baseline_95pct_high=float(hi)))
for cls_, lab in (("two or more cohorts", "two or more cohorts"),
                  ("several environments, one cohort", "two or more field environments of one cohort"),
                  ("single environment", "one field environment"), ("mean phenotypes only", "multi-environment mean only")):
    k, n = frac("M2_consistent", lmm.evidence_class == cls_); ks_, _ = frac("M2_significant", lmm.evidence_class == cls_)
    rows_d.append(dict(analysis=f"atlas loci, support: {lab}", model="mixed model, kinship and three principal components",
                       accessions="all 600 accessions", n_tested=n, n_consistent=k, pct_consistent=round(100 * k / n, 1),
                       binomial_P=float(f"{stats.binomtest(k, n).pvalue:.3g}"), pct_significant=round(100 * ks_ / n, 1),
                       baseline_95pct_low=None, baseline_95pct_high=None))
s12d = pd.DataFrame(rows_d)
assert s12d.loc[(s12d.analysis == "atlas loci") & s12d.model.str.startswith("mixed") &
                (s12d.accessions == "all 600 accessions"), "n_consistent"].item() == 373
add("Table S12d", "Table S12d. Directional consistency under three models, against matched random SNPs and by atlas support",
    "Atlas loci: share of the 532 testable association loci (526 in the 279 unique accessions not in the GWAS cohorts) at which the Elite "
    "genotype was favorable, under raw group means, a linear model with three principal components, and the mixed "
    "model used in Figure 2. pct_significant: favorable with combined z ≥ 1.96 (lmm and linear model) or |t| ≥ 1.96 in "
    "at least one environment (raw means). Random SNPs: for each tested locus, the 20 nearest genome-wide SNPs at least "
    "1 Mb from every atlas lead, matched on the frequency of the pseudo-Elite homozygote or on that frequency and its "
    "correlation with principal components 1-3, tested with the trait and environments of that locus; the 95% range is "
    "over 2,000 draws of one SNP per locus (Methods). Support classes follow Figure 2d.", s12d)

# ================================================================== S13 colocalization (v6 S10)
CALLMAP = {"separable": "distinct", "shared signal": "shared", "unresolved": "unresolved",
           "recombination-suppressed": "not tested (A08 inversion)", None: None}
res_a, plabels, hub_ant, focal_lp, coupling = rc.analyse("allele")
plab = {}
for h, a, b, ta, tb, lab in plabels:
    pid = rc.pair_id(h, a, b)
    if pid:
        plab[pid] = lab
ant_pids = collections.defaultdict(list)
for pid, lab in plab.items():
    if lab == "antagonistic":
        ant_pids[pid.split(":")[0]].append(pid)
s13a = v6("Table S10a")
assert len(s13a) == 103
s13a["coordination"] = s13a.pleiotropy_ID.map(lambda h: "Antagonistic" if hub_ant.get(h) else "Synergistic")
assert (s13a.coordination == "Antagonistic").sum() == 45
s13a["n_antagonistic_pairs"] = s13a.pleiotropy_ID.map(lambda h: len(ant_pids.get(h, [])))
s13a["n_antagonistic_shared"] = s13a.pleiotropy_ID.map(
    lambda h: sum(rc.calls[p]["abf_call"] == "shared" for p in ant_pids.get(h, [])))
s13a["n_antagonistic_distinct"] = s13a.pleiotropy_ID.map(
    lambda h: sum(rc.calls[p]["abf_call"] == "distinct" for p in ant_pids.get(h, [])))


def ant_call(h, which):
    if h == "PL031":
        return "not tested (A08 inversion)" if hub_ant.get(h) else None
    if not hub_ant.get(h):
        return None
    return rc.hub_class([rc.calls[p][which] for p in ant_pids[h]])


s13a["call_antagonistic_pairs"] = s13a.pleiotropy_ID.map(lambda h: ant_call(h, "abf_call"))
s13a["call_antagonistic_pairs_multi_variant"] = s13a.pleiotropy_ID.map(lambda h: ant_call(h, "final_call"))
x = s13a[(s13a.coordination == "Antagonistic") & (s13a.pleiotropy_ID != "PL031")]
assert len(x) == 44 and ((x.call_antagonistic_pairs == "shared") & (x.call_antagonistic_pairs_multi_variant == "shared")).sum() == 34
s13a["call_all_pairs"] = s13a.architecture.map(CALLMAP)
s13a["call_all_pairs_multi_variant"] = s13a.architecture_fine_mapping.map(CALLMAP)
assert (s13a.call_all_pairs == s13a.pleiotropy_ID.map(lambda h: hub_call(h, "abf_call"))).all()
s13a = s13a.drop(columns=["architecture", "breakability", "separable_with_mean_phenotypes", "architecture_fine_mapping",
                          "breakability_fine_mapping"])
add("Table S13a", "Table S13a. Colocalization of the 103 co-localized association hubs",
    "pleiotropy_ID identifies the co-localized association hub. Every pair of member loci with different traits was tested for a shared causal variant (Table S13b; Methods). "
    "coordination is antagonistic when at least one pair has different Elite alleles (Methods). peak_distance_kb is "
    "the distance between the most distant member lead SNPs. n_inconclusive includes pairs at which one trait lacked a "
    "clear signal. call_all_pairs is distinct when at least one pair is distinct (PP.H3 ≥ 0.8), shared when at least "
    "one pair is shared (PP.H4 ≥ 0.8) and none is distinct, and unresolved otherwise. call_antagonistic_pairs applies "
    "the same rule to the antagonistic pairs only, as in Figure 3b. The _multi_variant columns apply the same rules "
    "to the calls of the multi-variant test (SuSiE with coloc.susie), keeping the single-variant call where the "
    "multi-variant test gave none, and n_pairs_fine_mapped counts the pairs with a multi-variant call. PL031 lies in "
    "the A08 inversion and was not tested. Distinct calls were not used to divide hubs, and each hub is treated as one "
    "unit (Methods; Extended Data Fig. 5). Member loci are listed in Table S14.", s13a)

s13b = v6("Table S10b")
assert len(s13b) == 339
s13b["direction"] = s13b.pair_id.map(plab)
assert s13b.direction.notna().all() and (s13b.direction == "antagonistic").sum() == len(
    [l for l in plab.values() if l == "antagonistic"])
s13b["cohort"] = s13b.cohort.map(lambda c: " + ".join(COHORT[x.strip()] for x in str(c).split("+"))
                                 if c is not None else c)
s13b["cohort_choice"] = s13b["cohort_choice"].replace({
    "cohort detecting both QTLs": "cohort detecting both association loci",
    "cohort detecting one QTL": "cohort detecting one association locus",
})
add("Table S13b", "Table S13b. Colocalization of locus pairs within hubs",
    "pleiotropy_ID identifies the co-localized association hub. The 339 pairs of member loci with different traits in the 102 tested hubs. cohort is the cohort in which the pair "
    "was tested, chosen as one that detected both loci, else one that detected either, else the largest "
    "(cohort_choice). Nine pairs whose traits were never analyzed together were tested across their two detecting "
    "cohorts. environment_1 and environment_2 are the association runs with the smallest P within each locus interval, "
    "AVE or AVG denoting the multi-environment mean. region is the tested interval, the union of the two locus intervals "
    "extended by 100 kb. PP_H0 to PP_H4 are posterior probabilities under the default priors (p1 = p2 = 10⁻⁴, p12 = "
    "10⁻⁵), and PP_H4_p12_5e-6 repeats PP.H4 with p12 = 5 × 10⁻⁶. call is shared (PP.H4 ≥ 0.8), distinct (PP.H3 ≥ "
    "0.8), inconclusive, or not tested (two pairs involving Fusarium wilt in MAGIC920, phenotype file unavailable). "
    "direction is antagonistic when the Elite alleles of the two loci differ (Methods). effect_direction_at_top_SNP is "
    "the direction from the signs of both traits' effects at their most strongly associated common SNP, oriented to "
    "the favorable direction of each trait (pairs tested within one cohort). mean_PP_H3, mean_PP_H4 and mean_call "
    "repeat the test with multi-environment mean phenotypes where both traits had one. fine_mapping_ columns give the "
    "multi-variant test: each trait was fine-mapped with SuSiE (susie_rss, up to ten single effects, 95% credible "
    "sets) and credible sets were compared with coloc.susie (Methods). n_credible_sets_1 and _2 count the credible "
    "sets of each trait, shared_and_distinct marks pairs with both a shared and a distinct pair of credible sets, and "
    "call_used_with_fine_mapping is the call used for the multi-variant hub classes in Table S13a.", s13b)

# ================================================================== S14 hub members (v6 S11)
s14 = v6("Table S11")
assert len(s14) == 284
s14["hub_architecture"] = s14.pleiotropy_ID.map(lambda h: hub_call(h, "abf_call"))
s14 = s14.rename(columns={"hub_architecture": "hub_colocalization"})
s14["Elite_allele"] = s14.QTL_ID.map(rc.elite_allele)
assert s14.Elite_allele.notna().all()
add("Table S14", "Table S14. Member loci of the 103 co-localized association hubs",
    "The 284 association loci in the 103 hubs, one row per locus, grouped by hub. lead_Elite is the Elite genotype at the lead SNP "
    "(Table S9), and Elite_allele the allele that the Elite genotype carries in more copies than the Bad genotype. Two "
    "loci of a hub are synergistic when they have the same Elite allele and antagonistic otherwise. hub_colocalization "
    "is the single-variant class of the hub over all pairs (Table S13a).", s14)

# ================================================================== S15 coupling and phenotypic correlation (v6 S12)
from scipy import stats as _st
f3 = pd.read_csv(os.path.join(ROOT, "output", "source_data", "Figure3a_concordance.csv"))
assert len(f3) == 106
n6 = v6("Table S12")
nacc = {tuple(sorted((a, b))): n for a, b, n in zip(n6.Trait_1, n6.Trait_2, n6.n_accessions)}
s15 = pd.DataFrame(dict(Trait_1=f3.trait_1, Trait_2=f3.trait_2, synergistic_hubs=f3.synergistic_hubs,
                        antagonistic_hubs=f3.antagonistic_hubs, genetic_coupling=f3.coupling,
                        pooled_phenotypic_r=f3.pooled_phenotypic_r.round(4)))
s15["n_accessions"] = [nacc[tuple(sorted((a, b)))] for a, b in zip(s15.Trait_1, s15.Trait_2)]
rho, p_rho = _st.spearmanr(f3.coupling, f3.pooled_phenotypic_r)
p_mw = _st.mannwhitneyu(f3[f3.coupling > 0].pooled_phenotypic_r, f3[f3.coupling < 0].pooled_phenotypic_r,
                        alternative="two-sided").pvalue
assert round(rho, 2) == 0.60 and f"{p_rho:.1e}" == "7.8e-12"
S15_MW = p_mw
s15 = s15.reindex(s15.pooled_phenotypic_r.abs().sort_values(ascending=False).index).reset_index(drop=True)
add("Table S15", "Table S15. Genetic coupling and phenotypic correlation of trait pairs",
    "The 106 trait pairs that share at least one hub and were measured together. synergistic_hubs and "
    "antagonistic_hubs count the shared hubs at which the two traits have the same or different Elite alleles, and "
    "genetic_coupling is their difference. pooled_phenotypic_r is the phenotypic correlation computed within each "
    "cohort from multi-environment trait means, with every trait oriented to its favorable direction, and pooled by "
    "Fisher z transformation weighted by n - 3. n_accessions sums the accessions over cohorts. Spearman ρ between "
    f"genetic coupling and pooled phenotypic correlation = {rho:.2f} (P = {p_rho:.1e}); pairs with positive and "
    f"negative coupling, two-sided Mann-Whitney P = {p_mw:.1e} (Figure 3a). Sorted by the absolute phenotypic "
    "correlation.", s15)

# ================================================================== S16-S17 trajectories (v6 S13-S14)
fr = pd.read_csv(os.path.join(ASSETS, "Figure4_cluster_freq.tsv"), sep="\t").set_index("QTL_ID")
CL = ["Inherent backbone", "Post-selection fixed", "On-selecting", "Inherent antagonistic", "Temporarily forgotten",
      "Unintentionally given-up"]
CLUSTER_DISPLAY = {
    "Inherent backbone": "Persistently high",
    "Post-selection fixed": "Founder-enriched",
    "On-selecting": "Steadily rising",
    "Inherent antagonistic": "Gradually declining",
    "Temporarily forgotten": "Persistently rare",
    "Unintentionally given-up": "Founder-depleted",
}
RES = {"Inherent antagonistic", "Temporarily forgotten", "Unintentionally given-up"}
s16v6 = v6("Table S13").set_index("Cluster_label")
rows = []
for i, c in enumerate(CL, 1):
    g = fr[fr.cluster_label == c]
    rows.append(dict(Cluster=i, Cluster_label=CLUSTER_DISPLAY[c], N_QTLs=len(g), Percent=round(100 * len(g) / len(fr), 1),
                     **{v: round(g[k].mean(), 3) for k, v in FCOL6.items()},
                     Reservoir="yes" if c in RES else "no", Top_traits=s16v6.at[c, "top_traits"]))
s16 = pd.DataFrame(rows).rename(columns={v: "mean_" + v for v in FCOL6.values()})
assert s16.N_QTLs.tolist() == [277, 178, 92, 75, 178, 72] and s16[s16.Reservoir == "yes"].N_QTLs.sum() == 325
grp = pd.read_csv(os.path.join(V6, "frequency_audit", "frequency", "sample_groups.tsv"), sep="\t")
assert grp.group.value_counts().to_dict() == {"G4": 76, "G3": 75, "G1": 46, "G2": 34}
meta = pd.read_csv(os.path.join(ASSETS, "period_accessions_231.tsv"), sep="\t", dtype=str, keep_default_na=False)
assert meta["sample"].tolist() == grp["sample"].tolist() and meta["group"].tolist() == grp["group"].tolist()
s16a = pd.DataFrame(dict(Accession=grp["sample"], Period=grp.group.map(PERIOD),
                         Accession_Name=meta.Accession_Name.tolist(), Data_source=meta.Data_source.tolist(),
                         Origin=[v or None for v in meta.Origin], Year=[int(v) if v else None for v in meta.Year]),
                    dtype=object)
assert s16a.Accession_Name.is_unique and (s16a.Accession_Name != "").all() and (s16a.Data_source != "").all()
add("Table S16a", "Table S16a. The 231 accessions of the four breeding periods",
    "Accessions used to compute Elite-allele frequencies in the four breeding periods (Methods). Ancestral, 46 wild "
    "and landrace accessions; Founder, 34 varieties introduced from the United States and the Soviet Union and early "
    "Chinese-bred lines from 1949 to the 1970s; Improvement, 75 cultivars mainly from 1980 to 2009; Modern, 76 cultivars mainly from "
    "2010 onward, mostly from Xinjiang. Accession is the sample ID in the sequencing data and Accession_Name the name "
    "in the sequencing or field records; entries of one cultivar obtained from different seed sources are numbered in "
    "parentheses. Data_source is the NCBI BioProject of the sequencing reads, followed by the GWAS cohort of "
    "Supplementary Table 1 where the accession belongs to one; the Modern accessions belong to the Core Donor Panel "
    "sequenced in this study. Origin and Year, the year of release or introduction, were taken from the sequencing "
    "project records of the accession or of the same cultivar in the GWAS cohorts; cultivars of the Xinluzao and "
    "Xinluzhong series are from Xinjiang. Both are blank where no record was found or the records disagree.", s16a)
add("Table S16b", "Table S16b. The six trajectory clusters",
    "Mean Elite-allele frequency of the association loci of each cluster in the four breeding periods (Table S16a). Clusters were "
    "obtained by k-means clustering (k = 6) of the 872 trajectories (Methods; Extended Data Fig. 8). The three "
    "reservoir clusters are those whose mean frequency stayed low or declined. Top_traits lists the five traits with "
    "the most loci in the cluster, with their counts. Per-locus frequencies are in Table S17.", s16)
s17 = v6("Table S14").rename(columns={"favorable_allele": "Elite_allele", **FCOL6})
s17["Cluster_label"] = s17["Cluster_label"].replace(CLUSTER_DISPLAY)
assert len(s17) == 872 and (s17.Elite_allele == s17.QTL_ID.map(rc.elite_allele)).all()
_res_qids = set(fr[fr.cluster_label.isin(RES)].index)
_res_in_ant_hub = sum(1 for q in _res_qids if hub_ant.get(a4.at[q, "pleiotropy_ID"]))
assert len(_res_qids) == 325 and _res_in_ant_hub == 59
add("Table S17", "Table S17. Elite-allele frequency of each association locus in the four breeding periods",
    "Frequency of the Elite allele (Table S14) of each of the 872 association loci in the Ancestral, Founder, Improvement and "
    "Modern pools (Table S16a), with the trajectory cluster of the locus (Table S16b). Of the 325 reservoir loci, 59 lie "
    "in antagonistic hubs and 266 lie outside antagonistic hubs.", s17)

# ================================================================== S18 frequency tests (v7 file)
WB21 = openpyxl.load_workbook(os.path.join(ROOT, "data", "upstream", "Table_S21_frequency_without_clusters.xlsx"), read_only=True,
                              data_only=True)


def v7s21(name):
    rows = [list(r) for r in WB21[name].iter_rows(values_only=True)]
    h = next(i for i, r in enumerate(rows) if sum(v is not None for v in r) >= 2)
    return pd.DataFrame([r for r in rows[h + 1:] if any(v is not None for v in r)], columns=rows[h])


GSUB = [("G1-to-G4 rise reached by G2", "Ancestral-to-Modern rise reached in the Founder pool"),
        ("G1 to G2", "Ancestral to Founder"), ("G2 to G3", "Founder to Improvement"),
        ("G3 to G4", "Improvement to Modern"), ("G1 to G4", "Ancestral to Modern"),
        ("matched for G1 frequency", "matched for Ancestral frequency"),
        ("in G4", "in the Modern pool"), ("in G2", "in the Founder pool"),
        ("favorable alleles of the atlas", "Elite alleles of the atlas")]


def gsub(x):
    if not isinstance(x, str):
        return x
    for a, b in GSUB:
        x = x.replace(a, b)
    assert not re.search(r"\bG[1-4]\b", x), x
    return x


s18a = v7s21("Table S21a").rename(columns={"QTL_set": "QTL_set"})
s18a["QTL_set"] = s18a.QTL_set.replace({"all QTLs": "all association loci",
                                        "without the 123 QTLs lacking a ranked favorable homozygote":
                                        "without the 123 loci lacking a ranked Elite homozygote",
                                        "without the 138 heterozygous-Elite QTLs":
                                        "without the 138 heterozygous-Elite loci"})
add("Table S18a", "Table S18a. Elite alleles below each frequency threshold in the Modern pool",
    "For each locus set and threshold, the number and fraction of association loci whose Elite-allele frequency in the Modern pool is "
    "below the threshold, defined without the trajectory clusters. The 123 loci are those whose Elite genotype is the "
    "heterozygote and whose other homozygote was not ranked in the main cohort, and the 138 are all heterozygous-Elite "
    "loci (Methods). Intervals are the 2.5% and 97.5% quantiles over 2,000 resamples of accessions within periods. The "
    "primary threshold, 0.5, was fixed before the analysis (Extended Data Fig. 9a).", s18a)
s18b = v7s21("Table S21b")
s18b["statistic"] = s18b.statistic.map(gsub).replace({
    "QTLs at or above 0.8 in the Modern pool that had reached 0.8 in the Founder pool":
        "Association loci at or above 0.8 in the Modern pool that had reached 0.8 in the Founder pool",
    "Median share of the Ancestral-to-Modern rise reached in the Founder pool, QTLs rising by at least 0.2":
        "Median share of the Ancestral-to-Modern rise reached in the Founder pool, association loci rising by at least 0.2",
})
add("Table S18b", "Table S18b. Timing of fixation, change per period transition, trait contrast and background",
    "Statistics of the per-locus Elite-allele frequencies (Table S17), defined without the trajectory clusters. Bootstrap "
    "intervals come from 2,000 resamples of accessions within periods. For each period transition, the mean absolute "
    "change over the 872 association loci is compared with its expectation when the accessions of the two periods are permuted "
    "(2,000 permutations), with the excess and the one-sided permutation P (Extended Data Fig. 9b). The trait "
    "contrast compares lint percentage and fiber length with fiber strength, micronaire, seed index and Verticillium "
    "wilt, with P from 10,000 permutations of trait labels. The pre-specified grouping also placed fiber maturity with "
    "lint percentage and fiber length. Fiber maturity was measured only in MZY419 and was estimated by the fiber "
    "instrument from other fiber readings. It tracks micronaire with the opposite favorable direction, so its "
    "near-fixed Elite alleles and the low-frequency Elite alleles of micronaire partly record the same change. A further comparison removes both "
    "fiber maturity and micronaire (Extended Data Fig. 9c). Background: 50,000 biallelic SNPs were drawn at random "
    "among those with a minor allele frequency of at least 0.05 in the largest of the six variant call sets that "
    "supplied the 231 accessions, in which the two public projects outside the GWAS cohorts were called jointly, and "
    "genotyped in all 231 accessions from their own call sets. "
    "SNPs with alleles inconsistent across call sets or fewer than 185 typed accessions were removed, leaving 24,543, "
    "all typed in at least ten accessions of every period. For each atlas lead SNP, a background SNP in the same "
    "0.1-wide bin of alternative-allele frequency in the Ancestral pool was drawn with replacement, 2,000 times. "
    "P = (k + 1)/2,001, where k is the number of draws whose mean change reached that of the atlas. The background is "
    "matched on Ancestral frequency only and does not separate selection from drift.", s18b)
s18c = v7s21("Table S21c").rename(columns={"median_G4": "median_Modern"})
add("Table S18c", "Table S18c. Elite-allele frequency in the Modern pool by trait",
    "Traits with at least ten association loci, ordered by the fraction of Elite alleles below 0.5 in the Modern pool. "
    "contrast_group marks the two trait sets compared in Table S18b. Fiber maturity belonged to the pre-specified set "
    "with lint percentage and fiber length and is reported separately there.", s18c)
s18d = v7s21("Table S21d")
s18d["cluster"] = s18d["cluster"].replace(CLUSTER_DISPLAY)
add("Table S18d", "Table S18d. Trajectory clusters against frequency classes in the Modern pool",
    "Number of association loci of each trajectory cluster (Table S16b) whose Elite-allele frequency in the Modern pool is below "
    "0.5, from 0.5 to 0.8, or at least 0.8 (Extended Data Fig. 9d).", s18d)

# ================================================================== S19 focal-trait tests (v6 S20)
rel = collections.defaultdict(dict)
for h, a, b, ta, tb, lab in plabels:
    k = tuple(sorted((ta, tb)))
    rel[h][k] = rel[h].get(k, False) or lab == "antagonistic"
F4 = list(FCOL6)


def focal_table(ft):
    out = []
    for h in sorted(rel):
        partners = sorted(x for (t1, t2), a in rel[h].items() if a and ft in (t1, t2) for x in (t1, t2) if x != ft)
        if not partners:
            continue
        fq = sorted(q for q in rc.hubs[h] if rc.T[q]["Trait"] == ft)
        pq = [q for q in rc.hubs[h] if rc.T[q]["Trait"] in partners]
        fm = {v: round(fr.loc[fq, k].astype(float).mean(), 4) for k, v in FCOL6.items()}
        fc = (fr.loc[fq, F4[3]] - fr.loc[fq, F4[0]]).mean()
        pc = (fr.loc[pq, F4[3]] - fr.loc[pq, F4[0]]).mean()
        out.append(dict(pleiotropy_ID=h, Chr=rc.chrom[fq[0]], colocalization=ant_call(h, "abf_call"),
                        in_A08_inversion="yes" if h == "PL031" else "no", antagonistic_partners=",".join(partners),
                        focal_QTLs=",".join(fq), **{"focal_" + k: v for k, v in fm.items()},
                        focal_change=round(fc, 4), partners_mean_change=round(pc, 4),
                        outcome="rose more than partners" if fc > pc + 1e-9 else
                        ("rose less than partners" if fc < pc - 1e-9 else "tie")))
    return pd.DataFrame(out)


s19a = focal_table("LP")
assert len(s19a) == 22 and (s19a.outcome == "rose more than partners").sum() == 10
s19b = focal_table("MAT")
assert len(s19b) == 16 and (s19b.outcome == "rose more than partners").sum() == 13
NOTE19 = ("One row per hub at which {t} is antagonistic to at least one trait. focal_freq columns give the mean "
          "frequency of the {t} Elite allele over the {t} association loci of the hub in the four breeding periods. focal_change and "
          "partners_mean_change are the changes from the Ancestral to the Modern pool of the {t} Elite allele and the "
          "mean change of the Elite alleles of its antagonistic partners at the hub. outcome records whether the {t} "
          "Elite allele rose more than those of its partners. Ties are excluded from the test (Table S19c). "
          "colocalization is the single-variant class of the antagonistic pairs of the hub (Table S13a).")
add("Table S19a", "Table S19a. Change of the Elite allele at the antagonistic hubs of lint percentage",
    NOTE19.format(t="lint percentage") + " See Extended Data Fig. 9e.", s19a)
add("Table S19b", "Table S19b. Change of the Elite allele at the antagonistic hubs of fiber maturity",
    NOTE19.format(t="fiber maturity") + " At 10 of the 16 hubs, fiber maturity and micronaire share the lead SNP, so "
    "their changes are equal and opposite. See Extended Data Fig. 9f.", s19b)
s19c = v6("Table S20c")
ANALYSIS = {"primary: change G1 to G4": "primary: change from Ancestral to Modern",
            "frequency in G4 instead of change": "frequency in the Modern pool instead of change",
            "change G1 to G2": "change from Ancestral to Founder",
            "change G2 to G4 (Chinese breeding eras)": "change from Founder to Modern",
            "network rebuilt without 140 heterozygous-Elite QTLs": "network rebuilt without the 138 heterozygous-Elite loci"}
s19c["analysis"] = s19c.analysis.replace(ANALYSIS)
s19c = s19c.rename(columns={"gained_more": "rose_more", "gained_less": "rose_less",
                            "fraction_gained_more": "fraction_rose_more"})
assert s19c.iloc[0][["n_hubs", "rose_more", "rose_less", "ties"]].tolist() == [22, 10, 11, 1]
add("Table S19c", "Table S19c. Tests of the trait favored at antagonistic hubs",
    "For each focal trait, the number of hubs at which its Elite allele rose more than the mean of its antagonistic "
    "partners (Tables S19a and S19b), with a one-sided exact binomial test against 0.5. P_one_sided_permutation passes "
    "the focal role at each hub to a randomly chosen antagonistic trait of that hub (10,000 permutations). The "
    "bootstrap columns give the fraction after resampling accessions within periods (2,000 replicates). criteria_met "
    "requires all criteria fixed before the analysis: one-sided binomial P < 0.05, a fraction of at least 0.60, a 2.5% "
    "bootstrap quantile above 0.50, and a fraction of at least 0.55 without PL031, among hubs whose antagonistic pairs "
    "are shared, and with the network rebuilt without the 138 heterozygous-Elite loci (Methods). Lint percentage was "
    "the primary focal trait and fiber maturity the pre-specified second. Rows below each primary row are sensitivity "
    "analyses. Hubs are counted once.", s19c)
d6 = v6("Table S20d").set_index("QTL_ID")
lp_ant_hubs = sorted(h for h in rel if any(a and "LP" in k for k, a in rel[h].items()))
rows = []
for q in sorted(fr[fr.Trait == "LP"].index):
    hs = [h for h in rc.hubs if q in rc.hubs[h]]
    ah = [h for h in hs if h in lp_ant_hubs]
    partners = sorted({x for h in ah for (t1, t2), a in rel[h].items() if a and "LP" in (t1, t2)
                       for x in (t1, t2) if x != "LP"})
    grp = "antagonistic hub" if ah else ("hub, synergistic only" if hs else "not in a hub")
    fv = {v: round(float(fr.at[q, k]), 4) for k, v in FCOL6.items()}
    rows.append(dict(QTL_ID=q, Chr=rc.chrom[q], group=grp, hubs=",".join(hs), antagonistic_partners=",".join(partners),
                     heterozygous_Elite=d6.at[q, "heterozygous_Elite"], trajectory_cluster=CLUSTER_DISPLAY[fr.at[q, "cluster_label"]],
                     **fv, change=round(fv["freq_Modern"] - fv["freq_Ancestral"], 4),
                     at_or_above_08_Modern="yes" if fv["freq_Modern"] >= 0.8 else "no"))
s19d = pd.DataFrame(rows)
assert s19d.group.value_counts().to_dict() == {"not in a hub": 44, "antagonistic hub": 23, "hub, synergistic only": 10}
_nd = s19d[s19d.Chr != "D03"]
assert (s19d.Chr == "D03").sum() == 14
from scipy.stats import mannwhitneyu
_p_d03 = mannwhitneyu(_nd[_nd.group == "antagonistic hub"].change, _nd[_nd.group != "antagonistic hub"].change,
                      alternative="two-sided").pvalue
assert round(_p_d03, 3) == 0.030, _p_d03
# change per period transition (reproduces analysis/17_supplementary_analyses/reservoir_periods, section 2)
_per = [("Ancestral", "Founder", "A_to_F"), ("Founder", "Improvement", "F_to_I"), ("Improvement", "Modern", "I_to_M")]
for a, b, k in _per:
    s19d.insert(list(s19d.columns).index("change"), f"change_{k}", (s19d[f"freq_{b}"] - s19d[f"freq_{a}"]).round(4))
_ant = s19d.group == "antagonistic hub"
_pp = {k: mannwhitneyu(s19d[_ant][f"change_{k}"], s19d[~_ant][f"change_{k}"], alternative="two-sided").pvalue
       for _, _, k in _per}
assert [round(_pp[k], 3) for k in ("A_to_F", "F_to_I")] == [0.002, 0.087] and round(_pp["I_to_M"], 2) == 0.23, _pp
_mm = {k: (s19d[_ant][f"change_{k}"].mean(), s19d[~_ant][f"change_{k}"].mean()) for _, _, k in _per}
assert [round(x, 2) for x in _mm["A_to_F"]] == [-0.01, 0.13], _mm
_lp_low = s19d[s19d.freq_Modern < 0.5]
assert len(_lp_low) == 18 and (_lp_low.group == "antagonistic hub").sum() == 10
add("Table S19d", "Table S19d. Lint percentage association loci at and away from its antagonistic hubs",
    "One row per lint percentage association locus. group is antagonistic hub when the locus lies in a hub at which the lint percentage "
    "Elite allele differs from the Elite allele of at least one other trait, listed in antagonistic_partners; hub, "
    "synergistic only, when lint percentage is coupled only synergistically at its hubs; and not in a hub otherwise. "
    "The freq columns give the frequency of the lint percentage Elite allele in the four breeding periods. The 23 loci "
    "at antagonistic hubs had a mean frequency of 0.48 in the Ancestral pool and 0.52 in the Modern pool. The other 54 "
    "had 0.56 and 0.82. Two-sided Mann-Whitney U test on the change, P = 0.006 (Figure 4d). This comparison is "
    "descriptive and was not part of the pre-specified test. It gave P = 0.011 without the lint percentage locus of "
    "PL031, P = 0.016 without the 138 heterozygous-Elite loci and P = 0.030 without the 14 lint percentage loci on "
    "chromosome D03. Of the 18 LP association loci whose Elite-allele frequency remains below 0.5 in the Modern pool, 10 lie within LP-antagonistic hubs. "
    "The change_A_to_F, change_F_to_I and change_I_to_M columns split the change by period transition. "
    f"Mean changes at antagonistic hubs and at the other loci were {_mm['A_to_F'][0]:+.3f} and {_mm['A_to_F'][1]:+.3f} "
    f"from the Ancestral to the Founder pool (P = {_pp['A_to_F']:.3f}), {_mm['F_to_I'][0]:+.3f} and "
    f"{_mm['F_to_I'][1]:+.3f} from the Founder to the Improvement pool (P = {_pp['F_to_I']:.3f}) and "
    f"{_mm['I_to_M'][0]:+.3f} and {_mm['I_to_M'][1]:+.3f} from the Improvement to the Modern pool "
    f"(P = {_pp['I_to_M']:.2f}), each by a two-sided Mann-Whitney U test.", s19d)

# ------------------------------------------------------------------ S19e lint and seed components of lint percentage
_lpd = pd.read_csv(os.path.join(AN, "17_supplementary_analyses", "lp_decomp", "lp_decomposition.tsv"), sep="\t")
assert set(_lpd.QTL_ID) == set(s19d.QTL_ID) and len(_lpd) == 77
_lpd["group"] = _lpd.QTL_ID.map(s19d.set_index("QTL_ID").group)
_up = _lpd[_lpd.d_logitLP > 0].copy()
assert len(_up) == 76 and (_lpd.d_LI > 0).sum() == 75 and (_lpd.mechanism == "smaller seed").sum() == 4
_up["ant"] = (_up.group == "antagonistic hub").astype(int)
_med = (_up[_up.ant == 1].lint_share.median(), _up[_up.ant == 0].lint_share.median())
assert [round(x, 2) for x in _med] == [0.40, 0.74], _med
_up["r"] = _up.groupby("main_cohort").lint_share.rank(pct=True)
_obs = _up[_up.ant == 0].r.mean() - _up[_up.ant == 1].r.mean()
_rng = np.random.default_rng(1)
_null = np.array([(lambda a: _up[a == 0].r.mean() - _up[a == 1].r.mean())(
    _up.groupby("main_cohort").ant.transform(lambda x: _rng.permutation(x.values))) for _ in range(20000)])
_p_strat = (np.sum(_null >= _obs) + 1) / 20001
assert round(_p_strat, 3) == 0.011, _p_strat
_mg = _up[_up.main_cohort == "MAGIC920"]
_p_magic = mannwhitneyu(_mg[_mg.ant == 1].lint_share, _mg[_mg.ant == 0].lint_share, alternative="less").pvalue
_n_hub_magic = int(((_lpd.group == "antagonistic hub") & (_lpd.main_cohort == "MAGIC920")).sum())
_lpd["n_environments"] = _lpd.n_env
s19e = _lpd[["QTL_ID", "group", "hubs", "antagonistic_partners", "main_cohort", "lead_snp", "n_environments", "envs",
             "nElite", "nBad", "d_LP", "d_LI", "d_SI", "d_logitLP", "d_logLI", "d_logSI", "z_logitLP", "z_logLI",
             "z_logSI", "lint_share", "mechanism"]].rename(columns={
    "envs": "environments", "nElite": "n_Elite", "nBad": "n_Bad", "d_LP": "Elite_minus_Bad_LP_percent",
    "d_LI": "Elite_minus_Bad_LI_g", "d_SI": "Elite_minus_Bad_SI_g", "d_logitLP": "Elite_minus_Bad_logit_LP",
    "d_logLI": "Elite_minus_Bad_log_LI", "d_logSI": "Elite_minus_Bad_log_SI"})
s19e["mechanism"] = s19e.mechanism.replace({"Elite does not raise LP here": "Elite does not raise LP in main cohort"})
s19e = s19e.sort_values(["group", "QTL_ID"]).reset_index(drop=True)
add("Table S19e", "Table S19e. Lint and seed components of the effect of each lint percentage association locus",
    "Lint percentage (LP) equals lint index (LI) over the sum of lint index and seed index (SI), so logit(LP) = log LI "
    "- log SI. The Elite-minus-Bad difference in logit(LP) therefore splits exactly into a lint component (difference "
    "in log LI) and a seed component (minus the difference in log SI). Each locus was analyzed in its main cohort "
    "(Table S9) in every field environment with both LP and SI. LI was derived from LP and SI. Genotype effects "
    "(Elite and Mid against Bad) were estimated with an EMMAX-style mixed model on a kinship matrix of about 60,000 "
    "genome-wide SNPs. The variance ratio was estimated by REML for logit(LP) under the null model and held fixed for "
    "all three responses, so the split is exact within each environment. "
    "Differences are means over environments, and z scores combine environments by inverse-variance weighting. "
    "n_Elite and n_Bad are counts in the first listed environment. lint_share is the lint component over the logit(LP) difference. mechanism is more lint or "
    "smaller seed when only that component has |z| >= 1.96 and both when both do. group follows Table S19d. Median "
    f"lint_share was {_med[0]:.2f} at antagonistic hubs and {_med[1]:.2f} at the other loci, among loci whose Elite "
    "allele raised LP in the main cohort. Because main cohorts differ in lint share, the groups were compared on ranks "
    f"within main cohorts with 20,000 permutations of the group label within cohorts (one-sided P = {_p_strat:.3f}). "
    f"{_n_hub_magic} of the 23 loci at antagonistic hubs have MAGIC920 as their main cohort, and within MAGIC920 alone "
    f"the one-sided Mann-Whitney P was {_p_magic:.2f}.", s19e)

# ================================================================== write
def write(path):
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for sheet, title, note, df in TABLES:
        ws = wb.create_sheet(sheet)
        ws.append([title])
        ws["A1"].font = Font(bold=True, size=12)
        ws.append([note])
        ncol = max(1, min(len(df.columns), 12))
        ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=ncol)
        ws["A2"].alignment = Alignment(wrap_text=True, vertical="top")
        width = sum(min(max(len(str(c)), 10), 40) for c in df.columns[:ncol])
        ws.row_dimensions[2].height = max(30, 15 * (len(note) // max(width, 60) + 1))
        ws.append([])
        ws.append(list(df.columns))
        for c in ws[4]:
            c.font = Font(bold=True)
        for r in df.itertuples(index=False):
            ws.append([None if (isinstance(v, float) and np.isnan(v)) else
                       (v.item() if hasattr(v, "item") else v) for v in r])
        if len(df.columns) < 60:
            for i, c in enumerate(df.columns, 1):
                vals = [len(str(c))] + [len(str(v)) for v in df[c].head(200) if v is not None]
                ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = min(max(vals) + 2, 60)
        ws.freeze_panes = "A5"
    wb.save(path)


if __name__ == "__main__" and not os.environ.get("TABLES_DEBUG"):
    write(OUT)
    print(f"written {OUT}: {len(TABLES)} sheets")

if __name__ == "__main__" and os.environ.get("TABLES_DEBUG"):
    for s, t, n, d in TABLES:
        print(s, d.shape, t[:70])
