#!/bin/bash
# Step 1: GWAS-matched sample list for the joint PCA (v7 fig. S4).
# GWAS samples = the .fam files actually used for GWAS, MZY419 counted within MZY1081.
set -euo pipefail
W=/path/to/joint_pca
O=$W/10_gwas_matched_pca
G=/path/to/gwas_cohorts
mkdir -p $O; cd $O
declare -A FAM=(
  [cohort_DXM]=$G/1_DXM_1688/DXM_1202acc_filter_allele2_id_snp.fam
  [cohort_FL]=$G/2_FL_258/FL_258acc_filter_allele2_id_snp.fam
  [cohort_HZG]=$G/3_HZG_486/HZG_486acc_filter_allele2_id_snp.fam
  [cohort_16R]=$G/4_MAGIC_920/MAGIC_920acc_filter_allele2_snps.fam
  [cohort_MZY1081]=$G/5_MZY_1081/MZY_1081acc_filter_allele2_snp_id.fam
  [cohort_ZXL]=$G/7_ZXL_267/ZXL_267acc_filter_allele2_id_snp.fam
)
: > gwas_ids.tsv
for L in cohort_DXM cohort_FL cohort_HZG cohort_16R cohort_MZY1081 cohort_ZXL; do
  awk -v L=$L 'NR==FNR{m[$1]=$2;next} {id=($2 in m)?m[$2]:"UNMAPPED"; print L"\t"$2"\t"id}' \
      $W/02_prepared/rename_maps/$L.tsv ${FAM[$L]} >> gwas_ids.tsv
done
# MZY419 must be contained in MZY1081
G419=$G/6_MZY_419/MZY_419acc_filter_allele2_id_snp.fam
echo "MZY419 not in MZY1081 fam: $(comm -23 <(cut -d' ' -f2 $G419 | awk '{print $1}' | sort -u) <(awk '{print $2}' ${FAM[cohort_MZY1081]} | sort -u) | wc -l)"
echo "unmapped: $(grep -c UNMAPPED gwas_ids.tsv || true)"
cut -f1 gwas_ids.tsv | sort | uniq -c
awk '{print $2}' $W/04_filtered/all.qc.fam | sort > allqc_ids.txt
awk -F'\t' '$3!="UNMAPPED"{print $3}' gwas_ids.tsv | sort > gwas_renamed.txt
comm -12 gwas_renamed.txt allqc_ids.txt > gwas_in_allqc.txt
comm -23 gwas_renamed.txt allqc_ids.txt > gwas_missing_from_allqc.txt
echo "GWAS total $(wc -l < gwas_renamed.txt); in all.qc $(wc -l < gwas_in_allqc.txt); missing $(wc -l < gwas_missing_from_allqc.txt)"
head -3 gwas_missing_from_allqc.txt; tail -2 gwas_missing_from_allqc.txt
awk -F'\t' 'NR>1 && $3=="core_panel"{print $1}' $W/06_annotated/pca20.annotated.tsv | sort > panel_ids.txt
echo "panel $(wc -l < panel_ids.txt); panel∩GWAS renamed: $(comm -12 panel_ids.txt gwas_renamed.txt | wc -l)"
