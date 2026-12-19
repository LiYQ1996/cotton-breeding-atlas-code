#!/bin/bash
# Clump the rerun scans exactly as the original HZG486 pipeline (10_gwas/clump/3_HZG_486/0_plink_clump.sh):
# SNP set of the original *_clump.txt files (5,653,070 SNPs after the heterozygosity filter), p1 1.76895e-07, r2 0.2, 3072 kb.
set -e
cd /path/to/work/lint_index_correction
PL=plink
B=/path/to/gwas_cohorts/3_HZG_486/HZG_486acc_filter_allele2_id_snp
REF=/path/to/gwas_cohorts/3_HZG_486/clump/LI_2017_KRL_clump.txt
[ -s snpset.txt ] || awk "NR>1{print \$1}" $REF > snpset.txt
for r in LI_2016_KRL_orig LI_2017_KRL_orig LI_2017_KRL_fix LI_AVE_fix LI_AVE_orig; do
  awk -F"\t" "NR==FNR{k[\$1]=1; next} (\$1 in k){print \$1\"\t\"\$3}" snpset.txt bn_$r.ps | (echo -e "SNP\tP"; cat) > bn_${r}_clump.txt
  $PL --bfile $B --clump bn_${r}_clump.txt --clump-p1 1.76895e-07 --clump-r2 0.2 --clump-kb 3072 --aec --out bn_$r > /dev/null 2>&1 || true
done
echo clumped
