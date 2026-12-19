#!/bin/bash
# Extract the VCF records of the 77 lint percentage leads (and the header line) from four cohorts.
cd /path/to/work/lp_decomp
for p in 2_FL_258/FL_258acc_filter_allele2_id_snp 3_HZG_486/HZG_486acc_filter_allele2_id_snp 4_MAGIC_920/MAGIC_920acc_filter_allele2_snps 6_MZY_419/MZY_419acc_filter_allele2_id_snp; do
  c=${p%%/*}
  ( LC_ALL=C awk -F"\t" "NR==FNR{k[\$1]=1;next} /^#CHROM/{print;next} /^#/{next} (\$3 in k){print}" lead_ids.txt /path/to/gwas_cohorts/$p.recode.vcf > leads_$c.vcf ) &
done
wait
echo done
