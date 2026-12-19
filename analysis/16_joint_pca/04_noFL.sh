#!/bin/bash
# Final for v7 fig. S4a,b: PCA without FL258 (81% missing genotypes at the joint SNPs),
# on joint.pruned SNPs with missing <= 0.10 in each remaining cohort and in the panel, MAF >= 0.05 recomputed.
set -euo pipefail
O=/path/to/joint_pca/10_gwas_matched_pca
P2=plink2
cd $O; mkdir -p noFL; cd noFL
cut -f2 ../joint.pruned.bim | sort > keep.ids
for g in 16R DXM HZG MZY1081 ZXL panel; do
  awk 'NR>1 && $NF<=0.10{print $2}' ../sens_all_cohorts/miss_$g.vmiss | sort > ok.tmp
  comm -12 keep.ids ok.tmp > k.tmp && mv k.tmp keep.ids
  echo "after $g: $(wc -l < keep.ids)"
done
rm -f ok.tmp
awk '$2 !~ /^FL__/{print $1"\t"$2}' ../joint.pruned.fam > keep_samples.txt
echo "samples $(wc -l < keep_samples.txt)"
$P2 --bfile ../joint.pruned --allow-extra-chr --keep keep_samples.txt --extract keep.ids --maf 0.05 \
    --make-bed --out noFL --threads 16 >/dev/null
$P2 --bfile noFL --allow-extra-chr --pca 20 --out noFL.pca --threads 16 >/dev/null
wc -l noFL.bim noFL.fam noFL.pca.eigenvec
echo DONE
