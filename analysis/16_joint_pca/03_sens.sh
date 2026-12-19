#!/bin/bash
# Sensitivity: PCA on joint.pruned SNPs genotyped (missing <= 0.10) in every cohort and in the panel.
set -euo pipefail
O=/path/to/joint_pca/10_gwas_matched_pca
P2=plink2
cd $O; mkdir -p sens_all_cohorts; cd sens_all_cohorts
awk '{split($2,a,"__"); g=(a[2]=="")?"panel":a[1]; print $1"\t"$2 > "grp_"g".txt"}' ../joint.pruned.fam
cp ../joint.pruned.bim all.ids.tmp; cut -f2 ../joint.pruned.bim | sort > keep.ids
for f in grp_*.txt; do
  g=${f#grp_}; g=${g%.txt}
  $P2 --bfile ../joint.pruned --allow-extra-chr --keep $f --missing variant-only --out miss_$g --threads 8 >/dev/null
  awk 'NR>1 && $NF<=0.10{print $2}' miss_$g.vmiss | sort > ok_$g.ids
  comm -12 keep.ids ok_$g.ids > k.tmp && mv k.tmp keep.ids
  echo "$g: $(wc -l < ok_$g.ids) SNPs with missing <= 0.10; running intersection $(wc -l < keep.ids)"
done
$P2 --bfile ../joint.pruned --allow-extra-chr --extract keep.ids --pca 20 --out sens.pca --threads 16 >/dev/null
wc -l sens.pca.eigenvec; rm -f all.ids.tmp
echo DONE
