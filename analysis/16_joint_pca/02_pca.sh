#!/bin/bash
# Step 2: joint PCA of the 4,211 GWAS genotypes and the 600-accession panel.
# The 83 MZY1081 samples B001-B083 were dropped from all.qc by an ID clash with panel IDs;
# they are re-extracted from the MZY1081 source VCF as MZY1081__B0xx at the stage-1 SNPs and merged back.
# Filters: MAF >= 0.05, missing <= 0.10, prune 50 5 0.2, exact PCA, 20 PCs.
set -euo pipefail
W=/path/to/joint_pca
O=$W/10_gwas_matched_pca
P2=plink2; BCF=bcftools
P19=plink
VCF=/path/to/raw_vcf/MZY_1081acc_26chr.raw.id.vcf.gz
cd $O
echo "[$(date +%T)] stage 1: 4,128 GWAS + 600 panel from all.qc"
cat gwas_in_allqc.txt panel_ids.txt | awk '{print $1"\t"$1}' > keep_stage1.txt
$P2 --bfile $W/04_filtered/all.qc --keep keep_stage1.txt --allow-extra-chr --maf 0.05 --geno 0.10 \
    --make-bed --out stage1 --threads 16 --memory 64000 >/dev/null
wc -l stage1.fam stage1.bim
echo "[$(date +%T)] stage 2: extract 83 MZY1081 samples at stage-1 SNPs"
sed 's/^MZY1081__//' gwas_missing_from_allqc.txt > add83_orig.txt
paste add83_orig.txt gwas_missing_from_allqc.txt > add83_rename.tsv
awk '{print $1"\t"$4}' stage1.bim > stage1_targets.tsv
$BCF view -S add83_orig.txt -T stage1_targets.tsv -m2 -M2 -v snps --threads 16 -O u $VCF \
 | $BCF reheader --samples add83_rename.tsv \
 | $BCF annotate --set-id '%CHROM\_\_%POS' -O z -o add83.vcf.gz --threads 16
$P2 --vcf add83.vcf.gz --double-id --allow-extra-chr --make-bed --out add83 --threads 16 >/dev/null
wc -l add83.fam add83.bim
echo "[$(date +%T)] stage 3: merge"
cut -f2 stage1.bim | sort > s1.ids; cut -f2 add83.bim | sort > a83.ids
comm -12 s1.ids a83.ids > shared.ids
echo "shared SNPs $(wc -l < shared.ids) of stage1 $(wc -l < s1.ids)"
$P19 --bfile add83 --extract shared.ids --allow-extra-chr --make-bed --out add83s >/dev/null
set +e
$P19 --bfile stage1 --bmerge add83s --allow-extra-chr --make-bed --out merged --threads 16 >/dev/null
rc=$?; set -e
if [ $rc -ne 0 ] && [ -s merged-merge.missnp ]; then
  echo "allele mismatches: $(wc -l < merged-merge.missnp); excluding from add83"
  $P19 --bfile add83s --exclude merged-merge.missnp --allow-extra-chr --make-bed --out add83t >/dev/null
  $P19 --bfile stage1 --bmerge add83t --allow-extra-chr --make-bed --out merged --threads 16 >/dev/null
fi
wc -l merged.fam merged.bim
echo "[$(date +%T)] stage 4: QC, prune, PCA"
$P2 --bfile merged --allow-extra-chr --maf 0.05 --geno 0.10 --make-bed --out joint.qc --threads 16 --memory 64000 >/dev/null
$P2 --bfile joint.qc --allow-extra-chr --indep-pairwise 50 5 0.2 --out joint.qc --threads 16 >/dev/null
$P2 --bfile joint.qc --allow-extra-chr --extract joint.qc.prune.in --make-bed --out joint.pruned --threads 16 >/dev/null
$P2 --bfile joint.pruned --allow-extra-chr --pca 20 --out joint.pca --threads 16 >/dev/null
wc -l joint.qc.bim joint.pruned.bim joint.pca.eigenvec
rm -f stage1.bed merged.bed joint.qc.bed add83.vcf.gz
echo "[$(date +%T)] DONE"
