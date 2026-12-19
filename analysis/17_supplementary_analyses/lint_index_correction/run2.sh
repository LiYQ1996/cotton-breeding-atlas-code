#!/bin/bash
# HZG486 LI rerun with the original kinship type (emmax-kin BN). emmax-kin needs numeric chromosome codes,
# so chromosome names are recoded A01-A13 -> 1-13, D01-D13 -> 14-26 (SNP IDs and positions unchanged).
set -e
cd /path/to/work/lint_index_correction
EM=/path/to/emmax-beta-07Mar2010
[ -s hzgn.tped ] || awk "BEGIN{OFS=\" \"} {c=\$1; n=substr(c,2)+0; if (substr(c,1,1)==\"D\") n+=13; \$1=n; print}" hzg.tped > hzgn.tped
cp hzg.tfam hzgn.tfam
[ -s hzgn.BN.kinf ] || $EM/emmax-kin hzgn -v -d 10 > kinn.out 2>&1
for p in LI_2016_KRL_orig LI_2017_KRL_orig LI_2017_KRL_fix LI_AVE_fix LI_AVE_orig; do
  $EM/emmax -t hzgn -o bn_$p -p $p.pheno -k hzgn.BN.kinf > bn_$p.emmax.out 2>&1 &
done
wait
echo finished
