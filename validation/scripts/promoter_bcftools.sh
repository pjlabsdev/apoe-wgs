#!/bin/bash
# promoter_bcftools.sh SAMPLES.txt INDIR SUFFIX OUTDIR HG38.fa
# bcftools 1.19 (mpileup -a AD,DP | call -m) at the three promoter variants of APOE (rs449647,
# rs769446, rs405509) on INDIR/S<SUFFIX>.cram for every sample; result OUTDIR/S.txt with the
# same query lines as run_set.sh. All samples as "S<TAB>line" (gzip) are the BCF input of
# `apoe-wgs-validate promoter`.
L=$1; I=$2; X=$3; O=$4; R=$5; mkdir -p $O
printf "chr19\t44905307\nchr19\t44905371\nchr19\t44905579\n" > $O/sites.tsv
run() { s=$1; c=$I/$s$X.cram
  [ -s $O/$s.txt ] || bcftools mpileup -f $R -T $O/sites.tsv -a AD,DP $c 2>/dev/null | bcftools call -m -f GQ 2>/dev/null \
    | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' > $O/$s.txt; }
export -f run; export I X O R
grep -v '^#' $L | xargs -P 4 -I{} bash -c 'run {}'
