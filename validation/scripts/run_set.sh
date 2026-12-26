#!/bin/bash
# run_set.sh APOE_WGS SAMPLES.txt INDIR SUFFIX OUTDIR HG38.fa
# apoe-wgs (1 thread, no reference) and bcftools 1.19 (mpileup -a AD,DP | call -m, the two sites)
# on INDIR/S<SUFFIX>.cram for every sample; results OUTDIR/a/S.* and OUTDIR/b/S.txt
# TABLES=DIR (from `apoe-wgs-validate haplotypes-each`) gives every genome the table of known
# chromosomes without itself and its family (the test genomes are in the 1000 Genomes panel).
B=$1; L=$2; I=$3; X=$4; O=$5; R=$6; mkdir -p $O/a $O/b
printf "chr19\t44908684\nchr19\t44908822\n" > $O/sites.tsv
run() { s=$1; c=$I/$s$X.cram; [ -z "$TABLES" ] || export APOE_HAPLOTYPE_TABLE=$TABLES/$s.tsv APOE_LINKAGE_TABLE=$TABLES/$s.linkage.tsv
  APOE_WGS_NO_UPDATE=1 $B $c $O/a/$s 1 > $O/a/$s.err 2>&1 || echo "FAIL $s" >> $O/fail
  [ -s $O/b/$s.txt ] || bcftools mpileup -f $R -T $O/sites.tsv -a AD,DP $c 2>/dev/null | bcftools call -m -f GQ 2>/dev/null \
    | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' > $O/b/$s.txt; }
export -f run; export B I X O R TABLES
grep -v '^#' $L | xargs -P 4 -I{} bash -c 'run {}'
