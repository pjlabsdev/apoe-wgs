#!/bin/bash
# mix_set.sh APOE_WGS SAMPLE OTHER INDIR OUTDIR HG38.fa
# Contamination: the 30x region CRAM of SAMPLE with 2, 5, 10 and 20 % of its read pairs replaced
# by read pairs of OTHER (samtools view -s on both, then merge), apoe-wgs with 1 thread and
# bcftools on each. Results OUTDIR/PCT/a/SAMPLE.json and .tsv, OUTDIR/PCT/b/SAMPLE.txt; the truth
# stays the diplotype of SAMPLE. bcftools reads the mix as one sample (--ignore-RG). With PROMOTER=1
# bcftools is also run at the three promoter variants (OUTDIR/PCT/p/SAMPLE.txt).
# TABLES=DIR (from `apoe-wgs-validate haplotypes-each`) gives every genome the table of known
# chromosomes without both genomes and their families (the test genomes are in the 1000 Genomes panel).
# DEPTHS="15x 10x 5x" also thins each mix (samtools view -s 7.45 / 7.30 / 7.15) and runs both tools on
# it: OUTDIR/PCT_15x/a and so on. NO_BCF=1 leaves out bcftools at the two sites (its results stay
# the same when only apoe-wgs changes).
B=$1; s=$2; t=$3; I=$4; O=$5; R=$6; export APOE_WGS_NO_UPDATE=1; [ -z "$TABLES" ] || export APOE_HAPLOTYPE_TABLE=$TABLES/$s+$t.tsv APOE_LINKAGE_TABLE=$TABLES/$s+$t.linkage.tsv
mkdir -p $O/tmp $O/done; [ -s $O/done/$s ] && exit 0
printf "chr19\t44908684\nchr19\t44908822\n" > $O/tmp/$s.sites
both() { mkdir -p $O/$2/a $O/$2/b # both BAM NAME
  $B $1 $O/$2/a/$s 1 >/dev/null 2>&1
  rm -f $O/$2/a/$s.html $O/$2/a/$s.log.* $O/$2/a/$s.details.json $O/$2/a/$s.report.json
  [ -n "$NO_BCF" ] || bcftools mpileup --ignore-RG -f $R -T $O/tmp/$s.sites -a AD,DP $1 2>/dev/null | bcftools call -m -f GQ 2>/dev/null \
    | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' > $O/$2/b/$s.txt; }
for p in ${PCTS:-02 05 10 20}; do q=$((100 - 10#$p))
  samtools view -b -T $R -s 11.$q -o $O/tmp/$s.own.bam $I/$s.cram || exit 1
  samtools view -b -T $R -s 12.$p -o $O/tmp/$s.oth.bam $I/$t.cram || exit 1
  samtools merge -f -c -p $O/tmp/$s.mix.bam $O/tmp/$s.own.bam $O/tmp/$s.oth.bam && samtools index $O/tmp/$s.mix.bam || exit 1
  both $O/tmp/$s.mix.bam $p
  for d in $DEPTHS; do case $d in 15x) f=45;; 10x) f=30;; 5x) f=15;; *) echo "unknown depth $d" >&2; exit 1;; esac
    samtools view -b -s 7.$f -o $O/tmp/$s.thin.bam $O/tmp/$s.mix.bam && samtools index $O/tmp/$s.thin.bam || exit 1
    both $O/tmp/$s.thin.bam ${p}_$d
  done
  if [ "$PROMOTER" = 1 ]; then mkdir -p $O/$p/p; printf "chr19\t44905307\nchr19\t44905371\nchr19\t44905579\n" > $O/tmp/$s.psites
    bcftools mpileup --ignore-RG -f $R -T $O/tmp/$s.psites -a AD,DP $O/tmp/$s.mix.bam 2>/dev/null | bcftools call -m -f GQ 2>/dev/null \
      | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' > $O/$p/p/$s.txt; fi
done
rm -f $O/tmp/$s.*; echo ok > $O/done/$s
