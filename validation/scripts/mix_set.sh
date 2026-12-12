#!/bin/bash
# mix_set.sh APOE_WGS SAMPLE OTHER INDIR OUTDIR HG38.fa
# Contamination: the 30x region CRAM of SAMPLE with 2, 5, 10 and 20 % of its read pairs replaced
# by read pairs of OTHER (samtools view -s on both, then merge), apoe-wgs with 1 thread and
# bcftools on each. Results OUTDIR/PCT/a/SAMPLE.json and .tsv, OUTDIR/PCT/b/SAMPLE.txt; the truth
# stays the diplotype of SAMPLE. bcftools reads the mix as one sample (--ignore-RG). With PROMOTER=1
# bcftools is also run at the three promoter variants (OUTDIR/PCT/p/SAMPLE.txt).
B=$1; s=$2; t=$3; I=$4; O=$5; R=$6; export APOE_WGS_NO_UPDATE=1
mkdir -p $O/tmp $O/done; [ -s $O/done/$s ] && exit 0
printf "chr19\t44908684\nchr19\t44908822\n" > $O/tmp/$s.sites
for p in 02 05 10 20; do mkdir -p $O/$p/a $O/$p/b; q=$((100 - 10#$p))
  samtools view -b -T $R -s 11.$q -o $O/tmp/$s.own.bam $I/$s.cram || exit 1
  samtools view -b -T $R -s 12.$p -o $O/tmp/$s.oth.bam $I/$t.cram || exit 1
  samtools merge -f -c -p $O/tmp/$s.mix.bam $O/tmp/$s.own.bam $O/tmp/$s.oth.bam && samtools index $O/tmp/$s.mix.bam || exit 1
  $B $O/tmp/$s.mix.bam $O/$p/a/$s 1 >/dev/null 2>&1
  rm -f $O/$p/a/$s.html $O/$p/a/$s.log.* $O/$p/a/$s.details.json $O/$p/a/$s.report.json
  bcftools mpileup --ignore-RG -f $R -T $O/tmp/$s.sites -a AD,DP $O/tmp/$s.mix.bam 2>/dev/null | bcftools call -m -f GQ 2>/dev/null \
    | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' > $O/$p/b/$s.txt
  if [ "$PROMOTER" = 1 ]; then mkdir -p $O/$p/p; printf "chr19\t44905307\nchr19\t44905371\nchr19\t44905579\n" > $O/tmp/$s.psites
    bcftools mpileup --ignore-RG -f $R -T $O/tmp/$s.psites -a AD,DP $O/tmp/$s.mix.bam 2>/dev/null | bcftools call -m -f GQ 2>/dev/null \
      | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' > $O/$p/p/$s.txt; fi
done
rm -f $O/tmp/$s.*; echo ok > $O/done/$s
