#!/bin/bash
# replicates.sh APOE_WGS SAMPLE IN.cram OUTDIR HG38.fa
# Thins the 30x region CRAM of one genome 20 times (seeds 1 to 20) to about 15x, 10x, 5x and 3x
# (samtools view -s SEED.45 / .30 / .15 / .10, mates stay together) and runs apoe-wgs (1 thread,
# no reference) and bcftools (mpileup -a AD,DP | call -m, the two sites) on every thinned set.
# Writes OUTDIR/apoe/SAMPLE.tsv (sample, fraction, seed, then the columns of PREFIX.tsv) and
# OUTDIR/bcftools/SAMPLE.tsv (sample, fraction, seed, POS REF ALT GT GQ AD). All samples together
# (cat, gzip) are the input of `apoe-wgs-validate reps`. NO_BCF=1 skips bcftools (its results do
# not change with the apoe-wgs version; the same seeds give the same thinned sets).
# TABLES=DIR (from `apoe-wgs-validate haplotypes-each`) gives every genome the table of known
# chromosomes without itself and its family (the test genomes are in the 1000 Genomes panel).
B=$1; s=$2; in=$3; O=$4; R=$5; t=$O/tmp.$s; mkdir -p $t $O/apoe $O/bcftools
[ -z "$TABLES" ] || export APOE_HAPLOTYPE_TABLE=$TABLES/$s.tsv APOE_LINKAGE_TABLE=$TABLES/$s.linkage.tsv
[ -s $O/apoe/$s.tsv ] && { [ -n "$NO_BCF" ] || [ -s $O/bcftools/$s.tsv ]; } && exit 0
printf "chr19\t44908684\nchr19\t44908822\n" > $t/sites.tsv
samtools view -b -u -T $R -o $t/full.bam $in 2>/dev/null && samtools index $t/full.bam || exit 1
: > $t/a.tsv; : > $t/b.tsv
for f in 45 30 15 10; do for seed in $(seq 1 20); do
  samtools view -b -u -s $seed.$f -o $t/x.bam $t/full.bam && samtools index $t/x.bam
  APOE_WGS_NO_UPDATE=1 $B $t/x.bam $t/x 1 >/dev/null 2>&1
  if [ -s $t/x.tsv ]; then printf "$s\t$f\t$seed\t" >> $t/a.tsv; sed -n 2p $t/x.tsv | cut -f2- >> $t/a.tsv; else printf "$s\t$f\t$seed\tFAIL\n" >> $t/a.tsv; fi
  [ -n "$NO_BCF" ] || bcftools mpileup -f $R -T $t/sites.tsv -a AD,DP $t/x.bam 2>/dev/null | bcftools call -m -f GQ 2>/dev/null \
    | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' | sed "s/^/$s\t$f\t$seed\t/" >> $t/b.tsv
  rm -f $t/x.bam $t/x.bam.bai $t/x.tsv $t/x.json $t/x.details.json $t/x.report.json $t/x.html $t/x.log.jsonl $t/x.log.txt
done; done
mv $t/a.tsv $O/apoe/$s.tsv; mv $t/b.tsv $O/bcftools/$s.tsv; rm -f $t/full.bam $t/full.bam.bai $t/sites.tsv; rmdir $t
