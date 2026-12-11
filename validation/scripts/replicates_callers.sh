#!/bin/bash
# replicates_callers.sh SAMPLE IN.cram OUTDIR HG38.fa GATK.jar FREEBAYES [GATK_SEEDS]
# The same thinned copies as replicates.sh (samtools view -s SEED.45 / .30 / .15 / .10, seeds 1
# to 20) for FreeBayes 1.3.10 (every copy) and GATK HaplotypeCaller 4.6.2.0 (seeds 1 to
# GATK_SEEDS, default 2: a JVM start per copy), settings as in other_callers.sh. Writes
# OUTDIR/freebayes/SAMPLE.tsv and OUTDIR/gatk/SAMPLE.tsv (sample, fraction, seed, POS REF ALT GT
# GQ AD; a line with POS 0 marks a copy, so that a copy without any call is counted).
s=$1; in=$2; O=$3; R=$4; G=$5; F=$6; GS=${7:-2}; t=$O/tmp.$s; mkdir -p $t $O/freebayes $O/gatk
[ -s $O/freebayes/$s.tsv ] && [ -s $O/gatk/$s.tsv ] && exit 0
N=$(sed -n "/^N='/,/print}'$/p" $(dirname $0)/other_callers.sh | sed "1s/^N='//; \$s/'\$//")
printf "chr19\t44908683\t44908684\nchr19\t44908821\t44908822\n" > $t/sites.bed
printf "chr19\t44908684\nchr19\t44908822\n" > $t/sites.tsv
samtools view -b -u -T $R -o $t/full.bam $in 2>/dev/null && samtools index $t/full.bam || exit 1
: > $t/f.tsv; : > $t/g.tsv
for f in 45 30 15 10; do for seed in $(seq 1 20); do
  samtools view -b -s $seed.$f -o $t/x.bam $t/full.bam && samtools index $t/x.bam
  printf "$s\t$f\t$seed\t0\t.\t.\t.\t.\t.\n" >> $t/f.tsv
  $F -f $R -r chr19:44908583-44908922 --report-monomorphic -= $t/x.bam 2>/dev/null | bcftools norm -a 2>/dev/null \
    | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' 2>/dev/null | awk "$N" | sed "s/^/$s\t$f\t$seed\t/" >> $t/f.tsv
  if [ $seed -le $GS ]; then
    printf "$s\t$f\t$seed\t0\t.\t.\t.\t.\t.\n" >> $t/g.tsv
    java -Xmx2g -XX:+UseSerialGC -XX:ActiveProcessorCount=1 -jar $G HaplotypeCaller -R $R -I $t/x.bam -L $t/sites.bed -ip 300 -ERC BP_RESOLUTION -O $t/x.g.vcf.gz > $t/gatk.log 2>&1 \
      && bcftools query -T $t/sites.tsv -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' $t/x.g.vcf.gz | awk "$N" | sed "s/^/$s\t$f\t$seed\t/" >> $t/g.tsv
    rm -f $t/x.g.vcf.gz $t/x.g.vcf.gz.tbi
  fi
  rm -f $t/x.bam $t/x.bam.bai
done; done
mv $t/f.tsv $O/freebayes/$s.tsv; mv $t/g.tsv $O/gatk/$s.tsv; rm -rf $t
