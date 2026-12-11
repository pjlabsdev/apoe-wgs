#!/bin/bash
# downsample.sh SAMPLE INDIR OUTDIR HG38.fa : 15x, 10x and 5x subsets of the 30x region CRAM
# (samtools -s 7.45 / 7.3 / 7.15: seed 7, mates stay together)
for x in 15:0.45 10:0.3 5:0.15; do d=${x%%:*}; f=${x#*:}; o=$3/$1.${d}x.cram
  [ -s $o.crai ] || { samtools view -C -T $4 -s 7${f#0} -o $o $2/$1.cram && samtools index $o; }
done
