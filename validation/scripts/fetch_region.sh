#!/bin/bash
# fetch_region.sh SAMPLE CRAM_URL OUTDIR HG38.fa
# APOE region (chr19:44.88-44.94 Mb, GRCh38) of a 1000 Genomes 30x CRAM as a small CRAM.
# CRAM_URL: https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/[additional_698_related/]data/<run>/<S>.final.cram
s=$1; url=$2; o=$3/$s.cram; ref=$4
[ -s $o.crai ] && exit 0
for t in 1 2 3; do
  samtools view -C -T $ref -X -o $o.tmp $url $url.crai chr19:44880000-44940000 </dev/null 2>$o.err \
    && samtools index $o.tmp && mv $o.tmp $o && mv $o.tmp.crai $o.crai && rm -f $o.err && exit 0
  sleep 5
done
echo "FAIL $s" >&2; exit 1
