#!/bin/bash
# hgsvc3_pileup.sh SAMPLE HAP BAM_URL OUTDIR HG38.fa
# base of one HGSVC3 assembly haplotype (contigs aligned to GRCh38) at rs429358 and rs7412,
# input of `apoe-wgs-validate truth-pileup`
o=$4/$1.$2.txt; [ -s $o ] && exit 0
r=""
for p in 44908684 44908822; do
  b=$(samtools mpileup -Q 0 -q 0 -B --ff 0 -r chr19:$p-$p -f $5 "$3" 2>/dev/null </dev/null | awk '{print $3":"$4":"$5}')
  r="$r\t${b:-none}"
done
printf "$1\t$2$r\n" > $o
