#!/bin/bash
# simulate_set.sh APOE_WGS SAMPLE IN.cram OUTDIR HG38.fa
# Makes an e2/e4 and an e1/e3 genome from the 30x region CRAM of one e3/e3 genome
# (simulate_phase.py), thins each to about 15x, 10x and 5x (samtools view -s 7.45 / 7.30 / 7.15)
# and runs apoe-wgs (1 thread) and bcftools on all of them. Results: OUTDIR/DEPTH/a/SAMPLE_PHASE.*
# and OUTDIR/DEPTH/b/SAMPLE_PHASE.txt, the input of `apoe-wgs-validate eval` with
# truth/sim_phase.tsv and samples/sim_e2e4.txt or sim_e1e3.txt. The 30x BAMs stay in OUTDIR/bam.
# TABLES=DIR (from `apoe-wgs-validate haplotypes-each`) gives every genome the table of known
# chromosomes without itself and its family (the test genomes are in the 1000 Genomes panel).
B=$1; s=$2; in=$3; O=$4; R=$5; export APOE_WGS_NO_UPDATE=1; [ -z "$TABLES" ] || export APOE_HAPLOTYPE_TABLE=$TABLES/$s.tsv APOE_LINKAGE_TABLE=$TABLES/$s.linkage.tsv
mkdir -p $O/bam $O/done; [ -s $O/done/$s ] && exit 0
printf "chr19\t44908684\nchr19\t44908822\n" > $O/sites.$s.tsv
[ -s $O/bam/$s.e1e3.bam.bai ] || python3 $(dirname $0)/simulate_phase.py $in $R $O/bam/$s || exit 1
for p in e2e4 e1e3; do for d in 30:1 15:0.45 10:0.3 5:0.15; do x=${d%%:*}; f=${d#*:}; n=${s}_$p; mkdir -p $O/${x}x/a $O/${x}x/b
  if [ $x = 30 ]; then b=$O/bam/$s.$p.bam; else b=$O/bam/$s.$p.${x}x.bam; samtools view -b -s 7${f#0} -o $b $O/bam/$s.$p.bam && samtools index $b; fi
  $B $b $O/${x}x/a/$n 1 >/dev/null 2>&1
  bcftools mpileup -f $R -T $O/sites.$s.tsv -a AD,DP $b 2>/dev/null | bcftools call -m -f GQ 2>/dev/null \
    | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' > $O/${x}x/b/$n.txt
  rm -f $O/${x}x/a/$n.html $O/${x}x/a/$n.log.* $O/${x}x/a/$n.details.json $O/${x}x/a/$n.report.json
  [ $x = 30 ] || rm -f $b $b.bai
done; done
rm -f $O/sites.$s.tsv; echo ok > $O/done/$s
