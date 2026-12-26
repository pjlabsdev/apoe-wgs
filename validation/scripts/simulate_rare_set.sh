#!/bin/bash
# simulate_rare_set.sh APOE_WGS SAMPLE IN.cram OUTDIR HG38.fa
# A heterozygous carrier of each rare variant from the 30x region CRAM of one genome
# (simulate_rare.py), each also thinned to about 15x, 10x and 5x (samtools view -s 7.45 / 7.30 /
# 7.15), apoe-wgs with 1 thread on all. Results: OUTDIR/DEPTH/SAMPLE_RS.json and .tsv, the input of
# `apoe-wgs-validate rare` with truth/sim_rare.tsv and samples/sim_rare.txt.
# TABLES=DIR (from `apoe-wgs-validate haplotypes-each`) gives every genome the table of known
# chromosomes without itself and its family (the test genomes are in the 1000 Genomes panel).
B=$1; s=$2; in=$3; O=$4; R=$5; export APOE_WGS_NO_UPDATE=1; [ -z "$TABLES" ] || export APOE_HAPLOTYPE_TABLE=$TABLES/$s.tsv APOE_LINKAGE_TABLE=$TABLES/$s.linkage.tsv
mkdir -p $O/bam $O/done; [ -s $O/done/$s ] && exit 0
python3 $(dirname $0)/simulate_rare.py $in $R $O/bam/$s || exit 1
for rs in rs769452 rs121918393 rs769455 rs199768005 rs267606661 rs_e7 rs515726148; do for d in 30:1 15:0.45 10:0.3 5:0.15; do x=${d%%:*}; f=${d#*:}; n=${s}_$rs; mkdir -p $O/${x}x
  if [ $x = 30 ]; then b=$O/bam/$s.$rs.bam; else b=$O/bam/$s.$rs.${x}x.bam; samtools view -b -s 7${f#0} -o $b $O/bam/$s.$rs.bam && samtools index $b; fi
  $B $b $O/${x}x/$n 1 >/dev/null 2>&1
  rm -f $O/${x}x/$n.html $O/${x}x/$n.log.* $O/${x}x/$n.details.json $O/${x}x/$n.report.json
  [ $x = 30 ] || rm -f $b $b.bai
done; done
rm -f $O/bam/$s.rs*; echo ok > $O/done/$s
