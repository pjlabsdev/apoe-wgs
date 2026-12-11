#!/bin/bash
# other_callers.sh SAMPLES.txt INDIR SUFFIX OUTDIR HG38.fa GATK.jar FREEBAYES
# GATK HaplotypeCaller 4.6.2.0 (-ERC BP_RESOLUTION, the two sites with 300 bp padding) and
# FreeBayes 1.3.10 (--report-monomorphic, genotype qualities, 340 bp around the sites) on
# INDIR/S<SUFFIX>.cram, default settings otherwise. Results as bcftools query lines
# (POS REF ALT GT GQ AD) in OUTDIR/gatk/S.txt and OUTDIR/freebayes/S.txt, like run_set.sh.
L=$1; I=$2; X=$3; O=$4; R=$5; G=$6; F=$7; mkdir -p $O/gatk $O/freebayes $O/tmp
printf "chr19\t44908683\t44908684\nchr19\t44908821\t44908822\n" > $O/sites.bed
printf "chr19\t44908684\nchr19\t44908822\n" > $O/sites.tsv
# one line per site with the alleles of the site only: a genotype allele that is neither the
# reference nor the alternative base of the site (C at rs429358, T at rs7412) becomes ".", other
# alternative alleles of the record (for example <NON_REF>) are dropped, the quality is rounded
N='BEGIN{FS=OFS="\t"; e[44908684]="C"; e[44908822]="T"} ($1 in e){n=split($3,al,","); k=0; for(i=1;i<=n;i++) if(al[i]==e[$1]) k=i;
  m=split($4,g,/[\/|]/); o=""; for(i=1;i<=m;i++){x=g[i]; if(x!="0"&&x!=".") x=(x==k?"1":"."); o=o (i>1?"/":"") x}
  split($6,ad,","); $6=ad[1] (k?"," ad[k+1]:""); $3=(k?e[$1]:"."); $4=o; if($5!=".")$5=int($5+0.5); print}'
run() { s=$1; c=$I/$s$X.cram
  if [ ! -e $O/gatk/$s.txt ]; then
    java -Xmx2g -XX:+UseSerialGC -XX:ActiveProcessorCount=1 -jar $G HaplotypeCaller -R $R -I $c -L $O/sites.bed -ip 300 -ERC BP_RESOLUTION -O $O/tmp/$s.g.vcf.gz > $O/tmp/$s.gatk.log 2>&1 \
      && bcftools query -T $O/sites.tsv -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' $O/tmp/$s.g.vcf.gz \
         | awk "$N" > $O/tmp/$s.gatk.txt \
      && mv $O/tmp/$s.gatk.txt $O/gatk/$s.txt || echo "FAIL gatk $s" >> $O/fail
    rm -f $O/tmp/$s.g.vcf.gz $O/tmp/$s.g.vcf.gz.tbi
  fi
  if [ ! -e $O/freebayes/$s.txt ]; then
    $F -f $R -r chr19:44908583-44908922 --report-monomorphic -= $c 2> $O/tmp/$s.fb.log | bcftools norm -a 2>/dev/null \
      | bcftools query -f '[%POS\t%REF\t%ALT\t%GT\t%GQ\t%AD\n]' | awk "$N" > $O/tmp/$s.fb.txt \
      && mv $O/tmp/$s.fb.txt $O/freebayes/$s.txt || echo "FAIL freebayes $s" >> $O/fail
  fi; }
export -f run; export I X O R G F N
grep -v '^#' $L | xargs -P 4 -I{} bash -c 'run {}'
