# Method

All 31-mers are canonical (a 31-mer and its reverse complement count as one). The panel is built
at start from the GRCh38 window chr6:160 450 000-160 700 000 (built in, public domain):

- **KIV-2 31-mers**: occur exactly six times in the window, once in each KIV-2 copy of GRCh38
  (spacing 5-6 kb).
- **Single-copy 31-mers**: occur once in the window, inside LPA but outside the KIV-2 block.
- **Variant 31-mers**: for rs10455872, rs3798220 and rs41272114 the reference and alternative
  31-mers over the variant, where the reference 31-mer is unique in the window and the
  alternative 31-mer does not occur in it.
- **Genome filter**: 31-mers that also occur elsewhere in GRCh38 (with ALT, decoy and HLA contigs)
  are left out (`APOE_GENOME_FILTER=0` keeps them).
- **Allele markers**: 580 31-mers that cover at least 90 % of the KIV-2 copies of some development
  haplotypes (HPRC) and are missing in at least 20 % of them.

Every read is cut into 31-mers and each panel 31-mer is counted.

**KIV-2 copies** = 2 x mean count of the KIV-2 31-mers / mean count of the single-copy 31-mers,
both including 31-mers with count 0. The 95 % interval is copies x (1 +- 1.96 x CV), CV being the
spread of the mean depth between 10-kb blocks of the single-copy part (blocks with at least 2000
31-mers): no depth ratio can be known better than these blocks agree.

**Genotypes**: one vote per read, for the reference when more of its 31-mers over the site carry
the reference base, for the alternative when more carry the alternative (`APOE_GT_READS=0`: median
count of the reference and the alternative 31-mers); binomial likelihood of
0/0, 0/1 and 1/1 with 1 % error; quality = 10 x log10 lead of the best over the second best
genotype; below `APOE_MIN_GQ` (20) the call is `uncertain`.

**Copies per allele**: a marker on all copies of one allele and none of the other is counted at
the fraction p = copies of that allele / all copies of the KIV-2 31-mer depth. The split is the p
in 0.08-0.50 where markers (fraction between 0.08 and 0.92) pile up both within 0.03 of p and of
1 - p; at least 40 markers in the weaker peak, else no split (NA). p is refined as the mean
fraction of the markers in both peaks.
