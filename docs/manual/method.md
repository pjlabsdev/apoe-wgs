# Method

## The two sites

| rsID | GRCh38 | GRCh37 | Bases | Codon (mature protein) |
|---|---|---|---|---|
| rs429358 | chr19:44 908 684 | 19:45 411 941 | T > C | Cys112Arg (c.388T>C) |
| rs7412 | chr19:44 908 822 | 19:45 412 079 | C > T | Arg158Cys (c.526C>T) |

The two sites lie 138 bases apart in exon 4 of APOE. The APOE alleles are the four combinations
of one haplotype: ε2 = T, T; ε3 = T, C; ε4 = C, C; ε1 = C, T (rs429358, rs7412).

## Built-in window

apoe-wgs carries 7 000 bases of GRCh38 around APOE (chr19:44 904 001-44 911 000; the same bases
in GRCh37 at 45 407 258-45 414 257). Every 31-mer of the window that occurs once in it is an
anchor, on both strands. 31-mers that also occur anywhere else in GRCh38 (all contigs, ALT,
decoy and HLA included) are removed (`APOE_GENOME_FILTER`, 1 198 window positions, none in exon
4; built with `apoe-wgs-validate outside`), so reads from elsewhere in the genome do not anchor.

## Placing a read

1. Every 4th 31-mer of the read is looked up among the anchors. The anchors vote for a strand and
   a diagonal (window position minus read position); without an anchor the read is not used.
2. The read (reverse complemented if needed) is aligned to the window around the diagonal with a
   local alignment with affine gaps (Gotoh; match 1, mismatch -4, gap open -6, gap extend -1).
   The two sites are scored 0 for every base, so a read with the alternative base aligns exactly
   as well as one with the reference base (no reference bias). An alignment needs score 30
   (`APOE_MIN_SCORE`).
3. A site counts for a read when the alignment covers it with at least 1 aligned base on each
   side (`APOE_FLANK`; 5 in the first version); the base there and its quality are kept. Reads longer than 1 000 bases are
   not used (counted as `too_long`).

BAM and CRAM reads are placed the same way from their sequence; the alignment of the input file is
not used, only its index to find the reads. FASTQ, BAM and CRAM with the same reads therefore give
the same result.

## Fragments and duplicates

A read pair is one fragment. Pairs with the same outer ends and strands are duplicates; one is kept
(`APOE_DEDUP`). Where both mates read a site, it counts once; if they disagree, the site is not
used for this fragment (`mate_conflicts`). Bases below quality 13 (`APOE_MIN_BQ`, as bcftools
mpileup) are left out (`low_quality`).

## Diplotype, genotypes and phase

One model gives all three. The four haplotypes are ε1 (C, T), ε2 (T, T), ε3 (T, C) and ε4 (C, C);
a person carries one of the ten pairs of them (diplotypes). For each diplotype the likelihood of
the reads is the product over the fragments: a fragment comes from one of the two haplotypes with
probability 1/2 and shows that haplotype's base at each site it covers, with the error given by
the base quality (a base other than the two alleles counts as error). A fragment that reads both
sites ties them together; with probability 0.05 it is taken as wrong as a whole (chimera,
misplaced mate), then each site counts on its own.

The prior is Hardy-Weinberg on the haplotype frequencies ε1 0.03 %, ε2 7.97 %, ε3 77.03 %,
ε4 14.97 % (rs429358 C 0.15 and rs7412 T 0.08 as in the worldwide 1000 Genomes 30x panel; ε1 is
seen in about 1 of 3 000 haplotypes, the 6 404 haplotypes of that panel have none). `APOE_PRIOR=0`
uses the same prior for all ten diplotypes.

- **Diplotype:** the most probable one; its quality is the Phred-scaled probability that it is
  wrong (all other diplotypes together), at most 99. Below quality 30 (`APOE_MIN_GQ`) the
  diplotype is `uncertain`; the most probable one stays in `apoe_best`.
- **Genotype of a site:** the posterior summed over the diplotypes with 0, 1 or 2 alternative
  alleles there, with its own quality GQ (never below the diplotype quality). `PL` are the
  likelihoods of the site alone, without prior.
- **Phase:** when both sites are heterozygous, the two haplotypes are either T-T and C-C (ε2/ε4)
  or T-C and C-T (ε1/ε3). The phase quality is the probability of the other of these two.
  `phase_by` says what decided: `reads` (the fragments over both sites reach quality 30 alone),
  `reads_and_population` (they reach it only together with the prior), or `population` (no or
  too few such fragments). The prior alone favours ε2/ε4 about 52:1 (Phred 17), which is below
  the quality needed: without a fragment over both sites the diplotype is `uncertain` with
  ε2/ε4 as best guess. One fragment that shows ε2/ε4 or three that show ε1/ε3 are needed for a call (each fragment counts about 16, the prior 17 for or against).

What the joint model changes against two separate site calls (`APOE_JOINT=0`, the first version):
the quality is that of the whole diplotype, not the smaller of two site qualities; a base on a
fragment that is already tied to one haplotype by the other site is not counted again as evidence
about the second haplotype; and a result that needs the rare ε1 (for example C/C at rs429358
with C/T at rs7412) must beat the far more frequent explanation that one allele was missed by
chance. Measured on thinned replicates: see [validate](validate.md).

## What the result does not cover

- Only rs429358 and rs7412. Rare APOE variants (for example APOE3-Christchurch, rs121918393, or
  APOE-Jacksonville) are not typed.
- The result is research use only and not a diagnosis.
