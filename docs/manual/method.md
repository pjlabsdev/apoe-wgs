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

## Genotypes

For each site the likelihood of ref/ref, ref/alt and alt/alt is the product over fragments of the
base probability given by the base quality (bases other than the two alleles count as error). The
genotype quality GQ is the Phred-scaled posterior probability that the best genotype is wrong,
with a Hardy-Weinberg prior from the worldwide allele frequencies of the 1000 Genomes 30x panel
(rs429358 C 0.15, rs7412 T 0.08; `APOE_PRIOR=0` uses a flat prior), at most 99. Below GQ 20
(`APOE_MIN_GQ`) the genotype is `uncertain`; the best guess stays in `best`.

## Phase and diplotype

When at most one site is heterozygous, the diplotype follows from the genotypes. When both are
heterozygous, the two haplotypes are either T-T and C-C (ε2/ε4) or T-C and C-T (ε1/ε3). Fragments
that read both sites decide: their bases give the likelihood ratio of the two phases, where each
fragment may be wrong as a whole with probability 0.05. Without such fragments, the prior odds of
the two diplotypes from the population frequencies (ε2 7 %, ε3 78 %, ε4 14 %, ε1 0.03 %) decide,
which favour ε2/ε4 about 42:1 (Phred 16). That is below the quality 20 needed, so the
population alone never makes a certain call: the diplotype is then `uncertain` with ε2/ε4 as best
guess. The 1000 Genomes 30x panel (6 404 statistically phased haplotypes) has no ε1 haplotype.
The result says which of the two decided (`phase_by`
`reads` or `population`). The diplotype quality is the smaller of the genotype qualities and,
for a double heterozygote, the phase quality; below 20 the diplotype is `uncertain`.

## What the result does not cover

- Only rs429358 and rs7412. Rare APOE variants (for example APOE3-Christchurch, rs121918393, or
  APOE-Jacksonville) are not typed.
- The result is research use only and not a diagnosis.
