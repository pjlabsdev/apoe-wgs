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
   In a FASTQ nearly every read comes from elsewhere in the genome: one pass with a small bit table
   of all 31-mers looked for (also those [around the window](#foreign-dna-around-the-window))
   sorts these reads out first (`APOE_SCREEN=0`: every read is looked up in the tables; the result
   is the same).
2. The read (reverse complemented if needed) is aligned to the window around the diagonal with a
   local alignment with affine gaps (Gotoh; match 1, mismatch -4, gap open -6, gap extend -1).
   The two sites are scored 0 for every base, so a read with the alternative base aligns exactly
   as well as one with the reference base (no reference bias). An alignment needs score 30
   (`APOE_MIN_SCORE`). Most reads do not need the matrices: a read that equals the window
   outside the two sites (`APOE_EXACT`), and a read whose best ungapped stretch on the diagonal
   scores at least its length minus 6 (one mismatch) when no other diagonal can reach that
   score. Every alignment with a gap scores at most the read length minus 7, so the full
   alignment gives exactly this stretch. The matrices of the other reads are filled by
   anti-diagonals (`APOE_FAST_ALIGN=0`: the plain loop; the result is the same).
   The reads of a BAM or CRAM are collected and aligned on all threads at once
   (`APOE_PAR_ALIGN=0`: one after the other); the fragments are sorted afterwards, so the result
   does not depend on the number of threads. Of a BAM header only the binary list of contigs is
   read, not its text (`APOE_FAST_HEADER=0`: the text is parsed as well).
   Of the index of a BAM only the contig of the window is built, without the chunks that begin
   behind the window: reads are sorted by position, so from the first chunk of a 16-kb bin
   behind the window on no read reaches it. One thread then reads the few blocks of the window
   (`APOE_FAST_INDEX=0`: the whole index, and blocks unpacked ahead on several threads).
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

## Allele balance

The model assumes the reads of one diploid genome. If a sample holds reads of a second person,
a homozygous site can show a few reads of the other allele, too many for sequencing errors and
far too few for a heterozygous site; the model then prefers heterozygous with a high quality. For
every heterozygous best genotype apoe-wgs therefore computes the two-sided binomial probability
of a split at least as unequal as the one seen, when both alleles are equally likely (`balance`,
Phred-scaled). At 30 or more (`APOE_MIN_GQ`; fewer than 1 in 1 000 real heterozygous sites) the
genotype and the diplotype are `uncertain` with the note `allele_imbalance`; the most likely
diplotype of the model stays in `apoe_best`. The same check keeps a rare variant from being
`found` (it is `uncertain` then). `APOE_BALANCE=0` switches the check off.

Measured on 222 genomes with 2, 5, 10 and 20 % of their read pairs replaced by those of another
genome: see [validation](../../validation/README.md). The check does not find every mixture: a
homozygous genome with 20 % reads of the other allele can look like a heterozygous one; the
mixture test below closes this gap.

## The number of ε4 alleles

Some questions need only the number of ε4 alleles, not the whole diplotype: the risk of
amyloid-related imaging abnormalities under antibodies against amyloid is given by ε4 count (0, 1
or 2) in the prescribing information of lecanemab, and risk estimates for
Alzheimer's disease are mostly given by ε4 count as well. apoe-wgs therefore states it on its
own (`e4`): the probabilities of the ten diplotypes are summed over those with 0, 1 and 2 ε4
alleles, and the count is certain when the most likely one reaches the same quality as a
diplotype call (30, `APOE_MIN_GQ`). ε4 is C at rs429358 (the rare ε1 has C there too and is not
ε4), so the count is often certain where the diplotype is not: too few reads at rs7412 leave ε3
or ε2 open as the other allele, but not the number of ε4. What makes rs429358 uncertain makes
the count uncertain: no reads there (`no_reads`), too little quality (`low_quality`), or a
heterozygous genotype there that does not look like one diploid genome in the allele balance or
the mixture test (`site_not_one_genome`). Such a genotype at rs7412 makes the count uncertain
only when rs429358 shows C, because rs7412 then decides between ε4 and ε1 on that chromosome;
with T/T at rs429358 it does not touch the count. The diplotype call itself is unchanged. `APOE_E4COUNT=0` switches the statement off. It
is a count, not a risk and not a recommendation: research use only.

## The variant linked to rs7412

A heterozygous site shows only one allele in all its fragments by chance: with 8 fragments once
in 256 genomes. At rs7412 a second, independent look exists: chr19:44 909 976 G>T lies 1 154
bases away, is read by other fragments, and in the 1000 Genomes phased panel T is on 492 of 494
ε2 haplotypes, on 20 of 4 942 ε3 and on 0 of 968 ε4 haplotypes. apoe-wgs uses it as an
objection only: when the fragments there speak for a carrier of ε2, every diplotype without T at
rs7412 is made less likely by the factor by which it explains these fragments worse than a
carrier would (`linked.objection`, log10; base error 1 %). Reference fragments at the linked
variant are never counted against ε2, and nothing is ever added in favour of a diplotype. So the
objection can turn a call into `uncertain`, or leave ε2 the most likely, but it cannot make a
call certain that the two sites alone would not make certain. Measured on the thinned copies
(the full use of the linkage made more calls certain, but one more certain wrong call at 3x): see
[validation](../../validation/README.md). `APOE_LINKED=0` switches it off. For rs429358 no
variant of the window is linked closely enough (best r² 0.38).

## Mixture test over the window

Reads of a second person show at every position where the two people differ, not only at the two
sites. apoe-wgs therefore counts the fragments of both alleles at 50 known variants of the window
(the biallelic single-base variants of the 1000 Genomes phased panel with an allele frequency of
at least 0.1 %, without the two sites and the rare variants; two positions next to a repeat
are left out because they are unequal in clean genomes). Positions with at least 3 fragments of
each allele are tested together: the likelihood ratio of the observed split against an even split,
summed over the positions, is compared with a chi-square distribution with one degree of freedom
per position (`mixture.quality`, Phred-scaled). The share of the rarer allele, pooled over the
tested positions where it is below 35 %, estimates the fraction of the second genome
(`mixture.fraction`).

When the mixture quality reaches 30 (`APOE_MIN_GQ`), every heterozygous best genotype of the two
sites and of the rare variants is asked which explains its two allele counts better: an even split
or the pooled fraction (`mixture_lr`, log10 of the ratio). From -1 (the mixture explains the
counts at least a tenth as well) the genotype and the diplotype are `uncertain` with the note
`mixture`. A heterozygous site with an even split stays certain in a mixed sample, and homozygous
genotypes are not touched. `APOE_MIXTURE=0` switches the test off.

Measured on the same mixed samples: see [validation](../../validation/README.md). The test needs
positions where the two genomes differ; two people with the same alleles in the whole window
cannot be told apart, and then the two sites are the same as well.

## The whole window

With few reads the two sites alone cannot decide, and in a mixed sample they mislead. But the reads
on the known variants around them show which chromosomes the sample carries. `data/haplotypes.tsv`
holds the 184 different chromosomes of the window in the phased 1000 Genomes panel (6 404
chromosomes, 52 variants), each with the number of ε1, ε2, ε3 and ε4 chromosomes that carry it
(`apoe-wgs-validate haplotypes`). It is used only when it is needed: when a site has fewer than 25
fragments, when the diplotype of the two sites is below the needed quality or fails the allele
balance or the mixture test, or when these tests show a trace (Phred 10 or more). A clean 30x genome
is mostly decided by the two sites as before.

Every pair of chromosomes is a candidate, together with a share g of foreign DNA (0, 2, 5, 10, 15,
20, 25, 30 or 40 %) that comes from one other person with two chromosomes of the panel. The
probability of the reads is the product over the fragments of `(1 - g) / 2 · (P(fragment | first) +
P(fragment | second)) + g / 2 · (P(fragment | foreign first) + P(fragment | foreign second))`,
summed over the pairs of the foreign person. The own pairs are summed per diplotype, which gives its
quality. Beforehand foreign DNA has a probability of 5 %, small shares much more than large ones;
the [variants around the window](#foreign-dna-around-the-window) then say how likely each share is.
Three rules keep this careful:

- **Any allele on any surroundings.** Each of the 184 surroundings also carries the other APOE
  alleles with a small weight, and 1 % of the weight is a chromosome with unknown surroundings.
  Two of the 222 HPRC genomes carry an allele on surroundings that the panel shows only with
  another one (NA21144, NA19036); without this rule they were certain and wrong.
- **ε1 counted as 3 %** (it is about 0.03 %), so that a missed allele of an ε1 genome is not
  explained away. A certain result of the two sites also has to stand with this value, except
  ε2/ε4.
- **Unequal chromosomes.** In some people a chromosome is lost or doubled in part of the cells. Its
  alleles are then as unequal as in a sample with foreign DNA (HG02887 of the 1000 Genomes: 82 to
  18 along the whole window). When unequal shares of two own chromosomes explain the reads far
  better than foreign DNA does, the result is `uncertain`, unless both chromosomes then
  carry the same allele (HG02602 is ε4/ε4 with 58 of 58 reads).

The result is taken from the whole window when it reaches quality 30, no heterozygous site is too
unequal (allele balance 25, or 18 when foreign DNA is likely), and the older tests raise no
objection that it does not explain. A homozygous site where 30 % or more of the reads show the other
allele is never certain: at such a share a second person looks like the second chromosome. Otherwise the two sites decide if they are certain by
themselves and the window supports the same diplotype with quality 30 as well, or, for
ε2/ε4, shows no sign of foreign DNA. Otherwise the diplotype is `uncertain`. The field `haplotypes`
of the JSON shows both results and which one decided. The number of ε4 alleles and the promoter
variants are decided in the same way. `APOE_HAPLOTYPES=0` switches all of this off.

### Foreign DNA around the window

Two people often look the same in the 7 kb of the window, and foreign DNA then stays unseen: with
20 % of a second person at 5x the window showed it in 22 of 100 mixtures, the region of 60 kb around
it in 81. So when the whole window is needed, apoe-wgs also reads 113 common variants (2 % or more
in the 1000 Genomes panel) up to 27 kb to each side (`data/surroundings.tsv`, chr19:44 880 001-
44 940 000). A read shows such a variant when it contains a 31-mer over it with one of its two bases
that occurs nowhere else in GRCh38; no alignment is needed. From FASTQ these reads are found in the
same pass; a BAM or CRAM is read a second time in the wider region, and only when it is needed.

Each variant has its genotype in the sample and in a foreign person, both by their frequency, and the
reads are drawn from both by the share g. The product over the variants says how well each share
explains the reads (each variant counts 0.8, because neighbours travel together). The same is done
for unequal shares of the two own chromosomes. These numbers multiply the prior probabilities of the
shares in the window. When they show
clearly that there is one person only (every share of 10 % or more is 1 000 times less likely), the
older mixture test of the window is not used against the result. The field `surroundings` of the JSON
holds the counts, the best share and its likelihood ratio. `APOE_SURROUNDINGS=0` switches this off:
the foreign DNA is then drawn read by read from the whole panel, as before.

### Which ε alleles travel with the surroundings

The same 113 variants also say something about the APOE alleles: a chromosome with ε4 or ε2 mostly
carries other bases around it than one with ε3. `data/linkage.tsv` holds how many of the 6 404
chromosomes with ε1, ε2, ε3 and ε4 have the other base of each variant (`apoe-wgs-validate linkage`; 5
chromosomes of the whole panel are added to each kind, so that rare alleles say little). For every pair
of alleles and every share of foreign DNA, the reads on the variants are compared with what a person of
unknown alleles would show. Each variant counts 0.4, because neighbours travel together. This is a hint
and not a proof, so three rules bound it:

- **At most 7 Phred.** With a probability of 20 % the surroundings are those of some other pair. No pair can
  fall further behind the best one through them; the reads of the window have to decide.
- **Never in favour of ε1.** No chromosome of the panel carries ε1. A pair with ε1 gets the least of what the
  pairs with another allele get, and ε1/ε3 no more than ε2/ε4.
- **It must also hold where foreign DNA is likely.** The quality of the diplotype is computed a second
  time with shares of 10 % and more 300 times as probable beforehand, and the lower one counts. At 5x a
  few reads of a second person can look like one chromosome of the sample; four mixtures were
  certain and wrong for this reason.

Qualities of statements are rounded down, so that quality 30 is never more than 0.1 % (0.112 %
counted as 30 when rounded to the nearest).

`APOE_LINKAGE=0` switches the hint, the second computation and the rounding down off.

All 1000 Genomes test genomes are themselves in the panel. Every measurement therefore uses tables
without the genome and its family (`APOE_HAPLOTYPE_TABLE` and `APOE_LINKAGE_TABLE`,
`apoe-wgs-validate haplotypes-each` and `linkage-each`).

Limits: an ε2/ε4 or ε1/ε3 combination that nature has not made, such as ε2 on typical ε3
surroundings, is stated less often than by the two sites alone, and with three to eleven reads per site it
can be certain and wrong. With 20 % foreign DNA at 5x the few reads of a site can all look like
one other genome; a certain result can then still be wrong. Foreign DNA also makes more results
uncertain than before, because its real share is now seen (all in
[validation](../../validation/README.md)).

## Rare variants

Rare missense variants that change what an ε allele does are read from the same fragments
(`APOE_RARE=0` switches this off; the output is then as before). The last two rows together
of single bases are the allele ε7 (`APOE_E7=0`: these two are not reported, as before), and the
last row is a deletion of three bases (`APOE_DEL167=0`: not read and not reported, as before):

| Name | rsID | GRCh38 | Change (NM_000041.4) |
|---|---|---|---|
| Leu28Pro | rs769452 | chr19:44907853 T>C | c.137T>C, p.Leu46Pro |
| Arg136Ser (Christchurch) | rs121918393 | chr19:44908756 C>A | c.460C>A, p.Arg154Ser |
| Arg145Cys | rs769455 | chr19:44908783 C>T | c.487C>T, p.Arg163Cys |
| Val236Glu (Jacksonville) | rs199768005 | chr19:44909057 T>A | c.761T>A, p.Val254Glu |
| Arg251Gly | rs267606661 | chr19:44909101 C>G | c.805C>G, p.Arg269Gly |
| Glu244Lys (ε7) | rs140808909 | chr19:44909080 G>A | c.784G>A, p.Glu262Lys |
| Glu245Lys (ε7) | rs190853081 | chr19:44909083 G>A | c.787G>A, p.Glu263Lys |
| Leu149del (Leu167del) | rs515726148 | chr19:44908791 GCTC>G | c.500_502del, p.Leu167del |

The names count from the mature protein (18 residues less than HGVS). A unit test translates the
coding sequence from the built-in window and checks every codon change of this table.

Each variant is called on its own: fragments as at the two main sites (duplicates once, mates must
agree, base quality 13 or more), likelihoods of ref/ref, ref/alt and alt/alt, and a prior of 0.1 %
for the variant allele (they have population frequencies between about 0.001 % and 1 %, one
value keeps the rule simple). The positions are not masked in the alignment: one mismatch costs
far less than the smallest score needed.

- `found`: at least 2 fragments carry the variant and the genotype without it is excluded at
  quality 30 (`APOE_MIN_GQ`). `best` says whether it looks heterozygous or homozygous.
- `not_found`: the most likely genotype is ref/ref and the reads alone (without prior) exclude a
  carrier at the same quality; this needs about 10 fragments with the reference base.
- `uncertain`: neither; `not_covered`: no fragment.

apoe-wgs does not say on which chromosome a variant lies. Christchurch was described on ε3,
Jacksonville on ε3, Arg251Gly and Leu28Pro on ε4, Arg145Cys on ε3. ε7 is ε3 with Glu244Lys and
Glu245Lys on the same chromosome; it is found mostly in East Asia (about 0.3 % of the
chromosomes) and was described with raised blood lipids. Its two changes lie three bases apart
and are called one by one like every other variant; a carrier shows both, and the diplotype of
an ε3/ε7 genome is reported as ε3/ε3 with both changes found. The ε diplotype itself is
called as without them.

Leu149del (HGVS p.Leu167del) is the one variant here that is not a single base: one of the two
TCC units of `CTCCTCC` (chr19:44908792-44908798) is missing, which removes one of two leucines.
It was described as a cause of autosomal dominant hypercholesterolaemia and is carried by about
1 in 12 000 people. A read counts for the reference when it is aligned without a gap from the
base before to the base after the repeat, and for the deletion when exactly three bases of the
repeat are missing in one piece, with nothing inserted and no mismatch between the two bases
(where the alignment puts the gap in the repeat does not matter). In both cases 10 aligned
bases are needed beyond the repeat on each side: a gap of three bases costs 9, so a read with
the deletion that reaches that far is aligned with the gap, and a read that ends closer says
nothing. The quality of such an observation is the lowest base quality of the repeat bases, or
of the two bases next to the gap. From there the deletion is called like the other variants
(`best` reads `GCTC/GCTC`, `GCTC/G` or `G/G`). The two main sites lie 108 bases before and 24
bases after the repeat; reads with the deletion are aligned with the gap and still count at
rs7412.

Measured on real carriers and on simulated ones: see [validation](../../validation/README.md).

## Promoter variants

Three common variants in front of the gene are reported with their genotype (`promoter` in the
JSON, three columns named by the rs numbers in the TSV; `APOE_PROMOTER=0`: not reported, as
before):

| Name | rsID | GRCh38 | Other allele in the 1000 Genomes panel |
|---|---|---|---|
| -491 A/T | rs449647 | chr19:44905307 A>T | 20.5 % |
| -427 T/C | rs769446 | chr19:44905371 T>C | 6.4 % |
| -219 T/G | rs405509 | chr19:44905579 T>G | 53.5 % |

The names give the distance from the start of transcription. Studies describe that these
variants influence how strongly APOE is transcribed; whether they change the risk of Alzheimer
disease independently of ε4 is debated, so apoe-wgs states the genotype and nothing else.

The three positions are among the known variants of the window that the mixture test counts, so
no other read is used and `APOE_MIXTURE=0` leaves them out as well. Each genotype is called on
its own: one base per fragment as at the two main sites, likelihoods of the three genotypes, and
the genotype frequencies that follow from the allele frequency above as prior. The genotype is
stated when three conditions hold: its quality reaches 30 (`APOE_MIN_GQ`); the reads alone,
without the frequencies, give the same genotype with a quality of at least 40 (`reads_quality`),
so that a common genotype is never stated because it is common; and, if heterozygous, the two
alleles are balanced and the mixture test over the window does not point to a second genome:
from a mixture quality of 30 a heterozygous genotype is not stated, and from 10 only when its
alleles are well balanced (Phred of the allele balance at most 5, a split that one genome
shows in more than a quarter of the cases). These limits are lower than those of the
diplotype: a few foreign reads at one promoter position look like a second allele, and nothing
else covers that position. Otherwise the genotype is
`uncertain` and `best` names the most likely one. On 17,760 thinned copies and the mixed samples
the first condition alone gave wrong genotypes (4 of 53,280 and 6 of 2,664); all three together
gave none (see [validation](validate.md)). With fewer than 25 fragments at the position, a genotype
that these conditions leave open, or a mixture quality of 10 or more, the [whole window](#the-whole-window)
decides instead, with this variant as the question: its genotype needs quality 30, a heterozygous
one also balanced alleles (Phred at most 5 with a sign of foreign DNA, otherwise below 25), and it
must not contradict a genotype that the reads at the position state with quality 30.
When the diplotype needed the [variants around the window](#foreign-dna-around-the-window) and they
clearly show a second person, every heterozygous promoter variant takes this way.
`by_haplotypes` in the JSON says which way was taken. The promoter genotypes do not enter the diplotype.

## What the result does not cover

- Only rs429358, rs7412 and the rare variants above. Other rare APOE variants, deletions
  and copy number changes are not typed.
- The result is research use only and not a diagnosis.
