# Changelog

## Unreleased

- DOI of the software on Zenodo (10.5281/zenodo.25129892, all versions; 1.0.0: 10.5281/zenodo.25129893) in the result page, the report part,
  the software report, the README and `CITATION.cff`; the README names the release packages.
- Foreign DNA (`APOE_SURROUNDINGS=0`: as before, byte-identical TSV, JSON and details on 180 test
  inputs). In the 7 kb of the window two people often look the same, and 20 % of a second person stayed
  unseen in most samples at 5x. Where the whole window is needed, 113 common variants in the 60 kb around it
  (`data/surroundings.tsv`, chr19:44880001-44940000, recognised by 31-mers without alignment) now show how
  likely each share of foreign DNA is, and that DNA is one second person with two chromosomes instead of
  random chromosomes of the population. New JSON field `surroundings` and log decision `surroundings`; no
  other field, column or command changed. Two more objections: a homozygous site is never certain
  against 30 % or more reads of the other allele, and the two sites decide only when the window
  supports them with quality 30 as well (before: 25). Unequal shares of a genome's own two
  chromosomes no longer object when both carry the same allele. Heterozygous promoter variants are checked
  against a second person that the surroundings show. Right and certain, before -> now:

  | set | before right | wrong | now right | wrong |
  |---|---|---|---|---|
  | 222 HPRC mixtures at four depths, 2 % foreign (888) | 846 | 0 | 838 | 0 |
  | 222 HPRC mixtures at four depths, 5 % foreign (888) | 830 | 0 | 811 | 0 |
  | 222 HPRC mixtures at four depths, 10 % foreign (888) | 790 | 0 | 768 | 0 |
  | 222 HPRC mixtures at four depths, 20 % foreign (888) | 687 | 3 | 657 | 0 |
  | 407 panel mixtures at four depths, 5 % foreign (1 628) | 1525 | 0 | 1486 | 0 |
  | 407 panel mixtures at four depths, 10 % foreign (1 628) | 1456 | 0 | 1401 | 0 |
  | 407 panel mixtures at four depths, 20 % foreign (1 628) | 1249 | 10 | 1140 | 1 |
  | 428 mixed trio children at 30x, 2 % foreign | 428 | 0 | 428 | 0 |
  | 428 mixed trio children at 30x, 5 % foreign | 427 | 0 | 426 | 0 |
  | 428 mixed trio children at 30x, 10 % foreign | 419 | 0 | 419 | 0 |
  | 428 mixed trio children at 30x, 20 % foreign | 367 | 0 | 388 | 0 |
  | 815 panel genomes, 30x | 814 | 0 | 815 | 0 |
  | 815 panel genomes, 15x | 814 | 0 | 814 | 0 |
  | 815 panel genomes, 10x | 810 | 0 | 809 | 0 |
  | 815 panel genomes, 5x | 738 | 0 | 739 | 0 |
  | 808 unseen HGDP genomes, 30x | 806 | 0 | 805 | 0 |
  | 808 unseen HGDP genomes, 15x | 806 | 0 | 806 | 0 |
  | 808 unseen HGDP genomes, 10x | 788 | 0 | 787 | 0 |
  | 808 unseen HGDP genomes, 5x | 656 | 0 | 649 | 0 |
  | 404 unseen HGDP mixtures at four depths, 5 % foreign (1 616) | 1452 | 0 | 1377 | 0 |
  | 404 unseen HGDP mixtures at four depths, 10 % foreign (1 616) | 1353 | 4 | 1259 | 0 |
  | 404 unseen HGDP mixtures at four depths, 20 % foreign (1 616) | 1143 | 16 | 1010 | 3 |
  | 4 440 thinned HPRC copies, 15x | 4427 | 0 | 4425 | 0 |
  | 4 440 thinned HPRC copies, 10x | 4404 | 0 | 4399 | 0 |
  | 4 440 thinned HPRC copies, 5x | 4048 | 0 | 4063 | 0 |
  | 4 440 thinned HPRC copies, 3x | 3051 | 0 | 3141 | 0 |
  | 140 simulated ε2/ε4 genomes, 15x | 132 | 0 | 136 | 0 |
  | 140 simulated ε2/ε4 genomes, 10x | 103 | 0 | 123 | 0 |
  | 140 simulated ε2/ε4 genomes, 5x | 35 | 1 | 75 | 1 |

  Worse than before: foreign DNA makes more results uncertain, because its real share is now seen.
  Samples whose window is needed take longer (cloud computer, one thread, median of 8 region CRAMs or 6
  mixtures, before -> now: 30x 0.18 -> 0.28 s, 15x 0.24 -> 0.41 s, 10x 0.19 -> 0.33 s, 5x 0.15 -> 0.25 s, with
  20 % foreign DNA 0.39 -> 1.58 s at 30x and 0.11 -> 0.92 s at 5x; bcftools about 0.3 s on each). Where both
  sites and the promoter are clear, the time is the same.
- FASTQ reads that come from elsewhere in the genome are sorted out in one pass with a small bit table
  (`APOE_SCREEN=0`: off, same result), so the 31-mers around the window cost almost nothing: 3.2 million
  reads 5.5 s (before: 5.3 s; without the table about twice as long).
- `apoe-wgs-validate surroundings` builds the table of these variants.
- Fifth unseen set: 808 genomes of the Human Genome Diversity Project and 404 mixtures of them, measured
  once with the frozen model (`validation/results/hgdp`; the version before: `hgdp_before`). The objection
  of unequal shares was corrected afterwards; `hgdp_current` is the version with it.
- Known chromosomes of the whole window (`APOE_HAPLOTYPES=0`: as in 1.0.0, byte-identical TSV, JSON
  and details on 120 test inputs). When a site has fewer than 25 fragments, or quality, allele
  balance or mixture test leave a doubt, every pair of the 184 different chromosomes of the phased
  1000 Genomes panel (52 variants, `data/haplotypes.tsv`) is compared with all fragments, together with a
  possible share of foreign DNA. The result decides the diplotype, the number of ε4 alleles and the
  promoter variants, or objects to the two sites. New JSON field `haplotypes`, `by_haplotypes` at the
  promoter variants, log decision `haplotypes`; no other field, column or command changed.
  All measurements use tables without the test genome and its family. Right and certain, 1.0.0 -> now:

  | set | 1.0.0 right | wrong | now right | wrong |
  |---|---|---|---|---|
  | 4 440 thinned HPRC copies, 15x | 4430 | 0 | 4427 | 0 |
  | 4 440 thinned HPRC copies, 10x | 4264 | 0 | 4404 | 0 |
  | 4 440 thinned HPRC copies, 5x | 1839 | 0 | 4048 | 0 |
  | 4 440 thinned HPRC copies, 3x | 588 | 0 | 3051 | 0 |
  | 815 unseen genomes, 30x | 814 | 0 | 814 | 0 |
  | 815 unseen genomes, 15x | 814 | 0 | 814 | 0 |
  | 815 unseen genomes, 10x | 763 | 0 | 810 | 0 |
  | 815 unseen genomes, 5x | 253 | 0 | 738 | 0 |
  | 407 unseen mixtures at four depths, 5 % foreign (1 628) | 1228 | 6 | 1525 | 0 |
  | 407 unseen mixtures at four depths, 10 % foreign (1 628) | 1131 | 26 | 1462 | 0 |
  | 407 unseen mixtures at four depths, 20 % foreign (1 628) | 972 | 83 | 1268 | 11 |
  | 2 445 promoter genotypes of the unseen genomes, 30x | 2389 | 0 | 2440 | 0 |
  | 2 445 promoter genotypes of the unseen genomes, 15x | 1804 | 0 | 2345 | 0 |
  | 2 445 promoter genotypes of the unseen genomes, 10x | 1001 | 0 | 2090 | 0 |
  | 2 445 promoter genotypes of the unseen genomes, 5x | 386 | 0 | 1119 | 0 |
  | promoter genotypes of the unseen mixtures (14 652) | 6685 | 159 | 9848 | 24 |

  Worse than 1.0.0: 13 more of the 4 440 copies at 15x are uncertain (all of NA21144, ε3 on
  surroundings of ε4; 10 others are certain now), and simulated ε2/ε4 genomes, whose alleles were
  written into ε3 chromosomes (15x 137 -> 132, 10x 125 -> 103, 5x 89 -> 35 of 140, one certain wrong call
  at 5x). Simulated ε1/ε3 genomes: 30x 137 -> 140, 15x 103 -> 137, 10x 59 -> 122, 5x 17 -> 65, and the one
  wrong call at 10x is gone. With 20 % foreign DNA at 30x two of 1 284 promoter genotypes of the trio
  children are certain and wrong (1.0.0: none, with 723 right instead of 971). The model takes about
  0.1 s more per sample with few reads (cloud computer), and nothing at 30x.
- Unequal chromosomes: when unequal shares of the two own chromosomes explain the reads far better
  than foreign DNA (a chromosome lost in part of the cells), the result is `uncertain`. HG02887
  (shares 82 to 18) had two certain wrong promoter genotypes without this rule.
- Two rules of 1.0.0 are replaced where the window decides: a genome with a second person's reads is
  no longer `uncertain` only because a heterozygous site could be explained by them, and the
  promoter variants no longer need quality 40 from the reads of one position.
- `apoe-wgs-validate haplotypes` and `haplotypes-each` build the tables; `truth-vcf` also reads the
  phased 1000 Genomes panel and stops when a site has no record; `reps` counts the calls as the
  program states them (quality 30, 40, 50; the row for quality 20 is gone, the other rows of 1.0.0
  come out the same).
- Fourth unseen set: 815 genomes of the 1000 Genomes panel and 407 mixtures of them, measured once
  with the frozen model (`validation/results/unseen2`).

## 1.0.0

First version.

- `CONTRIBUTING.md` and issue forms for bug reports, feature requests and validation requests; the README says which validation data are wanted most.
- README: a "Quickstart" box and a section "Why this is different" at the top, so that a first visitor sees in a few lines how to start and what the tool does better; every number there also stands in the tables further down (test `tests/readme_top.rs`).
- APOE from whole-genome short reads (FASTQ pair, one FASTQ, BAM or CRAM on GRCh38 or GRCh37):
  genotypes of rs429358 and rs7412 with quality, depth and reads per allele, the phase of the two
  sites from fragments over both, and the diplotype ε2/ε2 to ε4/ε4 (and ε1). Below quality 30 a
  diplotype or genotype is reported as uncertain with its best guess.
- No reference genome needed: the 7-kb APOE window of GRCh38 (base-identical in GRCh37) and, for
  CRAM, 207 kb of chromosome 19 of each assembly are built in (`data/refpack.bin.gz`, 103 KB,
  `apoe-wgs build-refpack`; bundled noodles-cram with the same two changes as in lpa-wgs). With and
  without reference FASTA the result is byte-identical.
- Reads are found by 31-mers unique to the window in GRCh38 (1 198 window positions removed by the
  genome filter, `apoe-wgs-validate outside`) and aligned with both sites masked, so neither base is
  preferred. FASTQ, BAM and CRAM with the same reads give the same result, for every thread number.
- A site counts with at least 1 aligned base on each side (`APOE_FLANK`, 5 in the frozen version
  60f9cd1): on the 222 HPRC genomes thinned to 5x 183 instead of 176 diplotypes certain, at 10x
  219 instead of 218, at 15x and 30x all 222 as before, none wrong; the four ε2/ε4 genomes at 30x
  have a mean phase quality of 94 instead of 83 (more fragments over both sites). `APOE_FLANK=5`
  restores the frozen version byte for byte.
- Genotype quality with a Hardy-Weinberg prior from the 1000 Genomes 30x allele frequencies
  (`APOE_PRIOR=0`: flat prior). 5x: 176 instead of 133 diplotypes certain, none wrong.
- Validation (`validation/results`, `apoe-wgs-validate`): truth from HPRC release 2 and HGSVC3
  assemblies, built by `apoe-wgs-validate truth-vcf` and `truth-pileup`. 30x: development 111/111,
  check 111/111, unseen (58 HGSVC3, frozen version, once) 58/58 right, none uncertain. Thinned to
  15x/10x/5x: 222/209/92 right, 0 wrong, 0/13/130 uncertain (222/219/183 and 0/3/39 with the
  first model at quality 20); bcftools 1.19 on the same reads 221/219/213 right, 1/3/9 wrong.
- Stress test `apoe-wgs-validate reps` (`validation/results/replicates.txt`): every HPRC genome
  thinned 20 times to 15x, 10x, 5x and 3x, 17 760 copies. The first model (two separate site
  calls, quality 20) made 25 certain wrong calls (5x 14 of 3 854, 3x 11 of 2 552 certain), always a
  heterozygous site that showed one allele only in 5 to 12 reads.
- Joint model (`APOE_JOINT=0`: first model, byte-identical): one posterior over the ten diplotypes
  from all fragments and the haplotype frequencies of ε1 to ε4, instead of two site calls and a
  phase call. The diplotype quality is the probability of the whole diplotype; genotype and phase
  qualities follow from it. Same copies at quality 20: 11 certain wrong calls (5x 9 of 3 519, 3x 2 of
  1 909). New phase source `reads_and_population` and note `phase_from_reads_and_population`;
  `PREFIX.details.json` has the `posterior` of all ten diplotypes.
- A call needs quality 30 instead of 20 (`APOE_MIN_GQ`; 20 with `APOE_JOINT=0`): 1 certain wrong
  call in 11 124 on the copies (5x: 1 of 1 852; 15x 4 430, 10x 4 275 and 3x 567 certain, none
  wrong), bcftools 759 wrong of 17 694. At 30x nothing changes (lowest diplotype quality 70 on 280
  genomes). Quality 40 left no wrong call in 8 982.
- Both sites heterozygous, simulated from 140 e3/e3 genomes (`validation/scripts/simulate_phase.py`,
  `validation/results/sim`): ε2/ε4 right at 30x/15x/10x/5x 140/137/125/89 of 140, ε1/ε3
  137/103/59/17, the rest uncertain; one certain wrong call in all 1 120 runs (an ε1/ε3 genome at
  10x called ε3/ε3).
- Rare variants (`APOE_RARE=0`: not read and not reported, every file as before): Leu28Pro
  (rs769452), Arg136Ser Christchurch (rs121918393), Arg145Cys (rs769455), Val236Glu Jacksonville
  (rs199768005) and Arg251Gly (rs267606661) are read from the same fragments and reported as
  `found`, `not_found`, `uncertain` or `not_covered`: key `rare_variants` in `PREFIX.json`, last
  column `rare_variants` in `PREFIX.tsv`, one decision each in the run log, a table on the result
  page. A unit test checks the five codon changes on the built-in window. New commands
  `apoe-wgs-validate truth-rare` and `rare`. 222 HPRC genomes at 30x
  (`validation/results/rare_30x.txt`): 4 of 4 real carriers found (1 Leu28Pro, 3 Arg145Cys), 1 106
  sites of non-carriers all not found. Simulated carriers of all five from 140 e3/e3 genomes
  (`validation/results/sim_rare`, 708 carriers with the real ones among them): found at
  30x/15x/10x/5x 708/704/683/529, the rest uncertain, one carrier at 10x reported as not found
  (12 reads, none with the variant); no variant wrongly found at 2 792 sites of non-carriers at
  any depth. The ε diplotypes and every earlier result file are unchanged.
- Allele balance (`APOE_BALANCE=0`: as before): a heterozygous best genotype whose two alleles
  are split too unequally for one diploid genome (two-sided binomial probability below 0.1 %,
  Phred at least `APOE_MIN_GQ`) makes the genotype and the diplotype uncertain with the new note
  `allele_imbalance`; a rare variant is then not `found`. New field `balance` per heterozygous
  site in `PREFIX.json`. Reason: on 222 genomes with 2/5/10/20 % read pairs of another genome
  (`validation/scripts/mix_set.sh`, `validation/results/mix`) the version before made 0/1/8/35
  certain wrong calls (bcftools 0/1/1/17), now 0/0/1/2, with the same 221/218/196/161 right. No
  change on any other set: 30x 280 of 280, thinned 222/209/92 right, 17 760 thinned copies at
  quality 30 the same certain and wrong calls. On the 1 277 trio genomes one certain call became
  uncertain (HG02887, alleles split 6 to 34 at both sites; `validation/results/trios.txt`), the
  other 427 trios stay consistent.
  `apoe-wgs-validate reps` now decides per quality as the program does (quality, reads at both
  sites, allele balance); at quality 20 this makes 11 more copies uncertain.
- Second unseen set (`apoe-wgs-validate trios`, `validation/results/trios-frozen-2.txt`, tag
  `unseen-frozen-2`, measured once): 428 parent-child trios of the 1000 Genomes 30x data, 1 277
  genomes in no other set, inheritance as truth. All 1 277 diplotypes certain, 428 of 428 trios
  consistent (266 informative, 21 children heterozygous at both sites, all ε2/ε4 from the reads
  as the parents require); both sites 428 of 428. 21 carriers of rare variants (2 Leu28Pro, 2
  Christchurch, 17 Arg145Cys), all 6 carrier children with a carrier parent. bcftools is
  consistent in all 428 as well.
- Result page: the quality check said "quality at least 20" after the threshold became 30; it now
  shows the threshold in use, and the method text describes the joint model.
- BAM/CRAM: only the APOE window is read through the index; the unplaced reads at the end of the
  file are no longer scanned (`APOE_WINDOW_ONLY=0` scans them again). On five 1000 Genomes 30x
  genomes with 84 000 to 347 000 unplaced reads none carried an anchor and the result was the same
  (preliminary measurement, not in `validation/results`); a BAM with 30 million unplaced reads took
  22.7 s instead of under a second on the reference computer.
- Run time on the reference computer (MacBook Air M5, median of 3, `validation/results/timing.tsv`):
  HG002 30x BAM 0.07 s (0.42 s before; bcftools 1.24 0.07 s), a BAM with 30 million unplaced reads
  0.07 s (22.7 s before), HG002 30x FASTQ pair with 4 threads 185 s (191 s before). FASTQ and BAM
  give the same line.
- Reads equal to the window outside the two sites skip the dynamic programming (`APOE_EXACT=0`:
  always full alignment). Byte-identical TSV, JSON and details on 280 genomes at 30x.
- Result page: boxplots of the base quality per allele, and in the tab "Details" the matrix of the
  nine genotype pairs with the diplotype each gives and its probability for this sample.
- Software report `docs/paper/apoe-wgs-report.pdf` and `.html` (5 pages), typeset with Typst by
  `apoe-wgs-validate paper` (feature `paper`) from `validation/results`; the CI rebuilds it and
  compares byte for byte.
- Result page `PREFIX.html` (German/English, tabs "Result" and "Details" without JavaScript,
  figures of the gene with depth, reads per allele, phase fragments and base qualities),
  `PREFIX.details.json` (`genome.apoe.details.v1`), report part `PREFIX.report.json`
  (`genome.report.v1`), run log (`genome.log.v1`, no read names or sequences), MCP server
  (`apoe-wgs mcp`), `apoe-wgs update`, error codes AW-E001 to AW-E099.
- Mixture test over the window (`APOE_MIXTURE=0`: as before, byte-identical TSV, JSON and details):
  both alleles are counted at 50 known variants of the window (1000 Genomes phased panel, allele
  frequency from 0.1 %). Positions with at least 3 fragments of each allele are tested together
  against an even split (chi-square); from quality 30 the sample is mixed, and a heterozygous
  genotype that the fraction of the second genome explains at least a tenth as well as an even
  split is uncertain with the note `mixture`. New JSON field `mixture`, `mixture_lr` per
  heterozygous site in a mixed sample, TSV columns `mixture_quality` and `mixture_fraction`, QC
  row and log decision `mixture`. Mixed samples (2/5/10/20 % foreign reads, 222 genomes each):
  certain wrong calls 0/0/1/2 before, 0/0/0/0 now; right calls 221/218/196/161 before,
  221/218/192/146 now. Unchanged: all 30x sets, the thinned sets, the 17 760 thinned copies at
  quality 30, 40 and 50 (at 20: 6 and 2 more uncertain at 15x and 10x), the trios (4 of 1 277
  genomes are flagged as mixed, none changes its call), the calibration.
- Third unseen set, measured once with the frozen version (`unseen-frozen-3`,
  `validation/results/trio_mix`): the 428 trio children with 2/5/10/20 % read pairs of the father
  of another trio. Certain wrong calls 0/0/0/0 (bcftools 0/0/3/32), right
  427/421/379/287 of 428.
- Linked variant as an objection (`APOE_LINKED=0`: as before, byte-identical TSV, JSON and
  details): chr19:44,909,976 G>T, 1 154 bases from rs7412, carries T on 492 of 494 ε2 haplotypes
  of the 1000 Genomes panel, on 20 of 4 942 ε3 and on none of 968 ε4. The fragments with G and T
  there lower the likelihood of every diplotype without ε2 by as much as they speak for an ε2
  haplotype, and never raise one. A missed ε2 (rs7412 heterozygous, but only one allele among few
  reads) becomes uncertain instead of a certain ε3 call. New JSON field `linked`, log decision
  `linked`. Thinned copies (17 760), certain right / wrong at quality 30: 15x 4430 / 0 as before,
  10x 4275 / 0 -> 4264 / 0, 5x 1851 / 1 -> 1839 / 0, 3x 567 / 0 -> 588 / 0; the last certain wrong
  call in these copies is gone. Thinned sets: 10x 209 -> 208 right (one ε3/ε3 genome whose ε3
  carries the T is now uncertain), 15x and 5x as before; 30x sets, unseen set, trios (1 277
  genomes, 192 with an objection, no call changed) and rare variants unchanged. Calibration: no
  wrong diplotype from quality 30 (0 / 1.0, 0 / 0.1, 0 / 0.0), 168 observed against 229.5 stated
  in all. Counting the linked variant fully in both directions was measured and not built in: more
  certain calls (5x 2440, 3x 956), but the wrong call at 5x stayed and a new one came at 3x
  (`validation/results/experiments/linked_both_directions.txt`).
- Number of ε4 alleles as a statement of its own (`APOE_E4COUNT=0`: as before, byte-identical
  TSV, JSON and details): the diplotype probabilities summed over the diplotypes with 0, 1 and 2
  ε4 alleles, certain from quality 30 like a diplotype. Uncertain without reads at rs429358,
  with a heterozygous rs429358 that does not look like one genome (allele balance, mixture
  test), and with such an rs7412 when rs429358 shows C. New JSON field `e4`, TSV columns
  `e4_count`, `e4_best`, `e4_quality`, log decision `e4_count`, a line in the key findings of
  the page and the report part. The diplotype call does not change. Thinned copies (17 760),
  certain and right, count against diplotype: 15x 4434 against 4430, 10x 4335 against 4264, 5x 2581
  against 1839, 3x 1241 against 588; no certain count wrong (bcftools, C alleles at rs429358:
  2 / 13 / 120 / 304 wrong). Mixed samples (2 to 20 %): no certain count wrong, at 20 % 169 of 222 and
  323 of 428 certain (diplotype 146 and 287). The simulated ε1/ε3 genome at 10x with the wrong
  diplotype call ε3/ε4 has a wrong count as well. New commands `apoe-wgs-validate e4` and
  `e4-reps`, results in `validation/results/e4`.
- Whole-genome BAM: only the part of the `.bai` index that the window needs is built (the whole
  index has about a million bins), chunks that begin behind the window are no longer read, one
  thread reads the few blocks instead of unpacking ahead (`APOE_FAST_INDEX=0`: as before), and
  the checksum of an input above 2 GiB in the log covers its first and last MiB instead of 64 MiB
  each (`APOE_CRC_MIB=64`: as before). A whole-genome 1000 Genomes BAM (HG00096, GRCh37, 9.8 MB
  index), cloud, 4 threads: 115 ms before, 35 ms now; same reads, same result. New unit test:
  the smaller index gives the same records as the whole one.
  On the reference Mac the HG002 30x BAM takes 0.019 s instead of 0.041 s, with 18 MB instead
  of 45 MB (bcftools 1.24: 0.083 s, 113 MB; medians of 9 interleaved runs,
  `validation/results/timing.tsv`); the result is byte-identical. The HG002 30x FASTQ pair,
  runs alternating with the build before the speed work: 209, 227 and 238 s against 196, 222
  and 233 s (CPU time 0 to 7 % apart, within the drift of the computer over the series).
- Reads of a BAM or CRAM are aligned on all threads at once (`APOE_PAR_ALIGN=0`: on one thread
  as before), each read is placed once instead of twice, and the text of a BAM header is no
  longer parsed (`APOE_FAST_HEADER=0`: as before; only the binary list of contigs is needed).
  The same 30x region BAM as below, 4 threads: 35 ms before, 22 ms now. All outputs but the
  run times are identical on 2,195 genomes, and the result is the same for 1 and 4 threads (new test
  `tests/threads.rs`).
- Faster alignment with the same result (`APOE_FAST_ALIGN=0`: the plain loop as before). A read
  with one mismatch to the window is aligned without the matrices when the full alignment must
  give exactly that (no path with a gap and no other diagonal can reach its score); the
  matrices of the other reads are filled by anti-diagonals with 16-bit values, which the
  compiler turns into vector code; the switches are read once per run. A 30x region BAM
  (1,971 reads): 129 ms before, 39 ms now (bcftools 1.19 on the same file about 300 ms); the
  same reads as CRAM 213 ms before, 97 ms now. On the reference Mac the HG002 30x BAM takes
  0.04 s instead of 0.07 s (bcftools 1.24: 0.07 s; medians of 7 runs). All outputs but the run times are identical on
  2,253 genomes (222 HPRC at 30x and their 666 thinned copies, 1,277 trio genomes, 58 unseen
  and 28 carrier genomes), and a test aligns 6,000 random reads with substitutions, N,
  insertions, deletions and foreign ends on every path.
- The three promoter variants -491 A/T (rs449647, chr19:44,905,307 A>T), -427 T/C (rs769446,
  chr19:44,905,371 T>C) and -219 T/G (rs405509, chr19:44,905,579 T>G) are reported with their
  genotype (`APOE_PROMOTER=0`: as before, byte-identical TSV, JSON and details; also off with
  `APOE_MIXTURE=0`): field `promoter` in the JSON, three columns named by the rs numbers at the
  end of the TSV, a table on the page and a log decision each. A genotype is stated when its
  quality reaches 30, when the reads alone give the same genotype with quality 40 or more, and,
  if heterozygous, when the alleles are balanced and the mixture test does not point to a second
  genome (from mixture quality 30 never, from 10 only with a Phred of the allele balance of at
  most 5); otherwise it is `uncertain`. Against the HPRC assemblies (666 genotypes of 222
  genomes; right / wrong / uncertain): 30x 650 / 0 / 16, 15x 521 / 0 / 145, 10x 316 / 0 / 350,
  5x 129 / 0 / 537; bcftools 666 / 0, 664 / 2, 653 / 13 and 624 / 41 (1 without a call).
  17 760 thinned copies (13 320 genotypes per depth): 10 542, 6 138, 2 351 and 1 254 stated at
  15x, 10x, 5x and 3x, none wrong. Mixed samples with 2 / 5 / 10 / 20 % foreign reads: 637 /
  563 / 451 / 355 stated, none wrong, where bcftools gave 0 / 1 / 12 / 67 wrong genotypes.
  Genomes on which no limit was set, against the 1000 Genomes panel: 3 744 of 3 831 genotypes
  of the trio members stated, and 1 235 / 1 126 / 948 / 723 of 1 284 of the trio children
  mixed with 2 / 5 / 10 / 20 % foreign reads, none wrong. Trios: 1 198 complete genotype
  triples, all consistent with inheritance (607 informative). A first rule with the limit of
  30 alone stated more (30x 664, 15x 642) but gave 4 wrong genotypes on the thinned copies and
  6 in the mixed samples, and was dropped; so was a blanket limit of 10 for the mixture test
  (30x 637) in favour of the finer one. The diplotype and every other result are unchanged.
  New commands
  `apoe-wgs-validate truth-promoter`, `promoter` and `promoter-reps`, results in
  `validation/results/promoter`.
- The deletion Leu167del (Leu149del, rs515726148, c.500_502del, chr19:44,908,791 GCTC>G; a cause
  of autosomal dominant hypercholesterolaemia) is read and reported with the rare variants
  (`APOE_DEL167=0`: as before, byte-identical TSV, JSON and details). It is the first variant
  here that is not a single base: a read counts for the reference when it covers the repeat
  CTCCTCC without a gap and for the deletion when exactly three bases of it are missing in one
  piece, with 10 aligned bases beyond the repeat on each side. No public genome used here
  carries it, so it is measured on simulated carriers (three bases taken out of half of the
  fragments of 140 e3/e3 genomes): found 140 / 137 / 134 / 100 of 140 at 30x / 15x / 10x / 5x,
  the others uncertain, none missed. It was not found in any other genome: 0 of 1 587 panel
  genomes at 30x (all reported as not found), 0 of 17 760 thinned copies, 0 in the mixed samples
  and trios. The page adds a sentence on the deletion when it is found. Every other result is
  unchanged (thinned copies: all columns but `rare_variants` identical).
- The allele ε7 (`APOE_E7=0`: as before, byte-identical TSV, JSON and details): its two changes
  Glu244Lys (rs140808909, chr19:44,909,080 G>A) and Glu245Lys (rs190853081, chr19:44,909,083
  G>A) are read and reported like the other rare variants, each on its own; the diplotype of an
  ε3/ε7 genome stays ε3/ε3 with both changes found. Real carriers: all 5 of the 1000 Genomes panel
  (HG00406, HG00408, HG00452, HG00453, NA19002; two of them fetched for this) are found at 30x
  with both changes, and HG00408 is confirmed by its HPRC assembly; the panel check now holds
  61 carriers in 1 587 genomes with 66 carried variants, all found, and 11043 sites of
  non-carriers, none wrongly found. Simulated carriers (both changes on the same fragments of
  140 e3/e3 genomes, with the real carrier among them 145): found 145 / 145 / 140 / 114 at
  30x / 15x / 10x / 5x, the others uncertain, none missed; no wrong finding at 695 sites of
  non-carriers per depth. In the trios the two changes are found in one parent and its child.
  The page names the variants it read in the limits and adds a sentence on ε7 when it is found.
  Every other result is unchanged (thinned copies: all columns but `rare_variants` identical).
- The page and the report part said "needed 20" for an uncertain diplotype; they now state the
  quality the run needed (30).
- Comparison with GATK HaplotypeCaller 4.6.2.0 and FreeBayes 1.3.10 on the same reads
  (`validation/scripts/other_callers.sh`, `replicates_callers.sh`; `apoe-wgs-validate pack`,
  `callers`, `reps-callers`; `validation/results/callers`, `replicates_callers.txt`; table 4 of
  the report). At 30x all callers call all 222 HPRC and
  58 unseen genomes right. Thinned copies, wrong calls at 15x / 10x / 5x / 3x: apoe-wgs 0 / 0 /
  0 / 0 of 4 440 each; FreeBayes as called 1 / 11 / 166 / 477 of 4 440, with genotype quality 30
  1 / 10 / 155 / 448; GATK as called 0 / 1 / 16 / 46 of 444, with genotype quality 20 none.
  Copies called: GATK at quality 20 99 / 97 / 41 / 11 %, at quality 30 97 / 82 / 11 / 2 %;
  apoe-wgs at quality 30 99.8 / 96 / 41 / 13 %.
- Rare variants against the carriers of the 1000 Genomes panel (`validation/results/rare_panel.txt`):
  the phased panel of the 3 202 genomes names 56 carriers (6 Leu28Pro, 2 Arg136Ser Christchurch,
  46 Arg145Cys, 2 Val236Glu Jacksonville). All 56 were found at 30x, and none of the other 7 869
  sites in the 1 585 panel genomes that were run was reported as found. `truth-rare` also reads a
  panel VCF.
- Calibration `apoe-wgs-validate calibration` (`validation/results/calibration.txt`, figure 4 of
  the report): the 17 716 thinned copies with reads at both sites, counted with their most likely
  diplotype by stated quality. Wrong diplotypes observed / stated by the qualities: 73 / 89.6
  (quality 0-9), 90 / 109.6 (10-19), 10 / 13.8 (20-29), 1 / 1.0 (30-39), 0 / 0.1 (40-49), 0 / 0.0
  (50+). The quality is slightly careful in every range; the program is unchanged.
- Measured and not built in: haplotype frequencies per population. With the frequencies of the
  known 1000 Genomes region of each genome (the best case for an ancestry estimate), certain right
  calls among the thinned copies rose from 4430 / 4275 / 1851 / 567 to 4432 / 4299 / 2000 / 619
  (15x / 10x / 5x / 3x), but certain wrong calls at 5x from 1 to 2.
