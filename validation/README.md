# Validation

Every number in README, paper and pull requests comes from `apoe-wgs-validate` and the files in
`validation/results`.

## Truth

Haplotype-resolved assemblies, independent of KILDA:

- Human Pangenome Reference Consortium, release 2 (HPRC): development and check samples.
  Assembly-to-GRCh38 alignments (winnowmap) and assembly FASTA: `sources/hprc_*.tsv`.
- Human Genome Structural Variation Consortium, phase 3 (HGSVC3, Verkko assemblies): unseen
  samples. Contig-to-GRCh38 alignments and FASTA: `sources/hgsvc3_bam_fasta.tsv`.

For each haplotype `scripts/fetch_region.py` cuts the contig that spans both anchors
chr6:160 525 000 and 160 685 000 (the whole LPA gene with its KIV-2 block) and writes it plus
strand. `apoe-wgs-validate truth` then counts, in that sequence, the 31-mers that occur exactly six
times with KIV-2 spacing in GRCh38 (2741). The most frequent count is the number of KIV-2 copies
of the haplotype; `agree` says how many of the 2741 have that count. The allele of each variant is
the base between two exact 20-mer GRCh38 flanks. A haplotype with a deletion at the variant
counts as unknown (two in HPRC, rs10455872).

The truth of 574 haplotypes is in `truth/hprc.tsv` (460) and `truth/hgsvc3_unseen.tsv` (114).

## Samples

223 HPRC samples have both an assembly and a 30x Illumina genome of the 1000 Genomes Project
(`samples/hprc.txt`), split as for kir-wgs: development (`dev.txt`, 78) and check (`check.txt`,
145). Changes are decided on development and check.

The unseen set (`unseen.txt`, 57) are HGSVC3 samples that are not among the HPRC samples and
have a 30x genome of the 1000 Genomes Project. It is measured once with a frozen version.

## Reads

`scripts/extract_reads.sh` takes, from the 1000 Genomes 30x GRCh38 CRAM
(`sources/1000g_30x_cram.tsv`), the reads of chr6:160 450 000-160 700 000 and all unmapped reads.
apoe-wgs and KILDA run on these same reads. Whole-genome tests use
all reads of the CRAM.

## Baselines

`scripts/baselines.sh`: KILDA at commit 74075935a895787e2d58b0663f7f2dcf771da21c (jellyfish 2.3.1
and kilda.py with the commands of its kilda.nf and its GRCh38 k-mer files, without Nextflow).
KILDA calls a carrier when one alternative 31-mer is seen.

## Commands

| Command | What it does |
|---|---|
| `fetch_region.py S H BAM FASTA` | LPA region of one assembly haplotype to `truth/seq/S.hH.fa` |
| `apoe-wgs-validate truth truth/seq/*.fa` | truth lines: sample, haplotype, ok, contig, length, N, median, KIV-2 copies, agree, variant alleles |
| `extract_reads.sh S` | reads of one sample |
| `apoe-wgs sr/S.R1.fq.gz sr/S.R2.fq.gz OUT/S` | apoe-wgs on them |
| `baselines.sh S` | KILDA on the same reads |
| `apoe-wgs-validate --truth truth/hprc.tsv --samples samples/check.txt --lpa results/check --kilda results/kilda --name check` | the tables in `results/check.txt` |

## Results

- `results/dev.txt`, `results/check.txt`: copy number (mean absolute error, median error, within
  1 and 2 copies, coverage of the 95 % interval), allele split, genotypes, for apoe-wgs and KILDA.
- `results/dev/`, `results/check/`: apoe-wgs output per sample; `results/kilda/`: KILDA output
  per sample.

## Unseen

Measured once with the version tagged `unseen-frozen-1` (commit 51ff2ca); nothing was changed
after it (`results/unseen/`, `results/unseen.txt`, `results/unseen_points.tsv`):
`apoe-wgs-validate --truth truth/hgsvc3_unseen.tsv --samples samples/unseen.txt --lpa results/unseen
--kilda results/kilda --name unseen --points results/unseen_points.tsv`.
57 HGSVC3 samples: apoe-wgs mean absolute error 0.75 copies (KILDA 3.75), 42 within
one copy, interval covers 56 of 57, genotypes 170 right, none wrong. These samples are now used.

## Depth

`scripts/depth.sh` keeps a fixed pseudo-random half, third and sixth of the read pairs (about 15x,
10x and 5x; the same pairs in R1 and R2) and runs apoe-wgs and KILDA on them. Results:
`results/depth/{15x,10x,5x}_{dev,check}.txt`; one line per check sample (truth, apoe-wgs with
interval, KILDA, written with `--points`) in `results/depth/{15x,10x,5x}_check_points.tsv`. At 5x the single-copy 31-mer depth of the 223
samples is 3.96 to about 5; the report part counts a run below 4 as outside the validated range.

## GRCh37

`scripts/grch37.sh` cuts the LPA window (6:160 871 032-161 121 032) from three 1000 Genomes
phase 3 low-coverage BAMs on GRCh37 (4-7x, 100-bp reads, mapped reads only) and runs apoe-wgs.
apoe-wgs recognises GRCh37 by the length of chromosome 6 and logs it as a decision. Result
`results/grch37.txt`: KIV-2 error 0.9 copies on average (29.2/28, 20.6/20, 25.9/25), interval
covers 3 of 3, genotypes 8 right, 1 uncertain, none wrong.

## Whole genomes

All reads of the 1000 Genomes 30x CRAM, streamed with `samtools fastq` into `apoe-wgs -` and into
KILDA's jellyfish count (`results/wholegenome/`, `results/wholegenome.txt`): HG00099 with the
current version (stream 1048 s in the cloud), HG00126 with version 0.1 before the genotype vote per
read (its CRAM is no longer kept). The genome filter is what keeps reads from elsewhere in the
genome out of the count.
