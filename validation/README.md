# Validation

Every number in README, paper and pull requests comes from `apoe-wgs-validate` and the files in
`validation/results`.

## Truth

Haplotype-resolved assemblies, independent of any read-based caller:

- Human Pangenome Reference Consortium, release 2 (HPRC): development and check samples. The
  phased Minigraph-Cactus GRCh38 VCF (`sources/hprc_release2_vcf.txt`), region
  chr19:44 904 001-44 911 000, is in `truth/hprc2_apoe.vcf.gz`.
  `apoe-wgs-validate truth-vcf truth/hprc2_apoe.vcf.gz truth/hprc.tsv` gives 231 samples with
  both alleles at both sites (one sample has a missing allele).
- Human Genome Structural Variation Consortium, phase 3 (HGSVC3, Verkko assemblies): unseen
  samples. `scripts/hgsvc3_pileup.sh` reads the base of each haplotype's contig alignment to GRCh38
  (`sources/hgsvc3_bam.tsv`) at both sites into `truth/hgsvc3_pileup/`;
  `apoe-wgs-validate truth-pileup truth/hgsvc3_pileup truth/hgsvc3.tsv` gives 64 samples.
- The four samples in both truths agree.

## Samples

222 HPRC samples have a 30x Illumina genome of the 1000 Genomes Project. Sorted by name, the odd
ones are the development set (`samples/dev.txt`, 111) and the even ones the check set
(`samples/check.txt`, 111); `samples/hprc.txt` is both. Changes were decided on both, so neither
is unseen.

The unseen set (`samples/unseen.txt`, 58) are HGSVC3 samples that are in no HPRC set and have a
1000 Genomes 30x genome. It was measured once with the frozen version (tag `unseen-frozen-1`,
commit 60f9cd1; `results/unseen-frozen-1.txt`, `results/calls/unseen-frozen-1.*`): 58 right, none
wrong or uncertain. Nothing was looked at before. These samples are now used; `results/unseen.txt`
is the current version on them (the same 58 calls).

## Reads

`scripts/fetch_region.sh` takes chr19:44 880 000-44 940 000 of each 1000 Genomes 30x GRCh38 CRAM
(`sources/1000g_30x_cram.tsv`) as a small CRAM. `scripts/downsample.sh` keeps a fixed random 45 %,
30 % and 15 % of the pairs (15x, 10x, 5x; seed 7, mates together). apoe-wgs reads the CRAMs
without reference FASTA.

## Baseline

bcftools 1.19 with the GRCh38 reference: `mpileup -f GRCh38.fa -T sites -a AD,DP | call -m -f GQ`
on the same CRAMs (`scripts/run_set.sh`). bcftools does not phase; a double heterozygote is read
as ε2/ε4, the usual convention.

## Commands

| Command | What it does |
|---|---|
| `scripts/run_set.sh APOE_WGS SAMPLES INDIR SUFFIX OUT GRCh38.fa` | apoe-wgs and bcftools on every sample |
| `apoe-wgs-validate collect SAMPLES OUT/a OUT/b results/calls/NAME` | the results of a run as two gzip files |
| `apoe-wgs-validate eval truth/hprc.tsv samples/check.txt results/calls/30x.apoe.jsonl.gz results/calls/30x.bcftools.tsv.gz results/check.txt results/check_points.tsv` | right, wrong and uncertain for both tools, each site, each wrong call |

## Results

| File | Set |
|---|---|
| `results/dev.txt`, `results/check.txt` | 30x, development and check |
| `results/unseen-frozen-1.txt`, `results/unseen.txt` | unseen, frozen version and current version |
| `results/depth15.txt`, `depth10.txt`, `depth5.txt` | all 222 HPRC genomes thinned |
| `results/depth/{15x,10x,5x}_{dev,check}.txt` | the same per set, with one line per sample in `*_points.tsv` |
| `results/calls/` | every result of both tools (apoe-wgs JSON lines, bcftools query lines) |

## GRCh37

`scripts/lift_grch37.py` moves reads of the GRCh38 window to their GRCh37 places (the window is
base-identical in both). Four genomes (HG00097, HG02717, HG00099, HG00126) give byte-identical
results as GRCh38 CRAM, GRCh37 BAM and GRCh37 CRAM with and without FASTA; the regression test
`tests/data/grch37.cram` does the same in CI. Low-coverage GRCh37 BAMs of phase 3 have almost no
reads at the GC-rich sites and are not used.
