# apoe-wgs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24794404.svg)](https://doi.org/10.5281/zenodo.24794404)

LPA from whole-genome sequencing reads: the number of KIV-2 repeats of both chromosomes together
with a 95 % interval, the copies of each allele where the reads tell them apart, and the genotypes
of the Lp(a) variants rs10455872, rs3798220 and rs41272114. A single Rust program, no external tool
at run time, no reference data to download (the LPA panel is built into the program). It replaces
KILDA. Research use only; it does not measure the Lp(a) level in
the blood.

Current release: 0.1.0 (3 December 2026). Software report:
[PDF](docs/paper/apoe-wgs-report.pdf), [HTML](docs/paper/apoe-wgs-report.html). Research page with
the report as full text (German and English):
[pjlabs.dev/forschung/apoe-wgs](https://pjlabs.dev/forschung/apoe-wgs). What changed since the
release (result page with the tabs "Result" and "Details", `PREFIX.details.json`, box plots) is in
the section "Unreleased" of [CHANGELOG.md](CHANGELOG.md); the numbers below are the same for both.

- **Input:** paired FASTQ, one FASTQ (single-end, interleaved or standard input), or an indexed
  BAM/CRAM on GRCh38 or GRCh37 (only the LPA window of chromosome 6 and the unmapped reads are
  read). All give the same result.
- **KIV-2 copies:** mean depth of the 2737 31-mers that occur exactly six times in the KIV-2 block of
  GRCh38 and nowhere else, relative to the single-copy part of LPA, with an interval from the depth spread between
  10 kb blocks.
- **Alleles:** 580 31-mers that only part of the KIV-2 alleles carry; two peaks at p and 1−p give
  the split.
- **Variants:** binomial genotypes from the 31-mers around each site.
- **Output:** `PREFIX.tsv`, `PREFIX.json` (`genome.lpa.v1`), the measurements behind it
  `PREFIX.details.json` (`genome.lpa.details.v1`), a result page `PREFIX.html` in German and English
  with the tabs "Result" and "Details" and figures of every core result (the switches work without
  JavaScript), the report part `PREFIX.report.json` for Genome, and a run log with every decision
  and stable error codes. MCP server: `apoe-wgs mcp`.

## Validation

Truth: haplotype-resolved assemblies of the Human Pangenome Reference Consortium (HPRC); KIV-2
copies of each haplotype counted in the assembly. Reads: 30x Illumina genomes of the same samples
from the 1000 Genomes Project. Numbers from `apoe-wgs-validate` ([validation](validation/README.md),
`validation/results/dev.txt` and `check.txt`). The development set set the parameters; the check
set decided every change as well, so neither is unseen. KILDA (commit 7407593, jellyfish 2.3.1) ran on
the same reads.

| 145 check samples (KIV-2 copies, both chromosomes) | apoe-wgs | KILDA |
|---|---|---|
| mean absolute error | 0.75 | 3.44 |
| median error | −0.05 | −3.25 |
| within 1 copy | 104 | 5 |
| within 2 copies | 139 | 19 |
| 95 % interval covers the truth | 143 | (none given) |

| 78 development samples | apoe-wgs | KILDA |
|---|---|---|
| mean absolute error | 0.76 | 3.59 |
| within 1 copy | 58 | 0 |
| within 2 copies | 74 | 10 |
| 95 % interval covers the truth | 78 | (none given) |

Genotypes: apoe-wgs called all 434 known genotypes of the check set and all 234 of the development
set right; KILDA reported one wrong carrier status (rs41272114). The allele split succeeded in 63 of
145 check samples with a mean error of 1.07 copies for the smaller allele (40 of 78, 1.13 in
development).

Fewer reads (`validation/results/depth`, the same pairs dropped for both tools):

| depth (145 check samples) | apoe-wgs MAE | KILDA MAE | apoe-wgs within 1 | KILDA within 1 | interval covers |
|---|---|---|---|---|---|
| 30x | 0.75 | 3.44 | 104 | 5 | 143/145 |
| 15x | 0.87 | 3.42 | 87 | 8 | 144/145 |
| 10x | 0.95 | 3.50 | 90 | 9 | 145/145 |
| 5x | 1.15 | 3.57 | 76 | 12 | 145/145 |

At 5x apoe-wgs reports 250 of 434 genotypes as uncertain (quality below 20) rather than guessing
(10x: 35); none of its genotypes was wrong at any depth.

Unseen set (`validation/results/unseen.txt`): 57 genomes of the Human Genome Structural Variation
Consortium (HGSVC3) that are in no other set, measured once with the frozen version (tag
`unseen-frozen-1`) and not looked at before.

| 57 unseen samples | apoe-wgs | KILDA |
|---|---|---|
| mean absolute error | 0.75 | 3.75 |
| median error | −0.21 | −3.83 |
| within 1 copy | 42 | 0 |
| within 2 copies | 55 | 6 |
| 95 % interval covers the truth | 56 | (none given) |

Genotypes on the unseen set: 170 right, none wrong (one with unknown truth). Other inputs: three
GRCh37 alignments (`grch37.txt`, mean error 0.89) and two whole 30x genomes (`wholegenome.txt`,
0.14; KILDA 1.95).

## Run time

MacBook Air (Apple M5, 16 GB), HG002 at 30x (truth 38 copies), `validation/results/timing`:

| | apoe-wgs | KILDA |
|---|---|---|
| BAM, 4 threads | 0.43 s, 58 MB | 5683 s, 7.3 GB |
| FASTQ pair, 4 threads | 263 s, 57 MB | 2873 s, 824 MB |
| KIV-2 copies | 38.2 (BAM), 37.9 (FASTQ) | 33.9 |

## Start

Download the package of your system from the
[releases page](https://github.com/pjlabsdev/apoe-wgs/releases/latest) (`apoe-wgs-macos.zip`,
`apoe-wgs-linux-x86_64.zip`, `apoe-wgs-windows-x86_64.zip`) and start `apoe-wgs-start.command`
(macOS, Linux) or `apoe-wgs-start.bat` (Windows). By hand:

    apoe-wgs SAMPLE.cram out/SAMPLE 8   # GRCh38/GRCh37 built in; other reference: add REF.fa
    apoe-wgs R1.fq.gz R2.fq.gz out/SAMPLE

## Documentation

- [How it works, step by step](docs/ablauf.html) (German; open the file in a browser)
- [Manual](docs/manual/README.md): commands, method, files, switches, run log, error codes, MCP server
- [Validation](validation/README.md) and [changes](CHANGELOG.md)

## Citation

Jungwirth P. apoe-wgs: KIV-2 copy number and Lp(a) variants of LPA from whole-genome sequencing.
PJ Labs software report. 2026. https://doi.org/10.5281/zenodo.24794404 (all versions). Report:
[docs/paper/apoe-wgs-report.pdf](docs/paper/apoe-wgs-report.pdf).

Author: Peter Jungwirth, PJ Labs, ORCID [0009-0001-3351-1179](https://orcid.org/0009-0001-3351-1179)

## License

MIT, Peter Jungwirth, PJ Labs.
