# apoe-wgs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25129892.svg)](https://doi.org/10.5281/zenodo.25129892)

APOE genotype from whole-genome sequencing reads: the genotypes of rs429358 and rs7412 with their
quality and read depth, the phase of the two sites from the reads, the APOE diplotype (ε2/ε2,
ε2/ε3, ε2/ε4, ε3/ε3, ε3/ε4, ε4/ε4, and the rare ε1), and rare variants that change what an
ε allele does (Christchurch, Jacksonville, Arg251Gly, Arg145Cys, Leu28Pro, the two changes of ε7, and the deletion Leu167del) and three promoter variants (rs449647, rs769446, rs405509). A single Rust program, no external tool at
run time, no reference genome needed (the APOE window of GRCh38 and GRCh37 is built into the
program). It replaces genotyping the two sites with bcftools. Research use only; not a diagnosis.

Current release: 1.0.0 (12 December 2026), DOI [10.5281/zenodo.25129893](https://doi.org/10.5281/zenodo.25129893) (all versions: [10.5281/zenodo.25129892](https://doi.org/10.5281/zenodo.25129892)). Software report:
[PDF](docs/paper/apoe-wgs-report.pdf), [HTML](docs/paper/apoe-wgs-report.html). What changed: [CHANGELOG.md](CHANGELOG.md).

- **Input:** paired FASTQ, one FASTQ (single-end, interleaved or standard input), or an indexed
  BAM/CRAM on GRCh38 or GRCh37, with or without the reference FASTA (only the APOE window of
  chromosome 19 is read, through the index). All give the same result.
- **Placing reads:** 31-mers that occur in the 7-kb APOE window and nowhere else in GRCh38 find
  the reads; each is aligned to the window with both sites masked, so neither base is preferred.
- **Genotypes:** likelihoods from the base qualities, one vote per fragment (duplicates and
  overlapping mates once), quality (GQ) from the posterior with a Hardy-Weinberg prior.
- **Phase:** when both sites are heterozygous, fragments over both sites (138 bases apart) decide
  between ε2/ε4 and ε1/ε3. Without them the diplotype stays uncertain; the population frequency
  only gives the best guess.
- **Number of ε4 alleles:** stated on its own (0, 1 or 2) with its own quality from the same
  model; certain more often than the whole diplotype at low depth, and uncertain whenever
  rs429358 is (`APOE_E4COUNT=0` switches this off).
- **Linked variant:** 1 154 bases from rs7412 lies a variant (chr19:44,909,976 G>T) whose T
  travels with ε2 on 492 of 494 haplotypes of the 1000 Genomes panel and with 20 of 4 942 ε3.
  Reads with T there object to a diplotype without ε2; they never add confidence to a call
  (`APOE_LINKED=0` switches this off).
- **Certain or uncertain:** a diplotype or genotype below quality 30 (more than 0.1 % probability of being wrong) is reported as uncertain with
  its best guess, never as a call.
- **Not one genome:** when the two alleles of a heterozygous site are too unequal for a single
  diploid genome (for example reads of a second person in the sample), the result is uncertain
  with the reason `allele_imbalance` instead of a wrong heterozygous call (`APOE_BALANCE=0`
  switches the check off). The program also counts both alleles at 50 known variants of the
  window: when they show a second genome and it explains a heterozygous site, the result is
  uncertain with the reason `mixture` (`APOE_MIXTURE=0` switches the test off).
- **Rare variants:** Leu28Pro (rs769452), Arg136Ser Christchurch (rs121918393), Arg145Cys
  (rs769455), Val236Glu Jacksonville (rs199768005), Arg251Gly (rs267606661) and the two changes
  of ε7, Glu244Lys (rs140808909) and Glu245Lys (rs190853081; `APOE_E7=0`: without these two), are each reported
  as found, not found or uncertain, with the reads behind it (`APOE_RARE=0` switches this off).
  So is one deletion of three bases, Leu167del (Leu149del, rs515726148), a known cause of
  autosomal dominant hypercholesterolaemia (`APOE_DEL167=0`: without it).
- **Promoter variants:** the genotypes of -491 A/T (rs449647), -427 T/C (rs769446) and -219 T/G
  (rs405509), each with its quality or as uncertain (`APOE_PROMOTER=0` switches this off).
  A genotype is stated only when the reads alone carry it: 650 of 666 at 30x and 521 at 15x on
  the 222 HPRC genomes, none wrong at any depth or in the mixed samples
  (`validation/results/promoter`).
- **Output:** `PREFIX.tsv`, `PREFIX.json` (`genome.apoe.v1`), the measurements behind it
  `PREFIX.details.json` (`genome.apoe.details.v1`), a result page `PREFIX.html` in German and
  English with the tabs "Result" and "Details" and figures of every core result (the switches work
  without JavaScript), the report part `PREFIX.report.json` for Genome, and a run log with every
  decision and stable error codes. MCP server: `apoe-wgs mcp`.

## Quickstart

Download `apoe-wgs-macos.zip`, `apoe-wgs-linux-x86_64.zip` or `apoe-wgs-windows-x86_64.zip` from the
[latest release](https://github.com/pjlabsdev/apoe-wgs/releases/latest), unpack it and run:

```bash
./apoe-wgs sample.cram out/sample 8     # GRCh38 or GRCh37, no reference needed
open out/sample.html                    # Linux: xdg-open
```

From source (Rust 1.85 or newer, nothing else): `cargo build --release`.

## Why this is different

- **It never guessed wrong in the tests:** all 802 certain diplotype calls of the six validation
  sets are right. In 17 760 thinned copies of the HPRC genomes (15x down to 3x) no certain call
  is wrong, while bcftools is wrong 4, 28, 219 and 508 times at 15x, 10x, 5x and 3x. Where the
  reads are too few, apoe-wgs says uncertain.
- **Phase from the reads:** when both sites are heterozygous, fragments over both decide between
  ε2/ε4 and ε1/ε3; bcftools does not phase.
- **The number of ε4 alleles on its own**, with its own quality: certain more often than the whole
  diplotype at low depth, and never wrong when certain.
- **Checks what a genotype call usually ignores:** eight rare variants that change an ε allele
  (Christchurch, Jacksonville, the two changes of ε7, the deletion Leu167del and three more), a linked variant that objects to a missed ε2, and
  a second genome mixed into the sample.
- **One program, nothing else to install:** Rust, the APOE window of GRCh38 and GRCh37 built in;
  macOS, Linux and Windows; FASTQ, BAM and CRAM; MCP server for agents (`apoe-wgs mcp`).

All numbers come from `validation/results` and are explained in the tables below.

## Validation

Truth: haplotype-resolved assemblies, independent of any read-based caller: HPRC release 2
(phased Minigraph-Cactus GRCh38 VCF, 231 complete samples) and HGSVC3 (assembly contigs aligned
to GRCh38). Reads: 30x Illumina genomes of the same samples from the 1000 Genomes Project, as
CRAM without reference FASTA. bcftools 1.19 (`mpileup -a AD,DP | call -m`, with the reference)
ran on the same reads; it does not phase, so its double heterozygotes count as ε2/ε4. Numbers from
`apoe-wgs-validate` ([validation](validation/README.md), `validation/results`). The development
and check sets decided every change, so neither is unseen. The unseen set (58 HGSVC3 genomes in no
other set) was measured once with the frozen version (tag `unseen-frozen-1`); the current version
gives the same 58 calls. A second unseen set of 428 trios follows below.

Diplotypes (right, wrong, uncertain; bcftools right and wrong):

| id | samples | right | wrong | uncertain | bcf_right | bcf_wrong |
|---|---|---|---|---|---|---|
| dev | 111 | 111 | 0 | 0 | 111 | 0 |
| check | 111 | 111 | 0 | 0 | 111 | 0 |
| unseen | 58 | 58 | 0 | 0 | 58 | 0 |
| depth15 | 222 | 222 | 0 | 0 | 221 | 1 |
| depth10 | 222 | 208 | 0 | 14 | 219 | 3 |
| depth5 | 222 | 92 | 0 | 130 | 213 | 9 |

`depth15`, `depth10` and `depth5` are the 222 HPRC genomes thinned to 15x, 10x and 5x (the same
pairs for both tools). apoe-wgs made no wrong call at any depth: all 802 certain calls in the table are
right. Where the reads are too few (at 5x often 3 or 4 reads at rs429358), it says uncertain
instead of guessing; bcftools guesses and is wrong 13 times at 15x, 10x and 5x. The four double
heterozygotes (ε2/ε4) at 30x were phased from the reads.

Stress test for calls that are certain but wrong: every HPRC genome thinned 20 times with
different seeds to 15x, 10x, 5x and 3x (17 760 copies, `validation/results/replicates.txt`;
certain = quality 30 or more for apoe-wgs, every call for bcftools):

| depth | copies | apoe-wgs certain | of them wrong | bcftools wrong |
|---|---|---|---|---|
| 15x | 4440 | 4430 | 0 | 4 |
| 10x | 4440 | 4264 | 0 | 28 |
| 5x | 4440 | 1839 | 0 | 219 |
| 3x | 4440 | 588 | 0 | 508 |

No certain call is wrong. Without the linked variant (`APOE_LINKED=0`) one copy at 5x was: an
ε2/ε4 genome whose rs7412 showed the same allele in all 11 reads, while 5 reads at the linked
variant showed the allele that travels with ε2. Both sites
heterozygous was also simulated on 140 genomes for ε2/ε4 and ε1/ε3
([validation](validation/README.md), `validation/results/sim`).

Number of ε4 alleles: some uses need only how many ε4 alleles a genome has (0, 1 or 2), for
example the ε4 status asked for before treatment with antibodies against amyloid. apoe-wgs
states it on its own with its own quality (`e4` in the JSON, `e4_count` in the TSV). It is often
certain where the diplotype is not, because too few reads at rs7412 leave ε3 or ε2 open as the
other allele, but not the number of ε4. On the same thinned copies
(`validation/results/e4/replicates.txt`; bcftools: the number of C alleles in its genotype at
rs429358, as called):

| depth | copies | diplotype certain | ε4 count certain | of them wrong | bcftools ε4 count wrong |
|---|---|---|---|---|---|
| 15x | 4440 | 4430 | 4434 | 0 | 2 |
| 10x | 4440 | 4264 | 4335 | 0 | 13 |
| 5x | 4440 | 1839 | 2581 | 0 | 120 |
| 3x | 4440 | 588 | 1241 | 0 | 304 |

No certain ε4 count is wrong. On the one thinned set per genome the count is certain for
213 of 222 genomes at 10x (diplotype 208) and for 128 at 5x (diplotype 92), all right
(`validation/results/e4`). In the mixed samples (2 to 20 % reads of a second genome) no certain
count is wrong either. The one certain wrong diplotype of all sets, a simulated ε1/ε3 genome at
10x that is called ε3/ε4, also has a wrong count (1 instead of 0). The diplotype call is
unchanged; `APOE_E4COUNT=0` switches the statement off.

Is the stated quality true? Each of these copies with reads at both sites (17 716), counted with
its most likely diplotype, also when the program says uncertain
(`validation/results/calibration.txt`):

| quality | copies | wrong | wrong as the qualities state |
|---|---|---|---|
| 0-9 | 432 | 92 | 107.6 |
| 10-19 | 2992 | 69 | 106.9 |
| 20-29 | 3171 | 7 | 13.9 |
| 30-39 | 2155 | 0 | 1.0 |
| 40-49 | 2036 | 0 | 0.1 |
| 50+ | 6930 | 0 | 0.0 |

In no range were more diplotypes wrong than the qualities state (168 in all, 230 stated): the
quality is slightly careful and needs no correction.

Second unseen set, inheritance as truth (`validation/results/trios-frozen-2.txt`): 428
parent-child trios of the 1000 Genomes 30x data, 1 277 genomes that are in no other set, measured
once with a frozen version (tag `unseen-frozen-2`). A child must have one haplotype from each
parent.

| tool | trios | complete | consistent | inconsistent | informative | double_het_children |
|---|---|---|---|---|---|---|
| apoe-wgs | 428 | 428 | 428 | 0 | 266 | 21 |
| bcftools | 428 | 428 | 428 | 0 | 266 | 21 |

All 1 277 diplotypes were certain (lowest quality 49) and every trio is consistent, also the 266
in which not every allele is ε3 and the 21 with a child heterozygous at both sites (all phased
from the reads as ε2/ε4, as the parents require). The set holds 21 carriers of rare variants (2
Leu28Pro, 2 Christchurch, 17 Arg145Cys); all 6 carrier children have a carrier parent. The two
changes of ε7, read by the current version, are found in one parent and its child
(`validation/results/trios.txt`). With the
allele balance check added afterwards (`validation/results/trios.txt`), one of the 1 277 genomes is
reported as uncertain: its two alleles are split 6 to 34 at both sites, which does not look like
one balanced diploid genome; the other 427 trios stay consistent.

Mixed samples (`validation/results/mix`): each of the 222 HPRC genomes with 2, 5, 10 and 20 % of
its read pairs replaced by those of another genome; the truth stays the first genome.

| mix | samples | right | wrong | uncertain | bcf_right | bcf_wrong |
|---|---|---|---|---|---|---|
| mix/02 | 222 | 221 | 0 | 1 | 222 | 0 |
| mix/05 | 222 | 218 | 0 | 4 | 221 | 1 |
| mix/10 | 222 | 192 | 0 | 30 | 221 | 1 |
| mix/20 | 222 | 146 | 0 | 76 | 205 | 17 |

Two tests guard against a second genome. Without them apoe-wgs made 0, 1, 8 and 35 certain wrong
calls on the same mixes (`validation/results/mix/frozen-2_*.txt`); with the allele balance check
of each heterozygous site 0, 0, 1 and 2 (`balance_*.txt`); with the mixture test over 50 known
variants of the window none, at the price of 4 and 15 right calls at 10 and 20 % that are now
uncertain. Neither test cost a certain call on the clean sets above or on the 17 760 thinned
copies at the default quality.

Third unseen set (`validation/results/trio_mix`): the rule of the mixture test was set with the
mixes above in view, so it was frozen (tag `unseen-frozen-3`) and measured once on genomes that no
rule was set on: each of the 428 trio children with 2, 5, 10 and 20 % of its read pairs replaced
by those of the father of another trio (248 pairs with different diplotypes); the truth is the
diplotype of the unmixed child, which agrees with inheritance.

| mix | samples | right | wrong | uncertain | bcf_right | bcf_wrong |
|---|---|---|---|---|---|---|
| trio_mix/frozen-3_02 | 428 | 427 | 0 | 1 | 428 | 0 |
| trio_mix/frozen-3_05 | 428 | 421 | 0 | 7 | 428 | 0 |
| trio_mix/frozen-3_10 | 428 | 379 | 0 | 49 | 425 | 3 |
| trio_mix/frozen-3_20 | 428 | 287 | 0 | 141 | 396 | 32 |

apoe-wgs made no certain wrong call in these 1 712 mixed samples; bcftools made 35.

Rare variants (`validation/results/rare_*.txt` and `sim_rare/`): the HPRC truth holds five
carriers with reads (one of Leu28Pro, three of Arg145Cys, one of ε7); for every variant 140 e3/e3
genomes were also given the variant in half of their fragments (simulated carriers; for ε7 both
changes on the same fragments, for the deletion Leu167del three bases less in these reads). A
carrier of ε7 counts once for each of its two changes, so the table counts carried variants: 6
real and, with the real ones among the simulated genomes, 1144 simulated. "Missed" is a carried variant reported as not found, "wrongly found" a finding
at one of the sites of non-carriers:

| set | depth | carriers | found | uncertain | missed | sites of non-carriers | wrongly found |
|---|---|---|---|---|---|---|---|
| HPRC | 30x | 6 | 6 | 0 | 0 | 1770 | 0 |
| HPRC | 15x | 6 | 6 | 0 | 0 | 1770 | 0 |
| HPRC | 10x | 6 | 5 | 1 | 0 | 1770 | 0 |
| HPRC | 5x | 6 | 4 | 2 | 0 | 1770 | 0 |
| simulated | 30x | 1144 | 1144 | 0 | 0 | 6696 | 0 |
| simulated | 15x | 1144 | 1137 | 7 | 0 | 6696 | 0 |
| simulated | 10x | 1144 | 1101 | 42 | 1 | 6696 | 0 |
| simulated | 5x | 1144 | 860 | 284 | 0 | 6696 | 0 |
| 1000 Genomes panel | 30x | 66 | 66 | 0 | 0 | 12630 | 0 |

No variant was wrongly found at any depth. At 30x and 15x no carrier was missed; with fewer reads
carriers become uncertain, and one simulated carrier at 10x was reported as not found (all 12
reads at the site came from the chromosome without the variant). Of the 140 simulated carriers
of the deletion, 140, 137, 134 and 100 were found at 30x, 15x, 10x and 5x and none was missed;
no public genome used here carries it, and it was not found in any of them.

The last row are real carriers again: the phased panel of the 3 202 genomes of the 1000 Genomes
30x data names 61 carriers (6 Leu28Pro, 2 Christchurch, 46 Arg145Cys, 2 Jacksonville and 5 of
ε7, each with both of its changes; none of Arg251Gly). apoe-wgs found all 61 at 30x and no other
carrier in the 1 587 panel genomes that were run (`validation/results/rare_panel.txt`). The
panel was called from the same reads by another program; the one ε7 carrier among the HPRC
genomes (HG00408) is confirmed by its assembly.

Other callers (`validation/results/callers`): no other program reports the APOE diplotype with
a quality from whole-genome reads, so apoe-wgs is compared with general variant callers at the two
sites: bcftools 1.19, GATK HaplotypeCaller 4.6.2.0 and FreeBayes 1.3.10 on the same reads of the
222 HPRC genomes, as called and with a genotype quality of at least 20 or 30 at both sites
(right / wrong / no call; apoe-wgs `as_called` is its default, quality 30):

| caller | calls counted | 30x | 15x | 10x | 5x |
|---|---|---|---|---|---|
| apoe-wgs | as_called | 222 / 0 / 0 | 222 / 0 / 0 | 208 / 0 / 14 | 92 / 0 / 130 |
| bcftools | as_called | 222 / 0 / 0 | 221 / 1 / 0 | 219 / 3 / 0 | 213 / 9 / 0 |
| gatk | as_called | 222 / 0 / 0 | 222 / 0 / 0 | 220 / 2 / 0 | 213 / 9 / 0 |
| gatk | quality_20 | 222 / 0 / 0 | 220 / 0 / 2 | 210 / 0 / 12 | 94 / 0 / 128 |
| gatk | quality_30 | 222 / 0 / 0 | 214 / 0 / 8 | 186 / 0 / 36 | 31 / 0 / 191 |
| freebayes | as_called | 222 / 0 / 0 | 222 / 0 / 0 | 220 / 2 / 0 | 214 / 8 / 0 |
| freebayes | quality_20 | 222 / 0 / 0 | 219 / 0 / 3 | 212 / 2 / 8 | 178 / 8 / 36 |
| freebayes | quality_30 | 222 / 0 / 0 | 219 / 0 / 3 | 207 / 1 / 14 | 173 / 8 / 41 |

At 30x all four agree with the truth, also on the 58 unseen genomes. The same on the thinned
copies (`validation/results/replicates_callers.txt`; FreeBayes on all 20 copies per genome and
depth, GATK on 2; right / wrong, the rest is no call):

| caller | calls counted | copies per depth | 15x | 10x | 5x | 3x |
|---|---|---|---|---|---|---|
| apoe-wgs | quality 30 | 4440 | 4430 / 0 | 4264 / 0 | 1839 / 0 | 588 / 0 |
| freebayes | as_called | 4440 | 4439 / 1 | 4429 / 11 | 4268 / 166 | 3907 / 477 |
| freebayes | quality_20 | 4440 | 4411 / 1 | 4243 / 11 | 3548 / 158 | 3193 / 452 |
| freebayes | quality_30 | 4440 | 4398 / 1 | 4172 / 10 | 3355 / 155 | 3032 / 448 |
| gatk | as_called | 444 | 444 / 0 | 443 / 1 | 428 / 16 | 398 / 46 |
| gatk | quality_20 | 444 | 440 / 0 | 431 / 0 | 181 / 0 | 47 / 0 |
| gatk | quality_30 | 444 | 432 / 0 | 365 / 0 | 51 / 0 | 8 / 0 |

With fewer reads the callers without a filter give wrong diplotypes, and the quality of FreeBayes
removes few of them. GATK with a genotype quality of at least 20 made no wrong call in its 1 776
copies and calls about as many copies as apoe-wgs at quality 30; at the same quality 30 it calls
far fewer (10x 82 % against 96 %, 5x 11 % against 41 %). apoe-wgs gives 7 reads without the
variant a quality of 25 to 28 where GATK gives 21, and asks for 30. The general callers do not
phase the two sites (ε1/ε3 against ε2/ε4), do not notice a mixed sample and need the reference
genome.

Other inputs: FASTQ, BAM and CRAM with the same reads give byte-identical results, also with 1, 2
or 8 threads and with or without the reference FASTA; the same reads on GRCh37 give the same
result as on GRCh38 (tests in `tests/page.rs`).

## Start

Download the package of your system from the
[releases page](https://github.com/pjlabsdev/apoe-wgs/releases/latest) (`apoe-wgs-macos.zip`,
`apoe-wgs-linux-x86_64.zip`, `apoe-wgs-windows-x86_64.zip`) and start `apoe-wgs-start.command`
(macOS, Linux) or `apoe-wgs-start.bat` (Windows). By hand:

    apoe-wgs SAMPLE.cram out/SAMPLE 8   # GRCh38/GRCh37 built in; other reference: add REF.fa
    apoe-wgs R1.fq.gz R2.fq.gz out/SAMPLE

## Documentation

- [How it works, step by step](docs/ablauf.html) (German: [docs/ablauf.de.html](docs/ablauf.de.html); open the file in a browser)
- [Software report](docs/paper/apoe-wgs-report.pdf) ([HTML](docs/paper/apoe-wgs-report.html)), built by `apoe-wgs-validate paper` from `validation/results`
- [Manual](docs/manual/README.md): commands, method, files, switches, run log, error codes, MCP server
- [Validation](validation/README.md) and [changes](CHANGELOG.md)

## Contributing

Bug reports, validation results and code are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md).
Most wanted: genomes with laboratory APOE genotypes, carriers of the rare variants, and validation on other sequencing platforms.

## Citation

Jungwirth P. apoe-wgs: APOE genotype from whole-genome sequencing. PJ Labs software report. 2026.

Author: Peter Jungwirth, PJ Labs, ORCID [0009-0001-3351-1179](https://orcid.org/0009-0001-3351-1179)

## License

MIT, Peter Jungwirth, PJ Labs.
