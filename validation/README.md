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
- Rare variants: `apoe-wgs-validate truth-rare truth/hprc2_apoe.vcf.gz truth/hprc_rare.tsv` reads
  the carriers of the rare variants from the same HPRC VCF (231 samples): one carrier of
  Leu28Pro (HG00329), four of Arg145Cys (HG00738, HG02109, HG02257, NA19043; HG02109 has no
  reads in the sample list) and one of ε7 (HG00408, both changes on one haplotype). No genome
  carries Arg136Ser, Val236Glu, Arg251Gly or the deletion Leu167del.
- Rare variants, carriers of the 1000 Genomes panel: `truth/kgp_panel_rare.vcf.gz` holds the
  records of the phased panel of the 3 202 genomes (New York Genome Center 30x, GATK and
  statistical phasing) at the seven positions (`bcftools view -r` on the chr19 panel file), and
  `apoe-wgs-validate truth-rare truth/kgp_panel_rare.vcf.gz truth/kgp_panel_rare.tsv` reads 61
  carriers from it: 6 of Leu28Pro, 2 of Arg136Ser, 46 of Arg145Cys, 2 of Val236Glu, 5 of ε7
  (HG00406, HG00408, HG00452, HG00453, NA19002; each with both changes on one haplotype) and
  none of Arg251Gly and none of the deletion Leu167del (no record at 44 908 791 in the panel). The panel also lists 44 909 082 G>A in the same five genomes;
  their reads show A at 44 909 080 and 44 909 083 only, as the HPRC assembly of HG00408 does. 31
  of the carriers are in the sets above; the other 30
  (`samples/panel_carriers.txt`, `sources/1000g_panel_carriers_cram.tsv`) were fetched for this
  check. The panel was called from the same reads by another program, so it is an independent
  analysis, not independent sequencing. `samples/panel.txt` lists the 1 587 genomes of all sets
  that are in the panel; their calls (`cat` of `results/calls/30x`, `unseen`, `trios` and
  `panel_carriers` `.apoe.jsonl.gz`) against this truth give `results/rare_panel.txt`.
- Promoter variants of the panel genomes: `truth/kgp_panel_promoter.vcf.gz` holds the three
  records of the same phased panel at rs449647, rs769446 and rs405509 (`bcftools view` at the
  three positions), and `apoe-wgs-validate truth-promoter truth/kgp_panel_promoter.vcf.gz
  truth/kgp_panel_promoter.tsv` reads the genotypes of the 3 202 genomes. It is the truth for
  the trio members and the mixed trio children, on which no limit of the promoter rule was set.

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

## Known chromosomes of the window

`truth/kgp_panel_window.vcf.gz` holds the records of the phased 1000 Genomes panel (3 202 genomes)
at the variants of the window. `apoe-wgs-validate haplotypes truth/kgp_panel_window.vcf.gz
sources/1000g_pedigree.txt OUT.tsv [SAMPLE...]` counts the different chromosomes with their APOE
allele; without samples the result is `data/haplotypes.tsv`, which is built into the program.

All HPRC, HGSVC3 and trio genomes are in this panel. So every measurement uses a table without the
genome and its family: `apoe-wgs-validate haplotypes-each truth/kgp_panel_window.vcf.gz
sources/1000g_pedigree.txt LIST.txt DIR` writes one table per line of LIST (`SAMPLE`, or `SAMPLE
OTHER` for a mixture, which then lacks both), and the scripts below take `TABLES=DIR` and pass the
right one with `APOE_HAPLOTYPE_TABLE`.

`data/surroundings.tsv`, the 113 common variants around the window that show foreign DNA, comes from
the same panel in chr19:44880001-44940000 (`bcftools view -r` on the chr19 file of the 1000 Genomes
30x phased panel) and GRCh38: `apoe-wgs-validate surroundings PANEL.vcf.gz GRCh38.fa OUT.tsv`. From
this table only the frequencies are used, so no genome has to be left out.

`truth/kgp_panel_surroundings.vcf.gz` holds the records of the panel at these variants and the two sites.
`apoe-wgs-validate linkage truth/kgp_panel_surroundings.vcf.gz sources/1000g_pedigree.txt OUT.tsv` counts which
ε alleles they travel with (`data/linkage.tsv`). Here a genome must not be in its own table either:
`linkage-each` writes one table per line of LIST into the same DIR (`S.linkage.tsv`), and the scripts
pass it with `APOE_LINKAGE_TABLE`.

## Unseen panel genomes (fourth unseen set)

The panel also serves as truth (`truth/kgp_panel.tsv`, from `apoe-wgs-validate truth-vcf`; it agrees
with the HPRC and HGSVC3 assemblies on all shared genomes). It was called from the same reads at
full depth, so it is independent of the program and of the thinning, not of the sequencing. After
all other sets 1 615 of its genomes were unused, two of which could not be fetched (HG00619,
HG00620; no index at the source). They were split:

- `samples/panel_unseen_1.txt` (798 genomes, 399 mixtures) was measured with a first frozen model. Its
  mixtures gave seven certain wrong calls, which led to one more rule (ε2/ε4 from the two sites alone
  only without a sign of foreign DNA). It is development data since then.
- `samples/panel_unseen_2.txt` (815 genomes, 407 mixtures in `panel_unseen_2_pairs.tsv`) was measured once
  with the next frozen model: `results/unseen2/{30x,15x,10x,5x}.txt`, the mixtures
  `results/unseen2/mix_{05,10,20}.txt` (30x) and `mix_PCT_DEPTH.txt`, the promoter variants
  `promoter_*.txt` and the ε4 count `e4_*.txt`.

Afterwards two rules changed with the second set in view: the allele balance is stricter (Phred 18
instead of 25) when foreign DNA is more likely than not, and unequal shares of the two own
chromosomes are an objection. `results/unseen2_current/` is the current version on the same reads. No
genome of the panel is left that these two rules have not seen.

## Genomes of the Human Genome Diversity Project (fifth unseen set)

808 HGDP genomes (`samples/hgdp.txt`), sequenced at the Wellcome Sanger Institute (Bergström et al. 2020)
and in no way part of the 1000 Genomes panel, so the built-in tables are used as they are. Reads: the
region of `scripts/fetch_region.sh` from the 30x CRAMs in `sources/hgdp_30x_cram.tsv` (data reuse
statement of the collection: README_HGDP_datareuse_statement.md at the source, Fort Lauderdale
principles; the producers' genome-wide analysis is published). Truth: `truth/hgdp_panel.vcf.gz`, the
two sites and the three promoter variants from the phased HGDP and 1000 Genomes call set of gnomAD
(Koenig et al. 2024), `apoe-wgs-validate truth-vcf` and `truth-promoter`. The unphased gnomAD genotypes
agree at 1 613 of 1 616 sites, the other three are missing there. As for the panel, the truth was
called from the same reads at full depth.

`samples/hgdp_pairs.tsv` pairs the shuffled list (seed 20261224) into 404 mixtures with 5, 10 and 20 %
foreign reads; it was committed before the first run. What was looked at when:

1. The model with the variants around the window was frozen (`unseen-frozen-5`) and the 808 unmixed
   genomes were evaluated at 30x, 15x, 10x and 5x.
2. A mixture of the trio children (HG02800, 20 %) then turned out certain and wrong. Two rules
   followed from the development mixtures: no certain homozygous site against 30 % or more reads of the
   other allele, and heterozygous promoter variants are checked against a second person that the
   variants around the window show. Frozen again as `unseen-frozen-6`. No result of a HGDP mixture had
   been looked at.
3. The mixtures were evaluated once. Results of `unseen-frozen-5` that the two rules can touch were
   computed again with `unseen-frozen-6`; the others are the same by construction (checked on 200
   mixtures drawn at random: every genotype the same).

`results/hgdp/` holds the frozen version, `results/hgdp_before/` the version before (commit 539cb54,
without the variants around the window) on the same reads. Afterwards one objection was corrected:
unequal shares of two own chromosomes that carry the same allele made HG02602 and HGDP01313 uncertain at
30x. `results/hgdp_current/` is the current version, for which this set is not unseen any more.

## Reads

`scripts/fetch_region.sh` takes chr19:44 880 000-44 940 000 of each 1000 Genomes 30x GRCh38 CRAM
(`sources/1000g_30x_cram.tsv`) as a small CRAM. `scripts/downsample.sh` keeps a fixed random 45 %,
30 % and 15 % of the pairs (15x, 10x, 5x; seed 7, mates together). apoe-wgs reads the CRAMs
without reference FASTA.

## Number of ε4 alleles

apoe-wgs states the number of ε4 alleles on its own (field `e4`, columns `e4_count`, `e4_best`,
`e4_quality`). `apoe-wgs-validate e4 TRUTH.tsv SAMPLES.txt APOE BCF results/e4/NAME.txt` sets it
against the truth for every set of this page (30x, 15x, 10x, 5x, unseen, the simulated genomes
`sim_DEPTH_PHASE`, the mixed samples `mix_PCT` and `trio_mix_PCT`), next to the diplotype call of
the same results and to bcftools (the number of C alleles in its genotype at rs429358, as
called). `apoe-wgs-validate e4-reps truth/hprc.tsv results/calls/replicates.apoe.tsv.gz results/calls/replicates.bcftools.tsv.gz results/e4/replicates.txt`
does the same for the thinned copies. A first version in which
an rs7412 that does not look like one genome never touched the count gave one certain wrong
count at 20 % (NA18944, ε3/ε4 with reads of an ε2 carrier: most likely ε1/ε3, count 0); now it
makes the count uncertain when rs429358 shows C. The trio
members (1 277 at 30x) have no truth of their own: the count is certain and equal to the number
of ε4 in the diplotype for all 1 275 with a certain diplotype. With `APOE_E4COUNT=0` TSV, JSON
and details are byte-identical to the version before (checked on six thinned genomes).

## Thinned copies

To find calls that are certain but wrong, `scripts/replicates.sh` thins the 30x reads of each of
the 222 HPRC genomes 20 times (seeds 1 to 20) to about 15x, 10x, 5x and 3x (45 %, 30 %, 15 % and
10 % of the pairs): 17 760 copies. apoe-wgs and bcftools run on each.
`apoe-wgs-validate reps truth/hprc.tsv results/calls/replicates.apoe.tsv.gz results/calls/replicates.bcftools.tsv.gz results/replicates.txt`
counts right, wrong and uncertain per depth: the calls that apoe-wgs states, with quality at least 30, 40 and 50, bcftools as
called and with at least 8 and 10 reads at both sites, and names every wrong call. The copies of
one genome are not independent samples.

`apoe-wgs-validate calibration truth/hprc.tsv results/calls/replicates.apoe.tsv.gz results/calibration.txt`
asks whether the stated quality is true: every copy with reads at both sites counts with its most
likely diplotype, also when the program says uncertain, and per quality range the wrong
diplotypes are set against the number that the qualities state (sum of 10^(-Q/10)), with the 95 %
interval (Wilson) of the observed share.

## Simulated double heterozygotes

Only 4 of the 222 HPRC genomes are heterozygous at both sites and none carries e1. For this case
`scripts/simulate_phase.py` makes an e2/e4 and an e1/e3 genome from the reads of each of 140 e3/e3
genomes (`samples/sim_e3.txt`): every read pair is put on one of two chromosomes by a hash of its
name, and the bases at the sites are changed on that chromosome. Depth, base qualities and read
ends stay real. `scripts/simulate_set.sh` runs both tools at 30x and on one thinned copy at 15x,
10x and 5x; `apoe-wgs-validate eval truth/sim_phase.tsv samples/sim_e2e4.txt DIR/30x/a DIR/30x/b results/sim/30x_e2e4.txt`
(and so on) gives `results/sim/`.

## Mixed samples (contamination)

`scripts/mix_set.sh` replaces 2, 5, 10 and 20 % of the read pairs of each of the 222 HPRC genomes
by read pairs of another genome (`samples/mix_pairs.tsv`, a fixed random partner; 118 partners
have another diplotype) and runs both tools; the truth stays the diplotype of the first genome.
`apoe-wgs-validate collect` and `eval` as for the other sets give `results/mix/{02,05,10,20}.txt`.
`results/mix/PCT_DEPTH.txt` are the same mixes thinned to 15x, 10x and 5x (`DEPTHS="15x 10x 5x"`).
`results/mix/frozen-2_*.txt` is the version before the allele balance check, `balance_*.txt` the
version with it and before the mixture test over the window (the same as `APOE_MIXTURE=0`).
The two panel positions that the mixture test leaves out were chosen on the 111 development
genomes at 30x; the rule itself (3 fragments per allele, likelihood ratio from -1) was set with
all 222 mixed genomes in view, so these mixes are development data for it.

## Mixed trio children (third unseen set)

The mixes above are development data for the mixture test. `scripts/trio_mix_set.py samples/trios.tsv results/calls/trios-frozen-2.apoe.jsonl.gz samples/trio_mix_pairs.tsv truth/trio_children.tsv samples/trio_children.txt`
gives every child of the trio set the father of the next trio in the list as second genome (fixed
by the list, 248 of 428 pairs with different diplotypes) and takes as truth the certain diplotype
of the unmixed 30x genome of the child from the frozen trio run, which agrees with inheritance.
The version was frozen (tag `unseen-frozen-3`), `scripts/mix_set.sh` ran once, and `collect` and
`eval` gave `results/trio_mix/frozen-3_{02,05,10,20}.txt`. This set is used up now. `results/trio_mix/{02,05,10,20}.txt`
is the same set with the current version (bcftools results as in the frozen run).

## Trios (second unseen set)

The 1000 Genomes 30x data hold 602 parent-child trios. `samples/trios.tsv` lists the 428 trios in
which no member is in any other set or truth of this folder (1 277 genomes,
`sources/1000g_trios_cram.tsv`). Inheritance is the truth: a child has one haplotype from each
parent. This finds wrong calls without any other caller, but not all of them (a wrong call can
still fit the parents). The set was measured once with the frozen version (tag
`unseen-frozen-2`): `scripts/run_set.sh` on `samples/trio_members.txt`, `collect` into
`results/calls/trios`, then
`apoe-wgs-validate trios samples/trios.tsv results/calls/trios-frozen-2.apoe.jsonl.gz results/calls/trios-frozen-2.bcftools.tsv.gz results/trios-frozen-2.txt`.
`results/trios.txt` (`results/calls/trios.apoe.jsonl.gz`) is the same set with the current version;
the set is a check set since then.

## Simulated carriers of the rare variants

Real carriers exist for three of the variants only (Leu28Pro, Arg145Cys, ε7), so each variant is
also written into the reads of the 140 e3/e3 genomes (`scripts/simulate_rare.py`, one half of the
fragments chosen by a hash of the name, as above; for ε7, `SAMPLE_rs_e7`, both changes on the
same fragments; for the deletion Leu167del, `SAMPLE_rs515726148`, the read bases at
chr19:44908796-44908798 are taken out of these fragments with their qualities): 980 simulated
heterozygous carriers. `scripts/simulate_rare_set.sh`
runs apoe-wgs at 30x and on one thinned copy at 15x, 10x and 5x. The truth
(`scripts/sim_rare_truth.py samples/sim_e3.txt truth/hprc_rare.tsv truth/sim_rare.tsv samples/sim_rare.txt`)
holds the simulated variant and the variants the source genome really carries.
`apoe-wgs-validate rare truth/sim_rare.tsv samples/sim_rare.txt results/calls/sim_rare/30x.apoe.jsonl.gz results/sim_rare/30x.txt`
(and so on) gives `results/sim_rare/`. Every run also tests the other positions as
non-carrier sites. A carrier of ε7 counts once for each of its two changes.

## Baseline

bcftools 1.19 with the GRCh38 reference: `mpileup -f GRCh38.fa -T sites -a AD,DP | call -m -f GQ`
on the same CRAMs (`scripts/run_set.sh`). bcftools does not phase; a double heterozygote is read
as ε2/ε4, the usual convention.

## Other callers

No other program reports the APOE diplotype with a quality from whole-genome reads, so the
comparison is with general variant callers on the two sites, as a user without apoe-wgs would
run them: bcftools (above), GATK HaplotypeCaller 4.6.2.0 (`-ERC BP_RESOLUTION`, the two sites
with 300 bases padding, defaults otherwise; the genotype and GQ of the gVCF) and FreeBayes 1.3.10
(`--report-monomorphic --genotype-qualities`, 340 bases around the sites, defaults otherwise),
both with the GRCh38 reference on the same CRAMs (`scripts/other_callers.sh`; a genotype allele
other than the two bases of a site counts as no call). `apoe-wgs-validate pack` keeps their
calls as `results/calls/SET.{gatk,freebayes}.tsv.gz`, and
`apoe-wgs-validate callers truth/hprc.tsv samples/hprc.txt results/callers/30x.txt results/calls/30x.apoe.jsonl.gz bcftools=results/calls/30x.bcftools.tsv.gz gatk=results/calls/30x.gatk.tsv.gz freebayes=results/calls/30x.freebayes.tsv.gz`
(and so on) counts every caller as called and with a genotype quality of at least 20 and at
least 30 at both sites (bcftools gives no quality at a homozygous reference site). The callers do
not phase the two sites; a double heterozygote is read as ε2/ε4. `scripts/replicates_callers.sh`
runs FreeBayes on all 17 760 thinned copies and GATK on seeds 1 and 2 (1 776 copies; one JVM
start per copy), and `apoe-wgs-validate reps-callers truth/hprc.tsv results/replicates_callers.txt freebayes=results/calls/replicates.freebayes.tsv.gz gatk=results/calls/replicates.gatk.tsv.gz`
counts them per depth. The quality of FreeBayes at a site without the alternative allele does not
fall with the number of reads (160 with two reads), so its quality filter mostly acts on the
variant sites.

## Commands

| Command | What it does |
|---|---|
| `apoe-wgs-validate haplotypes PANEL.vcf.gz PEDIGREE.txt OUT.tsv [SAMPLE...]` | table of the known chromosomes, without the samples named and their families |
| `apoe-wgs-validate haplotypes-each PANEL.vcf.gz PEDIGREE.txt LIST.txt DIR` | one such table per genome or mixture |
| `apoe-wgs-validate surroundings PANEL.vcf.gz GRCh38.fa OUT.tsv` | common variants around the window |
| `apoe-wgs-validate linkage PANEL.vcf.gz PEDIGREE.txt OUT.tsv [SAMPLE...]` | which ε alleles these variants travel with |
| `apoe-wgs-validate linkage-each PANEL.vcf.gz PEDIGREE.txt LIST.txt DIR` | one such table per genome or mixture |
| `scripts/run_set.sh APOE_WGS SAMPLES INDIR SUFFIX OUT GRCh38.fa` | apoe-wgs and bcftools on every sample |
| `apoe-wgs-validate collect SAMPLES OUT/a OUT/b results/calls/NAME` | the results of a run as two gzip files |
| `scripts/replicates.sh APOE_WGS SAMPLE IN.cram OUT GRCh38.fa` | 80 thinned copies of one genome, both tools |
| `scripts/simulate_set.sh APOE_WGS SAMPLE IN.cram OUT GRCh38.fa` | simulated e2/e4 and e1/e3 genome of one e3/e3 genome, both tools |
| `scripts/mix_set.sh APOE_WGS SAMPLE OTHER INDIR OUT GRCh38.fa` | SAMPLE with 2, 5, 10 and 20 % read pairs of OTHER, both tools; with `PROMOTER=1` bcftools also at the three promoter variants (`results/calls/promoter/mix_*.bcftools.tsv.gz`) |
| `scripts/simulate_rare_set.sh APOE_WGS SAMPLE IN.cram OUT GRCh38.fa` | simulated carrier of each rare variant from one e3/e3 genome |
| `scripts/promoter_bcftools.sh SAMPLES INDIR SUFFIX OUT GRCh38.fa` | bcftools at the three promoter variants on every sample |
| `apoe-wgs-validate promoter truth/hprc_promoter.tsv samples/hprc.txt results/calls/30x.apoe.jsonl.gz results/calls/promoter/30x.bcftools.tsv.gz results/promoter/30x.txt` | promoter genotypes: right, wrong and uncertain for both tools |
| `apoe-wgs-validate promoter truth/kgp_panel_promoter.tsv samples/trio_children.txt results/calls/trio_mix/20.apoe.jsonl.gz - results/promoter/trio_mix_20.txt` | the same for the mixed trio children against the 1000 Genomes panel (apoe-wgs only; `samples/trio_members.txt` and `results/calls/trios.apoe.jsonl.gz` for the unmixed members) |
| `apoe-wgs-validate rare truth/hprc_rare.tsv samples/hprc.txt results/calls/30x.apoe.jsonl.gz results/rare_30x.txt` | rare variants: carriers found, uncertain, missed; non-carriers wrongly found |
| `apoe-wgs-validate eval truth/hprc.tsv samples/check.txt results/calls/30x.apoe.jsonl.gz results/calls/30x.bcftools.tsv.gz results/check.txt results/check_points.tsv` | right, wrong and uncertain for both tools, each site, each wrong call |

## Results

| File | Set |
|---|---|
| `results/dev.txt`, `results/check.txt` | 30x, development and check |
| `results/unseen-frozen-1.txt`, `results/unseen.txt` | unseen, frozen version and current version |
| `results/depth15.txt`, `depth10.txt`, `depth5.txt` | all 222 HPRC genomes thinned |
| `results/depth/{15x,10x,5x}_{dev,check}.txt` | the same per set, with one line per sample in `*_points.tsv` |
| `results/rare_panel.txt` | rare variants at 30x against the carriers of the 1000 Genomes panel (61 carriers in 1 587 genomes) |
| `results/callers/{30x,15x,10x,5x,unseen}.txt` | apoe-wgs, bcftools, GATK HaplotypeCaller and FreeBayes on the same reads |
| `results/replicates_callers.txt` | FreeBayes (17 760) and GATK HaplotypeCaller (1 776) on the thinned copies |
| `results/replicates.txt` | 20 thinned copies per genome at 15x, 10x, 5x and 3x |
| `results/e4/*.txt` | the number of ε4 alleles on every set and on the thinned copies (`replicates.txt`) |
| `results/promoter/*.txt` | the genotypes of the three promoter variants on the 222 HPRC genomes (30x and thinned, with bcftools), the mixed samples (with bcftools) and the thinned copies (`replicates.txt`); `trios.txt` and `trio_mix_*.txt`: the trio members and the mixed trio children against the 1000 Genomes panel |
| `results/calibration.txt` | the same copies: stated quality against observed wrong diplotypes |
| `results/experiments/prior_by_region.txt` | the same copies with haplotype frequencies per 1000 Genomes region (measured, not built in: one more certain wrong call at 5x) |
| `results/experiments/linked_both_directions.txt` | the same copies with the variant linked to rs7412 counted in both directions (measured, not built in: one more certain wrong call at 3x; the program uses it as an objection only) |
| `results/sim/{30x,15x,10x,5x}_{e2e4,e1e3}.txt` | simulated double heterozygotes |
| `results/mix/{02,05,10,20}.txt` | 222 genomes with 2 to 20 % reads of another genome (`frozen-2_*`, `balance_*`: earlier versions) |
| `results/unseen2/*.txt` | fourth unseen set: 815 genomes and 407 mixtures, frozen version, measured once |
| `results/unseen2_current/*.txt` | the same reads with the current version |
| `results/version-1.0.0/*.txt` | version 1.0.0 on the same reads as `results/unseen2` and `results/mix` (`promoter_*`: promoter variants) |
| `results/trio_mix/frozen-3_{02,05,10,20}.txt` | third unseen set: 428 trio children with 2 to 20 % reads of another father, frozen version, measured once |
| `results/trios-frozen-2.txt`, `results/trios.txt` | inheritance in 428 unseen trios: frozen version, measured once, and current version |
| `results/rare_{30x,15x,10x,5x}.txt` | rare variants on the 222 HPRC genomes, 30x and thinned |
| `results/sim_rare/{30x,15x,10x,5x}.txt` | simulated carriers of the rare variants |
| `results/calls/` | every result of both tools (apoe-wgs JSON lines, bcftools query lines) |

## GRCh37

`scripts/lift_grch37.py` moves reads of the GRCh38 window to their GRCh37 places (the window is
base-identical in both). Four genomes (HG00097, HG02717, HG00099, HG00126) give byte-identical
results as GRCh38 CRAM, GRCh37 BAM and GRCh37 CRAM with and without FASTA; the regression test
`tests/data/grch37.cram` does the same in CI. Low-coverage GRCh37 BAMs of phase 3 have almost no
reads at the GC-rich sites and are not used.
