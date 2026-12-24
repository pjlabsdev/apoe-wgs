# Output

## PREFIX.tsv

One header line and one line per sample: `sample`, `apoe` (diplotype such as `e3/e4`, or
`uncertain`), `apoe_best` (most likely diplotype), `apoe_quality`, `phase_by` (`reads`,
`population`, or NA when the phase is not needed), `phase_quality`, `phase_tt`, `phase_tc`,
`phase_cc`, `phase_ct` (fragments over both sites with these bases at rs429358 and rs7412), then
per site `rsID` (genotype such as `T/C`, or `uncertain`), `rsID_best`, `rsID_gq`, `rsID_depth`,
`rsID_ref`, `rsID_alt`, `rsID_other` (fragments with the reference, the alternative or another
base). The last column `rare_variants` is `none` when all rare variants are `not_found`;
otherwise a comma list with `rsID:GENOTYPE` (for example `rs769455:C/T`) for each one found and
`rsID:?` for each one that is `uncertain` or `not_covered`. With `APOE_RARE=0` the column is
absent. The last two columns `mixture_quality` and `mixture_fraction` (`NA` without a tested position with a rarer allele below 35 %) are those of `mixture` in the JSON; with `APOE_MIXTURE=0` they are missing. The last three columns `e4_count` (`0`, `1`, `2` or `uncertain`), `e4_best` and `e4_quality` are those of `e4` in the JSON; with `APOE_E4COUNT=0` they are missing. The last three columns `rs449647`, `rs769446` and `rs405509` are the genotypes of the promoter variants (or `uncertain`); with `APOE_PROMOTER=0` or `APOE_MIXTURE=0` they are missing.

## PREFIX.json (schema genome.apoe.v1)

| Field | Meaning |
|---|---|
| `schema`, `tool`, `version` | `genome.apoe.v1`, `apoe-wgs`, program version |
| `sample`, `input`, `assembly` | name from the prefix, input files, `GRCh38`, `GRCh37` or `none (FASTQ)` |
| `fragments_seen`, `reads_seen` | fragments and reads read from the input |
| `apoe` | `call`, `best`, `quality`, `alternative` (the other diplotype of a double heterozygote), `note_key` |
| `sites` | per site `id`, `pos_grch38`, `ref_base`, `alt_base`, `genotype`, `best`, `pl` (Phred likelihoods of ref/ref, ref/alt, alt/alt), `gq`, `depth`, `ref_count`, `alt_count`, `other_count`, `mate_conflicts`, `low_quality`, `mean_qual`; for a heterozygous best genotype also `balance` (Phred of the allele balance, see [method](method.md)) and, in a mixed sample, `mixture_lr` |
| `promoter` | the three promoter variants (rs449647, rs769446, rs405509): `id`, `name`, `pos_grch38`, `ref_base`, `alt_base`, `genotype` (or `uncertain`), `best`, `gq`, `reads_quality` (quality of that genotype from the reads alone), `pl` (Phred-scaled likelihoods of the three genotypes), `depth`, `ref_count`, `alt_count`, `other_count`, `by_haplotypes` (decided from the whole window); absent with `APOE_PROMOTER=0` or `APOE_MIXTURE=0` |
| `e4` | the number of ε4 alleles as a statement of its own: `count` (0, 1 or 2; `null` = uncertain), `best` (most likely number), `quality` (Phred of the probability that `best` is wrong), `probabilities` (of 0, 1 and 2 ε4 alleles), `note_key` (`certain`, `low_quality`, `site_not_one_genome`, `no_reads`); absent with `APOE_E4COUNT=0` (see [method](method.md)) |
| `linked` | the variant linked to rs7412: `pos_grch38`, `ref_count`, `alt_count` (fragments with G and with T), `objection` (log10 of the factor on ε3/ε3 and, nearly the same, on every other diplotype without ε2; 0 = none); absent with `APOE_LINKED=0` or `APOE_MIXTURE=0` |
| `mixture` | the mixture test over the known variants of the window: `quality` (Phred that the allele counts do not come from one diploid genome), `tested` (positions with at least 3 fragments of each allele), `fraction` (pooled share of the rarer allele, or null), `sites` (GRCh38 position, reference fragments, other fragments for every position with a second allele); absent with `APOE_MIXTURE=0` |
| `haplotypes` | only when the whole window was needed (see [method](method.md)): `best` and `quality` from all variants of the window, `sites_best` and `sites_quality` from the two sites alone, `foreign_probability` (probability of foreign DNA in the sample), `foreign_fraction` (its expected share), `uneven_probability` (probability that unequal shares of the two own chromosomes explain the reads instead), `decision` (`haplotypes`: taken from the window, `sites`: from the two sites, `uncertain`); absent with `APOE_HAPLOTYPES=0` |
| `surroundings` | only when the whole window was needed: `variants` (common variants around the window with at least two fragments), `fragments`, `fraction` (share of foreign DNA that explains them best) and `lr` (logarithm to base 10 of its likelihood ratio against one person; 0: one person explains them best); see [method](method.md#foreign-dna-around-the-window) |
| `rare_variants` | per rare variant `id`, `name` (as in the literature, numbering of the mature protein), `change` (HGVS on NM_000041.4), `pos_grch38`, `ref_base`, `alt_base` (for the deletion Leu167del the VCF-like pair `GCTC` and `G` at the base before the repeat), `status`, `best` (most likely genotype), `gq`, `pl`, `depth`, `ref_count`, `alt_count`, `other_count`; absent with `APOE_RARE=0` |
| `phase` | `tt`, `tc`, `cc`, `ct`, `other` (fragments over both sites), `read_lod` (log10 likelihood ratio of T-T/C-C against T-C/C-T), `quality`, `decided_by` |
| `fragments` | `fragments` on the window, `duplicates`, `kept` |
| `seconds` | run time |

`note_key` is one of `phase_not_needed`, `phase_from_reads`, `phase_from_reads_and_population`, `phase_from_population`, `no_reads`,
`low_genotype_quality`, `low_phase_quality`, `allele_imbalance`, `mixture`.

`status` of a rare variant is `found` (at least 2 fragments carry it and a genotype without it is
excluded at the quality threshold; `best` says heterozygous or homozygous), `not_found` (the reads
exclude a carrier at the same threshold), `uncertain` (too few reads for either) or `not_covered`
(no read).

## PREFIX.details.json (schema genome.apoe.details.v1)

The measurements behind the result, for the figures and the tab "Details" of the page. A file of
its own, so that `PREFIX.json` keeps its schema.

| Field | Meaning |
|---|---|
| `window` | `start`, `end` (GRCh38), `bin` (50 bases), `depth` (fragments per bin), `gene` (APOE from-to), `exons` (the four exons of NM_000041.4), `sites` |
| `qualities` | per base quality: fragments with the reference, the alternative and another base, per site |
| `reads` | `fragments`, `reads`, `anchored`, `aligned`, `too_long` |
| `fragments` | `fragments`, `duplicates`, `kept` |

## PREFIX.report.json and PREFIX.html

The report part (schema genome.report.v1) and the result page, both built from PREFIX.json; see
[report](report.md).
