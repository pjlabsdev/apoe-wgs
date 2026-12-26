# apoe-wgs-validate

The validation program builds the truth, compares apoe-wgs, bcftools and other callers with it and writes every
number of README, paper and pull requests (`validation/results`). The whole procedure is in
[validation/README.md](../../validation/README.md).

```
apoe-wgs-validate truth-vcf PHASED.vcf.gz OUT.tsv
apoe-wgs-validate truth-pileup DIR OUT.tsv
apoe-wgs-validate haplotypes PANEL.vcf.gz PEDIGREE.txt OUT.tsv [SAMPLE...]
apoe-wgs-validate haplotypes-each PANEL.vcf.gz PEDIGREE.txt SAMPLES.txt OUT_DIR
apoe-wgs-validate surroundings PANEL.vcf.gz GENOME.fa OUT.tsv
apoe-wgs-validate linkage PANEL.vcf.gz PEDIGREE.txt OUT.tsv [SAMPLE...]
apoe-wgs-validate linkage-each PANEL.vcf.gz PEDIGREE.txt SAMPLES.txt OUT_DIR
apoe-wgs-validate eval TRUTH.tsv SAMPLES.txt APOE BCF OUT.txt [POINTS.tsv]
apoe-wgs-validate collect SAMPLES.txt APOE_DIR BCF_DIR OUT_PREFIX
apoe-wgs-validate pack SAMPLES.txt DIR OUT.tsv.gz
apoe-wgs-validate callers TRUTH.tsv SAMPLES.txt OUT.txt APOE NAME=CALLS...
apoe-wgs-validate reps TRUTH.tsv APOE_REPS.tsv.gz BCF_REPS.tsv.gz OUT.txt
apoe-wgs-validate reps-callers TRUTH.tsv OUT.txt NAME=REPS.tsv.gz...
apoe-wgs-validate e4 TRUTH.tsv SAMPLES.txt APOE BCF OUT.txt
apoe-wgs-validate e4-reps TRUTH.tsv APOE_REPS.tsv.gz BCF_REPS.tsv.gz OUT.txt
apoe-wgs-validate calibration TRUTH.tsv APOE_REPS.tsv.gz OUT.txt
apoe-wgs-validate truth-rare PHASED.vcf.gz OUT.tsv
apoe-wgs-validate rare TRUTH.tsv SAMPLES.txt APOE OUT.txt
apoe-wgs-validate truth-promoter PHASED.vcf.gz OUT.tsv
apoe-wgs-validate promoter TRUTH.tsv SAMPLES.txt APOE BCF OUT.txt
apoe-wgs-validate promoter-reps TRUTH.tsv APOE_REPS.tsv.gz OUT.txt
apoe-wgs-validate trios TRIOS.tsv APOE BCF OUT.txt
apoe-wgs-validate outside GENOME.fa OUT.txt.gz
apoe-wgs-validate paper [OUT.pdf]          (build with --features paper)
```

- `truth-vcf`: truth from a phased assembly VCF (HPRC release 2): the bases of both haplotypes at
  rs429358 and rs7412 and the diplotype, one line per sample (`sample`, `TC`, `CC`, `e3/e4`).
  Samples with a missing allele are left out. The phased 1000 Genomes panel works as well; a VCF
  without a record at one of the sites is an error.
- `truth-pileup`: the same from the pileup of assembly contigs aligned to GRCh38 (HGSVC3; one file
  per sample and haplotype from `validation/scripts/hgsvc3_pileup.sh`). A haplotype needs exactly
  one contig base at each site.
- `haplotypes`: the different chromosomes of a phased panel at the known variants of the window, each
  with the number of ε1 to ε4 chromosomes that carry it, without the samples named and everybody
  in their families (`validation/sources/1000g_pedigree.txt`). Without samples it writes
  `data/haplotypes.tsv`, which is built into apoe-wgs.
- `haplotypes-each`: one such table per line of SAMPLES (`S` gives `S.tsv`, `S OTHER` gives `S+OTHER.tsv`),
  for `APOE_HAPLOTYPE_TABLE`: a test genome must not be in its own table.
- `surroundings`: `data/surroundings.tsv`, the common variants around the window (built into apoe-wgs).
  PANEL holds the phased 1000 Genomes panel in chr19:44880001-44940000, GENOME.fa GRCh38 with ALT,
  decoy and HLA contigs; per variant position, both bases, frequency, the 61 bases around it and
  which of its 31-mers occur nowhere else.
- `linkage`: `data/linkage.tsv`, how many ε1 to ε4 chromosomes carry the other base of each of these variants
  (first line `all`: all chromosomes of each kind), without the samples named and their families.
- `linkage-each`: one such table per line of SAMPLES (`S.linkage.tsv`, `S+OTHER.linkage.tsv`), for
  `APOE_LINKAGE_TABLE`.
- `eval`: apoe-wgs (a folder with `S.json`, or a collected `.apoe.jsonl.gz`) and bcftools (a folder
  with `S.txt` of `bcftools query`, or a collected `.bcftools.tsv.gz`) against the truth: diplotypes
  right, wrong and uncertain (with how many uncertain ones had the right best guess), double
  heterozygotes and how their phase was decided, each site, and every wrong call by name.
  `POINTS.tsv` gets one line per sample. bcftools does not phase; its double heterozygotes are read
  as ε2/ε4, the usual convention.
- `collect`: the results of one run as two gzip files for the repository; `seconds` is set to 0, so
  a rerun gives the same bytes.
- `pack`: the `S.txt` files of one other caller (lines of `bcftools query`: POS REF ALT GT GQ AD,
  from `validation/scripts/other_callers.sh`) as one gzip file.
- `callers`: apoe-wgs and any number of general variant callers against the same truth. A caller
  counts as called (a missing genotype is no call) and, when it gives a genotype quality at every
  site, with at least 20 and at least 30 at both sites. Double heterozygotes are read as ε2/ε4.
- `reps-callers`: the same for the thinned copies (`validation/scripts/replicates_callers.sh`),
  per depth, also with at least 10 reads at both sites.
- `reps`: thinned copies of the same genomes (`validation/scripts/replicates.sh`; lines `sample`,
  `fraction`, `seed`, then the columns of `PREFIX.tsv`, or of `bcftools query`). Per depth: right,
  wrong and uncertain for the calls that apoe-wgs states with quality 30, 40 or 50 and more, and for bcftools as
  called and when both sites need at least 8 or 10 reads; every wrong call by name.
- `e4`: the number of ε4 alleles (field `e4`) of one set against the truth, next to the diplotype
  call of the same results and to bcftools (C alleles in its genotype at rs429358, as called);
  arguments as for `eval`.
- `e4-reps`: the same for the thinned copies (columns `e4_count`, `e4_best`, `e4_quality` at the
  end of each line), per depth; arguments as for `reps`.
- `calibration`: is the stated quality true? Every thinned copy with reads at both sites counts
  with its most likely diplotype (also when the program says uncertain). Per quality range (0-9,
  10-19, 20-29, 30-39, 40-49, 50+): copies, wrong diplotypes, the observed share with its 95 %
  interval (Wilson), the share the qualities state (mean of 10^(-Q/10)) and the number of wrong
  diplotypes this predicts.
- `truth-rare`: the carriers of the rare variants from the same phased assembly VCF or from a phased panel VCF (1000 Genomes), one line
  per sample (`sample`, comma list of rsIDs or `none`).
- `rare`: the rare variants of apoe-wgs against that truth. Per variant and in total: carriers
  `found`, `uncertain` and `missed` (reported as not found), sites of non-carriers `not_found`,
  uncertain and `wrongly_found`; every miss and every wrong finding by name.
- `truth-promoter`: the genotypes at the three promoter variants from the same phased assembly
  VCF, one line per sample (`sample` and the number of alternative alleles at rs449647, rs769446
  and rs405509, `NA` where an allele is missing).
  It also reads the three records of the phased 1000 Genomes panel
  (`truth/kgp_panel_promoter.vcf.gz`), the truth for the trio members and the mixed trio children.
- `promoter`: the promoter genotypes of apoe-wgs (field `promoter`) and of bcftools (its query
  lines at the three positions, `scripts/promoter_bcftools.sh`) against that truth. Per variant
  and in total: right, wrong and uncertain (bcftools: no call); every wrong genotype by name. `-` as BCF:
  apoe-wgs only.
- `promoter-reps`: the same for apoe-wgs on the thinned copies (columns `rs449647`, `rs769446`,
  `rs405509`), per depth.
- `trios`: inheritance in parent-child trios (lines `child`, `father`, `mother`), a truth that
  needs no other caller. A trio is complete when all three diplotypes are certain and consistent
  when the child can have one haplotype from each parent; `informative` leaves out families in
  which every allele is ε3. The same per site, and for bcftools (double heterozygotes read as
  ε2/ε4). Rare variants: a variant found in a child must not be `not_found` in both parents, and
  a homozygous parent must not have a child `not_found`. Promoter variants (when the results
  carry them): the genotypes per variant as at the two sites. Every inconsistent trio by name.
- `outside`: the window positions whose 31-mer occurs elsewhere in the genome
  (`data/grch38_outside_offsets.txt.gz`).
- `paper`: the report `docs/paper/apoe-wgs-report.pdf` from `validation/results`.
