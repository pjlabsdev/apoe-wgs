# Changelog

## Unreleased

First version.

- APOE from whole-genome short reads (FASTQ pair, one FASTQ, BAM or CRAM on GRCh38 or GRCh37):
  genotypes of rs429358 and rs7412 with quality, depth and reads per allele, the phase of the two
  sites from fragments over both, and the diplotype ε2/ε2 to ε4/ε4 (and ε1). Below quality 20 a
  genotype or diplotype is reported as uncertain with its best guess.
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
  15x/10x/5x: 222/219/183 right, 0 wrong, 0/3/39 uncertain; bcftools 1.19 on the same reads
  221/219/213 right, 1/3/9 wrong.
- Software report `docs/paper/apoe-wgs-report.pdf` and `.html` (4 pages), typeset with Typst by
  `apoe-wgs-validate paper` (feature `paper`) from `validation/results`; the CI rebuilds it and
  compares byte for byte.
- Result page `PREFIX.html` (German/English, tabs "Result" and "Details" without JavaScript,
  figures of the gene with depth, reads per allele, phase fragments and base qualities),
  `PREFIX.details.json` (`genome.apoe.details.v1`), report part `PREFIX.report.json`
  (`genome.report.v1`), run log (`genome.log.v1`, no read names or sequences), MCP server
  (`apoe-wgs mcp`), `apoe-wgs update`, error codes AW-E001 to AW-E099.
