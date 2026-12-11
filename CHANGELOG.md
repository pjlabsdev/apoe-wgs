# Changelog

## Unreleased

- Result page and workflow page: gold as text uses the design system's accent text colour (#7A5A16 light, #D4AE5C dark, at least 4.5:1); dark mode of the result page uses the design system tokens.
- Result page: the head cell "Input" breaks between file, assembly and reference first and never inside a word; a wrapped part is indented under its text (the same in all four PJ Labs tools).
- CRAM without reference FASTA: the GRCh38 and GRCh37 bases that apoe-wgs reads (the LPA window of chromosome 6 with 100 kb on each side) are built into the program (`data/refpack.bin.gz`, 229 KB, built with the new command `apoe-wgs build-refpack`), with the MD5 of the whole chromosome, so a CRAM is recognised by the `M5` tags of its header. noodles-cram 0.102.0 is bundled under `vendor/noodles-cram` with one change: a slice reaching into reference bases that are not built in is decoded without its MD5 check; every other slice is checked as before. A read that would need such bases stops the run with AW-E017 instead of counting wrong bases. Checked on two 1000 Genomes 30x CRAMs on GRCh38 (HG00438, HG00621, 80,239 and 85,689 records) and one GRCh37 CRAM (HG00096): the read pairs are byte-identical with and without FASTA (new command `apoe-wgs extract`, manual pages `build-refpack.md` and `extract.md`). The start file no longer asks for a reference for CRAM. `APOE_BUILTIN_REF=0` restores the old behaviour. With a FASTA nothing changes.
- Result page: the head cell "Input" reads `FILE · GRCh38 · reference: built in` (German `Referenz: eingebaut`), the same line as in the other tools; GRCh37 input shows `GRCh37, lifted to GRCh38`, a given reference FASTA is named instead of "built in", FASTQ shows the file names and the reference. The separate cell "Reference: GRCh38 LPA" is gone; its explanation is in the tooltip of the input cell, next to the checksums. Function figure: `PREFIX.tsv, .json` with a space, the box "Write" 10 units wider. The result files are unchanged.
- CRAM without reference FASTA: a substitution on a reference base that is not built in now decodes as unknown (byte 0) instead of a base from the N row of the substitution matrix, so the check for unknown bases also catches it (second change in `vendor/noodles-cram/PATCH.md`). Reads inside the built-in windows are unchanged.

- Update in the program itself: `apoe-wgs update` downloads the newest release of this system from GitHub and replaces the program files in its folder (`ref/` and the results stay); `apoe-wgs update --check` only looks (exit code 10 = newer release). At the start of a run in a terminal the program asks (3 s at most, `[y/N]`) and after the update runs the same command again with the new version; without a terminal nothing is asked and nothing goes to the network. `APOE_WGS_NO_UPDATE=1` switches the check off. Before, only the start file could update. Manual page `docs/manual/update.md`. The result files are unchanged.
- Author ORCID (0009-0001-3351-1179) in the head of the software report and in the footer of the result page, as in kir-wgs and hla-wgs. The report text is otherwise unchanged.
- Report figures, second pass: the lettering of the function figure (figure 1) is at least 6 pt in print (15 of 1260 units; before 11.5 and 13), with wider boxes and shorter lines so that every text stays inside its box; docs/ablauf.html has the same layout. Figure 4 (error by depth) shows the 95 % interval of the mean absolute error (1.96 standard errors over the 145 check samples) as a line on each bar; the per-sample values behind it are in validation/results/depth/{15x,10x,5x}_check_points.tsv, and the report build fails if their mean differs from the result table. No number changes.
- Report figures: the bar figure of the error by sequencing depth has an x axis with ticks and a title with unit, the y axis of figure 2 says what is plotted (KIV-2 copies, estimate from the reads), and the figures are numbered in the order of their first mention (error per sample is figure 3, lower depth figure 4). No number changes.
- Result page: the accent colour is the gold of the software report (#a88600; text accent #8a6e00, in the dark scheme #d7af00) instead of terracotta, as in all PJ Labs tools. The result files are unchanged.
- README: the depth table renders on GitHub (its separator row had five columns for six), current release, links to the report (PDF and HTML), the research page and the packages, author ORCID.
- Result page as in kir-wgs and hla-wgs: tabs "Result" and "Details"; new figures of the LPA gene
  with the depth per 10 kb block, of the reads per variant, of the allele markers with the split,
  and of the KIV-2 copies along the repeat unit; the details tab adds the block depths, the 31-mer
  counts per variant, the read and 31-mer hits, the decisions of the program and the parameters.
  The language switch and the tabs work without JavaScript (macOS preview); in 0.1.0 the language
  buttons did nothing there.
- Box plots where a figure shows a distribution: the depth per 10 kb block and the KIV-2 copies along
  the repeat unit on the result page (box 25-75 %, line median, whiskers to the furthest value within 1.5 x the interquartile range), and a new figure 3
  in the report with the error per sample of apoe-wgs and KILDA on the development, check and unseen
  sets. No number changes.
- Every table of the result page sets head and cells of a column the same way (numbers right).
- README: at 5x, 250 of 434 genotypes are uncertain (it said 435; one genotype has no truth).
- New file `PREFIX.details.json` (schema `genome.lpa.details.v1`) with these measurements.
  `PREFIX.json` (`genome.lpa.v1`) and `PREFIX.tsv` are unchanged, byte for byte.

- Comparison only with KILDA, the tool apoe-wgs replaces: `apoe-wgs-validate` has no `--g3` option any
  more, and the depth-window ratio is gone from the result tables, README, report and function
  figure. No apoe-wgs or KILDA number changes.
- DOI 10.5281/zenodo.24794404 (all versions) in README, CITATION.cff, report, result page and
  `PREFIX.report.json`.
- Tests: the test BAM gives stored bytes on macOS, Linux and Windows with 1 and 4 threads
  (`tests/cram.rs`); every manual link resolves and every command has a manual section
  (`tests/manual.rs`).

## 0.1.0 (2026-12-03)

First version. Measured against haplotype-resolved assemblies (HPRC release 2) on the reads of
the LPA window and the unmapped reads of 1000 Genomes 30x genomes; numbers from
`apoe-wgs-validate` (`validation/results`).

- Release workflow `.github/workflows/release.yml`: packages for macOS (arm64 + x86_64), Linux and
  Windows with the start files, attached to each published release under fixed names, as the start
  file's update check expects.
- Report `docs/paper/apoe-wgs-report.pdf` and `.html` in the repository, rebuilt by
  `apoe-wgs-validate paper`; CI rebuilds it and requires the same file, and also recomputes the
  unseen, GRCh37 and whole-genome tables.
- Test `tests/readme.rs`: the copy-number tables in the README must equal `validation/results`.
- Fixed: the method text of the result page and of `PREFIX.report.json` named 2741 KIV-2 31-mers;
  after the genome filter there are 2737 (the count did not change, only the text).
- Unseen set, measured once with the frozen version (tag `unseen-frozen-1`): 57 HGSVC3 samples,
  KIV-2 mean absolute error 0.75 copies (KILDA 3.75), interval covers
  56 of 57, genotypes 170 right and 0 wrong (`validation/results/unseen.txt`).

- KIV-2 copy number from 31-mers: 2 x mean count of the 2737 KIV-2 31-mers (six copies in GRCh38)
  / mean count of the single-copy LPA 31-mers. Check set (145 samples): mean absolute error 0.75
  copies, median error -0.05, 104 of 145 within 1 copy; KILDA 3.44 (5 within 1 copy, median
  -3.25).
- 95 % interval from the depth spread between 10-kb blocks of LPA: covers the truth in 143 of 145.
- Genotypes of rs10455872, rs3798220 and rs41272114 with a binomial model on the median 31-mer
  counts (APOE_MIN_GQ, default 20): all 434 known genotypes of the check set right; KILDA's carrier
  rule one error (rs41272114).
- 31-mers that also occur elsewhere in GRCh38 (with ALT, decoy and HLA contigs) are left out
  (APOE_GENOME_FILTER=0 keeps them). Whole genome HG00126 (all reads of the CRAM): 24.99 copies,
  truth 25; KILDA 22.79.
- KIV-2 copies per allele from 580 allele marker 31-mers of the development assemblies
  (APOE_ALLELES=0 turns it off; the output is then byte-identical to the version without it).
  Check set: 63 of 145 split, smaller allele mean absolute error 1.07 copies, 56 within 2.
- Input: two FASTQ files, one FASTQ (single-end, interleaved or standard input), BAM or CRAM
  (GRCh38 or GRCh37; LPA window and unmapped reads).
- `apoe-wgs-validate`: builds the truth from the assembly regions (`truth`) and measures apoe-wgs
  and KILDA against it.
- Run log `PREFIX.log.jsonl` / `.log.txt` (schema genome.log.v1) with every decision and its
  values, `--trace`, `apoe-wgs diag`, MCP server `apoe-wgs mcp`, manual under `docs/manual`.
- A BAM or CRAM without index ends at once with AW-E013 (before: six I/O retries over five
  minutes, then AW-E015).
- Report part `PREFIX.report.json` (schema genome.report.v1: findings with certainty, tables, chart
  as data, run quality, method, validation numbers from `validation/results`, limits, references,
  messages German and English) and the result page `PREFIX.html` (self-contained, German/English,
  light/dark, print with page numbers). Commands `apoe-wgs report` and `apoe-wgs html` build them
  again from a result; `APOE_WGS_LANG` sets the first language. PREFIX.tsv unchanged (3 samples).
- The effect note of rs41272114 in PREFIX.json cites Kyriakou et al. 2014 (the study of this splice
  variant) instead of Di Maio et al. 2020.
- Start files `start/apoe-wgs-start.command` (macOS, Linux) and `.bat`/`.ps1` (Windows): ask only for
  the input, show the progress from the run log, write to Downloads/apoe-wgs-<sample> and open the
  result page; update check at start (`APOE_WGS_NO_UPDATE=1` skips it).
- Function figure `docs/ablauf.html`: the schema as data (boxes, arrows from box to box); `tests/ablauf.rs`
  checks arrows, box texts, names against the code and every number against `validation/results`.
- Genotypes from one vote per read (`APOE_GT_READS`, default on; `0` restores the median 31-mer
  count): a read spans many 31-mers of a site, so the median undercounted the reads. Uncertain
  genotypes of the 145 check samples 15x 7 -> 2, 10x 72 -> 35, 5x 324 -> 250 of 435; still no
  wrong genotype at any depth; 30x unchanged (all right). `rsID_ref`/`rsID_alt` are now reads.
  With `APOE_GT_READS=0` the output is byte-identical to before (3 samples).
- Depth robustness (`validation/results/depth`, 145 check samples, same pairs for both tools):
  mean error apoe-wgs / KILDA 15x 0.87 / 3.42, 10x 0.95 / 3.50, 5x 1.15 / 3.57; interval covers
  144, 145, 145 of 145; no wrong apoe-wgs genotype. The report part now
  counts a single-copy depth from 4 (lowest 5x sample 3.96) as validated (before: 8).
- Fixed: a CRAM whose reads are all placed on a chromosome (no unplaced container in the
  .crai) stopped with AW-E014 at its end. CRAM and BAM of the same reads now give the same
  result (3 HPRC samples and the test file `tests/data/no_unplaced.cram`, byte-identical TSV).
- GRCh37 input checked on three 1000 Genomes low-coverage BAMs (`validation/results/grch37.txt`):
  KIV-2 mean error 0.89 copies, interval covers 3 of 3, no wrong genotype. The recognised
  reference (GRCh38 or GRCh37, from the chr6 length) is now a decision in the run log.
- FASTQ input in several threads: each file is read in a thread of its own and `threads` counting
  threads (4th argument for two FASTQ, default 4; one FASTQ uses 4) count the 31-mers; before,
  FASTQ ran in one thread. Result byte-identical for every thread number (223 samples, TSV
  identical to `validation/results`; test `reads::same_counts_for_every_thread_number`). Cloud,
  0.7 GB gzip FASTQ pair: 22.1 s -> 11.3 s. Mac M5, HG002 30x FASTQ pair: 655 s (1 thread) ->
  263 s (4 threads, median of 3), same 37.94 copies; KILDA with 4 threads 2873 s.
