# Run log

Every run writes a log next to its results:

- `PREFIX.log.jsonl`: one JSON object per line, schema `genome.log.v1`, for programs
- `PREFIX.log.txt`: the same events as readable lines, for people

Both are written line by line at once, so the log of an interrupted run is readable up to the
point where it stopped. The log names files without their folders and never holds read sequences,
base qualities or read names.

## Fields of every event

| Field | Meaning |
|---|---|
| `schema` | always `genome.log.v1` |
| `seq` | number of the event in the run, from 1 |
| `t` | seconds since the start of the run |
| `kind` | one of the kinds below |

## Kinds

| Kind | When | Further fields |
|---|---|---|
| `header` | first line, after the panel is built (`reference.built_seconds`) | `tool`, `version`, `commit`, `platform` (os, arch, cpus), `mode` (fastq pair, fastq single, bam/cram), `command`, `parameters` (threads, trace, min_gq, genome_filter, allele_split), `environment_set` (every `APOE_*` variable that is set), `defaults` (every switch with its default), `inputs` (name, `bytes`, `crc32`, `crc32_scope`), `reference` (the built-in panel and its sizes) |
| `begin` | a step starts | `step` |
| `end` | a step ends | `step`, `seconds`, `peak_mb` (peak memory so far; Linux only, else null), `counts` |
| `progress` | every 2 million read pairs | `step`, `done`, `total` (MB of the input files), `eta_s` |
| `decision` | the program decided something on its own | `step`, `subject`, `decision`, `reason`, `values` |
| `trace` | detail for subjects named with `--trace` | `subject`, `what`, `values` |
| `note` | a message | `step`, `text` |
| `warn` | something to look at (e.g. an I/O retry) | `step`, `text` |
| `error` | the run ends with an error | `code`, `message`, `what`, `cause`, `fix` ([error codes](errors.md)) |
| `end_run` | last line of a finished run | `ok`, `seconds`, `peak_mb`, `outputs` |

A run that ends without `end_run` was interrupted. A run that fails writes an `error` event as its
last line.

## Steps and their counts

| Step | Counts |
|---|---|
| `panel` | `anchor_31mers`, `repeated_in_window`, `removed_by_genome_filter` |
| `reads` | `fragments`, `reads` = placed on the window (`anchored`) + not anchored; `aligned` (alignment score reached), `too_long`, `fragments_on_window`; for BAM/CRAM a note with records, pairs and mates without partner |
| `genotypes` | `fragments` = `duplicates` + `kept`; the genotype of each site and the diplotype |
| `write` | `files` |

## Decisions

- `reads`, subject `reference`: the assembly of a BAM/CRAM (GRCh38 or GRCh37) and the window read,
  with the length of chromosome 19 in the header that decided it.
- `genotypes`, subject the rsID: the genotype and why (quality and the quality needed, the
  fragments with each base). The same for each rare variant, with the decision `found`,
  `not_found`, `uncertain` or `not_covered`. The same for each promoter variant, with its
  genotype or `uncertain` (absent with `APOE_PROMOTER=0`).
- `e4_count`, subject `APOE`: `0`, `1`, `2` or `uncertain`, with the reason (`certain`,
  `low_quality`, `site_not_one_genome`, `no_reads`), the most likely number, its quality and the
  three probabilities (absent with `APOE_E4COUNT=0`).
- `linked`, subject `chr19:44909976`: `objection` or `none`, with the fragments of both bases at
  the variant linked to rs7412 (absent with `APOE_LINKED=0`).
- `mixture`, subject `window`: `one_genome` or `mixed`, with the tested positions, the quality
  and the fraction of the rarer allele (absent with `APOE_MIXTURE=0`).
- `haplotypes`, subject `APOE`: `haplotypes`, `sites` or `uncertain`: whether the whole window or the
  two sites decide the diplotype, with both results and the probability of foreign DNA (only when
  the window was needed; absent with `APOE_HAPLOTYPES=0`).
- `surroundings`, subject `chr19:44880001-44940000`: `foreign_dna` or `one_person`: what the common
  variants around the window show, with their number, the fragments, the best share of foreign DNA
  and its likelihood ratio (only when the window was needed; absent with `APOE_SURROUNDINGS=0`). For a
  BAM or CRAM a step `surroundings` before it counts the records read there.
- `diplotype`, subject `APOE`: the diplotype and the reason (`phase_not_needed`,
  `phase_from_reads`, `phase_from_reads_and_population`, `phase_from_population`, `no_reads`, `low_genotype_quality`,
  `low_phase_quality`, `allele_imbalance`, `mixture`).

## Following one subject

`--trace rs429358,rs7412,phase,reads` (or `APOE_TRACE=...`) adds `trace` events: for a site its
full call (likelihoods, counts, qualities), for `phase` the fragments over both sites with the
likelihood ratio, for `reads` every fragment on the window, numbered in sorted order, with the place,
strand, score and edits of each mate and the base and quality it read at each site. Read names and
sequences are not written.
