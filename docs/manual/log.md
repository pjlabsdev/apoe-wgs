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
| `panel` | `kiv2_31mers`, `norm_31mers`, `snp_ref_31mers`, `allele_markers`, `removed_by_genome_filter` |
| `reads` | `read_pairs`, `reads`, `31mers` = `hit_kiv2` + `hit_norm` + `hit_snp_ref` + `hit_snp_alt` + `no_panel_hit`; `hit_allele_marker` (a marker can also be a KIV-2 31-mer); for BAM/CRAM a note with records, pairs and mates without partner |
| `copy_number` | `kiv2` |
| `genotypes` | `variants` = `called` + `uncertain` |
| `alleles` | `split` |
| `write` | `files` |

## Decisions

- `copy_number`, subject `KIV-2`: copies and interval, with the number of KIV-2 31-mers and how
  many have count 0, both depths, the blocks used and left out, and their spread.
- `genotype`, subject the rsID: the call and why (best fit with its quality, quality below
  `APOE_MIN_GQ`, or no 31-mer seen), with median counts and the three log-likelihoods.
- `alleles`, subject `KIV-2 alleles`: the split and its marker peaks, or why there is none.

## Following one subject

`--trace rs10455872,kiv2,alleles` (or `APOE_TRACE=...`) adds `trace` events: for a variant the count
of every reference and alternative 31-mer, for `kiv2` the depth of every 10-kb block, for
`alleles` the histogram of the marker fractions.
