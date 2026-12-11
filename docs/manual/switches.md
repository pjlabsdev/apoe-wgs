# Switches

| Variable | Default | Effect |
|---|---|---|
| `APOE_GENOME_FILTER` | on | `0` keeps the anchor 31-mers that also occur elsewhere in GRCh38 |
| `APOE_MIN_SCORE` | 30 | smallest alignment score of a read on the window |
| `APOE_FLANK` | 1 | aligned bases needed on each side of a site (`5`: the first version) |
| `APOE_MIN_BQ` | 13 | smallest base quality used at a site |
| `APOE_MIN_GQ` | 20 | genotype, phase and diplotype quality needed for a call |
| `APOE_DEDUP` | on | `0` keeps fragments with the same outer ends (duplicates) |
| `APOE_PRIOR` | on | `0`: genotype quality with a flat prior instead of Hardy-Weinberg with the population allele frequencies |
| `APOE_WGS_LANG` | from `LANG` | first language of the page PREFIX.html (`de` or `en`) |
| `APOE_WGS_NO_UPDATE` | off | `1`: neither the start file nor the program (`apoe-wgs update`, check at the start of a run in a terminal) looks for a new release |
| `APOE_TRACE` | none | subjects followed in the run log, as `--trace` |
| `APOE_BUILTIN_REF` | on | `0`: a CRAM needs its reference FASTA again; by default GRCh38 and GRCh37 decode with the [built-in reference](build-refpack.md), with the same reads or an error |
| `APOE_IO_RETRIES` | 6 | retries of a failed read of a BAM/CRAM (waits 5, 10, 20 ... s) |
| `APOE_TEST_IO_FAULT` | none | testing only: one I/O fault after N records |

The run log header lists every switch with its default and the ones that are set.
