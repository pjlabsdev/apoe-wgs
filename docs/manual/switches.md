# Switches

| Variable | Default | Effect |
|---|---|---|
| `APOE_GENOME_FILTER` | on | `0` keeps the panel 31-mers that also occur elsewhere in GRCh38 |
| `APOE_ALLELES` | on | `0` leaves out the split between the alleles; PREFIX.tsv and PREFIX.json are then byte-identical to the version without it |
| `APOE_GT_READS` | on | `0` takes the genotype from the median 31-mer counts at the site instead of one vote per read |
| `APOE_MIN_GQ` | 20 | genotype quality needed for a call |
| `APOE_WGS_LANG` | from `LANG` | first language of the page PREFIX.html (`de` or `en`) |
| `APOE_WGS_NO_UPDATE` | off | `1`: neither the start file nor the program (`apoe-wgs update`, check at the start of a run in a terminal) looks for a new release |
| `APOE_TRACE` | none | subjects followed in the run log, as `--trace` |
| `APOE_BUILTIN_REF` | on | `0`: a CRAM needs its reference FASTA again, as before; by default GRCh38 and GRCh37 decode with the [built-in reference](build-refpack.md), with the same reads or an error |
| `APOE_IO_RETRIES` | 6 | retries of a failed read of a BAM/CRAM (waits 5, 10, 20 ... s) |
| `APOE_TEST_IO_FAULT` | none | testing only: one I/O fault after N records |

The run log header lists every switch with its default and the ones that are set.
