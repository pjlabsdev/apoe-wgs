# Output

## PREFIX.tsv

One header line and one line per sample: `sample`, `kiv2_copies`, `kiv2_low95`, `kiv2_high95`,
`norm_depth`, `kiv2_smaller_allele`, `kiv2_larger_allele` (NA when the copies cannot be split; both
columns are missing with `APOE_ALLELES=0`), then per variant `rsID` (0/0, 0/1, 1/1 or uncertain),
`rsID_ref`, `rsID_alt` (reads whose 31-mers at the site are mostly reference or alternative;
with `APOE_GT_READS=0` the median 31-mer counts) and `rsID_gq` (quality).

## PREFIX.json (schema genome.lpa.v1)

| Field | Meaning |
|---|---|
| `schema`, `tool`, `version` | `genome.lpa.v1`, `apoe-wgs`, program version |
| `sample`, `input`, `read_pairs` | name from the prefix, input files, read pairs counted |
| `kiv2` | `kiv2` (diploid copies), `low`, `high` (95 %), `norm_depth`, `kiv2_depth`, `block_cv` |
| `kiv2_alleles` | `smaller`, `larger` (copies), `support` (markers in the weaker peak), or null |
| `variants` | per variant `id`, `pos_grch38`, `refb`, `alt`, `ref_depth`, `alt_depth`, `call`, `alt_alleles`, `quality`, `effect` |
| `seconds` | run time |

## PREFIX.details.json (schema genome.lpa.details.v1)

The measurements behind the result, for the figures and the tab "Details" of the page. A file of
its own, so that `PREFIX.json` keeps its schema.

| Field | Meaning |
|---|---|
| `map` | `window`, `lpa_gene`, `kiv2_block` (GRCh38 from-to), `kiv2_copies_grch38` (start of the six KIV-2 copies of GRCh38), `kiv2_unit` (bases) |
| `kiv2_profile` | `bin` (250 bases), `bins`: `start` in the repeat unit, `kmers`, `copies` (median of 2 x count / single-copy depth of its KIV-2 31-mers), `box` (lower whisker, 25 %, median, 75 %, upper whisker of them; a whisker ends at the furthest value within 1.5 x the interquartile range) |
| `blocks` | per 10 kb block of the single-copy 31-mers `start`, `end`, `kmers`, `depth` (mean count), `box` (the same of the counts), `used` (at least 2000 31-mers) |
| `alleles` | `on`, `markers`, `bin` (0.02), `histogram` (markers per fraction of the KIV-2 depth), `split_fraction`, `support` |
| `variants` | per variant `id`, `pos_grch38`, `reads_ref`, `reads_alt`, `kmers_ref`, `kmers_alt`, `median_ref`, `median_alt` |
| `reads` | `read_pairs`, `reads`, `kmers`, `hits` (KIV-2, single-copy, variant, marker 31-mers), `kiv2_31mers`, `kiv2_31mers_zero`, `norm_31mers` |

## PREFIX.report.json and PREFIX.html

The report part (schema genome.report.v1) and the result page, both built from PREFIX.json; see
[report](report.md).
