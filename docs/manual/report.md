# Report part and result page

Every run also writes, from `PREFIX.json` alone:

- `PREFIX.report.json` (schema `genome.report.v1`): the report part for the overall report of
  Genome. Head (tool, version, commit, sample, inputs, CRC32 of the result file), key findings with
  their certainty (`certain`, `partial`, `none`), result tables (KIV-2 copy number, variants) and the
  interval chart as data, run quality with requirement and `ok`, method, validation numbers, limits
  and references. Texts are message keys; the messages in German and English (Fluent syntax) are in
  `messages`, so either language can be shown without a new run. `checksum` is the CRC32 of the
  part as compact JSON without that field.
- `PREFIX.html`: one self-contained page (fonts embedded, no network), light and dark, print on A4
  with page numbers. It shows everything in `PREFIX.json`, `PREFIX.details.json`, the report part
  and the decisions and parameters of `PREFIX.log.jsonl`. Two switches, German/English and the tabs
  "Result" and "Details", work without JavaScript (radio fields and CSS), also in the macOS preview;
  the script only remembers the language. The first language comes from `APOE_WGS_LANG` (`de` or
  `en`) or `LANG`.
  - Tab "Result": key findings; figures of the KIV-2 copies, of the LPA gene with the depth per
    10 kb block, of the reads per variant and, when the reads split the alleles, of the allele
    markers; the tables of the report part, run quality, method, validation, limits, references.
  - Tab "Details": KIV-2 copies along the repeat unit, the allele markers with the split, the depth
    of every 10 kb block, the 31-mer counts and reads per variant, reads and 31-mer hits, the
    decisions of the program and the parameters of the run.
  - A result of 0.1.0 (without `PREFIX.details.json` and log) gives the page without the tab
    "Details".

Both can be built again from an existing result, e.g. after an update of the program:

```
apoe-wgs report PREFIX.json [--text de|en]   # report part; --text prints it as plain text
apoe-wgs html PREFIX.json                    # page and report part
```

Run quality: single-copy depth at least 4 (31-mer depth, about 5x; below that the method is not validated),
depth variation between 10 kb blocks at most 0.10, every variant with quality at least 20.

The isoform of the smaller allele is KIV-2 copies plus 9 (KIV-1 and KIV-3 to KIV-10). An isoform of
at most 22 kringle IV counts as small (Kronenberg et al. 2022). Missing result file: AW-E021.
