# Report part and result page

Every run also writes, from `PREFIX.json` alone:

- `PREFIX.report.json` (schema `genome.report.v1`): the report part for the overall report of
  Genome. Head (tool, version, commit, sample, inputs, CRC32 of the result file), key findings with
  their certainty (`certain`, `partial`, `none`), result tables (diplotype, sites, phase), run
  quality with requirement and `ok`, meaning of the diplotype, method, validation numbers, limits
  and references. Texts are message keys; the messages in German and English (Fluent syntax) are in
  `messages`, so either language can be shown without a new run. `checksum` is the CRC32 of the
  part as compact JSON without that field.
- `PREFIX.html`: one self-contained page (fonts embedded, no network), light and dark, print on A4
  with page numbers. It shows everything in `PREFIX.json`, `PREFIX.details.json`, the report part
  and the decisions and parameters of `PREFIX.log.jsonl`. Two switches, German/English and the tabs
  "Result" and "Details", work without JavaScript (radio fields and CSS), also in the macOS preview;
  the script only remembers the language. The first language comes from `APOE_WGS_LANG` (`de` or
  `en`) or `LANG`.
  - Tab "Result": key findings; figures of the APOE gene with the read depth along the window and
    the two sites, of the reads per allele at each site and, for a double heterozygote, of the
    fragments over both sites; the tables of the report part, run quality, meaning, method,
    validation, limits, references.
  - Tab "Details": base qualities per allele, reads placed and fragments kept, the decisions of the
    program and the parameters of the run.

Both can be built again from an existing result, e.g. after an update of the program:

```
apoe-wgs report PREFIX.json [--text de|en]   # report part; --text prints it as plain text
apoe-wgs html PREFIX.json                    # page and report part
```

Run quality: at least 8 reads at each site (about 10x; below that the method is not validated),
both genotypes with quality at least 30 (`APOE_MIN_GQ`), at most 10 % of the reads with a third base at a site;
the duplicates removed are shown for information. Missing result file: AW-E021.
