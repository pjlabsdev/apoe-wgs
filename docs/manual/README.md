# apoe-wgs manual

apoe-wgs reads whole-genome sequencing reads and reports the LPA KIV-2 copy number, the copies of
each allele where they can be told apart, and the genotypes of rs10455872, rs3798220 and
rs41272114. Research use only.

| Page | Content |
|---|---|
| [run](run.md) | command line, inputs, threads, trace |
| [build-refpack](build-refpack.md) | the reference built in for CRAM (`apoe-wgs build-refpack`) |
| [extract](extract.md) | the read pairs taken from a BAM/CRAM as FASTQ (`apoe-wgs extract`) |
| [method](method.md) | how the numbers are computed |
| [output](output.md) | PREFIX.tsv and PREFIX.json (schema genome.lpa.v1) |
| [report](report.md) | PREFIX.report.json (genome.report.v1) and the page PREFIX.html |
| [log](log.md) | run log PREFIX.log.jsonl / .log.txt (schema genome.log.v1) |
| [mcp](mcp.md) | MCP server for agents (`apoe-wgs mcp`) |
| [diag](diag.md) | diagnostic package (`apoe-wgs diag`) |
| [update](update.md) | newer release from GitHub (`apoe-wgs update`) |
| [switches](switches.md) | environment variables |
| [errors](errors.md) | error codes |
| [validate](validate.md) | `apoe-wgs-validate`: truth and accuracy |
