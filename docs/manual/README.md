# apoe-wgs manual

apoe-wgs reads whole-genome short reads (FASTQ, BAM or CRAM) and reports the genotypes of
rs429358 and rs7412 in APOE with their quality and read depth, the phase of the two sites, and the
APOE diplotype (ε2/ε2 to ε4/ε4). Research use only.

| Page | Content |
|---|---|
| [run](run.md) | command line, inputs, threads, trace |
| [build-refpack](build-refpack.md) | the reference built in for CRAM (`apoe-wgs build-refpack`) |
| [extract](extract.md) | the reads taken from a BAM/CRAM as FASTQ (`apoe-wgs extract`) |
| [method](method.md) | how the reads are placed and the genotypes, phase and diplotype computed |
| [output](output.md) | PREFIX.tsv, PREFIX.json (schema genome.apoe.v1) and PREFIX.details.json |
| [report](report.md) | PREFIX.report.json (genome.report.v1) and the page PREFIX.html |
| [log](log.md) | run log PREFIX.log.jsonl / .log.txt (schema genome.log.v1) |
| [mcp](mcp.md) | MCP server for agents (`apoe-wgs mcp`) |
| [diag](diag.md) | diagnostic package (`apoe-wgs diag`) |
| [update](update.md) | newer release from GitHub (`apoe-wgs update`) |
| [switches](switches.md) | environment variables |
| [errors](errors.md) | error codes |
| [validate](validate.md) | `apoe-wgs-validate`: truth and accuracy |
