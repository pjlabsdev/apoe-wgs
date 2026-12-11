# Running apoe-wgs

```
apoe-wgs R1.fq.gz R2.fq.gz OUTPREFIX [threads]
apoe-wgs READS.fq.gz OUTPREFIX          one FASTQ: single-end, interleaved, or - for standard input
apoe-wgs INPUT.bam OUTPREFIX [threads]
apoe-wgs INPUT.cram OUTPREFIX [threads] [REF.fa]
apoe-wgs --version
```

- FASTQ may be plain or gzip. Two files must hold the same pairs in the same order. In an
  interleaved FASTQ two records in a row with the same name are a pair.
- BAM and CRAM need their index. Only the APOE window of chromosome 19 (GRCh38 or GRCh37, told by
  the chromosome length) and the unmapped reads are read, through the index.
- A CRAM against GRCh38 or GRCh37 is decoded with the reference window built into the program
  ([build-refpack](build-refpack.md)); `REF.fa` is needed only for a CRAM against another
  reference. With and without `REF.fa` the result is byte-identical.
- `threads` (default 4) sets the BAM/CRAM decompression threads, or for FASTQ the threads that
  place the reads (each FASTQ file is also read in a thread of its own; one FASTQ always uses 4).
  The result does not depend on it.
- `--trace SUBJECTS` (comma separated: `rs429358`, `rs7412`, `phase`, `reads`) writes the details
  of these subjects to the run log ([log](log.md)).

Written files: `OUTPREFIX.tsv`, `OUTPREFIX.json`, `OUTPREFIX.details.json` ([output](output.md)),
`OUTPREFIX.report.json` and `OUTPREFIX.html` ([report](report.md)), `OUTPREFIX.log.jsonl` and
`OUTPREFIX.log.txt` ([log](log.md)). An error ends the run with a code ([errors](errors.md)).
