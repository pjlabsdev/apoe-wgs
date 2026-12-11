# Running apoe-wgs

```
apoe-wgs R1.fq.gz R2.fq.gz OUTPREFIX [threads]
apoe-wgs READS.fq.gz OUTPREFIX          one FASTQ: single-end, interleaved, or - for standard input
apoe-wgs INPUT.bam OUTPREFIX [threads]
apoe-wgs INPUT.cram OUTPREFIX [threads] [REF.fa]
apoe-wgs --version
```

- FASTQ may be plain or gzip. Two files must hold the same pairs in the same order.
- BAM and CRAM need their index. Only the LPA window of chromosome 6 (GRCh38 or GRCh37, told by
  the chromosome length) and the unmapped reads are read, through the index.
- A CRAM against GRCh38 or GRCh37 is decoded with the reference window built into the program
  ([build-refpack](build-refpack.md)); `REF.fa` is needed only for a CRAM against another
  reference.
- `threads` (default 4) sets the BAM/CRAM decompression threads, or for FASTQ the threads that
  count the 31-mers (each FASTQ file is also read in a thread of its own; one FASTQ always uses 4).
  The result does not depend on it.
- `--trace SUBJECTS` (comma separated: `rs10455872`, `rs3798220`, `rs41272114`, `kiv2`, `alleles`)
  writes the details of these subjects to the run log ([log](log.md)).

Written files: `OUTPREFIX.tsv`, `OUTPREFIX.json` ([output](output.md)), `OUTPREFIX.log.jsonl` and
`OUTPREFIX.log.txt` ([log](log.md)). An error ends the run with a code ([errors](errors.md)).
