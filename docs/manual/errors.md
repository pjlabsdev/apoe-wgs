# Error codes

Every way a run of apoe-wgs can end with an error has a stable code. The message on the screen and the run log name the code; here is what it means and what to do.

## AW-E001

**Wrong command line.** Cause: too few arguments or an unknown option. What to do: run apoe-wgs without arguments to see the usage lines, or use the start file.

## AW-E010

**Input file not found.** Cause: a FASTQ, BAM, CRAM or reference path does not exist. What to do: check the path; paths with spaces must be quoted.

## AW-E011

**Input file empty.** Cause: a file of size 0, often an interrupted download or copy. What to do: copy or download the file again.

## AW-E012

**Input is a folder.** Cause: a folder was given where a file is expected. What to do: give the file inside the folder.

## AW-E013

**Index missing.** Cause: a BAM or CRAM file needs its index (.bai, .csi or .crai) next to it. What to do: create it with: samtools index FILE.

## AW-E014

**Input damaged.** Cause: the BAM or CRAM file is not valid or ends early (truncated download, failing disk). What to do: check the file with samtools quickcheck and copy it again.

## AW-E015

**Input not readable.** Cause: reading failed again after all retries (disconnected drive, network share gone). What to do: reconnect the drive or copy the input to a local disk; APOE_IO_RETRIES sets the number of retries.

## AW-E016

**FASTQ format error.** Cause: a record is malformed, or the two FASTQ files do not hold the same pairs in the same order. What to do: give the R1 and R2 files of the same run; check them with a FASTQ validator.

## AW-E017

**Reference needed for this CRAM.** Cause: the CRAM was compressed against a reference whose APOE part is not built into apoe-wgs (neither GRCh38 nor GRCh37), or a read needs reference bases outside the built-in window, or the given reference FASTA or its .fai is missing. What to do: give the reference FASTA the CRAM was made with as last argument and create its index with samtools faidx.

## AW-E018

**No reads at the APOE sites.** Cause: no read covers rs429358 or rs7412: wrong input, a targeted panel without APOE, long reads only, or a very low depth. What to do: give whole-genome short reads, or BAM/CRAM that contain chromosome 19 around APOE.

## AW-E019

**Unknown reference build.** Cause: the BAM/CRAM header has no chromosome 19 of GRCh38 or GRCh37 length. What to do: give reads aligned to GRCh38 or GRCh37, or FASTQ.

## AW-E020

**Results cannot be written.** Cause: the output folder does not exist or is read-only, or the disk is full. What to do: choose a writable folder with free space as OUTPREFIX.

## AW-E021

**Result file unreadable.** Cause: the JSON given to apoe-wgs html or diag is missing or not an apoe-wgs result. What to do: give the PREFIX.json written by a run.

## AW-E099

**Internal error.** Cause: a state the program does not expect (a bug). What to do: send the diagnostic package (apoe-wgs diag PREFIX) with a description to the issue tracker.
