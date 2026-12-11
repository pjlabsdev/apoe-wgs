# Extracting the input reads

    apoe-wgs extract INPUT.bam|INPUT.cram [REF.fa]

Writes the read pairs that apoe-wgs takes from a BAM or CRAM to standard output as interleaved
FASTQ (R1, R2, R1, R2, ...), in the order the counting sees them: the LPA window of chromosome 6 and the unmapped reads, without secondary and supplementary records, mates paired by name.
The counts go to standard error.

Used to check that a CRAM decodes to the same reads with the [built-in reference](build-refpack.md)
as with its reference FASTA:

    apoe-wgs extract sample.cram GRCh38.fa | md5sum
    apoe-wgs extract sample.cram | md5sum
