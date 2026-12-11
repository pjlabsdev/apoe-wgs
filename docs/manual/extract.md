# Extracting the input reads

    apoe-wgs extract INPUT.bam|INPUT.cram [REF.fa]

Writes the reads that apoe-wgs takes from a BAM or CRAM to standard output as FASTQ (pairs
interleaved, R1 then R2; mates without partner as single records), in the order the program sees
them: the APOE window of chromosome 19 (with `APOE_WINDOW_ONLY=0` also the unmapped reads), without secondary and supplementary
records, mates paired by name. The counts go to standard error.

Used to check that a CRAM decodes to the same reads with the [built-in reference](build-refpack.md)
as with its reference FASTA:

    apoe-wgs extract sample.cram GRCh38.fa | md5sum
    apoe-wgs extract sample.cram | md5sum
