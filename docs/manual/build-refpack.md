# Building the built-in CRAM reference

    apoe-wgs build-refpack OUT.bin.gz GENOME.fa...

A CRAM file stores most read bases as differences to the reference it was compressed against, so
decoding needs that reference at the place of each read. apoe-wgs reads only the APOE window of
chromosome 19 and the unmapped reads, so it carries exactly these reference bases inside the
program (`data/refpack.bin.gz`). A CRAM against GRCh38 or GRCh37 is then read without a reference
FASTA.

This command builds that file from the assemblies' FASTA files (each with its `.fai` index). The
shipped file was built from GRCh38 (`Homo_sapiens_assembly38.fasta`, the same chromosome 19 as
`GRCh38_full_analysis_set_plus_decoy_hla`, hs38DH and hs38d1) and GRCh37
(`Homo_sapiens_assembly19.fasta`, the same chromosome 19 as hs37d5 and hg19): the APOE window of each plus 100 kb on each side,
103 KB. The file also holds the length and the MD5 of the whole chromosome, so the chromosome of a
CRAM header is recognised by its `M5` tag (by name and length when the tag is missing), with and
without `chr`.

## How a CRAM is decoded without FASTA

- Every header contig is given in full length: the built-in bases where known, byte 0 elsewhere.
- The bundled noodles-cram (`vendor/noodles-cram`, one change, see its `PATCH.md`) checks the MD5
  of every slice that lies inside the known bases, as with a FASTA, and skips the check for slices
  that reach into the unknown part.
- A read whose decoded bases contain byte 0 used reference bases that are not built in. apoe-wgs
  then stops with [AW-E017](errors.md#aw-e017) instead of using wrong bases. So a run without
  FASTA gives the same reads as with the FASTA, or it stops.
- A CRAM against another reference also stops with AW-E017; give the reference FASTA as last
  argument then.

Checked: four 1000 Genomes 30x CRAMs (GRCh38) give byte-identical results with and without FASTA,
and the same reads moved to GRCh37 places (CRAM against GRCh37 chromosome 19) give the same
result as on GRCh38 (tests `bam_and_cram_give_the_same_result`, `tests/cram.rs`).
`APOE_BUILTIN_REF=0` restores the old behaviour (FASTA required).
