# Switches

| Variable | Default | Effect |
|---|---|---|
| `APOE_GENOME_FILTER` | on | `0` keeps the anchor 31-mers that also occur elsewhere in GRCh38 |
| `APOE_MIN_SCORE` | 30 | smallest alignment score of a read on the window |
| `APOE_FLANK` | 1 | aligned bases needed on each side of a site (`5`: the first version) |
| `APOE_MIN_BQ` | 13 | smallest base quality used at a site |
| `APOE_MIN_GQ` | 30 | diplotype, genotype and phase quality needed for a call (an error of at most 0.1 %); 20 was the first value and is the default with `APOE_JOINT=0` |
| `APOE_DEDUP` | on | `0` keeps fragments with the same outer ends (duplicates) |
| `APOE_PRIOR` | on | `0`: genotype quality with a flat prior instead of Hardy-Weinberg with the population allele frequencies |
| `APOE_WGS_LANG` | from `LANG` | first language of the page PREFIX.html (`de` or `en`) |
| `APOE_WGS_NO_UPDATE` | off | `1`: neither the start file nor the program (`apoe-wgs update`, check at the start of a run in a terminal) looks for a new release |
| `APOE_TRACE` | none | subjects followed in the run log, as `--trace` |
| `APOE_JOINT` | on | `0`: the first model: each site called on its own, diplotype quality = the smallest of the two genotype qualities and the phase quality (see [method](method.md)) |
| `APOE_EXACT` | on | `0`: reads that equal the window outside the two sites also go through the full alignment, as before; the result is the same, only slower |
| `APOE_FAST_ALIGN` | on | `0`: the plain matrix loop of the alignment for every read that needs it, as before; the result is the same, only slower |
| `APOE_PAR_ALIGN` | on | `0`: the reads of a BAM or CRAM are aligned one after the other on one thread, as before; the result is the same for every number of threads |
| `APOE_SCREEN` | on | `0`: every read of a FASTQ is looked up in the tables of 31-mers, without the small bit table before them; the result is the same, only slower |
| `APOE_FAST_HEADER` | on | `0`: the text of a BAM header (thousands of contig lines in a whole-genome file) is parsed, as before; otherwise only the binary list of contigs behind it is read, which the index and the records refer to |
| `APOE_FAST_INDEX` | on | `0`: the whole index of a BAM is read and its blocks are unpacked ahead on several threads, as before; otherwise, when only the window is read, the `.bai` is reduced to the contig of the window without the chunks that begin behind it, and one thread reads the few blocks. The records are the same |
| `APOE_CRC_MIB` | 1 | `64`: the checksum of an input above 2 GiB in the log covers its first and last 64 MiB, as before; otherwise its first and last MiB (64 MiB each took longer than the rest of a run on a whole-genome BAM) |
| `APOE_WINDOW_ONLY` | on | `0`: a BAM/CRAM is also scanned for unplaced reads at the end of the file, as before (no anchored read among them on five 30x genomes; costs the time to read them) |
| `APOE_E4COUNT` | on | `0`: the number of ε4 alleles is not stated on its own (no field `e4`, no columns `e4_*`, no log decision `e4_count`), as before; also off with `APOE_JOINT=0` |
| `APOE_LINKED` | on | `0`: the variant linked to rs7412 does not object to a diplotype without ε2, as before (see [method](method.md)); also off with `APOE_MIXTURE=0` |
| `APOE_MIXTURE` | on | `0`: the known variants of the window are not read and a mixed sample is not looked for, as before (see [method](method.md)) |
| `APOE_BALANCE` | on | `0`: a heterozygous genotype is not checked for its allele balance, as before (see [method](method.md)) |
| `APOE_DEL167` | on | `0`: the deletion Leu167del (Leu149del) is not read and not reported; TSV, JSON and details are then as before |
| `APOE_E7` | on | `0`: the two changes of ε7 (Glu244Lys, Glu245Lys) are not reported; TSV, JSON and details are then as before |
| `APOE_HAPLOTYPES` | on | `0`: the diplotype, the number of ε4 alleles and the promoter variants are decided by their own positions only, without the known chromosomes of the whole window (see [method](method.md)); TSV, JSON and details are then as before; also off with `APOE_MIXTURE=0` |
| `APOE_HAPLOTYPE_TABLE` | built in | file with another table of known chromosomes (format of `data/haplotypes.tsv`), for the validation: a test genome must not be in its own table |
| `APOE_SURROUNDINGS` | on | `0`: the variants around the window are not read, and foreign DNA is modelled read by read instead of as one person (see [method](method.md#foreign-dna-around-the-window)) |
| `APOE_LINKAGE` | on | `0`: the variants around the window say only how much foreign DNA there is and nothing about the ε alleles, the diplotype is not computed a second time for likely foreign DNA, and qualities are rounded to the nearest instead of down (see [method](method.md#which-ε-alleles-travel-with-the-surroundings)); TSV and JSON are then as before; also off with `APOE_SURROUNDINGS=0` |
| `APOE_LINKAGE_TABLE` | built in | file with another table of what travels with the ε alleles (format of `data/linkage.tsv`), for the validation: a test genome must not be in its own table |
| `APOE_PROMOTER` | on | `0`: the three promoter variants (rs449647, rs769446, rs405509) are not reported (no field `promoter`, no columns, no log decisions), as before; also off with `APOE_MIXTURE=0` |
| `APOE_RARE` | on | `0`: the rare APOE variants (see [method](method.md)) are not read and not reported; all files are then as before |
| `APOE_BUILTIN_REF` | on | `0`: a CRAM needs its reference FASTA again; by default GRCh38 and GRCh37 decode with the [built-in reference](build-refpack.md), with the same reads or an error |
| `APOE_IO_RETRIES` | 6 | retries of a failed read of a BAM/CRAM (waits 5, 10, 20 ... s) |
| `APOE_TEST_IO_FAULT` | none | testing only: one I/O fault after N records |

The run log header lists every switch with its default and the ones that are set.
