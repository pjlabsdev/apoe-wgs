# apoe-wgs-validate

```
apoe-wgs-validate truth HAP.fa...
apoe-wgs-validate --truth TRUTH.tsv --samples LIST --lpa DIR [--kilda DIR] [--name NAME] [--points OUT.tsv]
```

`truth` reads the LPA region of assembly haplotypes and prints one truth line each: sample,
haplotype, ok, contig, length, N bases, median and most frequent count of the 2741 six-copy KIV-2
31-mers of GRCh38 (the KIV-2 copies), how many 31-mers have that count, and the base of each
variant between two exact 20-mer GRCh38 flanks (`?` when no flank pair is unique).

The second form compares apoe-wgs results (DIR/S.tsv), and optionally KILDA, with the truth: mean absolute error, median error, within 1 and 2 copies, largest
error, coverage of the 95 % interval, the allele split, and the genotypes (right, wrong,
uncertain; each wrong one listed). `validation/README.md` has the data and every command.
