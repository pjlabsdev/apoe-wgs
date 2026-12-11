#!/usr/bin/env python3
"""simulate_phase.py IN.cram HG38.fa OUT_PREFIX

Double heterozygotes with known phase from the reads of an e3/e3 genome. Every fragment is put on
haplotype A or B by a hash of its name (both mates together). Then the base at rs429358 and
rs7412 is changed in the reads, only where a read shows the reference base, qualities unchanged:

  OUT_PREFIX.e2e4.bam   A: rs429358 T>C (e4)              B: rs7412 C>T (e2)
  OUT_PREFIX.e1e3.bam   A: rs429358 T>C and rs7412 C>T (e1)   B: unchanged (e3)

Depth, base qualities, read ends and errors stay those of the real genome; only the two alleles
and their phase are set. Needs pysam and samtools (for the index).
"""
import sys, zlib, subprocess
import pysam

SITES = ((44908684 - 1, "T", "C"), (44908822 - 1, "C", "T"))


def edit(read, which):
    if read.is_unmapped or read.query_sequence is None:
        return
    seq = list(read.query_sequence)
    qual = read.query_qualities
    changed = False
    for qi, ri in read.get_aligned_pairs(matches_only=True):
        for k, (pos, ref, alt) in enumerate(SITES):
            if ri == pos and k in which and seq[qi] == ref:
                seq[qi] = alt
                changed = True
    if changed:
        read.query_sequence = "".join(seq)
        read.query_qualities = qual


def main():
    src, fasta, out = sys.argv[1:4]
    for name, plan in (("e2e4", ({0}, {1})), ("e1e3", ({0, 1}, set()))):
        with pysam.AlignmentFile(src, reference_filename=fasta) as inp, pysam.AlignmentFile(f"{out}.{name}.bam", "wb", template=inp) as o:
            for read in inp:
                hap = zlib.crc32(read.query_name.encode()) & 1
                edit(read, plan[hap])
                o.write(read)
        subprocess.run(["samtools", "index", f"{out}.{name}.bam"], check=True)


main()
