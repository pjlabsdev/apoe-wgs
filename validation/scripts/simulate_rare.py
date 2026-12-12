#!/usr/bin/env python3
"""simulate_rare.py IN.cram HG38.fa OUT_PREFIX

Heterozygous carriers of each rare APOE variant that apoe-wgs reports, from the reads of a real
genome. Every fragment is put on haplotype A or B by a hash of its name (both mates together);
on haplotype A the reference base at the variant is changed to the variant base, qualities
unchanged. One BAM per variant: OUT_PREFIX.<rs number>.bam, and OUT_PREFIX.rs_e7.bam for e7 (its
two changes, three bases apart, on the same fragments), and OUT_PREFIX.rs515726148.bam for the
deletion Leu167del: on haplotype A the read bases at chr19:44908796-44908798 (the second TCC of
the repeat) are taken out with their qualities, so the read is up to three bases shorter.

Depth, base qualities, read ends and errors stay those of the real genome. Needs pysam and
samtools (for the index).
"""
import sys, zlib, subprocess
import pysam

RARE = (("rs769452", ((44907853, "T", "C"),)), ("rs121918393", ((44908756, "C", "A"),)), ("rs769455", ((44908783, "C", "T"),)),
        ("rs199768005", ((44909057, "T", "A"),)), ("rs267606661", ((44909101, "C", "G"),)),
        ("rs_e7", ((44909080, "G", "A"), (44909083, "G", "A"))), ("rs515726148", ((44908796, "TCC", ""),)))


def main():
    src, fasta, out = sys.argv[1:4]
    for rs, changes in RARE:
        with pysam.AlignmentFile(src, reference_filename=fasta) as inp, pysam.AlignmentFile(f"{out}.{rs}.bam", "wb", template=inp) as o:
            for read in inp:
                for pos, ref, alt in changes:
                    if len(ref) > 1:
                        if not read.is_unmapped and read.query_sequence is not None and zlib.crc32(read.query_name.encode()) & 1 == 0:
                            gone = [qi for qi, ri in read.get_aligned_pairs(matches_only=True) if pos - 1 <= ri < pos - 1 + len(ref)]
                            if gone:
                                q = list(read.query_qualities)
                                s = read.query_sequence
                                keep = [i for i in range(len(s)) if i not in gone]
                                read.query_sequence = "".join(s[i] for i in keep)
                                read.query_qualities = [q[i] for i in keep]
                                read.cigartuples = [(0, len(keep))]
                        continue
                    if not read.is_unmapped and read.query_sequence is not None and zlib.crc32(read.query_name.encode()) & 1 == 0 \
                            and read.reference_start < pos <= read.reference_end:
                        for qi, ri in read.get_aligned_pairs(matches_only=True):
                            if ri == pos - 1:
                                if read.query_sequence[qi] == ref:
                                    q = read.query_qualities
                                    s = read.query_sequence
                                    read.query_sequence = s[:qi] + alt + s[qi + 1:]
                                    read.query_qualities = q
                                break
                o.write(read)
        subprocess.run(["samtools", "index", f"{out}.{rs}.bam"], check=True)


main()
