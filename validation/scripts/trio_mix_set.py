#!/usr/bin/env python3
"""trio_mix_set.py TRIOS.tsv TRIOS.apoe.jsonl.gz OUT_PAIRS.tsv OUT_TRUTH.tsv OUT_SAMPLES.txt

Third unseen set (mixed samples of genomes that no rule was set on): every child of the trio set
gets as second genome the father of the next trio in the list (the last child the first father),
so the pair is fixed and not chosen by its result. The truth is the certain diplotype of the
unmixed 30x genome of the child from the frozen trio run, which agrees with inheritance in all
trios; the two genotypes are written as in the other truth files (sample, rs429358, rs7412,
diplotype)."""
import sys, gzip, json
trios = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])][1:]
calls = {}
for l in gzip.open(sys.argv[2], "rt"):
    j = json.loads(l)
    calls[j["sample"]] = j
with open(sys.argv[3], "w") as pairs, open(sys.argv[4], "w") as truth, open(sys.argv[5], "w") as samples:
    for i, t in enumerate(trios):
        child, other = t[0], trios[(i + 1) % len(trios)][1]
        j = calls[child]
        if j["apoe"]["call"] == "uncertain":
            sys.exit(f"{child}: no certain call in the frozen run")
        g = [s["genotype"].replace("/", "") for s in j["sites"]]
        pairs.write(f"{child}\t{other}\n")
        truth.write(f"{child}\t{g[0]}\t{g[1]}\t{j['apoe']['call']}\n")
        samples.write(child + "\n")
