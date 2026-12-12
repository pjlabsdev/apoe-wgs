#!/usr/bin/env python3
"""sim_rare_truth.py SAMPLES.txt HPRC_RARE.tsv OUT_TRUTH.tsv OUT_SAMPLES.txt

Truth of the simulated carriers of simulate_rare_set.sh: for every source genome and every rare
variant one line `SAMPLE_RS <tab> rs numbers` (RS = rs_e7 for the two changes of e7), the simulated variant plus the rare variants the
source genome really carries (HPRC_RARE.tsv of `apoe-wgs-validate truth-rare`).
"""
import sys

RARE = ("rs769452", "rs121918393", "rs769455", "rs199768005", "rs267606661", "rs_e7", "rs515726148")
E7 = ("rs140808909", "rs190853081")
real = {}
for line in open(sys.argv[2]):
    c = line.split()
    if len(c) == 2 and c[1] != "none":
        real[c[0]] = c[1].split(",")
with open(sys.argv[3], "w") as t, open(sys.argv[4], "w") as n:
    for rs in RARE:
        for s in open(sys.argv[1]).read().split():
            ids = [x for x in RARE[:5] + E7 + RARE[6:] if x == rs or (rs == "rs_e7" and x in E7) or x in real.get(s, [])]
            t.write(f"{s}_{rs}\t{','.join(ids)}\n")
            n.write(f"{s}_{rs}\n")
