#!/usr/bin/env python3
# Usage: python3 find_dups.py S5_Dataset.txt
import sys, csv, itertools
segs = {}
with open(sys.argv[1]) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["pop"] == "Papuans" and r["method"] == "HMM" and float(r["MeanProb"]) > 0.8:
            # round to 10 kb so near-identical boundaries match
            segs.setdefault(r["name"], set()).add((r["chrom"], int(r["start"]) // 10000, int(r["end"]) // 10000))
print(f"{len(segs)} Papuan individuals", file=sys.stderr)
for a, b in itertools.combinations(sorted(segs), 2):
    j = len(segs[a] & segs[b]) / len(segs[a] | segs[b])
    if j > 0.2:
        print(f"{a}\t{b}\t{j:.2f}")
