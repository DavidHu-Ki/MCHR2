#!/usr/bin/env python3
# Usage: python3 skov_local.py S5_Dataset.txt CHR START END   (hg19 coordinates)
import sys, csv
from collections import defaultdict

f, chrom, rs, re_ = sys.argv[1], sys.argv[2].replace("chr", ""), int(sys.argv[3]), int(sys.argv[4])
is_pap = lambda r: "papua" in (r["pop"] + r["country"] + r["region"]).lower()

inds = defaultdict(set)                                   # outgroup -> all Papuan individuals
hits = defaultdict(lambda: defaultdict(set))              # (outgroup, cutoff, rule) -> individuals
rules = {
    "any_archaic":    lambda d, v, a: True,
    "Den>Vindija":    lambda d, v, a: d > v,              # assignment used in Skov et al. 2018
    "Den>Vin&Altai":  lambda d, v, a: d > max(v, a),
}
cutoffs = [0.5, 0.8, 0.9]

with open(f) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if not is_pap(r):
            continue
        og = r["outgroup"]
        inds[og].add(r["name"])
        if r["chrom"].replace("chr", "") != chrom:
            continue
        s, e = int(r["start"]), int(r["end"])
        if not (s < re_ and e > rs):                      # segment overlaps region
            continue
        p = float(r["MeanProb"])
        d, v, a = int(r["Shared_with_Denisova"]), int(r["Shared_with_Vindija"]), int(r["Shared_with_Altai"])
        for c in cutoffs:
            if p > c:
                for name, rule in rules.items():
                    if rule(d, v, a):
                        hits[og][(c, name)].add(r["name"])

print("outgroup\tcutoff\trule\tcarriers\tN_ind\tcarriers/2N\tcarriers/N")
for og in sorted(inds):
    N = len(inds[og])
    for c in cutoffs:
        for name in rules:
            k = len(hits[og][(c, name)])
            print(f"{og}\t{c}\t{name}\t{k}\t{N}\t{k/(2*N):.3f}\t{k/N:.3f}")
