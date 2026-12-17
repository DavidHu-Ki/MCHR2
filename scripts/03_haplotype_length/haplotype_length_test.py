#!/usr/bin/env python3
"""
Is an archaic haplotype too long to be ancestral retention?

Under neutral retention from the common ancestor of modern humans and the
archaic lineage, a shared segment has been broken by recombination for T
generations, so its expected genetic length is L = 1/T Morgans = 100/T cM.
Segment lengths are Gamma(shape=2, scale=L) distributed, and the probability
of observing a segment at least as long as x is the upper tail:

    P(X > x) = exp(-x/L) * (1 + x/L)

which is 1 - GammaCDF(x; k=2, rate=1/L), as in Huerta-Sanchez et al. 2014.

Genetic lengths are interpolated from a recombination map (deCODE,
Halldorsson et al. 2019).

Usage:
  python3 haplotype_length_test.py \\
      --map Miriam_MCHR2_Relate/sex_average_genetic_map_deCode2019_hg38_chr6.bed \\
      --generations 41000 \\
      --block Papuan_D:99881000-99929000 \\
      --block EAS_N:99851694-99964241 \\
      --block EAS_D:99843181-100049376
"""

import argparse
import bisect
import math
import sys


def load_map(path):
    """Return (positions, cumulative_cM) from a recombination map.

    Accepts a BED-like file (chrom, start, end, value) or a map with a
    header. Detects whether the value column is cumulative cM or a rate in
    cM/Mb and builds a cumulative map either way.
    """
    pos, val = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "chr\t", "Chr", "chrom")):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            try:
                p = int(f[1])
                v = float(f[-1])
            except ValueError:
                continue
            pos.append(p)
            val.append(v)
    if len(pos) < 2:
        sys.exit(f"Could not parse a usable map from {path}")

    monotonic = all(val[i] <= val[i + 1] for i in range(min(len(val), 2000) - 1))
    if monotonic and val[-1] > val[0]:
        return pos, val                      # already cumulative cM

    cum, total = [], 0.0                      # treat as cM/Mb rate
    for i, p in enumerate(pos):
        if i:
            total += val[i - 1] * (p - pos[i - 1]) / 1e6
        cum.append(total)
    return pos, cum


def cm_at(pos, cum, x):
    i = bisect.bisect_left(pos, x)
    if i == 0:
        return cum[0]
    if i >= len(pos):
        return cum[-1]
    p0, p1 = pos[i - 1], pos[i]
    c0, c1 = cum[i - 1], cum[i]
    if p1 == p0:
        return c0
    return c0 + (c1 - c0) * (x - p0) / (p1 - p0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--map", required=True)
    ap.add_argument("--generations", type=float, default=41000,
                    help="branch length in generations (default 41000)")
    ap.add_argument("--block", action="append", required=True,
                    metavar="NAME:START-END", help="repeatable")
    a = ap.parse_args()

    pos, cum = load_map(a.map)
    L = 100.0 / a.generations                 # expected length, cM
    print(f"map: {a.map}  ({len(pos):,} points, {cum[-1]:.2f} cM total)")
    print(f"branch length: {a.generations:,.0f} generations")
    print(f"expected segment length under retention: L = {L:.5f} cM\n")

    print(f"{'block':14}{'start':>12}{'end':>12}{'kb':>8}{'cM':>9}{'x/L':>8}{'P':>12}")
    print("-" * 75)
    for b in a.block:
        name, rng = b.split(":")
        s, e = (int(v) for v in rng.replace(",", "").split("-"))
        x = cm_at(pos, cum, e) - cm_at(pos, cum, s)
        if x <= 0:
            print(f"{name:14}{s:>12,}{e:>12,}{(e-s)/1000:>8.0f}"
                  f"{x:>9.4f}      map gives zero length")
            continue
        r = x / L
        p = math.exp(-r) * (1 + r)
        print(f"{name:14}{s:>12,}{e:>12,}{(e-s)/1000:>8.0f}"
              f"{x:>9.4f}{r:>8.1f}{p:>12.2e}")

    print("\nP is the probability of a segment this long or longer surviving")
    print("recombination since the common ancestor; small P argues for admixture.")


if __name__ == "__main__":
    main()
