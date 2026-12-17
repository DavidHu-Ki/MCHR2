#!/usr/bin/env python3
"""
Empirical rank of the MCHR2 window among chromosome 6 windows, as a function of
the minimum number of informative sites a window must have to enter the null.

D is a ratio of summed allele-frequency products, so its sampling variance grows
sharply as the number of informative sites falls. Windows with very few sites can
reach extreme D values by chance alone, inflating the tail of the null. Reporting
the rank across a range of thresholds shows whether the result depends on that
choice rather than resting on a single cutoff.

Usage: python3 matched_null.py windows.tsv
"""
import sys

rows = []
target = None
with open(sys.argv[1]) as fh:
    next(fh)
    for line in fh:
        st, en, d, n, abba, baba, is_m = line.split("\t")
        rows.append((int(st), float(d), int(n)))
        if int(is_m):
            target = (int(st), float(d), int(n))

if target is None:
    sys.exit("No window flagged as MCHR2 in this file.")

print(f"MCHR2 window: chr6:{target[0]:,}  D = {target[1]:+.4f}  n = {target[2]} sites\n")
print(f"{'min sites':>10} {'windows':>9} {'median D':>10} {'95th pct':>10} {'>= MCHR2':>9} {'emp. p':>8}")
print("-" * 62)

for thr in [20, 30, 40, 50, 60, 74, 90, 110]:
    sub = [d for _, d, n in rows if n >= thr]
    if len(sub) < 50:
        print(f"{thr:>10} {len(sub):>9}   (too few windows to rank against)")
        continue
    sub.sort()
    above = sum(1 for d in sub if d >= target[1])
    mark = "  <- MCHR2's own n" if thr == target[2] else ""
    print(f"{thr:>10} {len(sub):>9} {sub[len(sub)//2]:>+10.4f} "
          f"{sub[int(0.95*len(sub))]:>+10.4f} {above:>9} {above/len(sub):>8.4f}{mark}")

# Matched band: windows of comparable informativeness, +/- 50% of MCHR2's site count
lo, hi = int(target[2] * 0.5), int(target[2] * 1.5)
band = sorted(d for _, d, n in rows if lo <= n <= hi)
if len(band) >= 50:
    above = sum(1 for d in band if d >= target[1])
    print(f"\nMatched band n = {lo}-{hi}: {len(band)} windows, "
          f"{above} at or above MCHR2, empirical p = {above/len(band):.4f}")
