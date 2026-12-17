#!/usr/bin/env python3
"""
Assign archaic genomes to the Neanderthal or Denisovan lineage empirically.

Sample names in the Denisova Cave series do not indicate lineage, so membership
is established by pairwise allele-sharing distance across the MCHR2 window
rather than assumed from the name.

Distance between two genomes is the mean absolute difference in alternate-allele
dosage over sites called in both, divided by two, so it runs 0 (identical) to
1 (opposite homozygotes everywhere).

Input: a TSV of archaic and ape genotypes in the window, one row per site:
    pos ref alt <genotype per genome...>
produced from the merged callset with:
    bcftools query -r <region> -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n' <vcf> > arch_window.tsv

Usage:
  python3 archaic_distances.py arch_window.tsv
"""

import sys

import numpy as np
import pandas as pd

COLS = ["pos", "ref", "alt",
        "Altai", "Vindija33.19", "Chagyrskaya8", "GoyetQ56_1", "Mez1",
        "Denisova", "Denisova17", "Denisova25",
        "panTro4", "panPan1.1", "gorGor3"]

ARCHAIC = ["Altai", "Vindija33.19", "Chagyrskaya8", "GoyetQ56_1", "Mez1",
           "Denisova", "Denisova17", "Denisova25"]

MIN_SHARED = 500          # minimum sites called in both genomes


def dosage(gt):
    """Genotype string -> alternate-allele dosage (0/1/2), NaN if missing."""
    if not isinstance(gt, str) or "." in gt:
        return np.nan
    return sum(int(a) for a in gt.replace("|", "/").split("/"))


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "arch_window.tsv"
    df = pd.read_csv(path, sep="\t", names=COLS)

    # .map on a DataFrame replaces applymap (deprecated in pandas 2.1)
    try:
        D = df[ARCHAIC].map(dosage)
    except AttributeError:                       # pandas < 2.1
        D = df[ARCHAIC].applymap(dosage)

    called = D.notna().sum()
    print(f"{len(df):,} sites in window\n")
    print("sites called per genome:")
    for g in ARCHAIC:
        print(f"  {g:16}{called[g]:>8,}  ({called[g]/len(df):.1%})")

    dist = pd.DataFrame(index=ARCHAIC, columns=ARCHAIC, dtype=float)
    for i, a in enumerate(ARCHAIC):
        for b in ARCHAIC[i:]:
            m = D[a].notna() & D[b].notna()
            d = (np.abs(D.loc[m, a] - D.loc[m, b]).mean() / 2
                 if m.sum() > MIN_SHARED else np.nan)
            dist.loc[a, b] = dist.loc[b, a] = d

    print("\npairwise allele-sharing distance:")
    print(dist.round(4).to_string())

    # Lineage summary. Mez1 is reported separately: it is equidistant from the
    # Neanderthals and the Neanderthal-Denisovan distance itself, with high
    # missingness, so it is excluded from the panel.
    nea = ["Altai", "Vindija33.19", "Chagyrskaya8", "GoyetQ56_1"]
    den = ["Denisova", "Denisova25"]

    def spread(xs, ys, same):
        v = [dist.loc[a, b] for a in xs for b in ys
             if a != b and not np.isnan(dist.loc[a, b])]
        return (min(v), max(v)) if v else (np.nan, np.nan)

    wn = spread(nea, nea, True)
    wd = spread(den, den, True)
    bt = spread(nea, den, False)
    print(f"\nwithin Neanderthal   {wn[0]:.4f} - {wn[1]:.4f}")
    print(f"within Denisovan     {wd[0]:.4f} - {wd[1]:.4f}")
    print(f"Neanderthal-Denisovan {bt[0]:.4f} - {bt[1]:.4f}")

    for odd in ["Mez1", "Denisova17"]:
        if odd in dist.index:
            to_n = [dist.loc[odd, x] for x in nea if not np.isnan(dist.loc[odd, x])]
            to_d = [dist.loc[odd, x] for x in den if not np.isnan(dist.loc[odd, x])]
            if to_n and to_d:
                print(f"{odd:12} to Neanderthals {min(to_n):.4f}-{max(to_n):.4f}, "
                      f"to Denisovans {min(to_d):.4f}-{max(to_d):.4f}, "
                      f"missing {1 - called[odd]/len(df):.0%}")

    dist.round(5).to_csv("archaic_distances.tsv", sep="\t")
    print("\nwrote archaic_distances.tsv")


if __name__ == "__main__":
    main()
