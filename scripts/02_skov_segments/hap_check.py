#!/usr/bin/env python3
"""
Does the Denisovan-like MCHR2 haplotype appear in East Asians?

Step 1. Define the haplotype from archaic + Papuan data, not from LD:
        sites in the region where the three HGDP Papuan carriers are all
        heterozygous AND the Denisovan carries the same non-reference allele.
Step 2. Count how many of those alleles each East Asian individual carries.
Step 3. Report the focal SNP genotype for any East Asian who carries the
        haplotype — if someone carries the haplotype but is 0/0 at
        chr6:100368868, that site is being miscalled rather than absent.

Usage:
  python3 hap_check.py --vcf merged.vcf.gz --eas-file Edits/eastasian.txt
"""

import argparse
import subprocess
import sys
from collections import Counter

CARRIERS = ["HGDP00545", "HGDP00546", "HGDP00556"]
DEN = "Denisova"
ARCHAIC_EXTRA = ["Denisova17", "Denisova25", "Vindija33.19", "Altai", "panTro4"]
FOCAL = 100368868


def gt(field):
    g = field.split(":")[0].replace("|", "/")
    a = [x for x in g.split("/") if x not in (".", "")]
    return a or None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--eas-file", required=True)
    ap.add_argument("--region", default="6:100300000-100450000")
    ap.add_argument("--sites-out", help="write the haplotype-defining sites to this TSV")
    ap.add_argument("--hg38-offset", type=int, default=-447876,
                    help="hg19->hg38 shift in this window (hg38 = hg19 + offset); verify before trusting")
    ap.add_argument("--min-frac", type=float, default=0.5,
                    help="fraction of haplotype sites an individual must carry to be called a carrier")
    a = ap.parse_args()

    eas = [l.strip() for l in open(a.eas_file) if l.strip()]
    keep = CARRIERS + [DEN] + ARCHAIC_EXTRA + eas

    import tempfile, os
    fh = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
    fh.write("\n".join(keep) + "\n")
    fh.close()

    cmd = ["bcftools", "view", "-m2", "-M2", "-v", "snps", "-r", a.region,
           "-S", fh.name, "--force-samples", a.vcf]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)

    col = None
    hap_sites = []          # (pos, alt_index_as_string)
    eas_counts = Counter()
    eas_present = []
    focal_gt = {}

    for line in proc.stdout:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            names = line.rstrip("\n").split("\t")[9:]
            col = {s: 9 + i for i, s in enumerate(names)}
            missing = [s for s in CARRIERS + [DEN] if s not in col]
            if missing:
                sys.exit(f"ERROR: samples not in VCF: {missing}")
            eas_present = [s for s in eas if s in col]
            print(f"{len(eas_present)} East Asian samples found in VCF\n")
            continue

        f = line.rstrip("\n").split("\t")
        pos = int(f[1])

        if pos == FOCAL:
            for s in CARRIERS + [DEN] + ARCHAIC_EXTRA:
                if s in col:
                    focal_gt[s] = f[col[s]].split(":")[0]

        cg = [gt(f[col[s]]) for s in CARRIERS]
        if any(g is None for g in cg):
            continue
        # all three Papuan carriers heterozygous for the same alt
        if not all(len(set(g)) == 2 and "0" in g for g in cg):
            continue
        alt = [x for x in cg[0] if x != "0"]
        if not alt or not all(alt[0] in g for g in cg):
            continue
        alt = alt[0]

        dg = gt(f[col[DEN]])
        if dg is None or alt not in dg:
            continue

        hap_sites.append((pos, alt))
        for s in eas_present:
            g = gt(f[col[s]])
            if g and alt in g:
                eas_counts[s] += 1
        if pos == FOCAL:
            focal_gt["_is_hap_site"] = True

    proc.stdout.close()
    proc.wait()
    os.unlink(fh.name)

    n = len(hap_sites)
    print(f"Haplotype defined by {n} sites in {a.region}")
    if n == 0:
        sys.exit("No sites met the definition — check sample names and region.")
    print(f"  span: chr6:{hap_sites[0][0]:,}-{hap_sites[-1][0]:,}")
    print(f"  focal SNP {FOCAL:,} included: {focal_gt.get('_is_hap_site', False)}\n")

    print("Genotypes at the focal SNP:")
    for s, g in focal_gt.items():
        if s != "_is_hap_site":
            print(f"  {s:16}{g}")

    thresh = max(1, int(a.min_frac * n))
    carriers = [(s, c) for s, c in eas_counts.items() if c >= thresh]
    carriers.sort(key=lambda x: -x[1])

    if a.sites_out:
        with open(a.sites_out, "w") as out:
            out.write("chrom\tpos_hg19\tpos_hg38\talt_index\n")
            for pos, alt in hap_sites:
                out.write(f"6\t{pos}\t{pos + a.hg38_offset}\t{alt}\n")
        print(f"\n{n} haplotype sites written to {a.sites_out}")

    print(f"\nEast Asians carrying >= {thresh} of {n} haplotype alleles: {len(carriers)}")
    for s, c in carriers[:40]:
        print(f"  {s:16}{c:4}/{n}  ({c/n:.0%})")

    print("\nDistribution of haplotype-allele counts across all East Asians:")
    dist = Counter()
    for s in eas_present:
        dist[eas_counts.get(s, 0) * 10 // max(n, 1)] += 1
    for b in sorted(dist):
        print(f"  {b*10:3}-{b*10+9:3}% of sites : {dist[b]} individuals")


if __name__ == "__main__":
    main()
