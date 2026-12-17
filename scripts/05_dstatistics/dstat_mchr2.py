#!/usr/bin/env python3
"""
D-statistic for MCHR2, recomputed from the merged chr6 VCF.

Quartet, in the conventional orientation for a claim of introgression into Papuans:

    D(Yoruba, Papuan; Denisovan, Chimpanzee)

    ABBA = Papuan and Denisovan share the derived allele   -> supports Papuan introgression
    BABA = Yoruba  and Denisovan share the derived allele
    D    = (ABBA - BABA) / (ABBA + BABA)

    POSITIVE D  =  excess Papuan-Denisovan allele sharing.

Note this is the reverse of the ordering written in the submitted manuscript,
D(Papuan, African; Denisovan, Chimpanzee), under which a positive D would mean
excess AFRICAN-Denisovan sharing.

ABBA/BABA are computed as sums of allele-frequency products (the standard
estimator, as in ADMIXTOOLS), so they are not integers.

Two results are reported:
  1. chr6-wide D, with a block jackknife Z over 5 Mb blocks.  <- has a valid Z
  2. D restricted to the MCHR2 locus.                          <- NO valid Z; the
     sites are in near-complete linkage and are not independent observations.

Usage:
    python3 dstat_mchr2.py --vcf merged_var_nosing_sites_arch_apes_hgdp_g1000_chr6.vcf.gz
    python3 dstat_mchr2.py --vcf FILE --dry-run        # just show matched samples
"""

import argparse
import re
import subprocess
import sys

# ----------------------------------------------------------------------------
# Sample selection. Each is a regex matched against the VCF sample names.
# Run with --dry-run first and check the matched sample lists are what you want.
# ----------------------------------------------------------------------------
DEFAULTS = {
    # Yoruba: 1000 Genomes YRI. If the VCF carries no population labels in the
    # sample names, pass --afr-file with one sample ID per line instead.
    "afr": r"^(NA18|NA19)\d{3}$",
    # HGDP Papuans (Papuan Highlands / Papuan Sepik).
    "pap": r"^HGDP005[2-6]\d(\.\w+)?$",
    "den": r"[Dd]enisova",
    "chimp": r"[Cc]himp|panTro|pan_trog",
}

# hg19 by default: rs201718043 is at chr6:100,368,868 (hg19) / 99,920,992 (hg38).
# The manuscript window is 99,865,300-99,960,000 in hg38, i.e. -55,692/+39,008
# around the variant; the same span around the hg19 position is used here.
LOCUS = ("6", 100_313_176, 100_407_876)
BLOCK = 5_000_000                       # jackknife block size, bp


def vcf_samples(vcf):
    out = subprocess.run(["bcftools", "query", "-l", vcf],
                         capture_output=True, text=True, check=True)
    return out.stdout.split()


def pick(samples, pattern, from_file=None):
    if from_file:
        wanted = {l.strip() for l in open(from_file) if l.strip()}
        return [s for s in samples if s in wanted]
    rx = re.compile(pattern)
    return [s for s in samples if rx.search(s)]


def derived_freq(fields, idx, anc):
    """Frequency of the non-ancestral allele across the given sample columns."""
    n = d = 0
    for i in idx:
        gt = fields[i].split(":")[0].replace("|", "/")
        for a in gt.split("/"):
            if a in (".", ""):
                continue
            n += 1
            if a != anc:
                d += 1
    return (d / n, n) if n else (None, 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--afr-regex", default=DEFAULTS["afr"])
    ap.add_argument("--pap-regex", default=DEFAULTS["pap"])
    ap.add_argument("--den-regex", default=DEFAULTS["den"])
    ap.add_argument("--chimp-regex", default=DEFAULTS["chimp"])
    ap.add_argument("--afr-file", help="file of African sample IDs, one per line")
    ap.add_argument("--pap-file", help="file of Papuan sample IDs, one per line")
    ap.add_argument("--locus", help="MCHR2 window as CHR:START-END, overrides the hg19 default")
    ap.add_argument("--regions", help="limit to a region, e.g. 6:99000000-101000000")
    ap.add_argument("--scan", action="store_true",
                    help="build an empirical null: D in every window across the scanned region, "
                         "and the percentile rank of the MCHR2 window")
    ap.add_argument("--window", type=int, default=95_000, help="scan window size in bp")
    ap.add_argument("--min-sites", type=int, default=20, help="minimum usable sites for a window to count")
    ap.add_argument("--scan-out", help="write per-window start/D/n to this TSV")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    global LOCUS
    if a.locus:
        c, rng = a.locus.split(":"); lo, hi = rng.replace(",", "").split("-")
        LOCUS = (c, int(lo), int(hi))

    samples = vcf_samples(a.vcf)
    groups = {
        "Yoruba":    pick(samples, a.afr_regex, a.afr_file),
        "Papuan":    pick(samples, a.pap_regex, a.pap_file),
        "Denisovan": pick(samples, a.den_regex),
        "Chimp":     pick(samples, a.chimp_regex),
    }

    print(f"{len(samples)} samples in VCF\n")
    for k, v in groups.items():
        print(f"{k:10} n={len(v):4}  {', '.join(v[:12])}{' ...' if len(v) > 12 else ''}")
    print()

    for k, v in groups.items():
        if not v:
            sys.exit(f"ERROR: no samples matched for {k}. Adjust the regex or pass a file.")
    if len(groups["Chimp"]) != 1:
        print(f"WARNING: {len(groups['Chimp'])} chimp samples matched; using the first.\n")

    if a.dry_run:
        return

    # Subset to only the samples we need, so bcftools does the heavy lifting.
    import tempfile, os
    keep = groups["Yoruba"] + groups["Papuan"] + groups["Denisovan"] + groups["Chimp"][:1]
    fh = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
    fh.write("\n".join(keep) + "\n")
    fh.close()

    cmd = ["bcftools", "view", "-m2", "-M2", "-v", "snps", "-S", fh.name, "--force-samples"]
    if a.regions:
        cmd += ["-r", a.regions]
    cmd.append(a.vcf)

    blocks = {}
    locus = [0.0, 0.0]
    locus_sites = 0
    used = 0
    idx = None
    seen = drop_chimp = drop_miss = drop_depth = drop_zero = 0
    wins = {}   # window start -> [abba, baba, nsites]

    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)

    for line in proc.stdout:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            # Column order after subsetting, read from the actual output header.
            out_samples = line.rstrip("\n").split("\t")[9:]
            col = {s: 9 + i for i, s in enumerate(out_samples)}
            idx = {k: [col[s] for s in v if s in col] for k, v in groups.items()}
            chimp_i = idx["Chimp"][0]
            print(f"streaming {len(out_samples)} subset samples\n")
            continue
        f = line.rstrip("\n").split("\t")
        pos = int(f[1])
        seen += 1

        # Ancestral allele from the chimp genotype; require it homozygous and called.
        cgt = f[chimp_i].split(":")[0].replace("|", "/").split("/")
        cgt = [g for g in cgt if g not in (".", "")]
        if not cgt or len(set(cgt)) != 1:
            drop_chimp += 1
            continue
        anc = cgt[0]

        p1, n1 = derived_freq(f, idx["Yoruba"], anc)
        p2, n2 = derived_freq(f, idx["Papuan"], anc)
        p3, n3 = derived_freq(f, idx["Denisovan"], anc)
        if p1 is None or p2 is None or p3 is None:
            drop_miss += 1
            continue
        if n1 < 20 or n2 < 4 or n3 < 2:      # minimum called alleles per group
            drop_depth += 1
            continue

        abba = (1 - p1) * p2 * p3            # Papuan + Denisovan derived
        baba = p1 * (1 - p2) * p3            # Yoruba + Denisovan derived
        if abba == 0 and baba == 0:
            drop_zero += 1
            continue
        used += 1

        b = blocks.setdefault(pos // BLOCK, [0.0, 0.0])
        b[0] += abba
        b[1] += baba

        w = wins.setdefault(pos // a.window, [0.0, 0.0, 0])
        w[0] += abba
        w[1] += baba
        w[2] += 1

        if LOCUS[1] <= pos <= LOCUS[2]:
            locus[0] += abba
            locus[1] += baba
            locus_sites += 1

    proc.stdout.close()
    proc.wait()
    os.unlink(fh.name)

    A = sum(b[0] for b in blocks.values())
    B = sum(b[1] for b in blocks.values())
    D = (A - B) / (A + B)

    # Weighted block jackknife: drop one block at a time.
    est = []
    for k in blocks:
        a_ = A - blocks[k][0]
        b_ = B - blocks[k][1]
        if a_ + b_ > 0:
            est.append((a_ - b_) / (a_ + b_))
    n = len(est)
    mean = sum(est) / n
    var = (n - 1) / n * sum((e - mean) ** 2 for e in est)
    se = var ** 0.5
    Z = D / se if se else float("nan")

    print(f"\nrecords {seen:,} | dropped: chimp {drop_chimp:,}, missing {drop_miss:,}, low-depth {drop_depth:,}, uninformative {drop_zero:,} | used {used:,}\n")
    print("=" * 62)
    print("D(Yoruba, Papuan; Denisovan, Chimpanzee)")
    print("positive D = excess Papuan-Denisovan allele sharing")
    print("=" * 62)
    print(f"\nCHR6-WIDE   sites used {used:,}   jackknife blocks {n}")
    print(f"  ABBA (Papuan+Den) = {A:.2f}")
    print(f"  BABA (Yoruba+Den) = {B:.2f}")
    print(f"  D  = {D:+.4f}")
    print(f"  SE = {se:.4f}")
    print(f"  Z  = {Z:+.2f}")

    lA, lB = locus
    lD = (lA - lB) / (lA + lB) if (lA + lB) else float("nan")
    print(f"\nMCHR2 LOCUS  chr{LOCUS[0]}:{LOCUS[1]:,}-{LOCUS[2]:,}   sites used {locus_sites}")
    print(f"  ABBA (Papuan+Den) = {lA:.2f}")
    print(f"  BABA (Yoruba+Den) = {lB:.2f}")
    print(f"  D  = {lD:+.4f}")
    print("  Z  = not computed. These sites lie within a single short haplotype")
    print("       (~0.025 cM) and are not independent; no valid standard error")
    print("       can be obtained from them.")


    if a.scan:
        vals = []
        for k, (wa, wb, n) in sorted(wins.items()):
            if n >= a.min_sites and (wa + wb) > 0:
                vals.append((k * a.window, (wa - wb) / (wa + wb), n))
        if a.scan_out:
            with open(a.scan_out, "w") as fh:
                fh.write("start\tend\tD\tn_sites\tabba\tbaba\tis_mchr2\n")
                for k, (wa, wb, n) in sorted(wins.items()):
                    if wa + wb <= 0:
                        continue
                    st = k * a.window
                    mid = st + a.window // 2
                    fh.write(f"{st}\t{st + a.window}\t{(wa - wb) / (wa + wb):.6f}\t{n}"
                             f"\t{wa:.4f}\t{wb:.4f}\t{int(LOCUS[1] <= mid <= LOCUS[2])}\n")
            print(f"\nper-window values written to {a.scan_out}")

        if not vals:
            print("\nscan: no windows met the minimum site count")
        else:
            ds = sorted(v[1] for v in vals)
            above = sum(1 for d in ds if d >= lD)
            print(f"\nEMPIRICAL NULL  {len(vals)} windows of {a.window//1000} kb "
                  f"with >= {a.min_sites} usable sites")
            print(f"  median D across windows = {ds[len(ds)//2]:+.4f}")
            print(f"  95th percentile         = {ds[int(0.95*len(ds))]:+.4f}")
            print(f"  MCHR2 window D          = {lD:+.4f}")
            print(f"  windows with D >= MCHR2 = {above} of {len(vals)}  "
                  f"(empirical p = {above/len(vals):.4f})")
            top = sorted(vals, key=lambda v: -v[1])[:10]
            print("\n  highest-D windows on the scanned region:")
            for start, d, n in top:
                mark = "  <-- MCHR2" if LOCUS[1] <= start + a.window // 2 <= LOCUS[2] else ""
                print(f"    chr{LOCUS[0]}:{start:,}-{start + a.window:,}  D={d:+.4f}  n={n}{mark}")


if __name__ == "__main__":
    main()
