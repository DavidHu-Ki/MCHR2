# Archaic lineage-diagnostic panel

## Step 1: lineage assignment (reproducible here)

`archaic_distances.py` computes pairwise allele-sharing distance between the
eight archaic genomes to establish which belong to the Neanderthal and which to
the Denisovan lineage, since the Denisova Cave sample names do not indicate it.

```bash
python3 archaic_distances.py ../../data/reference/arch_window.tsv
```

Input `arch_window.tsv` is from the **hg19** merged callset
(`merged_var_nosing_sites_arch_apes_hgdp_g1000_chr6.vcf.gz`), 32,403 sites,
generated with:

```bash
bcftools query -r 6:100168868-100568868 \
  -f '%POS\t%REF\t%ALT[\t%GT]\n' -s <archaic+ape samples> <vcf> > arch_window.tsv
```

Result: within-Neanderthal distances 0.0007-0.0020, Neanderthal-Denisovan
0.0069-0.0078. Neanderthal = Altai, Vindija 33.19, Chagyrskaya 8, GoyetQ56_1,
Denisova17. Denisovan = Denisova (Denisova 3), Denisova25. Mez1 excluded:
0.0079-0.0084 from every Neanderthal and 0.0127-0.0132 from the Denisovans,
with 17% missing data - an error-driven outlier.

## Step 2: panel construction (run on the group server)

Run on `bionc01`, `/mnt/scratch/<user>/MCHR2`. Copy these in before release:

- `01_nean_den.py`         window extraction, polarisation, D/N classification
- `02_filter.py`           AFR/EAS sample lists from gnomAD metadata
- `03_filter_calibrate.py` African filter, EAS background, HGDP00556 calibration
- `05_make_upload.py`      assembles the panel TSV

Input callset: `chr6_high_cov_archaics_chimp_hgdp1kgp_snv.vcf.gz`
(**hg38**, phased, biallelic SNVs; 4,099 HGDP + 1KGP samples, seven
high-coverage archaic genomes, panTro6). Not redistributed here.

Note the two steps use different assemblies: distances on hg19, panel on hg38.

Output: `data/reference/mchr2_panel_for_aou.tsv` (85 sites).

## Step 3: figures

- `plot_hgdp00556.py`           panel applied to the Papuan carrier
- `plot_archaic_block_locus.py` archaic blocks at the locus
