# Archaic lineage-diagnostic panel

Panel construction was run on the group server (`bionc01`,
`/mnt/scratch/<user>/MCHR2`). Copy these in before release:

- `01_nean_den.py`        window extraction, polarisation, D/N classification
- `02_filter.py`          AFR/EAS sample lists from gnomAD metadata
- `03_filter_calibrate.py` African filter, EAS background, HGDP00556 calibration
- `05_make_upload.py`     assembles the panel TSV

Input callset: `chr6_high_cov_archaics_chimp_hgdp1kgp_snv.vcf.gz`
(hg38, phased, biallelic SNVs; 4,099 HGDP + 1KGP samples, seven
high-coverage archaic genomes, panTro6). Not redistributed here.

Output: `data/reference/mchr2_panel_for_aou.tsv` (85 sites).
