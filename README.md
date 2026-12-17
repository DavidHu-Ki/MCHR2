# MCHR2 V324A — archaic introgression analyses

Code and derived data for the population-genetic analyses in:

> *[Author list]*. **[Title]**. *Molecular Biology and Evolution* (year). doi:[DOI]

The paper characterises a modern human-specific substitution in *MCHR2*
(V324A; rs201718043, chr6:99,920,992 G>A, hg38) and shows that the ancestral
allele was reintroduced into modern humans by archaic admixture — from
Denisovans in Oceania, and from both Neanderthals and Denisovans separately in
East Asia.

Functional assay code is not included; those analyses were performed in
GraphPad Prism as described in the paper's Methods.

## Layout

```
scripts/
  01_comparative_sequence/   multiple-sequence alignment inputs (NOTES.md)
  02_skov_segments/          Skov et al. 2018 segment analysis
  03_haplotype_length/       recombination-clock test on archaic blocks
  04_phylogeny_network/      IQ-TREE and PopART inputs/outputs (NOTES.md)
  05_dstatistics/            D-statistics (exploratory; see below)
  06_phenotype_association/  biobank association tables
  07_tajimas_d/              Tajima's D across the region
  08_lineage_panel/          archaic lineage-diagnostic panel (NOTES.md)
  09_allofus/                All of Us carrier scoring (scripts only; NOTES.md)
data/
  sample_lists/              population sample identifiers
  reference/                 85-site lineage-diagnostic panel
results/
  tables/                    supplementary tables and intermediate outputs
  figures/                   figure PDFs
```

Each section's `NOTES.md`, where present, records steps that were run
interactively or on external infrastructure rather than by a script here.

## Requirements

- Python 3.9+ with `matplotlib` and `scipy`
- `bcftools` and `tabix` (htslib)
- `vcftools` for Tajima's D
- R for the Tajima's D plotting scripts
- IQ-TREE, PopART, FigTree for the phylogeny and network (see NOTES)

## Running the analyses

Large input files are not redistributed — see `data/README.md` for sources.
Paths below assume inputs are in the working directory.

**Skov et al. segments** (`02_skov_segments/`)

```bash
python3 find_dups.py S5_Dataset.txt                      # duplicate genomes
python3 skov_local.py S5_Dataset.txt 6 100368868 100368868  # carrier frequency
python3 hap_check.py --vcf <merged.vcf.gz> --eas-file <samples.txt>
```

**Haplotype length** (`03_haplotype_length/`)

```bash
python3 haplotype_length_test.py \
  --map sex_average_genetic_map_deCode2019_hg38_chr6.bed \
  --generations 41000 \
  --block Papuan_D:99881000-99929000 \
  --block EAS_N:99851694-99964241
```

Reports the probability that a block of the observed genetic length survived
recombination since the common ancestor, under a Gamma(k=2) model.

**Biobank association tables** (`06_phenotype_association/`)

```bash
curl -s https://pheweb.jp/api/variant/6-100368868-G-A > bbj.json
curl -s 'https://pheweb.org/UKB-TOPMed/api/variant/6:99920992-G-A' > ukb.json
python3 make_table.py bbj.json SupplementaryTable_BBJ
python3 make_table.py ukb.json SupplementaryTable_UKB
```

Adds a per-trait minimum detectable effect at 80% power, α = 5×10⁻⁸.

**Tajima's D** (`07_tajimas_d/`)

```bash
bash Population_extraction.sh        # per-population subsets + vcftools --TajimaD
Rscript tajima_D_MCHR2.R
Rscript TajimasD_plotting.R
```

## D-statistics

`05_dstatistics/` is retained for transparency but the analysis is **not**
reported in the paper. A four-population test averages over all sampled
chromosomes and has limited power at a single locus for a haplotype at low
frequency; the recomputed value was elevated but not significant against an
empirical distribution of comparable windows. The introgression inference rests
on the haplotype-length test and the lineage-diagnostic panel instead.

## Data availability and access restrictions

All of Us individual-level data cannot leave the Researcher Workbench. The
scripts in `09_allofus/` are included; no genotypes, carrier matrices or
intermediate files derived from them are. Per-group counts below the
programme's disclosure threshold are suppressed in all exported results.

ToMMo allele frequencies are public but subject to the Tohoku Medical Megabank
conditions of use.

## Citation

If you use this code, please cite the paper above. Key resources used:

- Tadaka, Kawashima, Hishinuma et al. jMorp: Japanese Multi-Omics Reference
  Panel update report 2023. *Nucleic Acids Research* (2023).
  doi:10.1093/nar/gkad978
- All of Us Research Program Genomics Investigators. Genomic data in the All of
  Us Research Program. *Nature* 627, 340–346 (2024).
  doi:10.1038/s41586-023-06957-x
- Skov et al. Detecting archaic introgression using an unadmixed outgroup.
  *PLoS Genetics* (2018). doi:10.1371/journal.pgen.1007641
- Halldorsson et al. Characterizing mutagenic effects of recombination through
  a sequence-level genetic map. *Science* (2019).

## License

MIT (see `LICENSE`).
