# All of Us carrier haplotype scoring

Run inside the All of Us Researcher Workbench against the v9 controlled-tier
phased short-read WGS callset. **No individual-level data, intermediate files
or carrier x site matrices may be committed here** — scripts only.

Steps:
1. Extract carrier genotypes at the focal site and at the 85 panel positions
   (`bcftools query -R -S`, not per-site pysam fetches).
2. Identify the haplotype carrying the focal allele from the phasing; score it
   against the D and N site sets. Score the opposite haplotype as a negative
   control.
3. Cross-tabulate haplotype class against predicted genetic ancestry
   (`aux/ancestry/ancestry_preds.tsv`) and against self-reported ethnicity
   (Basics survey).

Aggregate results only leave the Workbench, with small per-group counts
suppressed per the All of Us Publication and Presentation Policy.
