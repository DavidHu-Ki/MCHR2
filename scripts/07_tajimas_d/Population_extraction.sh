#!/usr/bin/env bash
# Tajima's D across the MCHR2 region, per 1000 Genomes population.
# Produces all_tajima.txt: tab-delimited, one column per population,
# joined on window start.
set -euo pipefail

VCF_FILE="../../Basic_data/1000g/chr6_MCHR2_5mb.vcf"
SAMPLE_PANEL="../../Basic_data/1000g/integrated_call_samples_v3.20130502.ALL.panel"
OUTPUT_DIR="tajima_d_results"
WINDOW_SIZE=10000                      # bp, per-window Tajima's D
REGION_START=98420000                  # hg38; region retained for plotting
REGION_END=101420000
POPULATIONS=(CEU CHB PJL PEL YRI)      # European, Han Chinese, Punjabi, Peruvian, Yoruba

mkdir -p "$OUTPUT_DIR"

for POP in "${POPULATIONS[@]}"; do
  echo "Processing $POP"
  # one sample ID per line - bcftools -S requires this, not a comma-separated list
  awk -v pop="$POP" '$2 == pop {print $1}' "$SAMPLE_PANEL" > "$OUTPUT_DIR/${POP}_samples.txt"
  echo "  $(wc -l < "$OUTPUT_DIR/${POP}_samples.txt") samples"

  bcftools view -S "$OUTPUT_DIR/${POP}_samples.txt" "$VCF_FILE" \
    -Oz -o "$OUTPUT_DIR/${POP}_chr6.vcf.gz"

  vcftools --gzvcf "$OUTPUT_DIR/${POP}_chr6.vcf.gz" \
    --TajimaD "$WINDOW_SIZE" --out "$OUTPUT_DIR/${POP}_Tajima"
done

echo "Merging populations on window start"
python3 - "$OUTPUT_DIR" "$REGION_START" "$REGION_END" "${POPULATIONS[@]}" <<'PY'
import sys, csv
outdir, start, end, *pops = sys.argv[1:]
start, end = int(start), int(end)

cols = {}
chrom = {}
for p in pops:
    with open(f"{outdir}/{p}_Tajima.Tajima.D") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            b = int(row["BIN_START"])
            if not (start <= b <= end):
                continue
            chrom[b] = row["CHROM"]
            cols.setdefault(b, {})[p] = row["TajimaD"]

with open("all_tajima.txt", "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["CHROM", "BIN_START"] + pops)
    for b in sorted(cols):
        w.writerow([chrom[b], b] + [cols[b].get(p, "NA") for p in pops])
print(f"wrote all_tajima.txt ({len(cols)} windows, {len(pops)} populations)")
PY

echo "Done."
