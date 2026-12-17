#!/bin/bash

# --- Configuration ---
VCF_FILE="../../Basic_data/1000g/chr6_MCHR2_5mb.vcf"
SAMPLE_PANEL="../../Basic_data/1000g/integrated_call_samples_v3.20130502.ALL.panel"
OUTPUT_DIR="tajima_d_results"
WINDOW_SIZE="10000" # Window size in bp for Tajima's D
OUTPUT_PLOT="TajimaD_plot.png"

# --- Populations to Analyze ---
POPULATIONS=("CEU" "YRI" "CHB" "PJL" "PEL") # Europeans, Yorubans, Chinese Han, Punjabi, American (Lima Peru)

# --- Create Output Directory ---
mkdir -p "$OUTPUT_DIR"

# --- Function to Get Sample IDs for a Population ---
get_samples_for_pop() {
  local pop="$1"
  awk -v pop="$pop" '$2 == pop {print $1}' "$SAMPLE_PANEL"
}

# --- Main Loop ---
for i in "${!POPULATIONS[@]}"; do
  POP="${POPULATIONS[$i]}"
  echo "Processing population: $POP"

  # Get sample IDs for this population
  SAMPLES=$(get_samples_for_pop "$POP")
  SAMPLES_STR=$(IFS=, ; echo "$SAMPLES") # Convert array to comma-separated string

  # Save sample IDs to a file
  echo "$SAMPLES_STR" > "$OUTPUT_DIR/${POP}_samples.txt"

  # Subset the VCF
  echo "  Subsetting VCF..."
  bcftools view -S "$OUTPUT_DIR/${POP}_samples.txt" "$VCF_FILE" -Oz -o "$OUTPUT_DIR/${POP}_chr6.vcf.gz"

  # Run Tajima's D
  echo "  Calculating Tajima's D..."
  vcftools --gzvcf "$OUTPUT_DIR/${POP}_chr6.vcf.gz" --TajimaD "$WINDOW_SIZE" --out "$OUTPUT_DIR/${POP}_Tajima"

  echo "Finished processing population: $POP"
done

# --- Extract Tajima's D Values and Create a Combined File ---
echo "Creating combined data file..."

# Create an empty header file
echo "pos,CEU,YRI,CHB,MXL,PEL" > all_tajima.txt

# Loop through populations and extract Tajima's D values
for i in "${!POPULATIONS[@]}"; do
  POP="${POPULATIONS[$i]}"
  echo "  Extracting data for $POP..."
  awk 'NR>1 {print $2}' "$OUTPUT_DIR/${POP}_Tajima.Tajima.D" | sed "s/^/${POP}/" | awk -F, '{print $1","$2","$3","$4","$5","$6}' >> all_tajima.txt
done

# Add a header row
sed -i '1i \pos,CEU,YRI,CHB,MXL,PEL' all_tajima.txt

echo "Done!"