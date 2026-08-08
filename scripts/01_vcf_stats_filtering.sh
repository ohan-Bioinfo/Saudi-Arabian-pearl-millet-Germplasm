#!/bin/bash
# 01_vcf_stats_filtering.sh
# Objective: Generate raw stats, filter VCF, and prepare PLINK binary files

BASE_DIR="${BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
VCF="$BASE_DIR/pop.vcf.gz"

# Create output directories
mkdir -p "$BASE_DIR/01_Summary_Stats"
mkdir -p "$BASE_DIR/02_QC_Filtering"

echo "========= STEP 1: Raw VCF Statistics ========="
bcftools stats "$VCF" > "$BASE_DIR/01_Summary_Stats/raw_vcf_stats.txt"
grep "^TSTV" "$BASE_DIR/01_Summary_Stats/raw_vcf_stats.txt" > "$BASE_DIR/01_Summary_Stats/raw_tstv_summary.txt"
grep "^SN" "$BASE_DIR/01_Summary_Stats/raw_vcf_stats.txt" > "$BASE_DIR/01_Summary_Stats/raw_summary_numbers.txt"
grep "^PSC" "$BASE_DIR/01_Summary_Stats/raw_vcf_stats.txt" > "$BASE_DIR/01_Summary_Stats/raw_per_sample_counts.txt"
echo "Raw statistics saved to 01_Summary_Stats/raw_vcf_stats.txt (and individual summaries extracted)."
echo "========= STEP 2: Stringent PLINK Filtering ========="
# Filter criteria:
# - Biallelic SNPs only (--snps-only)
# - MAF > 0.05
# - Genotype call rate > 90% (missingness < 0.1) (--geno 0.1)
# - Maximum missing per individual < 0.2 (--mind 0.2)
# - Remove indels

plink --vcf "$VCF" \
      --double-id \
      --allow-extra-chr \
      --set-missing-var-ids @:# \
      --vcf-filter \
      --snps-only just-acgt \
      --maf 0.05 \
      --geno 0.1 \
      --mind 0.2 \
      --make-bed \
      --out "$BASE_DIR/02_QC_Filtering/millet_filtered"

echo "Filtered PLINK files saved to 02_QC_Filtering/"
echo "Check millet_filtered.log for variant attrition statistics."
