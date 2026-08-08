#!/bin/bash
# 02_pca_and_diversity.sh
# Objective: Calculate genetic diversity indices and Principal Component Analysis

BASE_DIR="${BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
FILTERED_BED="$BASE_DIR/02_QC_Filtering/millet_filtered"

# Output directories
mkdir -p "$BASE_DIR/03_Population_Genetics/pca"
mkdir -p "$BASE_DIR/03_Population_Genetics/diversity"

echo "========= STEP 1: Genetic Diversity (PLINK) ========="
# Calculate allele frequencies (MAF)
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --freq \
      --out "$BASE_DIR/03_Population_Genetics/diversity/millet"

# Calculate Hardy-Weinberg (Observed/Expected Heterozygosity)
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --hardy \
      --out "$BASE_DIR/03_Population_Genetics/diversity/millet"

echo "Diversity outputs generated in 03_Population_Genetics/diversity/"

echo "========= STEP 2: PCA Calculation (PLINK) ========="
# Run PCA analysis with 10 components
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --pca 10 'header' \
      --out "$BASE_DIR/03_Population_Genetics/pca/millet_pca"

echo "PCA successfully calculated! Check .eigenval and .eigenvec files."
