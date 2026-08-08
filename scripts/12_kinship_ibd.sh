#!/bin/bash
# 12_kinship_ibd.sh
# Objective: Calculate Kinship (Relationship) matrix and IBD (Identity By Descent) statistics

BASE_DIR="${BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
FILTERED_BED="$BASE_DIR/02_QC_Filtering/millet_filtered"
OUT_DIR="$BASE_DIR/03_Population_Genetics/kinship_ibd"
mkdir -p "$OUT_DIR"

echo "========= Step 1: Calculate Relationship Matrix (Kinship) ========="
# --make-rel calculates the observed relationship matrix. 
# It produces .rel and .rel.id files
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --threads 55 \
      --make-rel square \
      --out "$OUT_DIR/millet_kinship"

echo "========= Step 2: Calculate IBD Statistics ========="
# --genome calculates the IBD sharing (PI_HAT) for all possible sample pairs.
# NOTE: This can be intensive if the number of SNPs is very large (7 million).
# Usually IBD is calculated on a pruned subset of SNPs (LD-pruned).
# We already have a pruned SNP list from the fingerprinting script!

PRUNED_SNPS="$BASE_DIR/04_DNA_Fingerprinting/millet_pruning.prune.in"

if [ -f "$PRUNED_SNPS" ]; then
    echo "Using LD-pruned SNPs for IBD calculation..."
    plink --bfile "$FILTERED_BED" \
          --allow-extra-chr \
          --threads 55 \
          --extract "$PRUNED_SNPS" \
          --genome \
          --out "$OUT_DIR/millet_ibd"
else
    echo "Pruned SNPs not found, running IBD on all filtered SNPS (This might take a while)..."
     plink --bfile "$FILTERED_BED" \
          --allow-extra-chr \
          --threads 55 \
          --genome \
          --out "$OUT_DIR/millet_ibd"
fi

echo "Success! Kinship and IBD files generated in $OUT_DIR/"
