#!/bin/bash
# 03_ibs_distance.sh
# Objective: Generate pairwise IBS distance matrix for phylogenetic tree (NJ) construction

BASE_DIR="${BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
FILTERED_BED="$BASE_DIR/02_QC_Filtering/millet_filtered"

# Output directories
mkdir -p "$BASE_DIR/03_Population_Genetics/distance"

echo "========= STEP 1: Creating IBS Distance Matrix ========="
# Calculate Identity-By-State pairwise distances
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --distance square ibs \
      --out "$BASE_DIR/03_Population_Genetics/distance/millet_ibs_distance"

echo "Distance matrix created!"
echo "Outputs are: millet_ibs_distance.mdist and millet_ibs_distance.mdist.id"
echo "These files will be the exact inputs loaded into R for the ape/phangorn tree generation."
