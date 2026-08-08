#!/bin/bash
# 04_run_admixture.sh
# Objective: Run population ancestry modeling (Admixture) from K=2 to K=10

BASE_DIR="${BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
FILTERED_BED="$BASE_DIR/02_QC_Filtering/millet_filtered.bed"

mkdir -p "$BASE_DIR/03_Population_Genetics/admixture"
cd "$BASE_DIR/03_Population_Genetics/admixture"

echo "========= STEP 1: Running Admixture (K=2 to K=10) ========="
# Note: Admixture requires the .bed, .bim, and .fam files strictly matched.
# It also does not support extra chromosomes out of the box unless we rename them,
# but we will try running it directly first. 
# If it fails due to chromosome names, we'll need to update the BIM file to use pseudo-chromosomes.

for K in {2..10}
do
    echo "Running Admixture for K=$K..."
    # --cv computes cross-validation error, which helps us pick the best K.
    admixture --cv -j55 "$FILTERED_BED" $K | tee log${K}.out
done

echo "========= STEP 2: Extracting Best K ========="
grep "CV error" log*.out > CV_errors_summary.txt
cat CV_errors_summary.txt

echo "Admixture completed! The lowest CV error indicates the optimal K."
echo "Results are in 03_Population_Genetics/admixture"
