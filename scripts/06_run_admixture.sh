#!/bin/bash
# 06_run_admixture.sh
# Objective: Run Admixture from K=2 to K=10 and extract CV errors to find optimal K

BASE_DIR="${BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
FILTERED_BED="$BASE_DIR/02_QC_Filtering/millet_filtered"
OUT_DIR="$BASE_DIR/03_Population_Genetics/admixture"

mkdir -p "$OUT_DIR"
cd "$OUT_DIR"

echo "========= Running Admixture K=2 to K=10 ========="
# Loop through K values
for K in {2..10}
do
    echo "Running Admixture for K=${K}..."
    # --cv flag runs Cross-Validation (default 5-fold)
    # Output logs to capture CV error
    admixture --cv "$FILTERED_BED.bed" $K > "admixture_K${K}_log.txt"
done

echo "========= Extracting CV Errors to find Optimal K ========="
# Extract CV errors from all logs and sort them to find the minimum
grep -h CV admixture_K*.txt | sed 's/CV error (K=//g' | sed 's/): /\t/g' | sort -n -k 1 > admixture_cv_errors.txt
cat admixture_cv_errors.txt

echo "Admixture completed! Look at optimal K (lowest error) in admixture_cv_errors.txt"
