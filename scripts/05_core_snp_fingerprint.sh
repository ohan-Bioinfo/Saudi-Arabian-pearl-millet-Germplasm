#!/bin/bash
# 05_core_snp_fingerprint.sh
# Objective: Prune SNPs for linkage disequilibrium (LD) and generate a core highly informative SNP panel.

BASE_DIR="${BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
FILTERED_BED="$BASE_DIR/02_QC_Filtering/millet_filtered"

mkdir -p "$BASE_DIR/04_DNA_Fingerprinting"
cd "$BASE_DIR/04_DNA_Fingerprinting"

echo "========= STEP 1: LD Pruning ========="
# Prune for Linkage Disequilibrium
# Window size: 50, Step size: 5, R^2 threshold: 0.2
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --threads 55 \
      --indep-pairwise 50 5 0.2 \
      --out "millet_pruning"

echo "========= STEP 2: Extract Pruned Panel ========="
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --threads 55 \
      --extract millet_pruning.prune.in \
      --make-bed \
      --out "core_snp_panel"

echo "========= STEP 3: Sub-sampling top 150 Core SNPs ========="
# Calculate Major/Minor Allele frequencies within the pruned panel to pick high polymorphic markers
plink --bfile "core_snp_panel" \
      --allow-extra-chr \
      --threads 55 \
      --freq \
      --out "core_freq"

# Sort to find SNPs with MAF close to 0.5 and pick the top 150
awk 'NR>1 {print $2, $5}' core_freq.frq | awk '$2>0.3' | sort -k2,2rn | head -n 150 | awk '{print $1}' > top_150_snps_id.txt

# Extract the 150 panel
plink --bfile "core_snp_panel" \
      --allow-extra-chr \
      --threads 55 \
      --extract top_150_snps_id.txt \
      --recode vcf \
      --out "millet_150_core_panel"

echo "Extracting literal Base Pairs (A/A, G/T) into a clean CSV format..."
# Python inline script to parse the 150 SNP VCF into a BP matrix
python3 -c "
import pandas as pd
import sys

vcf_file = 'millet_150_core_panel.vcf'
out_csv = 'millet_150_core_basepairs.csv'

lines = []
samples = []
with open(vcf_file, 'r') as f:
    for line in f:
        if line.startswith('#CHROM'):
            samples = line.strip().split('\t')[9:]
        elif not line.startswith('#'):
            parts = line.strip().split('\t')
            snp_id = parts[2] if parts[2] != '.' else f'{parts[0]}_{parts[1]}'
            ref = parts[3]
            alt = parts[4]
            genotypes = []
            for gt in parts[9:]:
                call = gt.split(':')[0]
                if call == '0/0': genotypes.append(f'{ref}/{ref}')
                elif call == '0/1': genotypes.append(f'{ref}/{alt}')
                elif call == '1/1': genotypes.append(f'{alt}/{alt}')
                else: genotypes.append('N/N')
            lines.append([snp_id] + genotypes)

df = pd.DataFrame(lines, columns=['SNP_ID'] + samples)
df = df.set_index('SNP_ID').T
df.index.name = 'Sample_ID'
df.to_csv(out_csv)
"

echo "Done! The final fingerprinting VCF and CSV is in 04_DNA_Fingerprinting/"
