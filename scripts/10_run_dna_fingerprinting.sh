#!/bin/bash
# 10_run_dna_fingerprinting.sh
# Objective: Extract exactly 150 high-quality Core SNPs to generate a DNA fingerprinting matrix

BASE_DIR="${BASE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
FILTERED_BED="$BASE_DIR/02_QC_Filtering/millet_filtered"
OUT_DIR="$BASE_DIR/05_DNA_Fingerprinting"

mkdir -p "$OUT_DIR"

echo "========= STEP 1: Strict LD Pruning for Core Panel ========="
# Prune for Highly Informative Core SNPs 
# - maf 0.3 means extremely common alleles only
# - r2 0.1 ensures they are entirely unlinked (independent)
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --maf 0.3 \
      --indep-pairwise 50 10 0.1 \
      --out "$OUT_DIR/core_snps"

echo "========= STEP 2: Extracting exactly 150 SNPs ========="
# Take the first 150 independent SNPs
head -n 150 "$OUT_DIR/core_snps.prune.in" > "$OUT_DIR/final_150_core_snps.txt"

# Extract these 150 SNPs into a clean matrix of alleles
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --extract "$OUT_DIR/final_150_core_snps.txt" \
      --recode A \
      --out "$OUT_DIR/millet_150_core_panel"

# Create a tabular matrix (.raw is standard format for machine learning / fingerprinting: 0,1,2 copies of alt allele)
# Plink also has a generic allele output we can use to print actual letters if wanted using --recode vcf
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --extract "$OUT_DIR/final_150_core_snps.txt" \
      --recode vcf \
      --out "$OUT_DIR/millet_150_core_panel"

echo "Extracting literal Base Pairs (A/A, G/T) into a clean CSV format..."
# Quick Python inline script to parse the 150 SNP VCF into a beautiful BP matrix
python3 -c "
import pandas as pd
import sys

vcf_file = '$OUT_DIR/millet_150_core_panel.vcf'
out_csv = '$OUT_DIR/millet_150_core_basepairs.csv'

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
echo "✅ Core 150 SNP matrix saved to $OUT_DIR/millet_150_core_basepairs.csv"
