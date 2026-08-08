#!/usr/bin/env python3
"""15 — Genetic Diversity Summary: MAF, Ho, He, PIC"""

import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline_config import *

import pandas as pd, numpy as np

os.makedirs(TABLE_DIR, exist_ok=True)

frq = pd.read_csv(f"{DIVERSITY_DIR}/{CROP_PREFIX}.frq", sep=r"\s+")
maf = frq["MAF"].dropna()

hwe = pd.read_csv(f"{DIVERSITY_DIR}/{CROP_PREFIX}.hwe", sep=r"\s+")
ho = hwe["O(HET)"].dropna().astype(float)
he = hwe["E(HET)"].dropna().astype(float)

p = 1 - maf; q = maf
pic = 2 * p * q * (1 - 2 * p * q)

summary = pd.DataFrame({
    "Parameter": ["MAF", "Ho (Observed Heterozygosity)", "He (Expected Heterozygosity)", "PIC"],
    "Mean": [maf.mean(), ho.mean(), he.mean(), pic.mean()],
    "Median": [maf.median(), ho.median(), he.median(), pic.median()],
    "Minimum": [maf.min(), ho.min(), he.min(), pic.min()],
    "Maximum": [maf.max(), ho.max(), he.max(), pic.max()],
    "Std_Dev": [maf.std(), ho.std(), he.std(), pic.std()],
})
for c in ["Mean","Median","Minimum","Maximum","Std_Dev"]:
    summary[c] = summary[c].round(6)

summary.to_csv(f"{TABLE_DIR}/Table_Genetic_Diversity_Summary.tsv", sep="\t", index=False)

detail = pd.DataFrame({"SNP_ID": frq["SNP"], "Chromosome": frq["CHR"],
                        "MAF": maf.values,
                        "Ho": ho.values if len(ho)==len(maf) else np.nan,
                        "He": he.values if len(he)==len(maf) else np.nan,
                        "PIC": pic.values})
detail.to_csv(f"{TABLE_DIR}/Table_Per_SNP_Diversity.tsv", sep="\t", index=False)

print(f"\nGenetic Diversity Summary ({CROP_NAME}):")
print(summary.to_string(index=False))
print(f"\nSaved to: {TABLE_DIR}/")
