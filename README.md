# Saudi Arabian Pearl Millet Germplasm — reproducibility package

This repository preserves the population-genetics workflow and the 150-SNP DNA fingerprinting results for the Saudi Arabian pearl millet germplasm collection.

## Contents

- `scripts/`: the original analysis scripts; the core Bash steps now derive their base directory from the cloned repository (or `BASE_DIR`).
- `data/passport_metadata.csv`: cleaned accession metadata used for the released barcode records.
- `results/fingerprint/`: selected 150-SNP marker IDs, genotype matrix, panel VCF, and consolidated barcode figure.
- `results/qr_barcodes/`: one scannable QR fingerprint card per accession plus `qr_barcode_index.csv`.

## Reproduce the core analysis

The source WGS reads and full cohort VCF are intentionally not uploaded here because of their size and controlled provenance. Obtain access to the original study VCF, place or symlink it as `pop.vcf.gz` in the repository root, then run the core stages in order: `bash scripts/01_vcf_stats_filtering.sh`, `02_pca_and_diversity.sh`, `03_ibs_distance.sh`, `05_core_snp_fingerprint.sh`, and `12_kinship_ibd.sh`. Set `BASE_DIR` when outputs should be written elsewhere.

Required command-line software: PLINK 1.9, bcftools, ADMIXTURE (optional), Python 3 with pandas, NumPy, matplotlib, seaborn, adjustText, qrcode, and openpyxl. The plotting and phylogeny extensions also use R packages ape, ggtree, and phangorn.

## Fingerprint interpretation

The released 150-marker panel was obtained from LD-pruned, common SNPs (`MAF > 0.3`) and is intended for accession-level identity and comparison within this dataset. It is not a validated diagnostic assay for other pearl millet populations without external validation.

---

# Project Handoff: Millet-57 Population Genetics

**Status:** Iter-1 Complete (No-Metadata Baseline)
**Date:** March 12, 2026

## 📋 Context
We have completed a comprehensive genetic analysis for the 49 sequenced Millet samples. Due to inaccuracies in the initial `passport.csv`, all visualizations were generated in a **metadata-independent** manner (sorting by ancestry instead of geography, and using uniform coloring). This provides a reliable genetic baseline while we wait for corrected metadata.

## 📂 Key File Locations
- **VCFs**: `02_QC_Filtering/millet_filtered.vcf.gz` (Final filtered set)
- **PCA**: `04_Visualizations/PCA_NoMetadata/`
- **Admixture**: `04_Visualizations/Admixture_NoMetadata/` (Aligned bars K=2..6)
- **Phylogeny**: `04_Visualizations/Phylogeny_NoMetadata/` (Circular/Rectangular NJ)
- **Kinship/IBD**: `04_Visualizations/Kinship_IBD/` (Hierarchical heatmaps)
- **Fingerprinting**: `04_Visualizations/Fingerprint/` (150 core SNP barcode)
- **Scripts**: All automation in `scripts/` (01-13)

## 🛠️ Iter-2 Resumption Plan
When the new passport information arrives:
1.  **Update Metadata**: Save the new file as `METADATA_CLEANED.csv` in the base directory.
2.  **Rerun viz**: Update and run the following scripts to apply colors/labels:
    - `scripts/05_plot_pca.py`
    - `scripts/07_plot_admixture.py`
    - `scripts/08_plot_phylogeny.R`
3.  **Run AMOVA**: Execute `scripts/09_run_amova.R` (currently skipped).

## 💻 Environment Notes
- **Threads**: All scripts optimized for **55 threads**.
- **Python**: Uses `pandas`, `seaborn`, `adjustText`, `matplotlib`.
- **R**: Uses `ape`, `ggtree`, `phangorn`.

---
*Handoff prepared for high-accuracy resumption.*
