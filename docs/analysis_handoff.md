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
