#!/usr/bin/env Rscript
# 09_run_amova.R
# Prepares vcf data as a genind object and runs AMOVA (Analysis of Molecular Variance)

suppressPackageStartupMessages({
  library(vcfR)
  library(poppr)
  library(adegenet)
})

base_dir <- "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
# Note: AMOVA requires genotypes. We can load the original VCF or a filtered VCF if available.
# Since the bash script filters the VCF and creates a .bed, we would ideally need a filtered .vcf 
# We can use the original or assume the user has a filtered vcf.
# Let's use the raw vcf with vcfR, but it's 5.8GB. Loading that into memory will crash R.
# Let's construct a plink command to convert the filtered BED to a small VCF first!

cat("To run AMOVA, we first need a VCF format of the filtered dataset.\n")
filtered_base <- file.path(base_dir, "02_QC_Filtering/millet_filtered")
filtered_vcf <- file.path(base_dir, "02_QC_Filtering/millet_filtered_amova.vcf")

if(!file.exists(filtered_vcf)) {
  cat("Generating highly-filtered VCF from PLINK binaries for AMOVA...\n")
  cmd <- sprintf("plink --bfile %s --allow-extra-chr --recode vcf --out %s", 
                 filtered_base, 
                 file.path(base_dir, "02_QC_Filtering/millet_filtered_amova"))
  system(cmd)
}

vcf_file <- file.path(base_dir, "02_QC_Filtering/millet_filtered_amova.vcf")
meta_file <- file.path(base_dir, "METADATA_CLEANED.csv")
out_dir <- file.path(base_dir, "04_Visualizations/AMOVA")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Read metadata mapping
meta_df <- read.csv(meta_file, stringsAsFactors=FALSE)
meta_df$Collection.Cite[is.na(meta_df$Collection.Cite) | meta_df$Collection.Cite == ""] <- "Unknown"

cat("Loading VCF into memory (this may take a minute)...\n")
vcf <- read.vcfR(vcf_file, verbose = FALSE)

cat("Converting to genind object...\n")
gen_ind <- vcfR2genind(vcf)

# Ensure sampling matches
# The VCF sample names
vcf_samples <- rownames(gen_ind@tab)

# Match metadata rows to the VCF sample order
matched_meta <- meta_df[match(vcf_samples, meta_df$Sample_ID), ]

# Assign hierarchy
strata(gen_ind) <- matched_meta
# Define hierarchy: Region / Sample
setPop(gen_ind) <- ~Collection.Cite

cat("Running AMOVA (missing data ignored silently)...\n")
# AMOVA formula: ~Region
# 'poppr.amova' handles missing data better via 'missing="ignore"'
amova_result <- poppr.amova(gen_ind, ~Collection.Cite, method="ade4", missing="ignore")

cat("Calculating significance via randomization (n=999)...\n")
set.seed(42)
signif_test <- randtest(amova_result, nrepet=999)

print(amova_result)
print(signif_test)

# Save to CSV
amova_df <- as.data.frame(amova_result$results)
amova_df$Source <- rownames(amova_df)
amova_df <- amova_df[, c("Source", "Df", "Sum Sq", "Mean Sq")]

write.csv(amova_df, file.path(out_dir, "millet_amova_table.csv"), row.names=FALSE)

cat("AMOVA completed successfully! Table saved in:", out_dir, "\n")
