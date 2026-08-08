#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ape); library(RColorBrewer)
})

base    <- "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
ibs.f   <- file.path(base, "03_Population_Genetics/distance/millet_ibs_distance.mibs")
ids.f   <- file.path(base, "03_Population_Genetics/distance/millet_ibs_distance.mibs.id")
pass.f  <- file.path(base, "passport.csv")
out.dir <- file.path(base, "04_Visualizations/Dendrogram")
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

ibs  <- as.matrix(read.table(ibs.f, header = FALSE))
ids  <- read.table(ids.f, header = FALSE, stringsAsFactors = FALSE)$V1
rownames(ibs) <- colnames(ibs) <- ids
n    <- length(ids)

pass <- read.table(pass.f, header = TRUE, sep = "\t", quote = "",
                   stringsAsFactors = FALSE, check.names = FALSE,
                   na.strings = c("", "NA"), fill = TRUE, comment.char = "")
pass$Sample_ID <- gsub(" ", "", pass$Code)

map <- pass[match(ids, pass$Sample_ID), ]
region <- ifelse(is.na(map[["Collection Cite"]]) | map[["Collection Cite"]] == "",
                 "Unknown", map[["Collection Cite"]])
source.donor <- ifelse(is.na(map[["Source or Donor Name"]]) | map[["Source or Donor Name"]] == "",
                       "Unknown", map[["Source or Donor Name"]])

normalize_region <- function(x) {
  x <- gsub("S\\.province", "Southern province", x)
  x <- gsub("AL-taif", "Al-Taif", x)
  x
}
region <- normalize_region(region)

cat("Sample regions table:\n"); print(table(region, useNA = "ifany"))
cat("Unmatched samples (in IBS, not in passport): ",
    paste(ids[is.na(map$Sample_ID)], collapse = ", "), "\n")

# Distance and clustering
d  <- as.dist(1 - ibs)
hc <- hclust(d, method = "average")  # UPGMA
hc.ward <- hclust(d, method = "ward.D2")

# Color palette per region
regions.unique <- sort(unique(region))
pal <- if (length(regions.unique) <= 12) {
  brewer.pal(max(3, length(regions.unique)), "Set3")[1:length(regions.unique)]
} else {
  colorRampPalette(brewer.pal(12, "Set3"))(length(regions.unique))
}
names(pal) <- regions.unique
tip.col <- pal[region]

admx.k2 <- rep(NA_character_, length(ids))
admx.q.f <- file.path(base, "03_Population_Genetics/admixture/millet_filtered.2.Q")
admx.fam.f <- file.path(base, "02_QC_Filtering/millet_filtered.fam")
if (file.exists(admx.q.f) && file.exists(admx.fam.f)) {
  admx.q <- as.matrix(read.table(admx.q.f, header = FALSE))
  admx.fam <- read.table(admx.fam.f, header = FALSE, stringsAsFactors = FALSE)
  if (nrow(admx.q) == nrow(admx.fam)) {
    admx.cluster <- paste0("K2_C", max.col(admx.q, ties.method = "first"))
    names(admx.cluster) <- admx.fam$V2
    admx.k2 <- unname(admx.cluster[ids])
  } else {
    cat("Warning: K=2 admixture rows do not match FAM rows; leaving proxy column as NA.\n")
  }
}

plot_dendro <- function(hc, lbl, file_prefix) {
  ord <- hc$order
  ordered.ids <- hc$labels[ord]
  ordered.cols <- setNames(tip.col, ids)[ordered.ids]
  legend.ncol <- min(4, max(1, ceiling(length(regions.unique) / 4)))
  for (ext in c("png", "pdf")) {
    fp <- file.path(out.dir, paste0(file_prefix, ".", ext))
    if (ext == "png") png(fp, width = 14, height = 8, units = "in", res = 300)
    else pdf(fp, width = 14, height = 8)
    layout(matrix(c(1, 2), nrow = 2), heights = c(5, 1.4))
    par(mar = c(10, 4, 3, 1))
    plot(hc, labels = FALSE, main = paste0("Millet dendrogram (", lbl, ", 1 - IBS)"),
         ylab = "Genetic distance (1 - IBS)")
    usr <- par("usr")
    text(x = seq_along(ordered.ids),
         y = rep(usr[3] - 0.02 * diff(usr[3:4]), length(ordered.ids)),
         labels = ordered.ids,
         srt = 90, adj = 1, xpd = NA, cex = 0.72, col = ordered.cols)
    par(mar = c(0, 1, 0, 1))
    plot.new()
    legend("center", legend = regions.unique, fill = pal,
           border = NA, cex = 0.8, bty = "n", ncol = legend.ncol,
           title = "Collection region")
    dev.off()
    cat("Wrote:", fp, "\n")
  }
}

plot_dendro(hc,      "UPGMA",     "Dendrogram_UPGMA_byRegion")
plot_dendro(hc.ward, "Ward.D2",   "Dendrogram_Ward_byRegion")

# Also write the cluster-membership table
cl4 <- cutree(hc.ward, k = 4)
cl2 <- cutree(hc.ward, k = 2)
out.df <- data.frame(
  Sample = ids,
  Region = region,
  SourceDonor = source.donor,
  ADMIXTURE_K2_proxy = admx.k2,
  Hclust_Ward_K2 = cl2,
  Hclust_Ward_K4 = cl4,
  stringsAsFactors = FALSE
)
write.table(out.df, file.path(base, "tables/Table_Dendrogram_Clusters.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote: tables/Table_Dendrogram_Clusters.tsv\n")
