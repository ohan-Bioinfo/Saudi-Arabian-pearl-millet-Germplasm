#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ape)
})

base <- "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
iter.dir <- file.path(base, "04_Visualizations/Iteration_03_MacroRegions_WithUnknown")
meta.f <- file.path(iter.dir, "metadata/passport_macroregions.tsv")
ibs.f <- file.path(base, "03_Population_Genetics/distance/millet_ibs_distance.mibs")
ids.f <- file.path(base, "03_Population_Genetics/distance/millet_ibs_distance.mibs.id")
out.dir <- file.path(iter.dir, "Dendrogram")
tab.dir <- file.path(iter.dir, "tables")
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab.dir, showWarnings = FALSE, recursive = TRUE)

ibs <- as.matrix(read.table(ibs.f, header = FALSE))
ids <- read.table(ids.f, header = FALSE, stringsAsFactors = FALSE)$V1
rownames(ibs) <- colnames(ibs) <- ids

meta <- read.table(meta.f, header = TRUE, sep = "\t", quote = "",
                   stringsAsFactors = FALSE, check.names = FALSE,
                   na.strings = c("", "NA"), fill = TRUE, comment.char = "")
meta$Include_In_Iteration <- tolower(trimws(meta$Include_In_Iteration)) == "true"
keep.meta <- meta[meta$Include_In_Iteration & meta$Sample_ID %in% ids, ]
keep.ids <- keep.meta$Sample_ID

ibs <- ibs[keep.ids, keep.ids, drop = FALSE]
ids <- keep.ids
region <- keep.meta$Merged_Region
source.donor <- keep.meta[["Source or Donor Name"]]
orig.region <- keep.meta$Original_Region
names(region) <- ids

d <- as.dist(1 - ibs)
hc <- hclust(d, method = "average")
hc.ward <- hclust(d, method = "ward.D2")

region.levels <- c(names(sort(table(region[region != "Unknown"]), decreasing = TRUE)), "Unknown")
region.levels <- unique(region.levels[region.levels %in% unique(region)])
region <- factor(region, levels = region.levels)
region.counts <- table(region)

pal <- c(
  "Southern" = "#D95F02",
  "Western" = "#1B9E77",
  "Central" = "#7570B3",
  "Eastern Province" = "#E7298A",
  "Unknown" = "#7F7F7F"
)
tip.col <- pal[as.character(region)]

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
  }
}

plot_dendro <- function(hc.obj, label, file.prefix) {
  tree <- as.phylo(hc.obj)
  fig.height <- max(10, length(tree$tip.label) * 0.24)
  tree.depth <- max(node.depth.edgelength(tree))
  legend.labels <- paste0(levels(region), " (n=", as.integer(region.counts[levels(region)]), ")")

  for (ext in c("png", "pdf")) {
    fp <- file.path(out.dir, paste0(file.prefix, ".", ext))
    if (ext == "png") png(fp, width = 14, height = fig.height, units = "in", res = 300)
    else pdf(fp, width = 14, height = fig.height)

    layout(matrix(c(1, 2), nrow = 2), heights = c(6, 1.1))
    par(mar = c(4, 1, 3, 8))
    plot.phylo(tree,
               type = "phylogram",
               direction = "rightwards",
               show.tip.label = FALSE,
               edge.width = 1.3,
               no.margin = FALSE,
               x.lim = c(0, tree.depth * 1.42),
               main = paste0("Millet dendrogram (", label, ", macro-regions + unknown)"))
    abline(v = pretty(c(0, tree.depth), n = 5), col = "#ECECEC", lty = 3)
    mtext("Genetic distance (1 - IBS)", side = 1, line = 2.2, cex = 0.9)

    pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
    tip.idx <- seq_len(length(tree$tip.label))
    tip.labels <- tree$tip.label
    tip.x <- pp$xx[tip.idx]
    tip.y <- pp$yy[tip.idx]
    tip.regions <- region[tip.labels]
    tip.cols <- pal[as.character(tip.regions)]
    offset <- diff(pp$x.lim) * 0.02
    label.x <- max(tip.x) + offset * 1.4

    segments(tip.x, tip.y, tip.x + offset, tip.y, col = tip.cols, lwd = 2, xpd = NA)
    points(tip.x, tip.y, pch = 16, cex = 0.8, col = tip.cols, xpd = NA)
    text(rep(label.x, length(tip.y)), tip.y,
         labels = tip.labels, adj = 0, cex = 0.74, xpd = NA, col = "#1F1F1F")

    par(mar = c(0, 1, 0, 1))
    plot.new()
    legend("center", legend = legend.labels, fill = pal[levels(region)],
           border = NA, cex = 0.92, bty = "n", ncol = 2,
           title = "Macro-region")
    dev.off()
    cat("Wrote:", fp, "\n")
  }
}

plot_dendro(hc, "UPGMA", "Dendrogram_UPGMA_MacroRegions_WithUnknown")
plot_dendro(hc.ward, "Ward.D2", "Dendrogram_Ward_MacroRegions_WithUnknown")

cl2 <- cutree(hc.ward, k = 2)
cl4 <- cutree(hc.ward, k = 4)
out.df <- data.frame(
  Sample = ids,
  Original_Region = orig.region,
  Macro_Region = as.character(region),
  SourceDonor = source.donor,
  ADMIXTURE_K2_proxy = admx.k2,
  Hclust_Ward_K2 = cl2,
  Hclust_Ward_K4 = cl4,
  stringsAsFactors = FALSE
)
write.table(out.df, file.path(tab.dir, "Table_Dendrogram_Clusters.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote:", file.path(tab.dir, "Table_Dendrogram_Clusters.tsv"), "\n")
