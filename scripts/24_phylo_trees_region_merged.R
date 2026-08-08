#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ape)
  library(RColorBrewer)
})

base <- "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
iter.dir <- file.path(base, "04_Visualizations/Iteration_02_MergedRegions_NoUnknown")
meta.f <- file.path(iter.dir, "metadata/passport_region_merged.tsv")
ibs.f <- file.path(base, "03_Population_Genetics/distance/millet_ibs_distance.mibs")
ids.f <- file.path(base, "03_Population_Genetics/distance/millet_ibs_distance.mibs.id")
out.dir <- file.path(iter.dir, "Phylo_Trees")
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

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
names(region) <- ids

d <- as.dist(1 - ibs)
nj.tree <- nj(d)
upgma.tree <- as.phylo(hclust(d, method = "average"))
ward.tree <- as.phylo(hclust(d, method = "ward.D2"))

outgroup.idx <- which.max(rowSums(as.matrix(d)))
nj.rooted <- tryCatch(
  ape::root(nj.tree, outgroup = nj.tree$tip.label[outgroup.idx], resolve.root = TRUE),
  error = function(e) nj.tree
)

region.levels <- names(sort(table(region), decreasing = TRUE))
region <- factor(region, levels = region.levels)
n.lev <- length(levels(region))
pal.base <- c(brewer.pal(8, "Set1"), brewer.pal(8, "Dark2"))
pal <- pal.base[seq_len(n.lev)]
names(pal) <- levels(region)
tip.col <- pal[as.character(region)]

plot_tree <- function(tree, type, file.prefix, title, lab.cex = 0.68) {
  legend.ncol <- min(3, max(1, ceiling(length(levels(region)) / 3)))
  for (ext in c("png", "pdf")) {
    fp <- file.path(out.dir, paste0(file.prefix, ".", ext))
    w <- if (type %in% c("unrooted", "fan", "radial")) 12 else 11
    h <- if (type %in% c("unrooted", "fan", "radial")) 12 else 10
    if (ext == "png") png(fp, width = w, height = h, units = "in", res = 300)
    else pdf(fp, width = w, height = h)

    layout(matrix(c(1, 2), nrow = 2), heights = c(5, 1.4))
    par(mar = c(1, 1, 3, 1))
    plot.phylo(tree, type = type, tip.color = tip.col,
               cex = lab.cex, edge.width = 1.2,
               no.margin = FALSE, label.offset = 0.0005,
               main = title)
    tiplabels(pch = 21, bg = tip.col, col = "black", cex = 1.0,
              adj = c(0.5, 0.5))
    if (type == "phylogram") add.scale.bar(cex = 0.7)

    par(mar = c(0, 1, 0, 1))
    plot.new()
    legend("center", legend = levels(region), pt.bg = pal, col = "black",
           pch = 21, ncol = legend.ncol, cex = 0.82, bty = "n",
           title = "Merged region")
    dev.off()
    cat("Wrote:", fp, "\n")
  }
}

plot_tree(upgma.tree, "phylogram",
          "Tree_Rooted_UPGMA_RegionMerged",
          "Millet rooted UPGMA tree (merged passport regions)")
plot_tree(ward.tree, "phylogram",
          "Tree_Rooted_WardD2_RegionMerged",
          "Millet rooted Ward.D2 tree (merged passport regions)")
plot_tree(nj.rooted, "phylogram",
          "Tree_Rooted_NJ_RegionMerged",
          "Millet rooted NJ tree (merged passport regions)")
plot_tree(nj.tree, "unrooted",
          "Tree_Unrooted_NJ_RegionMerged",
          "Millet unrooted NJ tree (merged passport regions)")
plot_tree(nj.tree, "fan",
          "Tree_Fan_NJ_RegionMerged",
          "Millet circular NJ tree (merged passport regions)",
          lab.cex = 0.72)

write.tree(nj.tree, file.path(out.dir, "millet_NJ_RegionMerged.nwk"))
write.tree(upgma.tree, file.path(out.dir, "millet_UPGMA_RegionMerged.nwk"))
write.tree(ward.tree, file.path(out.dir, "millet_Ward_RegionMerged.nwk"))
cat("Wrote:", file.path(out.dir, "*.nwk"), "\n")
