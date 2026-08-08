#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ape); library(RColorBrewer)
})

base    <- "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
ibs.f   <- file.path(base, "03_Population_Genetics/distance/millet_ibs_distance.mibs")
ids.f   <- file.path(base, "03_Population_Genetics/distance/millet_ibs_distance.mibs.id")
pass.f  <- file.path(base, "passport.csv")
out.dir <- file.path(base, "04_Visualizations/Phylo_Trees")
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

ibs <- as.matrix(read.table(ibs.f, header = FALSE))
ids <- read.table(ids.f, header = FALSE, stringsAsFactors = FALSE)$V1
rownames(ibs) <- colnames(ibs) <- ids
d <- as.dist(1 - ibs)

pass <- read.table(pass.f, header = TRUE, sep = "\t", quote = "",
                   stringsAsFactors = FALSE, check.names = FALSE,
                   na.strings = c("", "NA"), fill = TRUE, comment.char = "")
pass$Sample_ID <- gsub(" ", "", pass$Code)
map <- pass[match(ids, pass$Sample_ID), ]
region <- ifelse(is.na(map[["Collection Cite"]]) | map[["Collection Cite"]] == "",
                 "Unknown", map[["Collection Cite"]])

# Group small/duplicate region labels for clearer legend
region <- gsub("S\\.province", "Southern province", region)
region <- gsub("AL-taif", "Al-Taif", region)
region.order <- names(sort(table(region), decreasing = TRUE))
region <- factor(region, levels = region.order)

# Distinct, accessible palette (Set1 + Dark2 + Paired up to 16 levels)
n.lev <- length(levels(region))
pal.base <- c(brewer.pal(8, "Set1"), brewer.pal(8, "Dark2"))
pal <- pal.base[seq_len(n.lev)]
names(pal) <- levels(region)
tip.col <- pal[as.character(region)]

# === Trees ===
nj.tree   <- nj(d)
upgma.tree <- as.phylo(hclust(d, method = "average"))
ward.tree  <- as.phylo(hclust(d, method = "ward.D2"))

# Midpoint-root NJ for the "rooted" view
nj.rooted <- phytools_midpoint <- tryCatch(
  ape::root(nj.tree, outgroup = nj.tree$tip.label[which.max(rowSums(as.matrix(d)))], resolve.root = TRUE),
  error = function(e) nj.tree
)

# Helper: plot tree with consistent style + legend below
plot_tree <- function(tree, type, file_prefix, title, lab.cex = 0.65, legend.ncol = 4) {
  for (ext in c("png", "pdf")) {
    fp <- file.path(out.dir, paste0(file_prefix, ".", ext))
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
    # Filled circle "nodes" at the tips
    tiplabels(pch = 21, bg = tip.col, col = "black", cex = 1.0,
              adj = c(0.5, 0.5))
    if (type == "phylogram") add.scale.bar(cex = 0.7)

    par(mar = c(0, 1, 0, 1))
    plot.new()
    legend("center", legend = levels(region), pt.bg = pal, col = "black",
           pch = 21, ncol = legend.ncol, cex = 0.78, bty = "n",
           title = "Collection region (passport)")
    dev.off()
    cat("Wrote:", fp, "\n")
  }
}

# 1. Rooted phylogram from UPGMA (ultrametric — visualises divergence)
plot_tree(upgma.tree, "phylogram",
          "Tree_Rooted_UPGMA",
          "Millet rooted UPGMA tree (1 - IBS)")

# 2. Rooted phylogram from Ward.D2
plot_tree(ward.tree, "phylogram",
          "Tree_Rooted_WardD2",
          "Millet rooted Ward.D2 tree (1 - IBS)")

# 3. Rooted NJ tree (midpoint-rooted equivalent via furthest-leaf outgroup)
plot_tree(nj.rooted, "phylogram",
          "Tree_Rooted_NJ",
          "Millet rooted NJ tree (1 - IBS)")

# 4. Unrooted NJ (classical lattice)
plot_tree(nj.tree, "unrooted",
          "Tree_Unrooted_NJ",
          "Millet unrooted NJ tree (1 - IBS)")

# 5. Fan (circular unrooted) NJ
plot_tree(nj.tree, "fan",
          "Tree_Fan_NJ",
          "Millet circular NJ tree (1 - IBS)",
          lab.cex = 0.7)

# Save trees in Newick for reuse
write.tree(nj.tree,    file.path(out.dir, "millet_NJ.nwk"))
write.tree(upgma.tree, file.path(out.dir, "millet_UPGMA.nwk"))
write.tree(ward.tree,  file.path(out.dir, "millet_Ward.nwk"))
cat("Wrote:", file.path(out.dir, "*.nwk"), "\n")
