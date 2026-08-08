#!/usr/bin/env Rscript
# 08 — Neighbor-Joining Phylogeny (No Metadata)
# Unrooted and Midpoint-rooted NJ trees

suppressPackageStartupMessages({
    library(ape)
    library(phangorn)
    library(ggtree)
    library(ggplot2)
})

BASE_DIR = "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
DIST_FILE = file.path(BASE_DIR, "03_Population_Genetics/distance/millet_ibs_distance.mibs")
ID_FILE   = file.path(BASE_DIR, "03_Population_Genetics/distance/millet_ibs_distance.mibs.id")
OUT_DIR   = file.path(BASE_DIR, "04_Visualizations/Phylogeny_NoMetadata")
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

cat("Loading IBS Distance Matrix...\n")
dists <- read.table(DIST_FILE, header=FALSE)
ids   <- read.table(ID_FILE, header=FALSE)
rownames(dists) <- ids$V2
colnames(dists) <- ids$V2
D <- as.dist(dists)

cat("Building Neighbor-Joining tree...\n")
nj_tree <- nj(D)
cat("Rooting tree at midpoint...\n")
rooted_tree <- midpoint(nj_tree)

cat("Plotting trees (No Metadata coloring)...\n")
# 1. Circular tree with labels
p1 <- ggtree(rooted_tree, layout="circular", size=0.5, color="#555") +
      geom_tiplab(size=2, offset=0.005, color="#111") +
      theme_void() +
      ggtitle("Millet Neighbor-Joining Tree (Circular)")
ggsave(file.path(OUT_DIR, "millet_nj_tree_circular_NoMetadata.png"), p1, width=12, height=12, dpi=300)

# 2. Rectangular tree with labels
p2 <- ggtree(rooted_tree, layout="rectangular", size=0.5, color="#555") +
      geom_tiplab(size=2.5, offset=0.001, color="#111") +
      theme_tree2() +
      ggtitle("Millet Neighbor-Joining Tree (Rectangular)")
ggsave(file.path(OUT_DIR, "millet_nj_tree_rectangular_NoMetadata.png"), p2, width=10, height=14, dpi=300)

cat("Success! Phylogenetic trees (No Metadata) saved in: ", OUT_DIR, "\n")
