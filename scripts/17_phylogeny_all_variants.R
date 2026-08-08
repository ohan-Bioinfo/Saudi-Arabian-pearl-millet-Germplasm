#!/usr/bin/env Rscript
# 17 — IQ-TREE ML Phylogenetic Trees (8 variants)
# Requires: 17a_run_iqtree.sh to be run first

# ── Read config ──
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly=FALSE), value=TRUE)))
if (length(script_dir) == 0 || script_dir == ".") script_dir <- getwd()
cfg <- list()
for (l in readLines(file.path(script_dir, "config.sh"))) {
    l <- trimws(l)
    if (nchar(l) > 0 && !startsWith(l, "#") && grepl("=", l)) {
        l <- sub("^export\\s+", "", l)
        parts <- strsplit(l, "=", fixed=TRUE)[[1]]
        if (length(parts) >= 2) {
            k <- trimws(parts[1])
            v <- gsub('["\']', '', paste(parts[-1], collapse="="))
            for (ek in names(cfg)) v <- gsub(paste0("$", ek), cfg[[ek]], v, fixed=TRUE)
            for (ek in names(cfg)) v <- gsub(paste0("${", ek, "}"), cfg[[ek]], v, fixed=TRUE)
            cfg[[k]] <- v
        }
    }
}
BASE_DIR    <- cfg[["BASE_DIR"]]
CROP_NAME   <- cfg[["CROP_NAME"]]
CROP_PREFIX <- cfg[["CROP_PREFIX"]]

suppressPackageStartupMessages({ library(ape); library(phangorn); library(ggtree); library(ggplot2) })

TREE_FILE <- file.path(BASE_DIR, paste0("03_Population_Genetics/phylogeny/", CROP_PREFIX, "_iqtree.treefile"))
OUT_DIR   <- file.path(BASE_DIR, "04_Visualizations/Phylogeny")
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

cat("Loading IQ-TREE ML tree...\n")
tree <- read.tree(TREE_FILE)
rooted <- midpoint(tree)

bold_theme <- theme(plot.title = element_text(face="bold", size=14))

# 1. Rooted circular WITH accession labels
cat("1/8 Rooted circular + accessions...\n")
p <- ggtree(rooted, layout="circular", size=0.6, color="#444") +
     geom_tiplab(size=3, offset=0.002, color="#111", fontface="bold") +
     theme_void() + bold_theme +
     ggtitle(paste0(CROP_NAME, " ML Tree — IQ-TREE (Circular, Accessions)"))
ggsave(file.path(OUT_DIR, "ML_rooted_circular_labels.png"), p, width=12, height=12, dpi=300)

# 2. Rooted circular WITHOUT labels
cat("2/8 Rooted circular - no labels...\n")
p <- ggtree(rooted, layout="circular", size=0.6, color="#444") +
     geom_tippoint(size=2.5, color="#1565C0") +
     theme_void() + bold_theme +
     ggtitle(paste0(CROP_NAME, " ML Tree — IQ-TREE (Circular)"))
ggsave(file.path(OUT_DIR, "ML_rooted_circular_nolabel.png"), p, width=12, height=12, dpi=300)

# 3. Rooted rectangular WITH labels
cat("3/8 Rooted rectangular + accessions...\n")
p <- ggtree(rooted, layout="rectangular", size=0.6, color="#444") +
     geom_tiplab(size=3, offset=0.001, color="#111", fontface="bold") +
     theme_tree2() + bold_theme +
     ggtitle(paste0(CROP_NAME, " ML Tree — IQ-TREE (Rectangular, Accessions)"))
ggsave(file.path(OUT_DIR, "ML_rooted_rectangular_labels.png"), p, width=10, height=14, dpi=300)

# 4. Rooted rectangular WITHOUT labels
cat("4/8 Rooted rectangular - no labels...\n")
p <- ggtree(rooted, layout="rectangular", size=0.6, color="#444") +
     geom_tippoint(size=2.5, color="#1565C0") +
     theme_tree2() + bold_theme +
     ggtitle(paste0(CROP_NAME, " ML Tree — IQ-TREE (Rectangular)"))
ggsave(file.path(OUT_DIR, "ML_rooted_rectangular_nolabel.png"), p, width=10, height=14, dpi=300)

# 5. Unrooted WITH labels
cat("5/8 Unrooted + accessions...\n")
p <- ggtree(tree, layout="unrooted", size=0.6, color="#444") +
     geom_tiplab(size=3, color="#111", fontface="bold") +
     theme_void() + bold_theme +
     ggtitle(paste0(CROP_NAME, " ML Tree — IQ-TREE (Unrooted, Accessions)"))
ggsave(file.path(OUT_DIR, "ML_unrooted_labels.png"), p, width=14, height=14, dpi=300)

# 6. Unrooted WITHOUT labels
cat("6/8 Unrooted - no labels...\n")
p <- ggtree(tree, layout="unrooted", size=0.6, color="#444") +
     geom_tippoint(size=2.5, color="#1565C0") +
     theme_void() + bold_theme +
     ggtitle(paste0(CROP_NAME, " ML Tree — IQ-TREE (Unrooted)"))
ggsave(file.path(OUT_DIR, "ML_unrooted_nolabel.png"), p, width=14, height=14, dpi=300)

# 7. Fan WITH labels
cat("7/8 Fan + accessions...\n")
p <- ggtree(rooted, layout="fan", size=0.6, color="#444", open.angle=15) +
     geom_tiplab(size=3, offset=0.002, color="#111", fontface="bold") +
     theme_void() + bold_theme +
     ggtitle(paste0(CROP_NAME, " ML Tree — IQ-TREE (Fan, Accessions)"))
ggsave(file.path(OUT_DIR, "ML_fan_labels.png"), p, width=14, height=14, dpi=300)

# 8. Fan WITHOUT labels
cat("8/8 Fan - no labels...\n")
p <- ggtree(rooted, layout="fan", size=0.6, color="#444", open.angle=15) +
     geom_tippoint(size=2.5, color="#1565C0") +
     theme_void() + bold_theme +
     ggtitle(paste0(CROP_NAME, " ML Tree — IQ-TREE (Fan)"))
ggsave(file.path(OUT_DIR, "ML_fan_nolabel.png"), p, width=14, height=14, dpi=300)

cat("\nAll 8 IQ-TREE phylogenetic variants saved to:", OUT_DIR, "\n")
