#!/usr/bin/env python3
"""
13 — Kinship and IBD Heatmaps
Generate clustered heatmaps for:
  - Observed relationship matrix from PLINK .rel
  - Identity-by-descent sharing matrix from PLINK .genome
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

BASE_DIR = "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
KIN_DIR = os.path.join(BASE_DIR, "03_Population_Genetics/kinship_ibd")
OUT_DIR = os.path.join(BASE_DIR, "04_Visualizations/Kinship_IBD")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "savefig.dpi": 300,
    "figure.facecolor": "white",
})


def figure_size(n_samples):
    side = min(22, max(12, n_samples * 0.34))
    return (side, side)


def save_clustergrid(grid, stem):
    for ext in ("png", "pdf"):
        grid.fig.savefig(
            os.path.join(OUT_DIR, f"{stem}.{ext}"),
            bbox_inches="tight",
            pad_inches=0.12,
        )
    plt.close(grid.fig)
    print(f"  Wrote: {stem}.png/.pdf")


def save_figure(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(
            os.path.join(OUT_DIR, f"{stem}.{ext}"),
            bbox_inches="tight",
            pad_inches=0.12,
        )
    plt.close(fig)
    print(f"  Wrote: {stem}.png/.pdf")


def draw_clustered_heatmap(matrix, stem, title, cmap, cbar_label, vmin=None, vmax=None):
    n_samples = len(matrix)
    figsize = figure_size(n_samples)
    matrix = matrix.copy()
    matrix.index.name = None
    matrix.columns.name = None

    grid = sns.clustermap(
        matrix,
        cmap=cmap,
        metric="euclidean",
        method="ward",
        linewidths=0,
        xticklabels=True,
        yticklabels=True,
        figsize=figsize,
        vmin=vmin,
        vmax=vmax,
        dendrogram_ratio=(0.16, 0.16),
        cbar_pos=(0.02, 0.76, 0.05, 0.16),
        cbar_kws={"label": cbar_label},
    )

    grid.fig.subplots_adjust(top=0.95)
    grid.ax_heatmap.set_xlabel("")
    grid.ax_heatmap.set_ylabel("")
    grid.ax_heatmap.tick_params(axis="x", labelrotation=90, labelsize=8)
    grid.ax_heatmap.tick_params(axis="y", labelrotation=0, labelsize=8)
    grid.cax.tick_params(labelsize=8)
    grid.ax_col_dendrogram.set_title(title, fontsize=15, fontweight="bold", pad=16)
    save_clustergrid(grid, stem)


def draw_plain_heatmap(matrix, stem, title, cmap, cbar_label, vmin=None, vmax=None):
    n_samples = len(matrix)
    figsize = figure_size(n_samples)
    matrix = matrix.copy()
    matrix.index.name = None
    matrix.columns.name = None

    fig, ax = plt.subplots(figsize=figsize)
    sns.heatmap(
        matrix,
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        xticklabels=True,
        yticklabels=True,
        cbar_kws={"label": cbar_label},
        ax=ax,
    )
    ax.set_title(title, fontsize=15, fontweight="bold", pad=14)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="x", labelrotation=90, labelsize=8)
    ax.tick_params(axis="y", labelrotation=0, labelsize=8)
    fig.tight_layout()
    save_figure(fig, stem)


def load_kinship_matrix():
    rel_file = os.path.join(KIN_DIR, "millet_kinship.rel")
    id_file = os.path.join(KIN_DIR, "millet_kinship.rel.id")
    if not (os.path.exists(rel_file) and os.path.exists(id_file)):
        raise FileNotFoundError(f"Missing kinship input: {rel_file} or {id_file}")

    rel_matrix = pd.read_csv(rel_file, sep=r"\s+", header=None)
    ids = pd.read_csv(id_file, sep=r"\s+", header=None)
    sample_ids = ids.iloc[:, 1].astype(str).tolist()
    rel_matrix.index = sample_ids
    rel_matrix.columns = sample_ids
    return rel_matrix


def load_ibd_matrix():
    ibd_file = os.path.join(KIN_DIR, "millet_ibd.genome")
    if not os.path.exists(ibd_file):
        raise FileNotFoundError(f"Missing IBD input: {ibd_file}")

    ibd_df = pd.read_csv(ibd_file, sep=r"\s+")
    samples = sorted(set(ibd_df["IID1"]).union(set(ibd_df["IID2"])))
    matrix = pd.DataFrame(np.eye(len(samples)), index=samples, columns=samples)

    for row in ibd_df.itertuples(index=False):
        matrix.loc[row.IID1, row.IID2] = row.PI_HAT
        matrix.loc[row.IID2, row.IID1] = row.PI_HAT

    return matrix


def main():
    print("\n=== Plotting Kinship Heatmap ===")
    kinship = load_kinship_matrix()
    draw_clustered_heatmap(
        kinship,
        "Kinship_Heatmap_Clustermap",
        "Kinship Clustermap",
        "YlGnBu",
        "Kinship coefficient",
    )
    draw_plain_heatmap(
        kinship,
        "Kinship_Heatmap_Plain",
        "Kinship Heatmap",
        "YlGnBu",
        "Kinship coefficient",
    )

    print("\n=== Plotting IBD Heatmap ===")
    ibd = load_ibd_matrix()
    draw_clustered_heatmap(
        ibd,
        "IBD_Heatmap_Clustermap",
        "IBD Clustermap",
        "Reds",
        "PI_HAT",
        vmin=0.0,
        vmax=1.0,
    )
    draw_plain_heatmap(
        ibd,
        "IBD_Heatmap_Plain",
        "IBD Heatmap",
        "Reds",
        "PI_HAT",
        vmin=0.0,
        vmax=1.0,
    )

    print(f"\nAll kinship and IBD heatmaps saved to: {OUT_DIR}")


if __name__ == "__main__":
    main()
