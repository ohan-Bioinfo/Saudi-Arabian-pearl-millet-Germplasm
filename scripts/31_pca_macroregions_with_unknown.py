#!/usr/bin/env python3

import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse
from scipy.spatial import ConvexHull

warnings.filterwarnings("ignore")

try:
    from adjustText import adjust_text
    HAS_ADJUSTTEXT = True
except ImportError:
    HAS_ADJUSTTEXT = False


BASE_DIR = "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
PCA_DIR = os.path.join(BASE_DIR, "03_Population_Genetics", "pca")
META_FILE = os.path.join(
    BASE_DIR,
    "04_Visualizations",
    "Iteration_03_MacroRegions_WithUnknown",
    "metadata",
    "passport_macroregions.tsv",
)
OUT_DIR = os.path.join(
    BASE_DIR,
    "04_Visualizations",
    "Iteration_03_MacroRegions_WithUnknown",
    "PCA",
)
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "savefig.dpi": 300,
    "figure.facecolor": "white",
    "axes.facecolor": "#FBFBFB",
})

REGION_ORDER = ["Southern", "Western", "Central", "Eastern Province", "Unknown"]
REGION_COLORS = {
    "Southern": "#D95F02",
    "Western": "#1B9E77",
    "Central": "#7570B3",
    "Eastern Province": "#E7298A",
    "Unknown": "#7F7F7F",
}
REGION_MARKERS = {
    "Southern": "o",
    "Western": "s",
    "Central": "^",
    "Eastern Province": "D",
    "Unknown": "X",
}


def load_inputs():
    evec = pd.read_csv(os.path.join(PCA_DIR, "millet_pca.eigenvec"), sep=r"\s+")
    eval_ = pd.read_csv(os.path.join(PCA_DIR, "millet_pca.eigenval"), header=None, names=["val"])
    var_exp = (eval_["val"] / eval_["val"].sum() * 100).tolist()

    meta = pd.read_csv(META_FILE, sep="\t")
    meta["Include_In_Iteration"] = (
        meta["Include_In_Iteration"].astype(str).str.strip().str.lower() == "true"
    )
    meta = meta[meta["Include_In_Iteration"]].copy()

    df = evec.merge(meta[["Sample_ID", "Merged_Region"]], left_on="IID", right_on="Sample_ID", how="inner")
    df["Merged_Region"] = pd.Categorical(df["Merged_Region"], categories=REGION_ORDER, ordered=True)
    df = df.sort_values(["Merged_Region", "IID"]).reset_index(drop=True)
    df["Label"] = df["IID"]

    return df, var_exp


def add_labels(ax, sub_df):
    texts = []
    for _, row in sub_df.iterrows():
        texts.append(
            ax.text(
                row["PC1"],
                row["PC2"],
                row["Label"],
                fontsize=7,
                color="#222222",
                zorder=20,
                ha="left",
                va="bottom",
            )
        )
    if HAS_ADJUSTTEXT and texts:
        adjust_text(
            texts,
            ax=ax,
            arrowprops=dict(arrowstyle="-", color="#B9B9B9", lw=0.35),
            force_text=0.4,
            force_points=0.2,
        )


def add_group_scatter(ax, df):
    for region in REGION_ORDER:
        sub = df[df["Merged_Region"] == region]
        if sub.empty:
            continue
        ax.scatter(
            sub["PC1"],
            sub["PC2"],
            s=96 if region == "Unknown" else 92,
            c=REGION_COLORS[region],
            marker=REGION_MARKERS[region],
            edgecolors="white",
            linewidths=0.8,
            alpha=0.9 if region == "Unknown" else 0.88,
            zorder=12 if region == "Unknown" else 10,
        )


def add_convex_hulls(ax, df):
    for region in REGION_ORDER:
        sub = df[df["Merged_Region"] == region]
        if len(sub) < 3:
            continue
        points = sub[["PC1", "PC2"]].to_numpy()
        if np.linalg.matrix_rank(points - points.mean(axis=0)) < 2:
            continue
        hull = ConvexHull(points)
        hull_points = points[hull.vertices]
        hull_points = np.vstack([hull_points, hull_points[0]])
        ax.fill(
            hull_points[:, 0],
            hull_points[:, 1],
            color=REGION_COLORS[region],
            alpha=0.10 if region == "Unknown" else 0.12,
            zorder=2,
        )
        ax.plot(
            hull_points[:, 0],
            hull_points[:, 1],
            color=REGION_COLORS[region],
            lw=1.4,
            alpha=0.8,
            zorder=3,
        )


def covariance_ellipse(points, n_std=1.75):
    cov = np.cov(points, rowvar=False)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    width, height = 2 * n_std * np.sqrt(np.maximum(vals, 0))
    center = points.mean(axis=0)
    return center, width, height, theta


def add_ellipses(ax, df):
    for region in REGION_ORDER:
        sub = df[df["Merged_Region"] == region]
        if len(sub) < 3:
            continue
        points = sub[["PC1", "PC2"]].to_numpy()
        if np.linalg.matrix_rank(points - points.mean(axis=0)) < 2:
            continue
        center, width, height, theta = covariance_ellipse(points)
        ell = Ellipse(
            xy=center,
            width=width,
            height=height,
            angle=theta,
            facecolor=REGION_COLORS[region],
            edgecolor=REGION_COLORS[region],
            alpha=0.10 if region == "Unknown" else 0.12,
            lw=1.5,
            zorder=2,
        )
        ax.add_patch(ell)
        ax.plot(center[0], center[1], marker="+", ms=10, mew=1.4, color=REGION_COLORS[region], zorder=4)


def make_legend(ax, df):
    counts = df["Merged_Region"].value_counts().reindex(REGION_ORDER).fillna(0).astype(int)
    handles = [
        Line2D(
            [0],
            [0],
            marker=REGION_MARKERS[region],
            color="none",
            markerfacecolor=REGION_COLORS[region],
            markeredgecolor="white",
            markeredgewidth=0.8,
            markersize=9,
            label=f"{region} (n={counts[region]})",
        )
        for region in REGION_ORDER
        if counts[region] > 0
    ]
    ax.legend(
        handles=handles,
        title="Macro-region",
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        frameon=False,
        borderaxespad=0,
    )


def style_axes(ax, title, var_exp):
    ax.set_xlabel(f"PC1 ({var_exp[0]:.2f}% variance)", fontweight="bold", fontsize=12)
    ax.set_ylabel(f"PC2 ({var_exp[1]:.2f}% variance)", fontweight="bold", fontsize=12)
    ax.set_title(title, fontweight="bold", fontsize=13, pad=12)
    ax.axhline(0, color="#E4E4E4", lw=0.8, zorder=1)
    ax.axvline(0, color="#E4E4E4", lw=0.8, zorder=1)
    ax.grid(True, which="major", color="#EFEFEF", linewidth=0.7)
    sns.despine(ax=ax)


def save_figure(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT_DIR, f"{stem}.{ext}"), bbox_inches="tight")
    plt.close(fig)
    print(f"  Wrote: {stem}.png/.pdf")


def make_plot(df, var_exp, stem, title, overlay_fn=None):
    fig, ax = plt.subplots(figsize=(11.5, 8.6))
    if overlay_fn is not None:
        overlay_fn(ax, df)
    add_group_scatter(ax, df)
    add_labels(ax, df)
    style_axes(ax, title, var_exp)
    make_legend(ax, df)
    plt.tight_layout()
    save_figure(fig, stem)


def make_triptych(df, var_exp):
    fig, axes = plt.subplots(1, 3, figsize=(22, 7.4), sharex=True, sharey=True)
    panels = [
        ("Standard", None),
        ("Convex Hull", add_convex_hulls),
        ("Ellipse", add_ellipses),
    ]
    for ax, (panel_title, overlay_fn) in zip(axes, panels):
        if overlay_fn is not None:
            overlay_fn(ax, df)
        add_group_scatter(ax, df)
        add_labels(ax, df)
        style_axes(ax, f"PC1 vs PC2 — {panel_title}", var_exp)
    make_legend(axes[-1], df)
    fig.suptitle("Millet PCA (Iteration 03 Macro-regions with Unknown)", fontweight="bold", fontsize=15, y=1.02)
    plt.tight_layout()
    save_figure(fig, "PCA_MacroRegions_WithUnknown_MultiStyle_PC1_PC2")


def main():
    df, var_exp = load_inputs()
    print(f"Using {len(df)} samples for Iteration_03 PCA with Unknown.")

    make_plot(
        df,
        var_exp,
        "PCA_MacroRegions_WithUnknown_Standard_PC1_PC2",
        "Millet PCA — Macro-regions with unknown (PC1 vs PC2)",
    )
    make_plot(
        df,
        var_exp,
        "PCA_MacroRegions_WithUnknown_ConvexHull_PC1_PC2",
        "Millet PCA — Macro-regions with unknown and convex hulls (PC1 vs PC2)",
        overlay_fn=add_convex_hulls,
    )
    make_plot(
        df,
        var_exp,
        "PCA_MacroRegions_WithUnknown_Ellipse_PC1_PC2",
        "Millet PCA — Macro-regions with unknown and ellipses (PC1 vs PC2)",
        overlay_fn=add_ellipses,
    )
    make_triptych(df, var_exp)

    coords = df[["IID", "Merged_Region", "PC1", "PC2"]].rename(columns={"IID": "Sample_ID"})
    coords.to_csv(os.path.join(OUT_DIR, "PCA_MacroRegions_WithUnknown_PC1_PC2_coordinates.tsv"), sep="\t", index=False)
    print("  Wrote: PCA_MacroRegions_WithUnknown_PC1_PC2_coordinates.tsv")
    print(f"All Iteration_03 PCA outputs saved to: {OUT_DIR}")


if __name__ == "__main__":
    main()
