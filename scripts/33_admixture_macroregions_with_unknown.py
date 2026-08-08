#!/usr/bin/env python3

import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

warnings.filterwarnings("ignore")


BASE_DIR = "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
ADM_DIR = os.path.join(BASE_DIR, "03_Population_Genetics", "admixture")
FAM_FILE = os.path.join(BASE_DIR, "02_QC_Filtering", "millet_filtered.fam")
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
    "Admixture",
)
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "savefig.dpi": 300,
    "figure.facecolor": "white",
})

OPTIMAL_K = 2
K_RANGE = [2, 3, 4, 5, 6]
REGION_ORDER = ["Southern", "Western", "Central", "Eastern Province", "Unknown"]
REGION_COLORS = {
    "Southern": "#D95F02",
    "Western": "#1B9E77",
    "Central": "#7570B3",
    "Eastern Province": "#E7298A",
    "Unknown": "#7F7F7F",
}


fam_df = pd.read_csv(
    FAM_FILE,
    sep=r"\s+",
    header=None,
    names=["FID", "Sample_ID", "PID", "MID", "Sex", "Pheno"],
)

meta_df = pd.read_csv(META_FILE, sep="\t")
meta_df["Include_In_Iteration"] = (
    meta_df["Include_In_Iteration"].astype(str).str.strip().str.lower() == "true"
)
meta_df = meta_df[meta_df["Include_In_Iteration"]].copy()
meta_df["Merged_Region"] = pd.Categorical(
    meta_df["Merged_Region"], categories=REGION_ORDER, ordered=True
)


def load_q(k):
    q_file = os.path.join(ADM_DIR, f"millet_filtered.{k}.Q")
    q_df = pd.read_csv(q_file, sep=r"\s+", header=None)
    q_df.columns = [f"K{i+1}" for i in range(k)]
    return pd.concat([fam_df[["Sample_ID"]], q_df], axis=1)


def sort_by_region_and_ancestry(df, k):
    df = df.merge(meta_df[["Sample_ID", "Merged_Region"]], on="Sample_ID", how="inner").copy()
    k_cols = [f"K{i+1}" for i in range(k)]
    df["dom"] = df[k_cols].idxmax(axis=1)
    df["dom_val"] = df[k_cols].max(axis=1)
    return df.sort_values(
        ["Merged_Region", "dom", "dom_val", "Sample_ID"],
        ascending=[True, True, False, True],
    ).reset_index(drop=True)


def get_ancestry_palette(k):
    fixed_colors = [
        "#1565C0", "#C62828", "#2E7D32", "#E65100", "#6A1B9A",
        "#00838F", "#F9A825", "#37474F", "#AD1457", "#558B2F",
    ]
    return fixed_colors[:k]


def region_boundaries(df):
    counts = df["Merged_Region"].value_counts().reindex(REGION_ORDER).fillna(0).astype(int)
    boundaries = []
    centers = []
    start = 0
    for region in REGION_ORDER:
        n = counts[region]
        if n == 0:
            continue
        end = start + n
        boundaries.append(end - 0.5)
        centers.append((region, start + (n - 1) / 2.0, n))
        start = end
    return boundaries[:-1], centers


def figure_width(n_samples):
    return min(24, max(16, 0.38 * n_samples))


def bboxes_overlap(box_a, box_b, pad=4):
    return not (
        box_a.x1 + pad < box_b.x0
        or box_a.x0 - pad > box_b.x1
        or box_a.y1 + pad < box_b.y0
        or box_a.y0 - pad > box_b.y1
    )


def draw_region_labels(ax, centers):
    transform = ax.get_xaxis_transform()
    fig = ax.figure
    y_levels = (1.03, 1.065, 1.10)
    x_offsets = (0.0, -0.8, 0.8, -1.6, 1.6, -2.4, 2.4)
    x_min, x_max = ax.get_xlim()
    placed_boxes = []
    placed_labels = []

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    for region, center, n in centers:
        text = ax.text(
            center,
            y_levels[0],
            f"{region}\n(n={n})",
            ha="center",
            va="bottom",
            fontsize=9,
            color=REGION_COLORS[region],
            fontweight="bold",
            linespacing=1.0,
            clip_on=False,
            transform=transform,
            zorder=7,
        )

        chosen_x = center
        chosen_y = y_levels[0]
        chosen_box = None

        for y in y_levels:
            collision_free = False
            for dx in x_offsets:
                candidate_x = min(max(center + dx, x_min + 0.4), x_max - 0.4)
                text.set_position((candidate_x, y))
                fig.canvas.draw()
                candidate_box = text.get_window_extent(renderer=renderer).expanded(1.02, 1.08)
                if all(not bboxes_overlap(candidate_box, other_box) for other_box in placed_boxes):
                    chosen_x = candidate_x
                    chosen_y = y
                    chosen_box = candidate_box
                    collision_free = True
                    break
            if collision_free:
                break

        if chosen_box is None:
            text.set_position((center, y_levels[-1]))
            fig.canvas.draw()
            chosen_x = center
            chosen_y = y_levels[-1]
            chosen_box = text.get_window_extent(renderer=renderer).expanded(1.02, 1.08)
        else:
            text.set_position((chosen_x, chosen_y))

        placed_boxes.append(chosen_box)
        placed_labels.append((region, center, chosen_x, chosen_y))

    for region, center, label_x, label_y in placed_labels:
        if abs(center - label_x) > 0.01 or abs(label_y - y_levels[0]) > 1e-6:
            ax.plot(
                [center, label_x],
                [1.005, label_y - 0.01],
                color=REGION_COLORS[region],
                lw=0.8,
                alpha=0.85,
                transform=transform,
                clip_on=False,
                solid_capstyle="round",
                zorder=6,
            )


def add_region_band(ax, df):
    boundaries, centers = region_boundaries(df)
    for boundary in boundaries:
        ax.axvline(boundary, color="#FFFFFF", lw=1.2, zorder=5)
    draw_region_labels(ax, centers)


def save_current(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT_DIR, f"{stem}.{ext}"), bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    print(f"  Wrote: {stem}.png/.pdf")


def plot_single_k(k):
    df = sort_by_region_and_ancestry(load_q(k), k)
    n = len(df)
    k_cols = [f"K{i+1}" for i in range(k)]
    colors = get_ancestry_palette(k)

    fig, ax = plt.subplots(figsize=(figure_width(n), 6.4))
    bottom = np.zeros(n)
    for i, col in enumerate(k_cols):
        ax.bar(np.arange(n), df[col], bottom=bottom, width=1.0, color=colors[i], edgecolor="none")
        bottom += df[col].values

    ax.set_xticks(np.arange(n))
    ax.set_xticklabels(df["Sample_ID"], rotation=90, fontsize=8)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(0, 1.0)
    add_region_band(ax, df)
    ax.set_ylabel("Ancestry fraction", fontweight="bold", fontsize=12)
    ax.set_title(
        "ADMIXTURE K=2",
        fontweight="bold",
        fontsize=13,
        pad=24,
    )
    sns.despine(ax=ax)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_current(fig, "Admixture_K2_MacroRegions_WithUnknown")
    return df


def plot_multi_k(k_list, ordered_samples):
    n = len(ordered_samples)
    fig, axes = plt.subplots(
        len(k_list),
        1,
        figsize=(figure_width(n), 2.9 * len(k_list)),
        sharex=True,
    )
    if len(k_list) == 1:
        axes = [axes]

    order_df = sort_by_region_and_ancestry(load_q(OPTIMAL_K), OPTIMAL_K)
    boundaries, centers = region_boundaries(order_df)

    for ax, k in zip(axes, k_list):
        df = load_q(k).merge(meta_df[["Sample_ID", "Merged_Region"]], on="Sample_ID", how="inner")
        df["Merged_Region"] = pd.Categorical(df["Merged_Region"], categories=REGION_ORDER, ordered=True)
        df = df.set_index("Sample_ID").loc[ordered_samples].reset_index()
        k_cols = [f"K{i+1}" for i in range(k)]
        colors = get_ancestry_palette(k)
        bottom = np.zeros(n)
        for i, col in enumerate(k_cols):
            ax.bar(np.arange(n), df[col], bottom=bottom, width=1.0, color=colors[i], edgecolor="none")
            bottom += df[col].values
        for boundary in boundaries:
            ax.axvline(boundary, color="#FFFFFF", lw=1.2, zorder=5)
        ax.set_xlim(-0.5, n - 0.5)
        ax.set_ylim(0, 1.0)
        ax.set_ylabel(f"K={k}", fontweight="bold", fontsize=11, rotation=0, labelpad=26, va="center")
        ax.set_yticks([])
        sns.despine(ax=ax, left=True)

    draw_region_labels(axes[0], centers)

    axes[-1].set_xticks(np.arange(n))
    axes[-1].set_xticklabels(ordered_samples, rotation=90, fontsize=8)
    fig.suptitle(
        "ADMIXTURE structure progression — Macro-regions with unknown",
        fontweight="bold",
        fontsize=14,
        y=0.99,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save_current(fig, "Admixture_MultiPanel_K2_K6_MacroRegions_WithUnknown")


def plot_cv_errors():
    rows = []
    cv_file = os.path.join(ADM_DIR, "CV_errors_summary.txt")
    with open(cv_file, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or "CV error" not in line:
                continue
            left, right = line.split(":CV error (K=")
            k_part, value_part = right.split("): ")
            rows.append((int(k_part), float(value_part)))
    cv = pd.DataFrame(rows, columns=["K", "CV_Error"]).sort_values("K")

    fig, ax = plt.subplots(figsize=(8.5, 5))
    ax.plot(cv["K"], cv["CV_Error"], marker="o", color="#1565C0", lw=2)
    ax.scatter(cv["K"], cv["CV_Error"], s=55, color="#C62828", zorder=3)
    ax.set_xlabel("K", fontweight="bold")
    ax.set_ylabel("Cross-validation error", fontweight="bold")
    ax.set_title("ADMIXTURE CV error", fontweight="bold", fontsize=13)
    ax.set_xticks(cv["K"])
    ax.grid(axis="y", color="#EFEFEF")
    sns.despine(ax=ax)
    plt.tight_layout()
    save_current(fig, "Admixture_CV_Error_MacroRegions_WithUnknown")


def write_sample_order(df):
    out = df[["Sample_ID", "Merged_Region"]].copy()
    out.to_csv(
        os.path.join(OUT_DIR, "Admixture_MacroRegions_WithUnknown_sample_order.tsv"),
        sep="\t",
        index=False,
    )
    print("  Wrote: Admixture_MacroRegions_WithUnknown_sample_order.tsv")


def main():
    print("Generating Iteration_03 admixture with unknown retained...")
    ordered_df = plot_single_k(OPTIMAL_K)
    ordered_samples = ordered_df["Sample_ID"].tolist()
    plot_multi_k(K_RANGE, ordered_samples)
    plot_cv_errors()
    write_sample_order(ordered_df)
    print(f"All Iteration_03 admixture outputs saved to: {OUT_DIR}")


if __name__ == "__main__":
    main()
