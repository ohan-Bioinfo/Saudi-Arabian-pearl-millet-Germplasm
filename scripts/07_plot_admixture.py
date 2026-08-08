#!/usr/bin/env python3
"""
Admixture Visualization (No Metadata)
- Single bar plot for optimal K=2
- Multi-panel plot for K=2 to K=6
Samples are sorted by their ancestry proportions instead of geographic metadata
so ancestral groups are perfectly aligned.
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import os, warnings
warnings.filterwarnings("ignore")

BASE_DIR = "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
ADM_DIR  = os.path.join(BASE_DIR, "03_Population_Genetics/admixture")
FAM_FILE = os.path.join(BASE_DIR, "02_QC_Filtering/millet_filtered.fam")
OUT_DIR  = os.path.join(BASE_DIR, "04_Visualizations/Admixture_NoMetadata")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family":      "DejaVu Sans",
    "savefig.dpi":      300,
    "figure.facecolor": "white",
})

OPTIMAL_K = 2
K_RANGE   = [2, 3, 4, 5, 6]

# Load fam 
fam_df = pd.read_csv(FAM_FILE, sep=r"\s+", header=None,
                     names=["FID","Sample_ID","PID","MID","Sex","Pheno"])

def load_q(k):
    q_file = os.path.join(ADM_DIR, f"millet_filtered.{k}.Q")
    q_df   = pd.read_csv(q_file, sep=r"\s+", header=None)
    q_df.columns = [f"K{i+1}" for i in range(k)]
    return pd.concat([fam_df[["Sample_ID"]], q_df], axis=1)

def sort_by_ancestry(df, k):
    """Sort samples by primary ancestry component for clean alignment."""
    df = df.copy()
    K_cols = [f"K{i+1}" for i in range(k)]
    df["dom"] = df[K_cols].idxmax(axis=1)
    df["dom_val"] = df[K_cols].max(axis=1)
    return df.sort_values(["dom","dom_val"], ascending=[True, False]).reset_index(drop=True)

# ── Colors ────────────────────────────────────────────────────────────
def get_ancestry_palette(k):
    # Fixed rich palette for consistency across multi-panel
    fixed_colors = ["#1565C0", "#C62828", "#2E7D32", "#E65100", "#6A1B9A", "#00838F", "#F9A825", "#37474F", "#AD1457", "#558B2F"]
    return fixed_colors[:k]

# ── Single plot for K=2 ──────────────────────────────────────────────
def plot_single_k(k):
    df = sort_by_ancestry(load_q(k), k)
    n = len(df)
    K_cols = [f"K{i+1}" for i in range(k)]
    colors = get_ancestry_palette(k)

    fig, ax = plt.subplots(figsize=(14, 5))
    bottom = np.zeros(n)
    for i, col in enumerate(K_cols):
        ax.bar(np.arange(n), df[col], bottom=bottom, width=1.0, color=colors[i], edgecolor="none")
        bottom += df[col].values

    ax.set_xticks(np.arange(n))
    ax.set_xticklabels(df["Sample_ID"], rotation=90, fontsize=8)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Ancestry Fraction", fontweight="bold", fontsize=12)
    ax.set_title(f"ADMIXTURE (K={k}) — Ordered by Ancestry (Aligned Colors)", fontweight="bold", fontsize=13)
    sns.despine(ax=ax)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, f"Admixture_K{k}_NoMetadata.png"), bbox_inches="tight")
    plt.close()
    print(f"  ✓ Admixture_K{k}_NoMetadata.png")

# ── Multi-panel ────────────────────────────────────────────────────
def plot_multi_k(k_list):
    # Sort samples by the optimal K structure to fix the sample order for all panels
    order_df = sort_by_ancestry(load_q(OPTIMAL_K), OPTIMAL_K)
    sample_order = order_df["Sample_ID"].tolist()
    n = len(sample_order)

    fig, axes = plt.subplots(len(k_list), 1, figsize=(14, 2.5 * len(k_list)), sharex=True)
    if len(k_list) == 1: axes = [axes]

    for ax, k in zip(axes, k_list):
        df = load_q(k).set_index("Sample_ID").loc[sample_order].reset_index()
        K_cols = [f"K{i+1}" for i in range(k)]
        colors = get_ancestry_palette(k)
        bottom = np.zeros(n)
        for i, col in enumerate(K_cols):
            ax.bar(np.arange(n), df[col], bottom=bottom, width=1.0, color=colors[i], edgecolor="none")
            bottom += df[col].values
        ax.set_xlim(-0.5, n - 0.5)
        ax.set_ylim(0, 1)
        ax.set_ylabel(f"K={k}", fontweight="bold", fontsize=11, rotation=0, labelpad=30, va="center")
        ax.set_yticks([])
        sns.despine(ax=ax, left=True)

    axes[-1].set_xticks(np.arange(n))
    axes[-1].set_xticklabels(sample_order, rotation=90, fontsize=8)
    fig.suptitle("ADMIXTURE Structure progression (Aligned and Sorted by Ancestry)", fontweight="bold", fontsize=14, y=1.01)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "Admixture_MultiPanel_K2_K6_NoMetadata.png"), bbox_inches="tight")
    plt.close()
    print("  ✓ Admixture_MultiPanel_K2_K6_NoMetadata.png")

print("\n=== Admixture Plots (No Metadata) ===")
plot_single_k(OPTIMAL_K)
plot_multi_k(K_RANGE)
print(f"✓ All Admixture figures in: {OUT_DIR}/")
