#!/usr/bin/env python3
"""
05 — PCA Visualization (No Metadata)
Standard dots, Convex-Hull, Confidence-Ellipse
Scree Plot for variance
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as transforms
from matplotlib.patches import Ellipse
from scipy.spatial import ConvexHull
import seaborn as sns
import os, warnings
warnings.filterwarnings("ignore")

try:
    from adjustText import adjust_text
    HAS_ADJUSTTEXT = True
except ImportError:
    HAS_ADJUSTTEXT = False

BASE_DIR = "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
PCA_DIR = f"{BASE_DIR}/03_Population_Genetics/pca"
OUT = f"{BASE_DIR}/04_Visualizations/PCA_NoMetadata"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family":      "DejaVu Sans",
    "savefig.dpi":      300,
    "figure.facecolor": "white",
    "axes.facecolor":   "#FAFAFA",
})

# Load eigenvec / eigenval
evec = pd.read_csv(f"{PCA_DIR}/millet_pca.eigenvec", sep=r"\s+")
eval_ = pd.read_csv(f"{PCA_DIR}/millet_pca.eigenval", header=None, names=["val"])
var_exp = (eval_["val"] / eval_["val"].sum() * 100).tolist()

df = evec.copy()
df["Label"] = df["IID"]

print(f"  {len(df)} accessions in PCA")

def add_labels(ax, sub_df, pc_x, pc_y):
    texts = []
    for _, row in sub_df.iterrows():
        texts.append(ax.text(row[pc_x], row[pc_y], row["Label"],
                             fontsize=6, color="#222", zorder=15,
                             fontweight="normal"))
    if HAS_ADJUSTTEXT:
        adjust_text(texts, ax=ax,
                    arrowprops=dict(arrowstyle="-", color="#BBBBBB", lw=0.3))

def make_pca(pc_x, pc_y, fname, title):
    vx = var_exp[int(pc_x[2:])-1]
    vy = var_exp[int(pc_y[2:])-1]

    fig, ax = plt.subplots(figsize=(10, 8))

    ax.scatter(df[pc_x], df[pc_y],
               color="#1565C0", marker="o", s=70,
               edgecolors="white", linewidths=0.6,
               alpha=0.8, zorder=10)

    add_labels(ax, df, pc_x, pc_y)

    ax.set_xlabel(f"{pc_x} ({vx:.2f}% variance)", fontweight="bold", fontsize=12)
    ax.set_ylabel(f"{pc_y} ({vy:.2f}% variance)", fontweight="bold", fontsize=12)
    ax.set_title(title, fontweight="bold", fontsize=13, pad=12)
    
    # Hide axis ticks
    ax.set_xticks([])
    ax.set_yticks([])

    sns.despine(ax=ax)
    plt.tight_layout()
    plt.savefig(f"{OUT}/{fname}", bbox_inches="tight")
    plt.close()
    print(f"  ✓ {fname}")

print(f"Generating Millet PCAs (No Metadata)...")

make_pca(pc_x="PC1", pc_y="PC2",
         fname="PCA_NoMetadata_PC1_PC2.png",
         title="PCA — Millet Population Structure (PC1 vs PC2)")

make_pca(pc_x="PC3", pc_y="PC4",
         fname="PCA_NoMetadata_PC3_PC4.png",
         title="PCA — Millet Population Structure (PC3 vs PC4)")

# Scree Plot
print("\n=== Scree plot ===")
fig, ax = plt.subplots(figsize=(9, 5))
max_pc = min(20, len(var_exp))
x = range(1, max_pc + 1)
ax.bar(x, var_exp[:max_pc], color="#1565C0", alpha=0.8,
       edgecolor="white", lw=0.6, zorder=3)
ax.plot(x, var_exp[:max_pc], "o-", color="#C62828", ms=5, lw=1.5, zorder=4)

ax2 = ax.twinx()
ax2.step(x, np.cumsum(var_exp[:max_pc]), where="mid",
         color="#2E7D32", ls="--", lw=1.8, label="Cumulative %")
ax2.set_ylabel("Cumulative Variance (%)", color="#2E7D32",
               fontweight="bold", fontsize=10)
ax2.tick_params(axis="y", colors="#2E7D32")
ax2.set_ylim(0, 105)
ax.set_xlabel("Principal Component", fontweight="bold", fontsize=11)
ax.set_ylabel("Variance Explained (%)", fontweight="bold", fontsize=11)
ax.set_title("PCA Scree Plot — Millet", fontweight="bold", fontsize=12)
sns.despine(ax=ax, top=True, right=False)
plt.tight_layout()
plt.savefig(f"{OUT}/PCA_NoMetadata_Scree.png", bbox_inches="tight")
plt.close()

print(f"\n✓ All PCA figures saved to:\n  {OUT}/")
