#!/usr/bin/env python3
"""Plot per-sample missing rate showing which samples were removed by QC."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

BASE = "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
OUT_DIR = f"{BASE}/04_Visualizations/SNP_QC"

# Parse raw missingness (all 51 samples, pre-filter)
samples, f_miss = [], []
with open(f"{BASE}/tables/millet_raw_missing.imiss") as f:
    next(f)
    for line in f:
        parts = line.split()
        samples.append(parts[1])
        f_miss.append(float(parts[5]))

removed = {"PM10", "PM22"}
mind_threshold = 0.20

# Sort by missingness
order = np.argsort(f_miss)[::-1]
samples_sorted = [samples[i] for i in order]
fmiss_sorted = [f_miss[i] for i in order]
is_removed = [s in removed for s in samples_sorted]

# ── Figure 1: Horizontal bar chart ──
fig, ax = plt.subplots(figsize=(10, 14))

colors = ["#D32F2F" if r else "#2196F3" for r in is_removed]
y_pos = np.arange(len(samples_sorted))

bars = ax.barh(y_pos, [f * 100 for f in fmiss_sorted], color=colors, edgecolor="white", height=0.7)

# Threshold line
ax.axvline(x=mind_threshold * 100, color="#FF6F00", linewidth=2, linestyle="--", label=f"--mind threshold ({mind_threshold*100:.0f}%)")

ax.set_yticks(y_pos)
ax.set_yticklabels(samples_sorted, fontsize=9, fontweight="bold")
ax.invert_yaxis()
ax.set_xlabel("Missing Genotype Rate (%)", fontsize=12, fontweight="bold")
ax.set_title("Millet-57: Per-Sample Missing Rate (Pre-QC)\n51 Samples — 2 Removed by --mind 0.2 Filter", fontsize=13, fontweight="bold")

# Add percentage labels on bars
for i, (bar, fm, rem) in enumerate(zip(bars, fmiss_sorted, is_removed)):
    label = f"  {fm*100:.1f}%"
    if rem:
        label += "  ✗ REMOVED"
    ax.text(bar.get_width() + 0.3, bar.get_y() + bar.get_height()/2, label,
            va="center", fontsize=8, color="#D32F2F" if rem else "#333",
            fontweight="bold" if rem else "normal")

# Legend
passed_patch = mpatches.Patch(color="#2196F3", label=f"Passed QC (n=49)")
removed_patch = mpatches.Patch(color="#D32F2F", label=f"Removed (n=2): PM10, PM22")
threshold_line = plt.Line2D([0], [0], color="#FF6F00", linewidth=2, linestyle="--", label=f"--mind 0.2 threshold (20%)")
ax.legend(handles=[passed_patch, removed_patch, threshold_line], loc="lower right", fontsize=10, framealpha=0.9)

ax.set_xlim(0, max(fmiss_sorted) * 100 + 5)
ax.grid(axis="x", alpha=0.3)
plt.tight_layout()
plt.savefig(f"{OUT_DIR}/Sample_QC_Removal.png", dpi=300, bbox_inches="tight")
plt.savefig(f"{OUT_DIR}/Sample_QC_Removal.pdf", bbox_inches="tight")
print(f"Saved: {OUT_DIR}/Sample_QC_Removal.png")

# ── Figure 2: Summary panel (compact) ──
fig2, axes = plt.subplots(1, 2, figsize=(14, 6), gridspec_kw={"width_ratios": [2, 1]})

# Left: distribution histogram
ax1 = axes[0]
passed_vals = [f * 100 for f, r in zip(fmiss_sorted, is_removed) if not r]
removed_vals = [f * 100 for f, r in zip(fmiss_sorted, is_removed) if r]

bins = np.arange(0, 30, 1)
ax1.hist(passed_vals, bins=bins, color="#2196F3", alpha=0.8, edgecolor="white", label="Passed (n=49)")
ax1.hist(removed_vals, bins=bins, color="#D32F2F", alpha=0.8, edgecolor="white", label="Removed (n=2)")
ax1.axvline(x=mind_threshold * 100, color="#FF6F00", linewidth=2, linestyle="--", label="--mind 0.2 (20%)")
ax1.set_xlabel("Missing Genotype Rate (%)", fontsize=11, fontweight="bold")
ax1.set_ylabel("Number of Samples", fontsize=11, fontweight="bold")
ax1.set_title("Distribution of Sample Missing Rates", fontsize=12, fontweight="bold")
ax1.legend(fontsize=9)
ax1.grid(axis="y", alpha=0.3)

# Right: summary table
ax2 = axes[1]
ax2.axis("off")
table_data = [
    ["Total samples loaded", "51"],
    ["Passed QC (--mind < 0.2)", "49"],
    ["Removed (--mind ≥ 0.2)", "2"],
    ["", ""],
    ["Removed Samples", "Missing Rate"],
    ["PM10", f"{f_miss[samples.index('PM10')]*100:.1f}%"],
    ["PM22", f"{f_miss[samples.index('PM22')]*100:.1f}%"],
    ["", ""],
    ["QC Filters Applied", ""],
    ["--snps-only just-acgt", "Biallelic SNPs"],
    ["--maf 0.05", "MAF > 5%"],
    ["--geno 0.1", "SNP missing < 10%"],
    ["--mind 0.2", "Sample missing < 20%"],
]

tbl = ax2.table(cellText=table_data, colLabels=None, loc="center",
                cellLoc="left", colWidths=[0.55, 0.45])
tbl.auto_set_font_size(False)
tbl.set_fontsize(10)
tbl.scale(1, 1.5)

# Style header rows
for i in [0, 1, 2]:
    for j in range(2):
        tbl[i, j].set_facecolor("#D6E4F0")
        tbl[i, j].set_text_props(fontweight="bold")
for j in range(2):
    tbl[4, j].set_facecolor("#FFCDD2")
    tbl[4, j].set_text_props(fontweight="bold")
    tbl[8, j].set_facecolor("#E8F5E9")
    tbl[8, j].set_text_props(fontweight="bold")
# Removed sample rows
for i in [5, 6]:
    for j in range(2):
        tbl[i, j].set_facecolor("#FFEBEE")

ax2.set_title("QC Summary", fontsize=12, fontweight="bold", pad=10)

plt.suptitle("Millet-57: Sample Quality Control Summary", fontsize=14, fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig(f"{OUT_DIR}/Sample_QC_Summary_Panel.png", dpi=300, bbox_inches="tight")
plt.savefig(f"{OUT_DIR}/Sample_QC_Summary_Panel.pdf", bbox_inches="tight")
print(f"Saved: {OUT_DIR}/Sample_QC_Summary_Panel.png")
