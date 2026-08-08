#!/usr/bin/env python3
"""18 — SNP QC Visualizations (6 plots) — uses 'Accession' throughout"""

import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline_config import *

import pandas as pd, numpy as np, warnings
warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

FILTERED_BIM = f"{FILTERED_BED}.bim"
os.makedirs(VIS_SNP_QC, exist_ok=True)
os.makedirs(TABLE_DIR, exist_ok=True)
plt.rcParams.update(PLOT_DEFAULTS)

# Load BIM
bim = pd.read_csv(FILTERED_BIM, sep="\t", header=None, names=["CHR","SNP","cM","POS","A1","A2"])

# ──────────── 1. SNP DENSITY (1 MB windows) ────────────
print("1/6 SNP Density Plot...")
bim_num = bim[bim["CHR"].astype(str).str.match(r"^\d+$")].copy()
bim_num["CHR"] = bim_num["CHR"].astype(int)
bim_num["window"] = (bim_num["POS"] // 1_000_000) * 1_000_000
density = bim_num.groupby(["CHR","window"]).size().reset_index(name="SNP_count")
density["window_mb"] = density["window"] / 1_000_000
density.to_csv(f"{TABLE_DIR}/Table_SNP_Density_1MB.tsv", sep="\t", index=False)

chromosomes = sorted(density["CHR"].unique())
fig, ax = plt.subplots(figsize=(16, 6))
colors = plt.cm.tab10(np.linspace(0, 1, max(len(chromosomes), 1)))
offset = 0; tpos, tlab = [], []
for i, c in enumerate(chromosomes):
    cd = density[density["CHR"]==c].sort_values("window_mb")
    x = cd["window_mb"].values + offset
    ax.bar(x, cd["SNP_count"], width=0.8, color=colors[i%len(colors)], alpha=0.8)
    tpos.append(offset + cd["window_mb"].median()); tlab.append(f"Chr{c}")
    offset = x.max() + 5
ax.set_xticks(tpos); ax.set_xticklabels(tlab, fontsize=9, rotation=45)
ax.set_ylabel("SNP Count per 1 MB Window"); ax.set_title(f"SNP Density — {CROP_NAME} (1 MB Windows)")
sns.despine(ax=ax); plt.tight_layout()
plt.savefig(f"{VIS_SNP_QC}/SNP_density_1MB.png", bbox_inches="tight"); plt.close()

# ──────────── Try loading company data ────────────
has_company = os.path.exists(COMPANY_SNP_STATS) if COMPANY_SNP_STATS else False
if has_company:
    full_snp = pd.read_csv(COMPANY_SNP_STATS, sep="\t")
    full_snp = full_snp[~full_snp["sample"].str.contains("FLT0", na=False)].copy()
else:
    print("  Company SNP stats not found — skipping per-accession plots 2-5")
    full_snp = None

if full_snp is not None:
    # ──────────── 2. GENOTYPE COUNTS per Accession ────────────
    print("2/6 Genotype Counts...")
    gt = full_snp[["sample","num_homo_ref","num_homo_alt","num_het","num_miss"]].copy()
    gt.columns = ["Accession","Hom_Ref","Hom_Alt","Het","Missing"]
    gt.to_csv(f"{TABLE_DIR}/Table_SNP_Count_Per_Genotype.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(14, 6))
    x = np.arange(len(gt)); w = 0.2
    ax.bar(x-1.5*w, gt["Hom_Ref"], w, label="Hom Ref", color="#2E7D32", alpha=0.8)
    ax.bar(x-0.5*w, gt["Hom_Alt"], w, label="Hom Alt", color="#C62828", alpha=0.8)
    ax.bar(x+0.5*w, gt["Het"], w, label="Heterozygous", color="#1565C0", alpha=0.8)
    ax.bar(x+1.5*w, gt["Missing"], w, label="Missing", color="#757575", alpha=0.8)
    ax.set_xticks(x); ax.set_xticklabels(gt["Accession"], rotation=90, fontsize=8, fontweight="bold")
    ax.set_ylabel("SNP Count"); ax.set_xlabel("Accession")
    ax.set_title(f"Total SNP Count per Genotype Class — {CROP_NAME}")
    ax.legend(fontsize=9); sns.despine(ax=ax); plt.tight_layout()
    plt.savefig(f"{VIS_SNP_QC}/SNP_count_per_genotype.png", bbox_inches="tight"); plt.close()

    # ──────────── 3. SNP CATEGORIZATION ────────────
    print("3/6 SNP Categorization...")
    ct = full_snp[["sample","num_nonref_gt","num_singleton","num_miss","num_gt"]].copy()
    ct["pct_nonref"] = ct["num_nonref_gt"]/ct["num_gt"]*100
    ct["pct_singleton"] = ct["num_singleton"]/ct["num_gt"]*100
    ct["pct_missing"] = ct["num_miss"]/ct["num_gt"]*100
    ct.to_csv(f"{TABLE_DIR}/Table_SNP_Categorization.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(14, 5))
    x = np.arange(len(ct)); w = 0.25
    ax.bar(x-w, ct["pct_nonref"], w, label="Non-Reference (%)", color="#E65100", alpha=0.85)
    ax.bar(x, ct["pct_singleton"], w, label="Singleton (%)", color="#6A1B9A", alpha=0.85)
    ax.bar(x+w, ct["pct_missing"], w, label="Missing (%)", color="#757575", alpha=0.85)
    ax.set_xticks(x); ax.set_xticklabels(full_snp["sample"], rotation=90, fontsize=8, fontweight="bold")
    ax.set_ylabel("Percentage (%)"); ax.set_xlabel("Accession")
    ax.set_title(f"SNP Categorization — {CROP_NAME} (Per Accession)")
    ax.legend(fontsize=9); sns.despine(ax=ax); plt.tight_layout()
    plt.savefig(f"{VIS_SNP_QC}/SNP_categorization.png", bbox_inches="tight"); plt.close()

    # ──────────── 4. Ti/Tv RATIO ────────────
    print("4/6 Ts/Tv Ratio...")
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    ax = axes[0]
    ax.bar(np.arange(len(full_snp)), full_snp["ts/tv"], color="#1565C0", alpha=0.85, edgecolor="white")
    ax.axhline(y=full_snp["ts/tv"].mean(), color="#C62828", ls="--", lw=1.5,
               label=f"Mean={full_snp['ts/tv'].mean():.3f}")
    ax.set_xticks(np.arange(len(full_snp)))
    ax.set_xticklabels(full_snp["sample"], rotation=90, fontsize=8, fontweight="bold")
    ax.set_ylabel("Ts/Tv Ratio"); ax.set_xlabel("Accession")
    ax.set_title(f"Ts/Tv Ratio per Accession"); ax.legend(); sns.despine(ax=ax)

    ax = axes[1]; x = np.arange(len(full_snp))
    tot = full_snp["num_ts"] + full_snp["num_tv"]
    ax.bar(x, full_snp["num_ts"]/tot*100, label="Transitions (%)", color="#2E7D32", alpha=0.85)
    ax.bar(x, full_snp["num_tv"]/tot*100, bottom=full_snp["num_ts"]/tot*100,
           label="Transversions (%)", color="#E65100", alpha=0.85)
    ax.set_xticks(x); ax.set_xticklabels(full_snp["sample"], rotation=90, fontsize=8, fontweight="bold")
    ax.set_ylabel("Percentage (%)"); ax.set_xlabel("Accession")
    ax.set_title(f"Ts vs Tv Proportions per Accession"); ax.legend(fontsize=9); sns.despine(ax=ax)
    plt.tight_layout()
    plt.savefig(f"{VIS_SNP_QC}/TsTv_ratio_plot.png", bbox_inches="tight"); plt.close()

    # ──────────── 5. HET vs HOM ────────────
    print("5/6 Het vs Hom...")
    hh = full_snp[["sample","num_homo_ref","num_homo_alt","num_het"]].copy()
    hh["total"] = hh["num_homo_ref"] + hh["num_homo_alt"] + hh["num_het"]
    hh["pct_het"] = hh["num_het"]/hh["total"]*100
    hh["pct_hr"] = hh["num_homo_ref"]/hh["total"]*100
    hh["pct_ha"] = hh["num_homo_alt"]/hh["total"]*100
    hh.to_csv(f"{TABLE_DIR}/Table_Het_Hom_Proportions.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(14, 6)); x = np.arange(len(hh))
    ax.bar(x, hh["pct_hr"], label="Hom Ref (%)", color="#2E7D32", alpha=0.85)
    ax.bar(x, hh["pct_het"], bottom=hh["pct_hr"], label="Het (%)", color="#1565C0", alpha=0.85)
    ax.bar(x, hh["pct_ha"], bottom=hh["pct_hr"]+hh["pct_het"], label="Hom Alt (%)", color="#C62828", alpha=0.85)
    ax.set_xticks(x); ax.set_xticklabels(hh["sample"], rotation=90, fontsize=8, fontweight="bold")
    ax.set_ylabel("Percentage (%)"); ax.set_xlabel("Accession")
    ax.set_title(f"Het vs Hom Allele Proportions — {CROP_NAME}")
    ax.legend(fontsize=9, loc="upper right"); sns.despine(ax=ax); plt.tight_layout()
    plt.savefig(f"{VIS_SNP_QC}/Het_vs_Hom_proportions.png", bbox_inches="tight"); plt.close()

# ──────────── 6. SNP DENSITY HEATMAP ────────────
print("6/6 SNP Density Heatmap...")
if len(density) > 0:
    hm = density.pivot_table(index="CHR", columns="window_mb", values="SNP_count", fill_value=0)
    hm = hm.reindex(sorted(hm.index))
    fig, ax = plt.subplots(figsize=(18, max(6, len(chromosomes)*0.6)))
    sns.heatmap(hm, cmap="YlOrRd", ax=ax, cbar_kws={"label": "SNP Count"},
                xticklabels=10, yticklabels=True, linewidths=0)
    ax.set_xlabel("Genomic Position (Mb)"); ax.set_ylabel("Chromosome")
    ax.set_title(f"SNP Density Heatmap — {CROP_NAME} (1 MB Windows)")
    plt.tight_layout()
    plt.savefig(f"{VIS_SNP_QC}/SNP_density_heatmap.png", bbox_inches="tight"); plt.close()

print(f"\nAll SNP QC visualizations saved to: {VIS_SNP_QC}/")
