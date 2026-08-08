import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os

BASE_DIR = "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
CSV_FILE = os.path.join(BASE_DIR, "04_DNA_Fingerprinting/millet_150_core_basepairs.csv")
OUT_DIR = os.path.join(BASE_DIR, "04_Visualizations/Fingerprint")
METADATA = os.path.join(BASE_DIR, "METADATA_CLEANED.csv")

if not os.path.exists(CSV_FILE):
    print("Fingerprint CSV not found. Please run 10_run_dna_fingerprinting.sh first.")
    exit(1)

os.makedirs(OUT_DIR, exist_ok=True)

# 1. Load data
df = pd.read_csv(CSV_FILE, index_col=0)

# Clean Sample_ID in index: PLINK often exports as FID_IID (e.g. PM1_PM1)
# We should try to match the Sample_ID in metadata (e.g. PM1)
new_index = []
for idx in df.index:
    if "_" in str(idx):
        # Take the part after the last underscore, or the first part if it's FID_IID where FID=IID
        parts = str(idx).split("_")
        if len(parts) == 2 and parts[0] == parts[1]:
            new_index.append(parts[1])
        else:
            new_index.append(parts[-1])
    else:
        new_index.append(str(idx))
df.index = new_index

# Replace 'N/N' missing data with NaN or a specific code
# To make a heatmap, we must convert string alleles (A/A, G/T) into discrete numeric codes
unique_alleles = set()
for col in df.columns:
    unique_alleles.update(df[col].unique())

allele_dict = {allele: i for i, allele in enumerate(sorted(unique_alleles))}

# Convert dataframe to numeric mapping
df_num = df.replace(allele_dict)

# Load metadata to sort or color the y-axis
meta_df = pd.read_csv(METADATA)

# Reorder df to match metadata order (by geographic region)
meta_df = meta_df.sort_values(by="Collection Cite")
ordered_samples = [s for s in meta_df['Sample_ID'] if s in df_num.index]

if not ordered_samples:
    print("Warning: No matching samples found between metadata and fingerprint CSV.")
    print(f"Metadata samples: {list(meta_df['Sample_ID'])[:5]}")
    print(f"CSV samples: {list(df_num.index)[:5]}")
    # Fallback: just use whatever is in the CSV
    df_num = df_num
else:
    df_num = df_num.loc[ordered_samples]

# 2. Plotting
plt.figure(figsize=(15, 10))
sns.set_context("paper", font_scale=0.8)

# We use a distinct vibrant palette (e.g. viridis or a set of custom categorical colors)
cmap = sns.color_palette("Set1", len(allele_dict))

ax = sns.heatmap(df_num, cmap=cmap, cbar=False, 
                 xticklabels=False, yticklabels=True, 
                 linewidths=0)

plt.title("DNA Fingerprint Barcode (150 Core SNPs)", fontsize=16, fontweight='bold')
plt.xlabel("Core SNPs", fontsize=12, fontweight='bold')
plt.ylabel("Sample ID (Sorted by Region)", fontsize=12, fontweight='bold')

plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "millet_dna_fingerprint_barcode.png"), dpi=300)
plt.savefig(os.path.join(OUT_DIR, "millet_dna_fingerprint_barcode.pdf"), dpi=300)

print(f"✅ DNA Fingerprint barcode saved to {OUT_DIR}/millet_dna_fingerprint_barcode.png")
