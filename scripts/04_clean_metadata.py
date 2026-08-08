import pandas as pd

# Load VCF samples
with open('/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local/vcf_samples.txt', 'r') as f:
    vcf_samples = set([line.strip() for line in f.readlines() if line.strip()])

# Load metadata. It looks tab-separated
try:
    df = pd.read_csv('/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local/passport.csv', sep='\t')
    if len(df.columns) < 3:
        df = pd.read_csv('/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local/passport.csv', sep=',')
except Exception as e:
    df = pd.read_csv('/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local/passport.csv', sep=',')

# Rename Code to Sample_ID
if 'Code' in df.columns:
    df.rename(columns={'Code': 'Sample_ID'}, inplace=True)
elif 'Sample ' in df.columns:
    df.rename(columns={'Sample ': 'Sample_ID'}, inplace=True)

# Clean Sample_ID: strip whitespace and remove spaces (so PM 1 becomes PM1)
df['Sample_ID'] = df['Sample_ID'].astype(str).str.replace(' ', '', regex=False).str.strip()

# Standardize text in string columns (specifically geographic traits)
for col in df.columns:
    if df[col].dtype == 'object':
        df[col] = df[col].astype(str).str.strip()

# Make case consistent for geographic columns
geo_cols = ['Collection Country', 'Collection Cite', 'Place of collection']
for col in geo_cols:
    if col in df.columns:
        # Title case, replace some common misspellings if any
        df[col] = df[col].str.title()

# Integrity check
metadata_samples = set(df['Sample_ID'].tolist())
vcf_only = vcf_samples - metadata_samples
metadata_only = metadata_samples - vcf_samples
intersection = vcf_samples.intersection(metadata_samples)

# Filter out metadata samples that are not in VCF
df_filtered = df[df['Sample_ID'].isin(vcf_samples)]

# If there are samples in VCF without metadata, we could append empty rows for them so they aren't lost, 
# or just let them be dropped in downstream scripts. 
# We'll stick to perfectly synchronized rows.
missing_df = pd.DataFrame([{'Sample_ID': s, 'Collection Country': 'Unknown', 'Collection Cite': 'Unknown'} for s in vcf_only])
if not missing_df.empty:
    df_filtered = pd.concat([df_filtered, missing_df], ignore_index=True)

df_filtered.to_csv('/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local/METADATA_CLEANED.csv', index=False)

print("=== Metadata Verification Summary ===")
print(f"Total VCF Samples: {len(vcf_samples)}")
print(f"Total Initial Metadata Samples: {len(metadata_samples)}")
print(f"Intersection (Perfect Matches): {len(intersection)}")
print(f"Missing from Metadata (VCF only): {len(vcf_only)}")
if len(vcf_only) > 0:
    print(f"   -> {', '.join(sorted(vcf_only))}")
print(f"Missing from VCF (Metadata only): {len(metadata_only)}")
if len(metadata_only) > 0:
    print(f"   -> {', '.join(sorted(metadata_only))}")

print("\nCleaned metadata saved to METADATA_CLEANED.csv")
