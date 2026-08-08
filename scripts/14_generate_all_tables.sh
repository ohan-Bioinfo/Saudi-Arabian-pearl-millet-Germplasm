#!/bin/bash
# 14 — Generate all QC tables (SNP-level, Sample-level, TsTv, Filtering report)
source "$(dirname "$0")/config.sh"

mkdir -p "$TABLE_DIR"

echo "========= TABLE 1: SNP-Level QC Table ========="
bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%INFO/DP\t%INFO/AF\n' "$VCF_INPUT" \
    > "$TABLE_DIR/snp_info_raw.tsv"

plink --bfile "$FILTERED_BED" --allow-extra-chr --missing --out "$TABLE_DIR/${CROP_PREFIX}_missing"

python3 -c "
import pandas as pd
frq = pd.read_csv('$BASE_DIR/03_Population_Genetics/diversity/${CROP_PREFIX}.frq', sep=r'\s+')
frq['SNP_ID'] = frq['SNP']
lmiss = pd.read_csv('$TABLE_DIR/${CROP_PREFIX}_missing.lmiss', sep=r'\s+')
lmiss['SNP_ID'] = lmiss['SNP']
merged = frq.merge(lmiss[['SNP_ID','F_MISS']], on='SNP_ID', how='left')
out = pd.DataFrame({
    'SNP_ID': merged['SNP_ID'], 'Chromosome': merged['CHR'],
    'Position': merged['SNP_ID'].apply(lambda x: x.split(':')[-1] if ':' in str(x) else 'NA'),
    'Reference_Allele': merged['A1'], 'Alternate_Allele': merged['A2'],
    'MAF': merged['MAF'], 'Missing_Rate': merged['F_MISS'],
})
out.to_csv('$TABLE_DIR/Table_SNP_Level_QC.tsv', sep='\t', index=False)
print(f'SNP-Level QC: {len(out)} SNPs')
"

echo "========= TABLE 2: Sample-Level QC ========="
if [ -f "$COMPANY_SNP_STATS" ] && [ -f "$COMPANY_MAP_STATS" ]; then
python3 -c "
import pandas as pd
map_df = pd.read_csv('$COMPANY_MAP_STATS', sep='\t')
snp_df = pd.read_csv('$COMPANY_SNP_STATS', sep='\t')
snp_df = snp_df[~snp_df['sample'].str.contains('FLT0', na=False)]
merged = snp_df.merge(map_df, left_on='sample', right_on='Sample ID', how='left')
out = pd.DataFrame({
    'Accession': merged['sample'],
    'Total_Genotypes': merged['num_gt'], 'Non_Reference_SNPs': merged['num_nonref_gt'],
    'Homozygous_Alt': merged['num_homo_alt'], 'Heterozygous': merged['num_het'],
    'Singleton': merged['num_singleton'], 'Missing': merged['num_miss'],
    'Transitions_Ts': merged['num_ts'], 'Transversions_Tv': merged['num_tv'],
    'TsTv_Ratio': merged['ts/tv'],
    'Mapped_Ratio_pct': merged.get('Mapped Ratio(%)', 'NA'),
    'Average_Depth': merged.get('Average Depth', 'NA'),
})
out.to_csv('$TABLE_DIR/Table_Sample_Level_QC.tsv', sep='\t', index=False)
print(f'Sample-Level QC: {len(out)} accessions')
"
else
    echo "Company QC data not found — skipping Sample-Level QC table"
fi

echo "========= TABLE 3: Transition/Transversion Summary ========="
if [ -f "$COMPANY_SNP_STATS" ]; then
python3 -c "
import pandas as pd
snp_df = pd.read_csv('$COMPANY_SNP_STATS', sep='\t')
snp_df = snp_df[~snp_df['sample'].str.contains('FLT0', na=False)]
sample_tstv = snp_df[['sample','num_ts','num_tv','ts/tv']].copy()
sample_tstv.columns = ['Accession','Transitions','Transversions','TsTv_Ratio']
sample_tstv.to_csv('$TABLE_DIR/Table_TsTv_Per_Accession.tsv', sep='\t', index=False)
print('Ts/Tv per-accession table written')
"
else
    echo "Company SNP stats not found — skipping TsTv table"
fi

echo "========= TABLE 4: QC Filtering Report ========="
python3 -c "
import re
log_file = '$FILTERED_BED.log'
with open(log_file) as f:
    log = f.read()
with open('$TABLE_DIR/Table_QC_Filtering_Report.tsv', 'w') as f:
    f.write('Step\tDescription\tDetails\n')
    f.write('Software\tPLINK v1.9\tGenome-wide association analysis toolset\n')
    f.write('Filter 1\t--snps-only just-acgt\tRetain biallelic SNPs only\n')
    f.write('Filter 2\t--maf 0.05\tMinor Allele Frequency > 5%\n')
    f.write('Filter 3\t--geno 0.1\tSNP missing rate < 10%\n')
    f.write('Filter 4\t--mind 0.2\tAccession missing rate < 20%\n')
    v = re.search(r'(\d+) variants loaded', log)
    s = re.search(r'(\d+) people.*loaded', log)
    final = re.search(r'(\d+) variants and (\d+) people pass', log)
    f.write(f'\nStep\tCount\n')
    if v: f.write(f'Variants loaded\t{v.group(1)}\n')
    if s: f.write(f'Accessions loaded\t{s.group(1)}\n')
    if final: f.write(f'Final variants\t{final.group(1)}\n')
    if final: f.write(f'Final accessions\t{final.group(2)}\n')
print('QC Filtering Report written')
"

echo "========= TABLE 5: Copy Core SNP Genotyping ========="
for src in "$LD_PRUNE_DIR/${CROP_PREFIX}_150_core_basepairs.csv" "$FINGERPRINT_DIR/${CROP_PREFIX}_150_core_basepairs.csv"; do
    if [ -f "$src" ]; then
        cp "$src" "$TABLE_DIR/Table_150_Core_SNP_Genotypes.csv"
        echo "Core SNP table copied"
        break
    fi
done

echo ""
echo "All tables generated in: $TABLE_DIR/"
ls -la "$TABLE_DIR/"
