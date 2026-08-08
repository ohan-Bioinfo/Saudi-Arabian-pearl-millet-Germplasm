#!/bin/bash
# ═══════════════════════════════════════════════════════════════
# PIPELINE CONFIGURATION — Millet-57
# ═══════════════════════════════════════════════════════════════

# ── Crop-specific settings ──
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export BASE_DIR="${BASE_DIR:-$(cd "$SCRIPT_DIR/.." && pwd)}"
export CROP_NAME="Millet"
export CROP_PREFIX="millet"
export THREADS=66

# ═══════════════════════════════════════════════════════════════
# DERIVED PATHS — Do NOT edit below this line
# ═══════════════════════════════════════════════════════════════
export VCF_INPUT="$BASE_DIR/pop.vcf.gz"
export FILTERED_BED="$BASE_DIR/02_QC_Filtering/${CROP_PREFIX}_filtered"
export LD_PRUNE_DIR="$BASE_DIR/04_DNA_Fingerprinting"
export FINGERPRINT_DIR="$BASE_DIR/05_DNA_Fingerprinting"
export TABLE_DIR="$BASE_DIR/tables"

# ── Company / external QC data (optional — leave empty if unavailable) ──
export COMPANY_DATA_DIR="$BASE_DIR/company_data"
export COMPANY_MAP_STATS="$COMPANY_DATA_DIR/wgs/data/03.mappingStat/all.summary.stats.xls"
export COMPANY_SNP_STATS="$COMPANY_DATA_DIR/wgs/data/04.snpIndel/snp/snp.stat.xls"
