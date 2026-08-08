#!/usr/bin/env bash
set -euo pipefail
RAW="/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Millet-Pennisetum typhoideum Rich"
OUT="/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local/05_FastQC_QC"
REP="$OUT/fastp_reports"
CLEAN="$OUT/fastp_clean"
LOG="$OUT/logs"
SAMPLES=$(ls "$RAW" | grep "R1.raw.fastq.gz$" | sed 's/.R1.raw.fastq.gz//' | sort -V)
PARALLEL=4
THREADS_PER=11
run_one() {
  local s="$1"
  local r1="$RAW/${s}.R1.raw.fastq.gz"
  local r2="$RAW/${s}.R2.raw.fastq.gz"
  if [[ -s "$REP/${s}.fastp.json" ]]; then
    echo "[skip] $s already done"
    return 0
  fi
  fastp \
    -i "$r1" -I "$r2" \
    -o "$CLEAN/${s}.R1.clean.fastq.gz" -O "$CLEAN/${s}.R2.clean.fastq.gz" \
    -j "$REP/${s}.fastp.json" -h "$REP/${s}.fastp.html" \
    -w "$THREADS_PER" \
    --detect_adapter_for_pe \
    > "$LOG/${s}.fastp.log" 2>&1
}
export -f run_one
export RAW REP CLEAN LOG THREADS_PER
echo "$SAMPLES" | xargs -n1 -P"$PARALLEL" -I{} bash -c 'run_one "$@"' _ {}
echo "all done"
