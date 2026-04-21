#!/usr/bin/env bash
set -euo pipefail

# MetaPhlAn4 Taxonomic Abundance: Fix & Merge
# Corrects rounding errors in relative abundance, standardizes format, and merges
# sample profiles into a single abundance matrix (clade_name, clade_taxid, abundance).

# ========= USER INPUT =========
INPUT_DIR="${1:-/data2/shared/felix/gut_cancer_reads_processing/processed}"
OUTPUT_DIR="${2:-/home/nofinska/multiomics/results/metaphlan4}"
# ==============================

FIXED_DIR="${OUTPUT_DIR}/fixed_profiles"
MERGE_DIR="${OUTPUT_DIR}/merge_input"
MERGED_TABLE="${OUTPUT_DIR}/merged_metaphlan4.tsv"
LOG_DIR="${OUTPUT_DIR}/logs"

mkdir -p "$FIXED_DIR" "$MERGE_DIR" "$LOG_DIR"

echo "======================================"
echo "MetaPhlAn4 Fix + Merge Pipeline"
echo "INPUT_DIR  = $INPUT_DIR"
echo "OUTPUT_DIR = $OUTPUT_DIR"
echo "======================================"

# Check tools
command -v fix_relab_mpa4.py >/dev/null 2>&1 || {
  echo "ERROR: fix_relab_mpa4.py not found. Activate your conda environment." >&2
  exit 1
}

command -v merge_metaphlan_tables.py >/dev/null 2>&1 || {
  echo "ERROR: merge_metaphlan_tables.py not found. Activate your conda environment." >&2
  exit 1
}

########################################
# STEP 1: FIND INPUT PROFILES
########################################
mapfile -t FILES < <(find "$INPUT_DIR" -type f -path "*/mpa4/*_profile.txt" | sort)

echo "[Step 1] Found ${#FILES[@]} MetaPhlAn profiles"
if [[ "${#FILES[@]}" -eq 0 ]]; then
  echo "ERROR: No files matched: ${INPUT_DIR}/**/mpa4/*_profile.txt" >&2
  exit 1
fi
echo

########################################
# STEP 2: FIX PROFILES
########################################
echo "[Step 2] Fixing MetaPhlAn profiles..."

i=0
for f in "${FILES[@]}"; do
  i=$((i+1))
  sample="$(basename "$f" _profile.txt)"
  out="${FIXED_DIR}/${sample}_profile.fixed.txt"

  echo "[$i/${#FILES[@]}] $sample"
  fix_relab_mpa4.py -i "$f" -o "$out" >> "${LOG_DIR}/fix.log" 2>&1
done

echo "Fixed profiles saved to: $FIXED_DIR"
echo

########################################
# STEP 3: PREPARE MERGE INPUT
########################################
echo "[Step 3] Preparing merge input..."

for fixed in "$FIXED_DIR"/*_profile.fixed.txt; do
  sample="$(basename "$fixed" _profile.fixed.txt)"
  out="${MERGE_DIR}/${sample}.txt"

  version="$(grep -m 1 '^#mpa_' "$fixed" || true)"
  if [[ -z "$version" ]]; then
    echo "ERROR: No MetaPhlAn version header (#mpa_) in: $fixed" >&2
    exit 1
  fi

  {
    echo "$version"
    echo -e "#clade_name\tclade_taxid\trelative_abundance"
    awk -F'\t' 'BEGIN{OFS="\t"} !/^#/ && NF>=3 && $1!="" && $2!="" && $3!="" {print $1,$2,$3}' "$fixed"
  } > "$out"
done

echo "Merge input saved to: $MERGE_DIR"
echo

########################################
# STEP 4: MERGE TABLE
########################################
echo "[Step 4] Merging tables..."

merge_metaphlan_tables.py "$MERGE_DIR"/*.txt > "$MERGED_TABLE" 2> "${LOG_DIR}/merge.log"

echo "Merged table saved to:"
echo "  $MERGED_TABLE"
echo

########################################
# STEP 5: QC
########################################
echo "[Step 5] QC checks..."
echo "Preview:"
head -n 5 "$MERGED_TABLE"

echo
echo "Number of samples:"
awk -F'\t' 'NR==2{print NF-1; exit}' "$MERGED_TABLE"

echo
echo "Pipeline finished successfully!"
