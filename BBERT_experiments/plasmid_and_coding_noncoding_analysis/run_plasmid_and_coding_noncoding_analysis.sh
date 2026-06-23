#!/usr/bin/env bash
#SBATCH --job-name=plasmid_coding_fnr
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=./logs/plasmid_coding_fnr_%j.out
#SBATCH --error=./logs/plasmid_coding_fnr_%j.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/plasmid_and_coding_noncoding_analysis.config.sh"

export MPLBACKEND=Agg

for path in \
  "${BACTERIAL_METADATA_CSV}" \
  "${SCRIPT_DIR}/01_build_bacterial_plasmid_reference_map.py" \
  "${SCRIPT_DIR}/02_compute_plasmid_fn_rates_from_new_bbert.py" \
  "${SCRIPT_DIR}/03_plot_plasmid_fn_rates_and_statistics.py" \
  "${SCRIPT_DIR}/04_plot_coding_vs_noncoding_fnr.py"
do
  if [[ ! -s "${path}" ]]; then
    echo "[ERROR] Missing or empty required file: ${path}" >&2
    exit 1
  fi
done

TRUTH_ARGS=()
for result_dir in "${RESULT_DIRS[@]}"; do
  truth_csv="${result_dir}/${TRUTH_ANNOTATION_FILENAME}"
  if [[ ! -s "${truth_csv}" ]]; then
    echo "[ERROR] Missing or empty shared annotation CSV: ${truth_csv}" >&2
    exit 1
  fi
  TRUTH_ARGS+=(--truth-csv "${truth_csv}")
done

echo "[INFO] Project directory: ${PROJECT_DIR}"
echo "[INFO] Shared annotation CSV files:"
for ((index=1; index<${#TRUTH_ARGS[@]}; index+=2)); do
  printf '  %s\n' "${TRUTH_ARGS[index]}"
done

echo "[INFO] Building bacterial plasmid reference maps."
python -u "${SCRIPT_DIR}/01_build_bacterial_plasmid_reference_map.py" \
  --bacteria-metadata "${BACTERIAL_METADATA_CSV}" \
  --reference-map-output "${REFERENCE_MAP}" \
  --organism-status-output "${ORGANISM_STATUS}"

echo "[INFO] Computing organism-level plasmid/chromosome FN rates."
python -u "${SCRIPT_DIR}/02_compute_plasmid_fn_rates_from_new_bbert.py" \
  "${TRUTH_ARGS[@]}" \
  --reference-map "${REFERENCE_MAP}" \
  --organism-status "${ORGANISM_STATUS}" \
  --organism-rates-output "${PLASMID_ORGANISM_RATES}" \
  --wide-rates-output "${PLASMID_WIDE_RATES}" \
  --group-summary-output "${PLASMID_GROUP_SUMMARY}" \
  --qc-output "${PLASMID_QC_OUTPUT}" \
  --unmapped-output "${PLASMID_UNMAPPED_OUTPUT}" \
  --chunk-size "${CHUNK_SIZE}" \
  --coding-only

echo "[INFO] Plotting plasmid/chromosome FN rates and statistics."
python -u "${SCRIPT_DIR}/03_plot_plasmid_fn_rates_and_statistics.py" \
  --organism-rates "${PLASMID_ORGANISM_RATES}" \
  --shapiro-output "${PLASMID_SHAPIRO_OUTPUT}" \
  --pairwise-output "${PLASMID_PAIRWISE_OUTPUT}" \
  --plot-prefix "${PLASMID_PLOT_PREFIX}" \
  --table-prefix "${PLASMID_TABLE_PREFIX}" \
  --combined-prefix "${PLASMID_COMBINED_PREFIX}" \
  --random-seed "${RANDOM_SEED}"

echo "[INFO] Computing and plotting coding versus noncoding FN rates."
python -u "${SCRIPT_DIR}/04_plot_coding_vs_noncoding_fnr.py" \
  "${TRUTH_ARGS[@]}" \
  --rates-output "${CODING_NONCODING_RATES}" \
  --wide-rates-output "${CODING_NONCODING_WIDE_RATES}" \
  --statistics-output "${CODING_NONCODING_STATISTICS}" \
  --summary-output "${CODING_NONCODING_SUMMARY}" \
  --plot-prefix "${CODING_NONCODING_PLOT_PREFIX}" \
  --min-reads-per-group "${CODING_NONCODING_MIN_READS_PER_GROUP}" \
  --random-seed "${RANDOM_SEED}"

echo "[DONE] Combined plasmid and coding/noncoding analyses completed."
echo "[DONE] Results directory: ${RESULTS_DIR}"
echo "[DONE] Figures directory: ${FIGURES_DIR}"
