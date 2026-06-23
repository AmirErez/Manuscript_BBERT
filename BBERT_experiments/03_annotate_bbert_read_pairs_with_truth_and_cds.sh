#!/usr/bin/env bash
#SBATCH --job-name=bbert_annotate_pairs
#SBATCH --array=1-4
#SBATCH --time=12:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/03_bbert_annotate_pairs_%A_%a.out
#SBATCH --error=logs/03_bbert_annotate_pairs_%A_%a.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/shared_bbert_processing.config.sh"

activate_python_environment

DATASET="${SLURM_ARRAY_TASK_ID:-${1:-}}"
if [[ -z "${DATASET}" ]]; then
    echo "[ERROR] Provide a dataset argument or submit this script as a Slurm array." >&2
    exit 1
fi
validate_dataset "${DATASET}"

RESULT_DIR="$(result_dir_for_dataset "${DATASET}")"
PREDICTIONS_CSV="${RESULT_DIR}/${CLASSIFICATION_OUTPUT_PREFIX}_merged_predictions.csv"
BACTERIAL_R1="${RESULT_DIR}/${CLASSIFICATION_OUTPUT_PREFIX}_bacteria_R1.fastq"
NONBACTERIAL_R1="${RESULT_DIR}/${CLASSIFICATION_OUTPUT_PREFIX}_nonbacterial_R1.fastq"
OUTPUT_CSV="${RESULT_DIR}/new_bbert_read_pair_truth_cds_annotations.csv"
PYTHON_SCRIPT="${SCRIPTS_DIR}/annotate_bbert_read_pairs_with_truth_and_cds.py"

for path in \
    "${PREDICTIONS_CSV}" \
    "${BACTERIAL_R1}" \
    "${NONBACTERIAL_R1}" \
    "${BACTERIAL_METADATA_CSV}" \
    "${EUKARYOTIC_METADATA_CSV}" \
    "${PYTHON_SCRIPT}"
do
    if [[ ! -s "${path}" ]]; then
        echo "[ERROR] Missing or empty required input: ${path}" >&2
        exit 1
    fi
done

echo "[INFO] Dataset: ${DATASET}"
echo "[INFO] Predictions: ${PREDICTIONS_CSV}"
echo "[INFO] Bacterial R1: ${BACTERIAL_R1}"
echo "[INFO] Nonbacterial R1: ${NONBACTERIAL_R1}"
echo "[INFO] Output: ${OUTPUT_CSV}"

python -u "${PYTHON_SCRIPT}" \
    --dataset "${DATASET}" \
    --predictions-csv "${PREDICTIONS_CSV}" \
    --bacterial-r1 "${BACTERIAL_R1}" \
    --nonbacterial-r1 "${NONBACTERIAL_R1}" \
    --bacterial-sources-csv "${BACTERIAL_METADATA_CSV}" \
    --eukaryotic-sources-csv "${EUKARYOTIC_METADATA_CSV}" \
    --output-csv "${OUTPUT_CSV}"

echo "[OK] Truth, confusion type, and CDS annotation completed."
