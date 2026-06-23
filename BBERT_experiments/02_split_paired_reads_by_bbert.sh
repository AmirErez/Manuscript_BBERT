#!/usr/bin/env bash
#SBATCH --job-name=bbert_split_reads
#SBATCH --array=1-4
#SBATCH --time=24:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/02_bbert_split_reads_%A_%a.out
#SBATCH --error=logs/02_bbert_split_reads_%A_%a.err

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
R1_FASTQ="${MIXED_READS_DIR}/mix_${DATASET}_${ORGANISMS_PER_DOMAIN}bact_${ORGANISMS_PER_DOMAIN}euk_R1.fastq"
R2_FASTQ="${MIXED_READS_DIR}/mix_${DATASET}_${ORGANISMS_PER_DOMAIN}bact_${ORGANISMS_PER_DOMAIN}euk_R2.fastq"
PARQUET_R1="${RESULT_DIR}/mix_${DATASET}_${ORGANISMS_PER_DOMAIN}bact_${ORGANISMS_PER_DOMAIN}euk_R1_scores_len.parquet"
PARQUET_R2="${RESULT_DIR}/mix_${DATASET}_${ORGANISMS_PER_DOMAIN}bact_${ORGANISMS_PER_DOMAIN}euk_R2_scores_len.parquet"
OUTPUT_PREFIX="${RESULT_DIR}/${CLASSIFICATION_OUTPUT_PREFIX}"
PYTHON_SCRIPT="${SCRIPTS_DIR}/split_paired_fastq_by_bbert_predictions.py"

for path in \
    "${R1_FASTQ}" \
    "${R2_FASTQ}" \
    "${PARQUET_R1}" \
    "${PARQUET_R2}" \
    "${PYTHON_SCRIPT}"
do
    if [[ ! -s "${path}" ]]; then
        echo "[ERROR] Missing or empty required input: ${path}" >&2
        exit 1
    fi
done

echo "[INFO] Dataset: ${DATASET}"
echo "[INFO] R1 FASTQ: ${R1_FASTQ}"
echo "[INFO] R2 FASTQ: ${R2_FASTQ}"
echo "[INFO] R1 parquet: ${PARQUET_R1}"
echo "[INFO] R2 parquet: ${PARQUET_R2}"
echo "[INFO] Bacterial threshold: ${BACTERIAL_PROBABILITY_THRESHOLD}"
echo "[INFO] Output prefix: ${OUTPUT_PREFIX}"

python -u "${PYTHON_SCRIPT}" \
    --r1 "${R1_FASTQ}" \
    --r2 "${R2_FASTQ}" \
    --parquet-r1 "${PARQUET_R1}" \
    --parquet-r2 "${PARQUET_R2}" \
    --output-prefix "${OUTPUT_PREFIX}" \
    --threshold "${BACTERIAL_PROBABILITY_THRESHOLD}"

echo "[OK] Paired-read classification and FASTQ splitting completed."
