#!/usr/bin/env bash
#SBATCH --job-name=bbert_inference
#SBATCH --array=1-4
#SBATCH --time=48:00:00
#SBATCH --mem=216G
#SBATCH --gres=gpu:1
#SBATCH --output=logs/01_bbert_inference_%A_%a.out
#SBATCH --error=logs/01_bbert_inference_%A_%a.err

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

export HF_HOME="${HF_CACHE_DIR}"
export TRANSFORMERS_CACHE="${HF_CACHE_DIR}"

if ! command -v bbert >/dev/null 2>&1; then
    echo "[ERROR] bbert is not available after activating ${PYTHON_ENV_ACTIVATE}" >&2
    exit 1
fi

RESULT_DIR="$(result_dir_for_dataset "${DATASET}")"
mkdir -p "${RESULT_DIR}"

echo "[INFO] Python: $(command -v python)"
python --version
echo "[INFO] BBERT: $(command -v bbert)"
bbert --version
echo "[INFO] Dataset: ${DATASET}"
echo "[INFO] Result directory: ${RESULT_DIR}"

for READ_NUMBER in 1 2; do
    INPUT_FASTQ="${MIXED_READS_DIR}/mix_${DATASET}_${ORGANISMS_PER_DOMAIN}bact_${ORGANISMS_PER_DOMAIN}euk_R${READ_NUMBER}.fastq"
    EXPECTED_PARQUET="${RESULT_DIR}/mix_${DATASET}_${ORGANISMS_PER_DOMAIN}bact_${ORGANISMS_PER_DOMAIN}euk_R${READ_NUMBER}_scores_len.parquet"

    if [[ ! -s "${INPUT_FASTQ}" ]]; then
        echo "[ERROR] Missing or empty input FASTQ: ${INPUT_FASTQ}" >&2
        exit 1
    fi

    echo "[INFO] Running new BBERT on R${READ_NUMBER}: ${INPUT_FASTQ}"

    srun bbert infer "${INPUT_FASTQ}" \
        --output-dir "${RESULT_DIR}" \
        --batch-size "${BBERT_BATCH_SIZE}"

    if [[ ! -s "${EXPECTED_PARQUET}" ]]; then
        echo "[ERROR] BBERT finished but the expected parquet file is missing:" >&2
        echo "        ${EXPECTED_PARQUET}" >&2
        exit 1
    fi

    echo "[OK] Completed R${READ_NUMBER}: ${EXPECTED_PARQUET}"
done
