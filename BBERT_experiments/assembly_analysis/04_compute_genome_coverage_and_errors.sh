#!/bin/bash
#SBATCH --job-name=coverage_errors
#SBATCH --array=1-4
#SBATCH --time=24:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/04_coverage_%A_%a.out
#SBATCH --error=logs/04_coverage_%A_%a.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

DS="${SLURM_ARRAY_TASK_ID}"

"${PYTHON}" -u "${SCRIPTS_DIR}/compare_genome_coverage_and_errors.py" \
    --ds "${DS}" \
    --size "${SIZE}" \
    --base-dir "${DATA_ROOT}" \
    --genome-info-csv "${BACTERIAL_METADATA_CSV}"
