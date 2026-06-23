#!/bin/bash
#SBATCH --job-name=collect_metaquast
#SBATCH --time=24:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/10_collect_metaquast_%j.out
#SBATCH --error=logs/10_collect_metaquast_%j.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

"${PYTHON}" -u "${SCRIPTS_DIR}/collect_metaquast_unaligned_decomposition.py" \
    --sweep_dir "${METAQUAST_OUTPUT_ROOT}" \
    --out_dir "${METAQUAST_TABLES_DIR}" \
    --profiles "${METAQUAST_PROFILES}" \
    --datasets "${NUM_DATASETS}" \
    --min-contig "${METAQUAST_MIN_CONTIG}"
