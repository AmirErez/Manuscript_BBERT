#!/bin/bash
#SBATCH --job-name=plot_metaquast
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/11_plot_metaquast_%j.out
#SBATCH --error=logs/11_plot_metaquast_%j.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

export MPLBACKEND=Agg

"${PYTHON}" -u "${SCRIPTS_DIR}/plot_metaquast_unaligned_decomposition.py" \
    --summary "${METAQUAST_TABLES_DIR}/metaquast_decomposition_summary.csv" \
    --outdir "${METAQUAST_PLOTS_DIR}" \
    --profiles "${METAQUAST_PROFILES}"
