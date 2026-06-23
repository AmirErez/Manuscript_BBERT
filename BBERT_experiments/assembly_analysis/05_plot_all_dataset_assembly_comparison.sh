#!/bin/bash
#SBATCH --job-name=plot_assembly_comparison
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/05_plot_comparison_%j.out
#SBATCH --error=logs/05_plot_comparison_%j.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

export MPLBACKEND=Agg

"${PYTHON}" -u "${SCRIPTS_DIR}/plot_all_dataset_assembly_comparison.py" \
    --base-dir "${DATA_ROOT}" \
    --datasets 1 2 3 4 \
    --size "${SIZE}" \
    --outdir "${ALL_DATASET_PLOTS_DIR}"
