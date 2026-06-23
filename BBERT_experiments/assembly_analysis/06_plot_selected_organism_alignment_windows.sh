#!/bin/bash
#SBATCH --job-name=plot_alignment_windows
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/06_alignment_windows_%j.out
#SBATCH --error=logs/06_alignment_windows_%j.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

export MPLBACKEND=Agg

"${PYTHON}" -u "${SCRIPTS_DIR}/plot_selected_organism_alignment_windows.py" \
    --organism "${WINDOW_ORGANISM}" \
    --ds "${WINDOW_DATASET}" \
    --size "${SIZE}" \
    --window-start "${WINDOW_START}" \
    --window-size "${WINDOW_SIZE}" \
    --num-windows "${WINDOW_COUNT}" \
    --base-dir "${DATA_ROOT}" \
    --genome-csv "${BACTERIAL_METADATA_CSV}"
