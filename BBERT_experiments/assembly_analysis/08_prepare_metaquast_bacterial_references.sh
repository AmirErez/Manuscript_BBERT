#!/bin/bash
#SBATCH --job-name=metaquast_refs
#SBATCH --time=12:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/08_metaquast_refs_%j.out
#SBATCH --error=logs/08_metaquast_refs_%j.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

"${PYTHON}" -u "${SCRIPTS_DIR}/prepare_metaquast_bacterial_references.py" \
    --bact_csv "${BACTERIAL_METADATA_CSV}" \
    --out_dir "${METAQUAST_REFERENCE_DIR}" \
    --datasets "${NUM_DATASETS}" \
    --size "${SIZE}"
