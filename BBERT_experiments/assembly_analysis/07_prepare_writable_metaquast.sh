#!/bin/bash
#SBATCH --job-name=prepare_metaquast
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/07_prepare_metaquast_%j.out
#SBATCH --error=logs/07_prepare_metaquast_%j.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

if [[ ! -x "${METAQUAST_SOURCE}" ]]; then
    echo "MetaQUAST source is missing: ${METAQUAST_SOURCE}" >&2
    exit 1
fi

SOURCE_PREFIX="$(dirname "$(dirname "${METAQUAST_SOURCE}")")"
mkdir -p "$(dirname "${WRITABLE_QUAST_DIR}")"

if [[ ! -d "${WRITABLE_QUAST_DIR}" ]]; then
    cp -aL "${SOURCE_PREFIX}" "${WRITABLE_QUAST_DIR}"
fi

chmod -R u+w "${WRITABLE_QUAST_DIR}"

QUAST_LIBS_DIR="$(find "${WRITABLE_QUAST_DIR}" -type d -name quast_libs | head -n 1 || true)"
if [[ -z "${QUAST_LIBS_DIR}" ]]; then
    echo "Could not find quast_libs under ${WRITABLE_QUAST_DIR}" >&2
    exit 1
fi
export PYTHONPATH="$(dirname "${QUAST_LIBS_DIR}"):${PYTHONPATH:-}"

"${METAQUAST}" --version
