#!/bin/bash
#SBATCH --job-name=assembly_new_bbert
#SBATCH --array=1-4
#SBATCH --time=98:00:00
#SBATCH --mem=640G
#SBATCH --cpus-per-task=80
#SBATCH --output=logs/01_assembly_%A_%a.out
#SBATCH --error=logs/01_assembly_%A_%a.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

DS="${SLURM_ARRAY_TASK_ID}"
THREADS="${SLURM_CPUS_PER_TASK:-${SPADES_THREADS}}"

run_spades_if_missing() {
    local r1="$1"
    local r2="$2"
    local outdir="$3"

    test -s "${r1}"
    test -s "${r2}"

    if [[ -s "${outdir}/contigs.fasta" ]]; then
        echo "[SKIP] ${outdir}/contigs.fasta already exists"
        return
    fi

    if [[ -d "${outdir}" ]]; then
        mv "${outdir}" "${outdir}.incomplete.$(date +%Y%m%d_%H%M%S)"
    fi

    "${PYTHON}" "${SPADES}" \
        -1 "${r1}" \
        -2 "${r2}" \
        -o "${outdir}" \
        -t "${THREADS}" \
        -m "${SPADES_MEMORY_GB}" \
        --meta
}

UNFILTERED_R1="${DATA_ROOT}/mix_${DS}_${SIZE}bact_${SIZE}euk_R1.fastq"
UNFILTERED_R2="${DATA_ROOT}/mix_${DS}_${SIZE}bact_${SIZE}euk_R2.fastq"
UNFILTERED_OUT="${ASSEMBLY_OUTPUT_DIR}/mix_${DS}_${SIZE}bact_${SIZE}euk"

BBERT_DIR="${DATA_ROOT}/bbert_results${DS}_size${SIZE}_new_bbert"
BBERT_R1="${BBERT_DIR}/new_classification_output_bacteria_R1.fastq"
BBERT_R2="${BBERT_DIR}/new_classification_output_bacteria_R2.fastq"
BBERT_OUT="${ASSEMBLY_OUTPUT_DIR}/new_bbert_384H_classified_bact_${DS}_${SIZE}bact_${SIZE}euk"

run_spades_if_missing "${UNFILTERED_R1}" "${UNFILTERED_R2}" "${UNFILTERED_OUT}"
run_spades_if_missing "${BBERT_R1}" "${BBERT_R2}" "${BBERT_OUT}"
