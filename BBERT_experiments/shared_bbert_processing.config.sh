#!/usr/bin/env bash

# Shared configuration for the new-BBERT preprocessing stage.
# All Slurm runners must be submitted from the Manuscript_BBERT repository root.

PROJECT_DIR="${SCRIPT_DIR}"
SCRIPTS_DIR="${PROJECT_DIR}/scripts"
LOGS_DIR="${PROJECT_DIR}/logs"

# Existing synthetic paired-end mixed-read datasets and result directories.
MIXED_READS_DIR="/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs"

# Repository data files.
DATA_DIR="${PROJECT_DIR}/data"

# Source metadata used to recover the true domain of each simulated read.
BACTERIAL_METADATA_CSV="${DATA_DIR}/genomes_bacteria_unique_genus.csv"
EUKARYOTIC_METADATA_CSV="${DATA_DIR}/genomes_eukaryotes_unique_genus.csv"

# New-BBERT environment and cache.
PYTHON_ENV_ACTIVATE="/cs/usr/stavperez/sp/BBERT_new/bbert_venv_new/bin/activate"
HF_CACHE_DIR="/cs/usr/stavperez/sp/BBERT_new/hf_cache"

# Dataset definition used in the manuscript analyses.
DATASETS=(1 2 3 4)
ORGANISMS_PER_DOMAIN="128"

# New-BBERT inference and paired-read classification settings.
BBERT_BATCH_SIZE="1024"
BACTERIAL_PROBABILITY_THRESHOLD="0.5"
CLASSIFICATION_OUTPUT_PREFIX="new_classification_output"

mkdir -p "${LOGS_DIR}"

result_dir_for_dataset() {
    local dataset="$1"
    printf '%s/bbert_results%s_size%s_new_bbert' \
        "${MIXED_READS_DIR}" \
        "${dataset}" \
        "${ORGANISMS_PER_DOMAIN}"
}

validate_dataset() {
    local requested="$1"
    local dataset

    for dataset in "${DATASETS[@]}"; do
        if [[ "${requested}" == "${dataset}" ]]; then
            return 0
        fi
    done

    echo "[ERROR] Unsupported dataset: ${requested}" >&2
    echo "[ERROR] Configured datasets: ${DATASETS[*]}" >&2
    return 1
}

activate_python_environment() {
    if [[ ! -f "${PYTHON_ENV_ACTIVATE}" ]]; then
        echo "[ERROR] Python environment activation script not found:" >&2
        echo "        ${PYTHON_ENV_ACTIVATE}" >&2
        return 1
    fi

    # shellcheck disable=SC1090
    source "${PYTHON_ENV_ACTIVATE}"
}
