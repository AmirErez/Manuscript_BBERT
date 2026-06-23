#!/bin/bash
#SBATCH --job-name=build_blast_db
#SBATCH --time=12:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/02_blast_db_%j.out
#SBATCH --error=logs/02_blast_db_%j.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

mkdir -p "$(dirname "${BLAST_DATABASE_PREFIX}")"
rm -f "${COMBINED_BACTERIAL_FASTA}"

PATH_LIST="${SCRIPT_DIR}/fna_paths.txt"

"${PYTHON3}" <<EOF_PY
import pandas as pd

df = pd.read_csv("${BACTERIAL_METADATA_CSV}").head(${NUM_DATASETS} * ${SIZE})
with open("${PATH_LIST}", "w") as handle:
    for path in df["fna_path"]:
        handle.write(str(path).strip() + "\n")
EOF_PY

while IFS= read -r fna_file; do
    if [[ -f "${fna_file}" ]]; then
        echo "Appending: ${fna_file}"
        zcat "${fna_file}" >> "${COMBINED_BACTERIAL_FASTA}"
    else
        echo "Missing: ${fna_file}" >&2
        exit 1
    fi
done < "${PATH_LIST}"

rm -f "${PATH_LIST}"

makeblastdb \
    -in "${COMBINED_BACTERIAL_FASTA}" \
    -dbtype nucl \
    -out "${BLAST_DATABASE_PREFIX}"
