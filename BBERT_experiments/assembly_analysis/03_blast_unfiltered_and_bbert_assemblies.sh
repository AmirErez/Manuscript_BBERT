#!/bin/bash
#SBATCH --job-name=assembly_blast
#SBATCH --array=1-4
#SBATCH --time=48:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --output=logs/03_blast_%A_%a.out
#SBATCH --error=logs/03_blast_%A_%a.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

DS="${SLURM_ARRAY_TASK_ID}"
THREADS="${SLURM_CPUS_PER_TASK:-${BLAST_THREADS}}"

run_blast() {
    local name="$1"
    local fasta="$2"
    local out_dir="$3"

    mkdir -p "${out_dir}"
    test -s "${fasta}"

    local raw_out="${out_dir}/${name}_blast_raw.tsv"
    local final_csv="${out_dir}/${name}_blast_with_error_types.csv"

    echo "Running BLAST for: ${name}"
    blastn \
        -query "${fasta}" \
        -db "${BLAST_DATABASE_PREFIX}" \
        -out "${raw_out}" \
        -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qseq sseq" \
        -max_target_seqs "${BLAST_MAX_TARGET_SEQS}" \
        -evalue "${BLAST_EVALUE}" \
        -num_threads "${THREADS}"

    "${PYTHON3}" <<EOF_PY
import pandas as pd

def classify_alignment_errors(qseq, sseq):
    single_errors = 0
    adjacent_pairs = 0
    longer_runs = 0
    run = 0

    for q, s in zip(str(qseq), str(sseq)):
        if q != s or q == "-" or s == "-":
            run += 1
        else:
            if run == 1:
                single_errors += 1
            elif run == 2:
                adjacent_pairs += 1
            elif run > 2:
                longer_runs += 1
            run = 0

    if run == 1:
        single_errors += 1
    elif run == 2:
        adjacent_pairs += 1
    elif run > 2:
        longer_runs += 1

    return pd.Series([single_errors, adjacent_pairs, longer_runs])

columns = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qseq", "sseq"
]

df = pd.read_csv("${raw_out}", sep="\t", header=None, names=columns)
df[["Single_Errors", "Adjacent_Pairs", "Longer_Runs"]] = df.apply(
    lambda row: classify_alignment_errors(row["qseq"], row["sseq"]),
    axis=1,
)
df.drop(columns=["qseq", "sseq"], inplace=True)
df.to_csv("${final_csv}", index=False)
print("Saved: ${final_csv}")
EOF_PY
}

UNFILTERED_NAME="mix_${DS}_${SIZE}bact_${SIZE}euk"
UNFILTERED_FASTA="${ASSEMBLY_OUTPUT_DIR}/${UNFILTERED_NAME}/contigs.fasta"
UNFILTERED_OUT="${DATA_ROOT}/bbert_results${DS}_${SIZE}/blast_results_adj_errors"

BBERT_NAME="new_bbert_384H_classified_bact_${DS}_${SIZE}bact_${SIZE}euk"
BBERT_FASTA="${ASSEMBLY_OUTPUT_DIR}/${BBERT_NAME}/contigs.fasta"
BBERT_OUT="${DATA_ROOT}/bbert_results${DS}_size${SIZE}_new_bbert/blast_results_adj_errors"

run_blast "${UNFILTERED_NAME}" "${UNFILTERED_FASTA}" "${UNFILTERED_OUT}"
run_blast "${BBERT_NAME}" "${BBERT_FASTA}" "${BBERT_OUT}"
