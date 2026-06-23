#!/bin/bash
#SBATCH --job-name=metaquast_decomposition
#SBATCH --array=1-16%4
#SBATCH --time=96:00:00
#SBATCH --mem=256G
#SBATCH --cpus-per-task=32
#SBATCH --output=logs/09_metaquast_%A_%a.out
#SBATCH --error=logs/09_metaquast_%A_%a.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/assembly_analysis.config.sh"

# Checkpoint-safe MetaQUAST decomposition run.
# Unit of work = one profile x one dataset x one condition.
# Default: 2 profiles x 4 datasets x 2 conditions = 16 jobs.
# This avoids losing both assemblies if one job times out.
# It also never rm -rf's a previous completed output.

MIN_CONTIG="${METAQUAST_MIN_CONTIG}"

BASE="${DATA_ROOT}"
REV="${QUAST_REVISION_DIR}"
OUT_ROOT="${METAQUAST_OUTPUT_ROOT}"

THREADS="${SLURM_CPUS_PER_TASK:-${METAQUAST_THREADS}}"

# Main profile first; identity80 is sensitivity.
# To run only the main profile, set:
#   PROFILES_OVERRIDE=identity95_use_all sbatch --array=1-8%4 09_run_metaquast_decomposition.sh
if [[ -n "${PROFILES_OVERRIDE:-}" ]]; then
    IFS=',' read -r -a PROFILES <<< "${PROFILES_OVERRIDE}"
else
    IFS=',' read -r -a PROFILES <<< "${METAQUAST_PROFILES}"
fi

CONDITIONS=(unfiltered bbert_filtered)
profile_count="${#PROFILES[@]}"
condition_count="${#CONDITIONS[@]}"
total_tasks=$((profile_count * NUM_DATASETS * condition_count))

task_id="${SLURM_ARRAY_TASK_ID:-}"

if [[ -n "${1:-}" && -n "${2:-}" && -n "${3:-}" ]]; then
    PROFILE="$1"
    DS="$2"
    CONDITION="$3"
elif [[ -n "${task_id}" ]]; then
    zero_based=$((task_id - 1))
    if (( zero_based < 0 || zero_based >= total_tasks )); then
        echo "[ERROR] SLURM_ARRAY_TASK_ID=${task_id} outside expected range 1-${total_tasks}" >&2
        exit 1
    fi
    condition_index=$((zero_based % condition_count))
    ds_index=$(((zero_based / condition_count) % NUM_DATASETS))
    profile_index=$((zero_based / (condition_count * NUM_DATASETS)))
    CONDITION="${CONDITIONS[$condition_index]}"
    DS=$((ds_index + 1))
    PROFILE="${PROFILES[$profile_index]}"
else
    PROFILE="identity95_use_all"
    DS="1"
    CONDITION="unfiltered"
fi

EXTRA_ARGS=()
case "${PROFILE}" in
    identity95_use_all)
        PROFILE_DESC="Main profile: identity 95, use all alignments, ambiguity usage all."
        EXTRA_ARGS+=(--min-identity 95 --use-all-alignments --ambiguity-usage all)
        ;;
    identity80_use_all)
        PROFILE_DESC="Sensitivity profile: identity 80, use all alignments, ambiguity usage all."
        EXTRA_ARGS+=(--min-identity 80 --use-all-alignments --ambiguity-usage all)
        ;;
    identity95)
        PROFILE_DESC="Strict identity 95 without use-all."
        EXTRA_ARGS+=(--min-identity 95)
        ;;
    *)
        echo "[ERROR] Unknown PROFILE=${PROFILE}" >&2
        echo "Known defaults: identity95_use_all identity80_use_all" >&2
        exit 1
        ;;
esac

case "${CONDITION}" in
    unfiltered)
        CONTIGS="${BASE}/assembly_output/mix_${DS}_${SIZE}bact_${SIZE}euk/contigs.fasta"
        LABEL="unfiltered"
        ;;
    bbert_filtered)
        CONTIGS="${BASE}/assembly_output/new_bbert_384H_classified_bact_${DS}_${SIZE}bact_${SIZE}euk/contigs.fasta"
        LABEL="bbert_filtered"
        ;;
    *)
        echo "[ERROR] Unknown CONDITION=${CONDITION}" >&2
        exit 1
        ;;
esac

REF_DIR="${METAQUAST_REFERENCE_DIR}/ds${DS}_bacterial_refs"
REF_COMBINED="${METAQUAST_REFERENCE_DIR}/ds${DS}_bacterial_combined.fna"
SOURCE_MAP="${METAQUAST_REFERENCE_DIR}/metaquast_reference_source_map.csv"

OUT_DIR="${OUT_ROOT}/${PROFILE}/ds${DS}/${CONDITION}"
SUCCESS_MARKER="${OUT_DIR}/_SUCCESS"
FAILED_MARKER="${OUT_DIR}/_FAILED"
RUNNING_ROOT="${OUT_ROOT}/_running"
RUN_ID="${SLURM_JOB_ID:-manual}_${SLURM_ARRAY_TASK_ID:-0}_$(date +%Y%m%d_%H%M%S)"
OUT_TMP="${RUNNING_ROOT}/${PROFILE}_ds${DS}_${CONDITION}_${RUN_ID}"

mkdir -p "${LOGS_DIR}" "${RUNNING_ROOT}"

has_finished_report() {
    [[ -s "${OUT_DIR}/combined_reference/transposed_report.tsv" ]] || \
    [[ -s "${OUT_DIR}/combined_reference/report.tsv" ]] || \
    [[ -s "${OUT_DIR}/transposed_report.tsv" ]] || \
    [[ -s "${OUT_DIR}/report.tsv" ]]
}

if [[ -s "${SUCCESS_MARKER}" ]] && has_finished_report; then
    echo "[SKIP] completed output already exists: ${OUT_DIR}"
    exit 0
fi

if [[ -d "${OUT_DIR}" && ! -s "${SUCCESS_MARKER}" ]]; then
    backup="${OUT_DIR}.incomplete.$(date +%Y%m%d_%H%M%S)"
    echo "[WARN] previous incomplete output exists. Moving to: ${backup}"
    mv "${OUT_DIR}" "${backup}"
fi

if [[ -d "${OUT_TMP}" ]]; then
    old="${OUT_TMP}.old.$(date +%Y%m%d_%H%M%S)"
    echo "[WARN] stale running output exists. Moving to: ${old}"
    mv "${OUT_TMP}" "${old}"
fi

mark_failed() {
    status=$?
    if [[ -d "${OUT_TMP}" ]]; then
        {
            echo "failed_status=${status}"
            echo "failed_time=$(date)"
            echo "profile=${PROFILE}"
            echo "dataset=${DS}"
            echo "condition=${CONDITION}"
        } > "${OUT_TMP}/_FAILED"
    fi
    exit "${status}"
}
trap mark_failed ERR INT TERM

QUAST_LIBS_DIR="$(find "${WRITABLE_QUAST_DIR}" -type d -name quast_libs | head -n 1 || true)"
if [[ -z "${QUAST_LIBS_DIR}" ]]; then
    echo "[ERROR] Could not find quast_libs under writable QUAST copy" >&2
    echo "[ERROR] First run: ./07_prepare_writable_metaquast.sh" >&2
    exit 1
fi
QUAST_SITE_PACKAGES="$(dirname "${QUAST_LIBS_DIR}")"
export PYTHONPATH="${QUAST_SITE_PACKAGES}:${PYTHONPATH:-}"

if [[ ! -x "${METAQUAST}" ]]; then
    echo "[ERROR] MetaQUAST is not executable: ${METAQUAST}" >&2
    echo "[ERROR] First run: ./07_prepare_writable_metaquast.sh" >&2
    exit 1
fi

if [[ ! -d "${REF_DIR}" ]]; then
    echo "[ERROR] missing reference directory: ${REF_DIR}" >&2
    echo "[ERROR] First run: ./08_prepare_metaquast_bacterial_references.sh" >&2
    exit 1
fi

n_refs=$(find "${REF_DIR}" -maxdepth 1 -type f \( -name "*.fna" -o -name "*.fa" -o -name "*.fasta" \) | wc -l)
if [[ "${n_refs}" -eq 0 ]]; then
    echo "[ERROR] no FASTA references found in: ${REF_DIR}" >&2
    exit 1
fi

if [[ ! -s "${REF_COMBINED}" ]]; then
    echo "[ERROR] missing concatenated reference sanity file: ${REF_COMBINED}" >&2
    exit 1
fi

if [[ ! -s "${CONTIGS}" ]]; then
    echo "[ERROR] missing contigs: ${CONTIGS}" >&2
    exit 1
fi

mkdir -p "${OUT_TMP}"

cat > "${OUT_TMP}/run_metadata.tsv" <<META
key	value
profile	${PROFILE}
profile_desc	${PROFILE_DESC}
dataset	${DS}
condition	${CONDITION}
size	${SIZE}
min_contig	${MIN_CONTIG}
ref_mode	directory_of_local_bacterial_refs
ref_dir	${REF_DIR}
ref_combined_sanity_file	${REF_COMBINED}
source_map	${SOURCE_MAP}
n_reference_fastas	${n_refs}
extra_args	${EXTRA_ARGS[*]}
contigs	${CONTIGS}
unfiltered_contigs	${BASE}/assembly_output/mix_${DS}_${SIZE}bact_${SIZE}euk/contigs.fasta
bbert_contigs	${BASE}/assembly_output/new_bbert_384H_classified_bact_${DS}_${SIZE}bact_${SIZE}euk/contigs.fasta
start_time	$(date)
slurm_job_id	${SLURM_JOB_ID:-manual}
slurm_array_task_id	${SLURM_ARRAY_TASK_ID:-manual}
META

{
    echo "[INFO] host=$(hostname)"
    echo "[INFO] start=$(date)"
    echo "[INFO] task=${task_id:-manual}/${total_tasks}"
    echo "[INFO] dataset=${DS}"
    echo "[INFO] condition=${CONDITION}"
    echo "[INFO] profile=${PROFILE}"
    echo "[INFO] profile_desc=${PROFILE_DESC}"
    echo "[INFO] ref_dir=${REF_DIR}"
    echo "[INFO] n_reference_fastas=${n_refs}"
    echo "[INFO] contigs=${CONTIGS}"
    echo "[INFO] output_tmp=${OUT_TMP}"
    echo "[INFO] output_final=${OUT_DIR}"
    echo "[INFO] threads=${THREADS}"
    echo "[INFO] extra_args=${EXTRA_ARGS[*]}"
    echo "[INFO] MetaQUAST=${METAQUAST}"
    echo "[INFO] QUAST_SITE_PACKAGES=${QUAST_SITE_PACKAGES}"
} | tee "${OUT_TMP}/run.log"

"${METAQUAST}" --version | tee -a "${OUT_TMP}/run.log"

# Important: no --space-efficient. We need contigs_reports and alignment detail files.
"${METAQUAST}" \
    "${CONTIGS}" \
    -r "${REF_DIR}" \
    -l "${LABEL}" \
    -o "${OUT_TMP}" \
    -t "${THREADS}" \
    --min-contig "${MIN_CONTIG}" \
    --unaligned-part-size 500 \
    "${EXTRA_ARGS[@]}" \
    --report-all-metrics \
    --no-html \
    --no-icarus \
    --no-plots

find "${OUT_TMP}" -type f | grep -Ei 'unaligned|alignment|alignments|misassembl|coords|nucmer|contigs_report|report.tsv' | sort > "${OUT_TMP}/available_detail_files.txt" || true

if [[ ! -s "${OUT_TMP}/combined_reference/transposed_report.tsv" && ! -s "${OUT_TMP}/combined_reference/report.tsv" && ! -s "${OUT_TMP}/transposed_report.tsv" && ! -s "${OUT_TMP}/report.tsv" ]]; then
    echo "[ERROR] MetaQUAST ended but no report.tsv/transposed_report.tsv was found" >&2
    exit 1
fi

if ! grep -Eiq 'alignment|alignments|coords|contigs_report' "${OUT_TMP}/available_detail_files.txt"; then
    echo "[WARN] No obvious alignment detail file found. Collector may only recover report-level unaligned metrics." | tee -a "${OUT_TMP}/run.log"
fi

cat >> "${OUT_TMP}/run_metadata.tsv" <<META
end_time	$(date)
output_final	${OUT_DIR}
META

date > "${OUT_TMP}/_SUCCESS"
rm -f "${OUT_TMP}/_FAILED"

mkdir -p "$(dirname "${OUT_DIR}")"
mv "${OUT_TMP}" "${OUT_DIR}"

trap - ERR INT TERM

echo "[OK] MetaQUAST completed: profile=${PROFILE} ds=${DS} condition=${CONDITION} out=${OUT_DIR}"
echo "[INFO] detail index: ${OUT_DIR}/available_detail_files.txt"
echo "[INFO] end=$(date)"
