#!/usr/bin/env bash
#SBATCH --job-name=go_tp_fn_tn_fp
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=48:00:00
#SBATCH --./logs/go_tp_fn_tn_fp_%j.out
#SBATCH --error=./logs/go_tp_fn_tn_fp_%j.err

set -euo pipefail

SCRIPT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not defined}"
source "${SCRIPT_DIR}/go_figure.config.sh"
export MPLBACKEND=Agg

RESULT_ARGS=()
for result_dir in "${RESULT_DIRS[@]}"; do
  RESULT_ARGS+=(--result-dir "${result_dir}")
done

BACTERIA_COUNTS="${BACTERIA_DATA_DIR}/go_term_counts_tp_fn.csv"
BACTERIA_ANNOTATION_QC="${BACTERIA_RESULTS_DIR}/go_annotation_qc_tp_fn.csv"
BACTERIA_ORGANISM_QC="${BACTERIA_RESULTS_DIR}/go_annotation_qc_by_organism_tp_fn.csv"
BACTERIA_STATISTICS="${BACTERIA_RESULTS_DIR}/go_enrichment_statistics_tp_fn.csv"
BACTERIA_SUMMARY="${BACTERIA_RESULTS_DIR}/go_enrichment_summary_tp_fn.csv"
BACTERIA_TOP_TERMS="${BACTERIA_RESULTS_DIR}/go_enrichment_top_terms_tp_fn.csv"
BACTERIA_TABLE="${BACTERIA_RESULTS_DIR}/Table_S9_bacteria_TP_FN_GO_enrichment.csv"
BACTERIA_TABLE_PANELS_DIR="${BACTERIA_RESULTS_DIR}/Table_S9_bacteria_TP_FN_panels"
BACTERIA_PANELS_DIR="${BACTERIA_FIGURES_DIR}/separate_panels"

EUKARYOTE_COUNTS="${EUKARYOTE_DATA_DIR}/go_term_counts_tn_fp.csv"
EUKARYOTE_ANNOTATION_QC="${EUKARYOTE_RESULTS_DIR}/go_annotation_qc_tn_fp.csv"
EUKARYOTE_ORGANISM_QC="${EUKARYOTE_RESULTS_DIR}/go_annotation_qc_by_organism_tn_fp.csv"
EUKARYOTE_EXCLUSIONS="${EUKARYOTE_RESULTS_DIR}/eukaryotic_gaf_exclusions.csv"
EUKARYOTE_STATISTICS="${EUKARYOTE_RESULTS_DIR}/go_enrichment_statistics_tn_fp.csv"
EUKARYOTE_SUMMARY="${EUKARYOTE_RESULTS_DIR}/go_enrichment_summary_tn_fp.csv"
EUKARYOTE_TOP_TERMS="${EUKARYOTE_RESULTS_DIR}/go_enrichment_top_terms_tn_fp.csv"
EUKARYOTE_TABLE="${EUKARYOTE_RESULTS_DIR}/Table_S9_eukaryote_TN_FP_GO_enrichment.csv"
EUKARYOTE_TABLE_PANELS_DIR="${EUKARYOTE_RESULTS_DIR}/Table_S9_eukaryote_TN_FP_panels"
EUKARYOTE_PANELS_DIR="${EUKARYOTE_FIGURES_DIR}/separate_panels"

validate_result_inputs() {
  for result_dir in "${RESULT_DIRS[@]}"; do
    for filename in \
      new_bbert_read_pair_truth_cds_annotations.csv \
      new_classification_output_bacteria_R1.fastq \
      new_classification_output_nonbacterial_R1.fastq
    do
      [[ -f "${result_dir}/${filename}" ]] || {
        echo "[ERROR] Missing input: ${result_dir}/${filename}" >&2
        exit 1
      }
    done
  done
}

run_step_1_bacterial_count() {
  echo "[STEP 1/4] Counting bacterial coding TP/FN GO terms"

  [[ -f "${BACTERIA_METADATA_CSV}" ]] || {
    echo "[ERROR] Missing bacterial metadata: ${BACTERIA_METADATA_CSV}" >&2
    exit 1
  }
  [[ -f "${GO_OBO}" ]] || {
    echo "[ERROR] Missing GO ontology: ${GO_OBO}" >&2
    exit 1
  }
  validate_result_inputs

  python -u "${SCRIPT_DIR}/01_count_bacterial_go_terms.py" \
    "${RESULT_ARGS[@]}" \
    --bacteria-metadata "${BACTERIA_METADATA_CSV}" \
    --go-obo "${GO_OBO}" \
    --counts-output "${BACTERIA_COUNTS}" \
    --qc-output "${BACTERIA_ANNOTATION_QC}" \
    --organism-qc-output "${BACTERIA_ORGANISM_QC}" \
    --chunk-size "${CHUNK_SIZE}" \
    --max-go-level "${MAX_GO_LEVEL}"
}

run_step_2_eukaryotic_count() {
  echo "[STEP 2/4] Preparing eukaryotic GAF files and counting TN/FP GO terms"

  [[ -f "${EUKARYOTE_METADATA_CSV}" ]] || {
    echo "[ERROR] Missing eukaryotic metadata: ${EUKARYOTE_METADATA_CSV}" >&2
    exit 1
  }
  [[ -f "${ASSEMBLY_SUMMARY_REFSEQ}" ]] || {
    echo "[ERROR] Missing RefSeq assembly summary: ${ASSEMBLY_SUMMARY_REFSEQ}" >&2
    exit 1
  }
  [[ -f "${GO_OBO}" ]] || {
    echo "[ERROR] Missing GO ontology: ${GO_OBO}" >&2
    exit 1
  }
  validate_result_inputs

  python -u "${SCRIPT_DIR}/01_count_eukaryotic_go_terms.py" \
    "${RESULT_ARGS[@]}" \
    --eukaryote-metadata "${EUKARYOTE_METADATA_CSV}" \
    --assembly-summary "${ASSEMBLY_SUMMARY_REFSEQ}" \
    --gaf-dir "${EUKARYOTIC_GAF_DIR}" \
    --gaf-manifest "${EUKARYOTIC_GAF_MANIFEST}" \
    --download-timeout-seconds "${GAF_DOWNLOAD_TIMEOUT_SECONDS}" \
    --download-retries "${GAF_DOWNLOAD_RETRIES}" \
    --go-obo "${GO_OBO}" \
    --counts-output "${EUKARYOTE_COUNTS}" \
    --qc-output "${EUKARYOTE_ANNOTATION_QC}" \
    --organism-qc-output "${EUKARYOTE_ORGANISM_QC}" \
    --exclusion-output "${EUKARYOTE_EXCLUSIONS}" \
    --chunk-size "${CHUNK_SIZE}" \
    --max-go-level "${MAX_GO_LEVEL}"
}

run_step_3_statistics() {
  echo "[STEP 3/4] Computing enrichment statistics"

  [[ -f "${BACTERIA_COUNTS}" ]] || {
    echo "[ERROR] Missing bacterial count table: ${BACTERIA_COUNTS}" >&2
    exit 1
  }
  [[ -f "${EUKARYOTE_COUNTS}" ]] || {
    echo "[ERROR] Missing eukaryotic count table: ${EUKARYOTE_COUNTS}" >&2
    exit 1
  }

  python -u "${SCRIPT_DIR}/02_compute_go_enrichment_statistics.py" \
    --counts "${BACTERIA_COUNTS}" \
    --correct-group TP \
    --error-group FN \
    --statistics-output "${BACTERIA_STATISTICS}" \
    --summary-output "${BACTERIA_SUMMARY}" \
    --top-output "${BACTERIA_TOP_TERMS}" \
    --table-output "${BACTERIA_TABLE}" \
    --panel-tables-dir "${BACTERIA_TABLE_PANELS_DIR}" \
    --fdr-threshold "${FDR_THRESHOLD}" \
    --fold-change-threshold "${LOG2_FOLD_CHANGE_THRESHOLD}" \
    --pseudocount "${FOLD_CHANGE_PSEUDOCOUNT}" \
    --top-n "${TOP_LABELS_PER_DIRECTION}"

  python -u "${SCRIPT_DIR}/02_compute_go_enrichment_statistics.py" \
    --counts "${EUKARYOTE_COUNTS}" \
    --correct-group TN \
    --error-group FP \
    --statistics-output "${EUKARYOTE_STATISTICS}" \
    --summary-output "${EUKARYOTE_SUMMARY}" \
    --top-output "${EUKARYOTE_TOP_TERMS}" \
    --table-output "${EUKARYOTE_TABLE}" \
    --panel-tables-dir "${EUKARYOTE_TABLE_PANELS_DIR}" \
    --fdr-threshold "${FDR_THRESHOLD}" \
    --fold-change-threshold "${LOG2_FOLD_CHANGE_THRESHOLD}" \
    --pseudocount "${FOLD_CHANGE_PSEUDOCOUNT}" \
    --top-n "${TOP_LABELS_PER_DIRECTION}"
}

run_step_4_plots() {
  echo "[STEP 4/4] Creating volcano panels"

  [[ -f "${BACTERIA_STATISTICS}" ]] || {
    echo "[ERROR] Missing bacterial statistics: ${BACTERIA_STATISTICS}" >&2
    exit 1
  }
  [[ -f "${EUKARYOTE_STATISTICS}" ]] || {
    echo "[ERROR] Missing eukaryotic statistics: ${EUKARYOTE_STATISTICS}" >&2
    exit 1
  }

  python -u "${SCRIPT_DIR}/03_plot_go_enrichment.py" \
    --statistics "${BACTERIA_STATISTICS}" \
    --output-dir "${BACTERIA_PANELS_DIR}" \
    --figure-prefix "figure_s9_bacteria_tp_fn" \
    --fdr-threshold "${FDR_THRESHOLD}" \
    --fold-change-threshold "${LOG2_FOLD_CHANGE_THRESHOLD}" \
    --top-n-per-direction "${TOP_LABELS_PER_DIRECTION}" \
    --no-legend

  python -u "${SCRIPT_DIR}/03_plot_go_enrichment.py" \
    --statistics "${EUKARYOTE_STATISTICS}" \
    --output-dir "${EUKARYOTE_PANELS_DIR}" \
    --figure-prefix "figure_s9_eukaryote_tn_fp" \
    --fdr-threshold "${FDR_THRESHOLD}" \
    --fold-change-threshold "${LOG2_FOLD_CHANGE_THRESHOLD}" \
    --top-n-per-direction "${TOP_LABELS_PER_DIRECTION}" \
    --no-legend
}

run_step_1_bacterial_count
run_step_2_eukaryotic_count
run_step_3_statistics
run_step_4_plots

echo "[DONE] Selected GO-analysis steps completed."
