#!/usr/bin/env bash

# Configuration for the combined plasmid and coding/noncoding BBERT analyses.
# Submit the runner from this directory so SCRIPT_DIR resolves to this directory.

PROJECT_DIR="${SCRIPT_DIR}"
REPOSITORY_DIR="$(cd "${PROJECT_DIR}/.." && pwd)"

# Shared repository data and analysis output directories.
SHARED_DATA_DIR="${REPOSITORY_DIR}/data"
DATA_DIR="${PROJECT_DIR}/data"
RESULTS_DIR="${PROJECT_DIR}/results"
FIGURES_DIR="${PROJECT_DIR}/figures"
LOGS_DIR="${PROJECT_DIR}/logs"

# Shared new-BBERT result directories. Each directory must already contain
# new_bbert_read_pair_truth_cds_annotations.csv from shared_bbert_processing.
RESULT_DIRS=(
  "/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs/bbert_results1_size128_new_bbert"
  "/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs/bbert_results2_size128_new_bbert"
  "/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs/bbert_results3_size128_new_bbert"
  "/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs/bbert_results4_size128_new_bbert"
)
TRUTH_ANNOTATION_FILENAME="new_bbert_read_pair_truth_cds_annotations.csv"

# Source metadata used to build the bacterial plasmid reference maps.
BACTERIAL_METADATA_CSV="${SHARED_DATA_DIR}/genomes_bacteria_unique_genus.csv"

# Shared analysis settings.
CHUNK_SIZE="250000"
RANDOM_SEED="42"
CODING_NONCODING_MIN_READS_PER_GROUP="1"

# Plasmid-analysis data and tabular outputs.
REFERENCE_MAP="${DATA_DIR}/bacterial_sequence_plasmid_map.csv"
ORGANISM_STATUS="${DATA_DIR}/bacterial_organism_plasmid_status.csv"
PLASMID_ORGANISM_RATES="${RESULTS_DIR}/organism_plasmid_fn_rates_coding_only.csv"
PLASMID_WIDE_RATES="${RESULTS_DIR}/organism_has_plasmid_with_fn_rates_CODING_only.csv"
PLASMID_GROUP_SUMMARY="${RESULTS_DIR}/group_summary_coding_only.csv"
PLASMID_QC_OUTPUT="${RESULTS_DIR}/plasmid_analysis_qc.csv"
PLASMID_UNMAPPED_OUTPUT="${RESULTS_DIR}/unmapped_bacterial_read_pairs.csv"
PLASMID_SHAPIRO_OUTPUT="${RESULTS_DIR}/shapiro_wilk_coding_only.csv"
PLASMID_PAIRWISE_OUTPUT="${RESULTS_DIR}/pairwise_statistical_tests_coding_only.csv"

# Plasmid-analysis figure prefixes. PNG, PDF, and SVG are written for each.
PLASMID_PLOT_PREFIX="${FIGURES_DIR}/figure_s10_plasmid_fn_rates"
PLASMID_TABLE_PREFIX="${FIGURES_DIR}/figure_s10_statistical_table"
PLASMID_COMBINED_PREFIX="${FIGURES_DIR}/figure_s10_combined"

# Coding/noncoding tabular outputs.
CODING_NONCODING_RATES="${RESULTS_DIR}/organism_coding_noncoding_false_negative_rates.csv"
CODING_NONCODING_WIDE_RATES="${RESULTS_DIR}/organism_coding_noncoding_false_negative_rates_wide.csv"
CODING_NONCODING_STATISTICS="${RESULTS_DIR}/coding_noncoding_false_negative_statistical_tests.csv"
CODING_NONCODING_SUMMARY="${RESULTS_DIR}/coding_noncoding_false_negative_summary.csv"

# Coding/noncoding figure prefix. PNG, PDF, and SVG are written.
CODING_NONCODING_PLOT_PREFIX="${FIGURES_DIR}/figure_s8_coding_vs_noncoding_false_negative_rate"

mkdir -p "${DATA_DIR}" "${RESULTS_DIR}" "${FIGURES_DIR}" "${LOGS_DIR}"
