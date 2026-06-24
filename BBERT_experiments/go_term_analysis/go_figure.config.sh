#!/usr/bin/env bash

PROJECT_DIR="${SCRIPT_DIR}"

RESULT_DIRS=(
  "/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs/bbert_results1_size128_new_bbert"
  "/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs/bbert_results2_size128_new_bbert"
  "/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs/bbert_results3_size128_new_bbert"
  "/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs/bbert_results4_size128_new_bbert"
)


# Source metadata used to build the bacterial plasmid reference maps.
BACTERIAL_METADATA_CSV="${SHARED_DATA_DIR}/genomes_bacteria_unique_genus.csv"
EUKARYOTE_METADATA_CSV="${SHARED_DATA_DIR}/genomes_eukaryotes_unique_genus.csv"

REFERENCE_DIR="${PROJECT_DIR}/reference"
GO_OBO="${REFERENCE_DIR}/go-basic.obo"
ASSEMBLY_SUMMARY_REFSEQ="${REFERENCE_DIR}/assembly_summary_refseq.txt"
EUKARYOTIC_GAF_DIR="${REFERENCE_DIR}/ncbi_eukaryotic_gaf"
EUKARYOTIC_GAF_MANIFEST="${REFERENCE_DIR}/eukaryotic_assembly_gaf_manifest.csv"

CHUNK_SIZE="250000"
MAX_GO_LEVEL="5"
GAF_DOWNLOAD_TIMEOUT_SECONDS="120"
GAF_DOWNLOAD_RETRIES="3"

FDR_THRESHOLD="0.05"
LOG2_FOLD_CHANGE_THRESHOLD="1.0"
FOLD_CHANGE_PSEUDOCOUNT="1e-10"
TOP_LABELS_PER_DIRECTION="10"

DATA_DIR="${PROJECT_DIR}/data"
RESULTS_DIR="${PROJECT_DIR}/results"
FIGURES_DIR="${PROJECT_DIR}/figures"
LOGS_DIR="${PROJECT_DIR}/logs"

BACTERIA_DATA_DIR="${DATA_DIR}/bacteria_tp_fn"
EUKARYOTE_DATA_DIR="${DATA_DIR}/eukaryote_tn_fp"
BACTERIA_RESULTS_DIR="${RESULTS_DIR}/bacteria_tp_fn"
EUKARYOTE_RESULTS_DIR="${RESULTS_DIR}/eukaryote_tn_fp"
BACTERIA_FIGURES_DIR="${FIGURES_DIR}/bacteria_tp_fn"
EUKARYOTE_FIGURES_DIR="${FIGURES_DIR}/eukaryote_tn_fp"

mkdir -p \
  "${REFERENCE_DIR}" \
  "${EUKARYOTIC_GAF_DIR}" \
  "${BACTERIA_DATA_DIR}" \
  "${EUKARYOTE_DATA_DIR}" \
  "${BACTERIA_RESULTS_DIR}" \
  "${EUKARYOTE_RESULTS_DIR}" \
  "${BACTERIA_FIGURES_DIR}/separate_panels" \
  "${EUKARYOTE_FIGURES_DIR}/separate_panels" \
  "${LOGS_DIR}"
