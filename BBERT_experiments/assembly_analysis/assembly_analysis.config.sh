#!/usr/bin/env bash

PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
SCRIPTS_DIR="${PROJECT_ROOT}/scripts/assembly_analysis"
LOGS_DIR="${SCRIPT_DIR}/logs"

# Existing mixed-read and new-BBERT result directory.
DATA_ROOT="/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs"
ASSEMBLY_OUTPUT_DIR="${DATA_ROOT}/assembly_output"

# Metadata copied into the repository.
BBERT_EXPERIMENT_DATA_DIR="${PROJECT_ROOT}/BBERT_experiments/data"
BACTERIAL_METADATA_CSV="${BBERT_EXPERIMENT_DATA_DIR}/genomes_bacteria_unique_genus.csv"
EUKARYOTIC_METADATA_CSV="${BBERT_EXPERIMENT_DATA_DIR}/genomes_eukaryotes_unique_genus.csv"

# BLAST reference files created by Step 02.
COMBINED_BACTERIAL_FASTA="${BBERT_EXPERIMENT_DATA_DIR}/combined_unique_genus_bact_genomes.fna"
BLAST_DATABASE_PREFIX="${BBERT_EXPERIMENT_DATA_DIR}/blastdb/genome_unique_genus_bacts_master_db"

# External tools.
PYTHON="python"
PYTHON3="python3"
SPADES="/cs/usr/stavperez/sp/SPAdes-4.0.0-Linux/bin/spades.py"
METAQUAST_SOURCE="/usr/local/spack/opt/spack/linux-debian12-x86_64_v2/gcc-12.2.0/py-quast-5.2.0-cif2roknmwv2nshrsez3we6oysntfsm5/bin/metaquast.py"

# Shared dataset settings.
SIZE="128"
NUM_DATASETS="4"

# SPAdes settings from the original scripts.
SPADES_THREADS="80"
SPADES_MEMORY_GB="640"

# BLAST settings from the original scripts.
BLAST_THREADS="8"
BLAST_EVALUE="1e-5"
BLAST_MAX_TARGET_SEQS="10"

# Combined BLAST comparison output.
ALL_DATASET_PLOTS_DIR="${DATA_ROOT}/new_bbert_384H_all_dataset_plots_separate"

# Organism-specific alignment windows from the README example.
WINDOW_ORGANISM="Chloroflexus_aurantiacus_J-10-fl"
WINDOW_DATASET="4"
WINDOW_START="0"
WINDOW_SIZE="10000"
WINDOW_COUNT="10"

# MetaQUAST paths and settings.
QUAST_REVISION_DIR="${DATA_ROOT}/quast_revision"
WRITABLE_QUAST_DIR="${QUAST_REVISION_DIR}/tools/quast_5.2.0_writable"
METAQUAST="${WRITABLE_QUAST_DIR}/bin/metaquast.py"
METAQUAST_REFERENCE_DIR="${QUAST_REVISION_DIR}/refs"
METAQUAST_MIN_CONTIG="100"
METAQUAST_OUTPUT_ROOT="${QUAST_REVISION_DIR}/metaquast_decomposition_checkpointed_min100_new_bbert"
METAQUAST_TABLES_DIR="${QUAST_REVISION_DIR}/tables_metaquast_decomposition_checkpointed_min100_new_bbert"
METAQUAST_PLOTS_DIR="${QUAST_REVISION_DIR}/plots_metaquast_decomposition_checkpointed_min100_new_bbert"
METAQUAST_PROFILES="identity95_use_all,identity80_use_all"
METAQUAST_THREADS="32"

mkdir -p "${LOGS_DIR}"
