# Assembly, BLAST, and MetaQUAST pipeline

## Inputs from Part 1

For each dataset `DS=1,2,3,4`, the following files must already exist:

```text
${DATA_ROOT}/mix_${DS}_128bact_128euk_R1.fastq
${DATA_ROOT}/mix_${DS}_128bact_128euk_R2.fastq
${DATA_ROOT}/bbert_results${DS}_size128_new_bbert/new_classification_output_bacteria_R1.fastq
${DATA_ROOT}/bbert_results${DS}_size128_new_bbert/new_classification_output_bacteria_R2.fastq
```

## Run order

Wait for each step to finish before starting a dependent step.

```bash
sbatch 01_assemble_unfiltered_and_bbert_reads.sh
sbatch 02_build_bacterial_blast_database.sh
sbatch 03_blast_unfiltered_and_bbert_assemblies.sh
sbatch 04_compute_genome_coverage_and_errors.sh
sbatch 05_plot_all_dataset_assembly_comparison.sh
sbatch 06_plot_selected_organism_alignment_windows.sh

sbatch 07_prepare_writable_metaquast.sh
sbatch 08_prepare_metaquast_bacterial_references.sh
sbatch 09_run_metaquast_decomposition.sh
sbatch 10_collect_metaquast_decomposition.sh
sbatch 11_plot_metaquast_decomposition.sh
```

Step 06 is optional and creates the selected organism windows configured in `assembly_analysis.config.sh`.

## Step descriptions

### 01 — metaSPAdes assemblies

For every dataset, assembles:

1. the original unfiltered mixed reads;
2. the reads classified as bacterial by new BBERT.

It uses the original settings:

```text
--meta
80 threads
640 GB SPAdes memory limit
```

### 02 — bacterial BLAST database

Reads the first `4 × 128 = 512` rows of `genomes_bacteria_unique_genus.csv`, concatenates their `fna_path` files, and runs `makeblastdb`.

### 03 — detailed BLAST and error-run counts

Runs the original 14-column BLAST command for both assemblies:

```text
qseqid sseqid pident length mismatch gapopen
qstart qend sstart send evalue bitscore qseq sseq
```

It then reproduces the original columns:

```text
Single_Errors
Adjacent_Pairs
Longer_Runs
```

Unfiltered outputs are stored in:

```text
bbert_results${DS}_128/blast_results_adj_errors/
```

New-BBERT-filtered outputs are stored in:

```text
bbert_results${DS}_size128_new_bbert/blast_results_adj_errors/
```

### 04 — genome coverage, mismatches, and gaps

Runs the recovered organism-level comparison separately for datasets 1–4 and creates:

```text
new_bbert_384H_genome_coverage_comparison_${DS}_128.csv
```

The script preserves the original interval CSV and `coverage_pickles` behavior. When deliberately replacing BLAST inputs and rerunning Step 04, delete the corresponding old interval CSV and `coverage_pickles` directory first.

### 05 — final four-dataset BLAST panels

Creates the combined CSV and the final coverage, gap, mismatch, histogram, ranking, and legend panels in PNG, PDF, and SVG.

### 06 — organism-specific alignment windows

Reproduces the legacy-coordinate window plots using the unfiltered and new-BBERT raw BLAST files.

### 07–09 — MetaQUAST setup and runs

- Step 07 copies QUAST into the writable analysis directory.
- Step 08 prepares four groups of 128 bacterial references.
- Step 09 runs the original checkpointed `2 profiles × 4 datasets × 2 conditions = 16` MetaQUAST jobs.

Profiles:

```text
identity95_use_all
identity80_use_all
```

### 10–11 — MetaQUAST tables and plots

Step 10 creates the recovered contig-level, summary, before/after, and QUAST-report tables. Step 11 creates absolute and percentage stacked plots plus the interpretation table.

