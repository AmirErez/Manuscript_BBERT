# Manuscript_BBERT: shared new-BBERT preprocessing

This directory contains the common preprocessing stage used by multiple
manuscript analyses. It starts from the four existing synthetic paired-end
mixed-read datasets and ends with paired-read BBERT classifications annotated
with source truth, confusion type, and CDS metadata.

## Repository layout

```text
Manuscript_BBERT/
├── data/
│   ├── genomes_bacteria_unique_genus.csv
│   └── genomes_eukaryotes_unique_genus.csv
├── scripts/
│   ├── split_paired_fastq_by_bbert_predictions.py
│   └── annotate_bbert_read_pairs_with_truth_and_cds.py
├── assembly_analysis/
├── go_term_analysis/
├── plasmid_and_coding_noncoding_analysis/
├── logs/
├── shared_bbert_processing.config.sh
├── 01_run_bbert_inference.sh
├── 02_split_paired_reads_by_bbert.sh
├── 03_annotate_bbert_read_pairs_with_truth_and_cds.sh
└── README.md
```

## Inputs

For datasets 1-4 and 128 organisms per domain:

```text
/cs/usr/stavperez/sp/InSilicoSeq/dataset_unique_genus/output_reads_mix_256_orgs/
  mix_${DS}_128bact_128euk_R1.fastq
  mix_${DS}_128bact_128euk_R2.fastq
```

All paths and thresholds are defined once in
`shared_bbert_processing.config.sh`.

## Step 1: new-BBERT inference

Run:

```bash
cd /cs/usr/stavperez/sp/Manuscript_BBERT
sbatch 01_run_bbert_inference.sh
```

The Slurm array processes datasets 1-4. R1 and R2 are inferred independently.

Outputs per dataset:

```text
bbert_results${DS}_size128_new_bbert/
  mix_${DS}_128bact_128euk_R1_scores_len.parquet
  mix_${DS}_128bact_128euk_R2_scores_len.parquet
```

## Step 2: combine mate predictions and split FASTQs

Run after Step 1 succeeds:

```bash
sbatch 02_split_paired_reads_by_bbert.sh
```

The paired-read decision rule is unchanged from the original code:

```text
Each mate is bacterial when bact_prob > 0.5.
If both mates agree, use their shared label.
If they disagree, use mean(bact_prob_R1, bact_prob_R2) > 0.5.
```

Outputs per dataset:

```text
bbert_results${DS}_size128_new_bbert/
  new_classification_output_merged_predictions.csv
  new_classification_output_bacteria_R1.fastq
  new_classification_output_bacteria_R2.fastq
  new_classification_output_nonbacterial_R1.fastq
  new_classification_output_nonbacterial_R2.fastq
```

The revised Python code adds validation for duplicated IDs, unmatched R1/R2
predictions, unequal paired FASTQ lengths, mismatched mate IDs, and missing
predictions. These checks do not change the classification rule.

## Step 3: annotate source truth, confusion type, and CDS status

Run after Step 2 succeeds:

```bash
sbatch 03_annotate_bbert_read_pairs_with_truth_and_cds.sh
```

The script reads the merged prediction CSV and the two split R1 FASTQs. It
creates one row per paired read and adds:

```text
dataset
source
cds_info
cds_percent
coding_status
true_label
predicted_label
confusion_type
```

`confusion_type` is assigned as TP, FP, FN, or TN from the true source domain
and the final pair-level BBERT prediction.

Output per dataset:

```text
bbert_results${DS}_size128_new_bbert/
  new_bbert_read_pair_truth_cds_annotations.csv
```

This output is the shared input used by later GO-term, coding/noncoding, and
other error analyses.
