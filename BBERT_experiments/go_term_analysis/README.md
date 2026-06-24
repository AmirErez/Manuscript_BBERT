# BBERT GO enrichment analysis

This directory contains the final Gene Ontology (GO) enrichment pipeline used to compare BBERT classification outcomes in the four synthetic mixed bacterial/eukaryotic datasets.

The pipeline performs two separate analyses:

1. **Bacterial coding reads:** correctly classified bacterial reads (**TP**) versus bacterial false negatives (**FN**).
2. **Eukaryotic coding reads:** correctly classified eukaryotic reads (**TN**) versus eukaryotic false positives (**FP**).

For each comparison, GO terms are propagated to exact GO DAG depths 1–5 in the three GO namespaces, enrichment statistics are computed independently in each of the 15 ontology/depth panels, and separate volcano plots are produced.

## Final scripts

```text
01_count_bacterial_go_terms.py
01_count_eukaryotic_go_terms.py
02_compute_go_enrichment_statistics.py
03_plot_go_enrichment.py
go_figure.config.sh
run_go_figure_pipeline.sh
README.md
```

## Required environment

The scripts require Python 3.10 or later and the following Python packages:

```text
numpy
pandas
scipy
matplotlib
goatools
intervaltree
```

## Required inputs

### New-BBERT result directories

The four directories configured in `go_figure.config.sh` must each contain:

```text
new_bbert_read_pair_truth_cds_annotations.csv
new_classification_output_bacteria_R1.fastq
new_classification_output_nonbacterial_R1.fastq
```

The truth CSV must include at least:

```text
normalized_id
source
cds_info
cds_percent
coding_status
true_label
confusion_type
is_bact
```

### Organism metadata

Configured in `go_figure.config.sh`:

```text
genomes_bacteria_unique_genus.csv
genomes_eukaryotes_unique_genus.csv
```

Both metadata files require:

```text
organism_name
gtf_path
```

The eukaryotic `gtf_path` must contain the matching RefSeq assembly accession, such as `GCF_000243375.1`.

### Reference files

Required files:

```text
go-basic.obo
assembly_summary_refseq.txt
```

The pipeline creates and reuses:

```text
reference/ncbi_eukaryotic_gaf/
reference/eukaryotic_assembly_gaf_manifest.csv
```

## Configuration

Edit `go_figure.config.sh` before running. Important settings include:

```bash
PROJECT_DIR="/cs/usr/stavperez/sp/master/test_go_analysis_figure"
RESULT_DIRS=(...four New-BBERT result directories...)
BACTERIA_METADATA_CSV="..."
EUKARYOTE_METADATA_CSV="..."
GO_OBO="${REFERENCE_DIR}/go-basic.obo"
ASSEMBLY_SUMMARY_REFSEQ="${REFERENCE_DIR}/assembly_summary_refseq.txt"
CHUNK_SIZE="250000"
MAX_GO_LEVEL="5"
FDR_THRESHOLD="0.05"
LOG2_FOLD_CHANGE_THRESHOLD="1.0"
FOLD_CHANGE_PSEUDOCOUNT="1e-10"
TOP_LABELS_PER_DIRECTION="10"
GAF_DOWNLOAD_TIMEOUT_SECONDS="120"
GAF_DOWNLOAD_RETRIES="3"
```

## Run the pipeline

```bash
chmod +x run_go_figure_pipeline.sh go_figure.config.sh
sbatch run_go_figure_pipeline.sh
```

The runner contains four independent function calls at the bottom:

```bash
run_step_1_bacterial_count
run_step_2_eukaryotic_count
run_step_3_statistics
run_step_4_plots
```

Do not run Step 3 before both bacterial and eukaryotic count tables exist. Do not run Step 4 before Step 3 has created both statistics tables.

## Step 1: bacterial TP/FN GO counting

`01_count_bacterial_go_terms.py`:

1. Reads each truth/classification CSV in chunks.
2. Selects rows satisfying:

   ```text
   true_label == bacteria
   coding_status == coding
   cds_percent > 0
   confusion_type in {TP, FN}
   ```

3. Validates `confusion_type` against `is_bact`.
4. Recovers read coordinates and source metadata from the classified R1 FASTQs.
5. Loads one organism GTF/GFF at a time.
6. Selects the overlapping CDS with the greatest read overlap, using deterministic tie-breaking.
7. Reads bacterial GO annotations from the GTF/GFF feature hierarchy.
8. Propagates GO annotations to exact depths 1–5.
9. Deduplicates propagated terms per read, ontology, and level.
10. Counts each unique term as TP or FN.

Output count columns:

```text
ontology
level
go_id
go_name
TP
FN
```

## Step 2: eukaryotic TN/FP GO counting

`01_count_eukaryotic_go_terms.py` implements the full chain:

```text
read coordinates
→ overlapping CDS
→ resolved NCBI GeneID
→ assembly-specific NCBI GAF
→ direct GO terms
→ GO ancestors at exact depths 1–5
```

### Read selection

Rows must satisfy:

```text
true_label == eukaryote
coding_status == coding
cds_percent > 0
confusion_type in {FP, TN}
```

The script validates:

```text
is_bact == True  → FP
is_bact == False → TN
```

FP reads are recovered from:

```text
new_classification_output_bacteria_R1.fastq
```

TN reads are recovered from:

```text
new_classification_output_nonbacterial_R1.fastq
```

### Exact NCBI GAF discovery

For each eukaryotic organism, the script:

1. Extracts the `GCF_...` accession from `gtf_path`.
2. Looks up the exact assembly in `assembly_summary_refseq.txt`.
3. Reads the assembly directory's `md5checksums.txt`.
4. Selects the exact filename ending in `_gene_ontology.gaf.gz`.
5. Downloads that exact file.
6. Verifies its MD5 checksum.
7. Verifies that it is a readable GAF gzip file.
8. Stores it locally as:

   ```text
   reference/ncbi_eukaryotic_gaf/
       <assembly_accession>_gene_ontology.gaf.gz
   ```

9. Reuses valid local files as `cached` on later runs.

The remote filename is deliberately **not guessed from the assembly-directory basename**, because NCBI eukaryotic annotation releases may use a different release-specific filename prefix.

### Missing GAF handling

An organism without a valid assembly-specific GAF is excluded completely from both FP and TN term counting. Its reads are not treated as having zero biological function.

Possible manifest statuses include:

```text
cached
downloaded
http_404
missing_assembly
download_failed
```

Here, `http_404` means that no `_gene_ontology.gaf.gz` file was listed for that assembly. Download or checksum failures are recorded separately as `download_failed`.

### CDS and GeneID resolution

The script:

1. Converts GTF/GFF CDS coordinates from 1-based inclusive to 0-based half-open coordinates.
2. Chooses the greatest-overlap CDS for each read.
3. Resolves NCBI GeneIDs directly or through linked identifiers including:

   ```text
   ID
   Parent
   gene_id
   transcript_id
   protein_id
   locus_tag
   ```

4. Preserves multiple resolved GeneIDs and takes the union of their GO annotations.
5. Skips GAF comments, malformed rows, `NOT` qualifiers, unknown GO IDs, and namespace mismatches.
6. Retains computational evidence codes such as IEA.

Output count columns:

```text
ontology
level
go_id
go_name
TN
FP
```

## Step 3: enrichment statistics

`02_compute_go_enrichment_statistics.py` is run separately for:

```text
Bacteria: correct group = TP, error group = FN
Eukaryotes: correct group = TN, error group = FP
```

For every ontology and exact GO level independently:

```text
correct_total = sum(correct-group counts across panel terms)
error_total   = sum(error-group counts across panel terms)

correct_norm = correct_count / correct_total
error_norm   = error_count / error_total

log2_fold_change = log2(
    (correct_norm + 1e-10) /
    (error_norm + 1e-10)
)
```

For each GO term, a two-sided Fisher exact test uses:

```text
[
  [correct_term, correct_total - correct_term],
  [error_term,   error_total - error_term]
]
```

Benjamini-Hochberg correction is applied independently inside each of the 15 ontology/level panels.

Classification:

```text
Correct-group enriched:
    BH-FDR < 0.05 and log2 fold change > 1

Error-group enriched:
    BH-FDR < 0.05 and log2 fold change < -1

Neither:
    all remaining terms
```

## Step 4: volcano plots

`03_plot_go_enrichment.py` creates 15 separate panels for each analysis:

```text
Biological Process levels 1–5
Cellular Component levels 1–5
Molecular Function levels 1–5
```

Plot conventions:

```text
x = log2(correct_norm / error_norm)
y = -log10(BH-FDR)

blue/right = correct-group enriched
red/left   = error-group enriched
grey       = inside the cutoff or not significant
```

The default runner passes `--no-legend`. Remove that option from the runner to display a legend inside every panel.

Each figure is saved as:

```text
PNG
PDF
SVG
```

## Output structure

```text
data/
├── bacteria_tp_fn/
│   └── go_term_counts_tp_fn.csv
└── eukaryote_tn_fp/
    └── go_term_counts_tn_fp.csv

results/
├── bacteria_tp_fn/
│   ├── go_annotation_qc_tp_fn.csv
│   ├── go_annotation_qc_by_organism_tp_fn.csv
│   ├── go_enrichment_statistics_tp_fn.csv
│   ├── go_enrichment_summary_tp_fn.csv
│   ├── go_enrichment_top_terms_tp_fn.csv
│   └── Table_S9_bacteria_TP_FN_GO_enrichment.csv
└── eukaryote_tn_fp/
    ├── go_annotation_qc_tn_fp.csv
    ├── go_annotation_qc_by_organism_tn_fp.csv
    ├── eukaryotic_gaf_exclusions.csv
    ├── go_enrichment_statistics_tn_fp.csv
    ├── go_enrichment_summary_tn_fp.csv
    ├── go_enrichment_top_terms_tn_fp.csv
    └── Table_S9_eukaryote_TN_FP_GO_enrichment.csv

figures/
├── bacteria_tp_fn/separate_panels/
│   ├── figure_s9_bacteria_tp_fn_*_level_*.png
│   ├── figure_s9_bacteria_tp_fn_*_level_*.pdf
│   ├── figure_s9_bacteria_tp_fn_*_level_*.svg
│   └── figure_s9_bacteria_tp_fn_panels_manifest.csv
└── eukaryote_tn_fp/separate_panels/
    ├── figure_s9_eukaryote_tn_fp_*_level_*.png
    ├── figure_s9_eukaryote_tn_fp_*_level_*.pdf
    ├── figure_s9_eukaryote_tn_fp_*_level_*.svg
    └── figure_s9_eukaryote_tn_fp_panels_manifest.csv
```

## QC interpretation

### Bacterial QC

Inspect:

```text
results/bacteria_tp_fn/go_annotation_qc_tp_fn.csv
results/bacteria_tp_fn/go_annotation_qc_by_organism_tp_fn.csv
```

Confirm that selected reads were found in the expected classified FASTQs and inspect CDS-overlap and GO-assignment coverage.

### Eukaryotic QC

Inspect:

```text
results/eukaryote_tn_fp/go_annotation_qc_tn_fp.csv
results/eukaryote_tn_fp/go_annotation_qc_by_organism_tn_fp.csv
results/eukaryote_tn_fp/eukaryotic_gaf_exclusions.csv
reference/eukaryotic_assembly_gaf_manifest.csv
```

Important fields include:

```text
eligible_selected_fp_rows
eligible_selected_tn_rows
fp_reads_with_go
tn_reads_with_go
fp_go_coverage_percentage
tn_go_coverage_percentage
reads_with_cds_overlap
reads_with_resolved_geneid
reads_with_at_least_one_gaf_go_term
unknown_go_ids
not_qualified_annotations_excluded
invalid_namespace_assignments
multi_geneid_cds_records
```

Compare FP and TN GO coverage before interpreting enrichment. Differences in annotation coverage should be reported as a limitation and should not be converted into a synthetic "No function" category.

## Reusing the successfully downloaded GAF collection

The completed run produced a local collection of verified eukaryotic GAF files. Keep both:

```text
reference/ncbi_eukaryotic_gaf/
reference/eukaryotic_assembly_gaf_manifest.csv
```

On later runs, the final eukaryotic counter validates and marks existing files as `cached`. A clean installation can also reconstruct the collection directly through the same counter, without running the historical repair script.
