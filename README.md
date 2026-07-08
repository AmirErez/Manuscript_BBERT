# BBERT Manuscript — Production Code

This repository holds the analysis and plotting code that produces a subset of
the figures and tables in the BBERT manuscript.


## Directories

### `compare_singlem_kraken/`
Density scatter plots comparing prokaryote/eukaryote fraction estimates between
SingleM and Kraken2 across sequencing runs, under different database
configurations (curated 200K prokaryote DB vs. default PlusPFP).
- Script: `plot_compare_singlem_kraken.py` (uses `newfig.py`).
- Inputs: `singlem_v022_prok_fraction.tsv`, `Kraken2_*_conf01.tsv`,
  `all_SRAs.tsv` (metadata; this is Table S1).
- **Produces:**
  - `prok_fracs_curated200K.{png,svg,pdf}` → **Fig 1** (SingleM-vs-Kraken panel)
  - `prok_fracs_defaultPFP_conf01.{png,pdf}` and
    `euk_fracs_defaultPFP_conf01.{png,pdf}` → **Fig S2**

### `plot_prokbases/`
Metagenome size vs. prokaryotic bases (SingleM) before and after BBERT
filtering, unweighted regression through the origin.
- Script: `plot_prokbases.py`.
- Inputs: `collected_prokfrac_before.tsv`, `collected_prokfrac_after.tsv`.
- **Produces:** `num_bases_before_after_BBERT_unweighted.svg` → **Fig 4, panel a**.

### `compare_bbert/`
Per-sample histograms of the four read-classification categories (bacterial by
both kraken2 & BBERT, by BBERT only, by kraken2 only, non-bacterial by both).
Copied here from `Revision/Figures/Fig4/`; runs stand-alone.
- Script: `plot_compare_bbert.py`.
- Input: `compare_bbert.tsv`.
- **Produces:** `compare_bbert_histograms.{png,svg,pdf}` → **Fig 4, panel b**.
  (Fig 4 panel c, the before/after ordination SVG, is a standalone graphic with
  no plotting script — see `family_before_after_ordination/`.)

### `plot_model_metrics/`
Classifier performance comparison (accuracy, precision, recall, AUROC) across 10
benchmark datasets for BBERT, REMME, BERTax and Tiara, plus coding/frame
comparisons for BBERT vs. REMME. Copied here from `Revision/Figures/Fig3/`; runs
stand-alone.
- Script: `plot_model_metrics.py`.
- Input: `TableS3-BBERT_BERTAX_TIARA_REMME_comparison.xlsx` (Table S3).
- **Produces:** `BBERT_REMME_BERTax_Tiara_metric_comparison.{png,svg,pdf}` → **Fig 3**.

### `BBERT_experiments/`
Shared new-BBERT preprocessing plus the downstream error analyses. The shared
stage (`01`–`03`, top level) runs BBERT inference on the four synthetic
mixed bacterial/eukaryotic datasets, splits paired reads by prediction, and
annotates each read pair with source truth, confusion type, and CDS status.
Its output CSV (`new_bbert_read_pair_truth_cds_annotations.csv`) feeds the
sub-analyses below. See `BBERT_experiments/README.md` for full details.

- **`assembly_analysis/`** — metaSPAdes assembly, BLAST, genome coverage/error,
  and MetaQUAST decomposition of unfiltered vs. BBERT-filtered reads.
  - Step 05 (`plot_all_dataset_assembly_comparison.py`) **produces**
    `panel_a_coverage_scatter`, `panel_b_full_only_coverage_histogram`,
    `panel_b_inset_full_only_coverage_ranking`, `panel_c_gap_scatter`,
    `panel_d_mismatch_scatter`, `panel_legend_only` (PNG/PDF/SVG)
    → **Fig 6, panels a–d + legend**. (The binning / ANI panels of Fig 6 are
    produced separately — see `binning_ani_comparison/`.)
  - Step 06 (`plot_selected_organism_alignment_windows.py`) **produces**
    the `legacy_window_*.pdf` per-organism alignment windows → **Fig S4**.
  - Step 04 (`compare_genome_coverage_and_errors.py`) generates the per-organism
    `..._genome_coverage_comparison_*.csv` coverage/mismatch/gap stats that
    underlie **Table S7** (`TableS7-assembly_stats.tsv`).
  - Steps 09–10 (`collect_metaquast_unaligned_decomposition.py`) generate
    `metaquast_decomposition_summary*.csv`, the source of
    **Table S4** (`TableS4-MetaQuast-summary.xlsx`).

- **`go_term_analysis/`** — GO enrichment of BBERT outcomes (bacterial TP vs.
  FN; eukaryotic TN vs. FP) across 3 ontologies × 5 GO depths.
  - `03_plot_go_enrichment.py` **produces** the `figure_s9_*_tn_fp_*_level_*`
    and `figure_s9_*_tp_fn_*_level_*` volcano panels (PNG/PDF/SVG) → **Fig S6**.
  - `02_compute_go_enrichment_statistics.py` **produces**
    `Table_S9_bacteria_TP_FN_GO_enrichment.csv` and
    `Table_S9_eukaryote_TN_FP_GO_enrichment.csv` → **Table S9**
    (`TableS9-bact_euk_GO_enrichment.xlsx`).

- **`plasmid_and_coding_noncoding_analysis/`** — two false-negative-rate (FNR)
  analyses on the annotated read pairs.
  - `04_plot_coding_vs_noncoding_fnr.py` **produces**
    `new_bbert_coding_vs_noncoding_false_negative_rate.{png,pdf,svg}` → **Fig S5**.
  - `02`/`03` (`compute_plasmid_fn_rates`, `plot_plasmid_fn_rates_and_statistics`)
    **produce** `figure_s10_plasmid_fn_rates.{png,pdf,svg}` and
    `figure_s10_statistical_table.*` → **Fig S7**.

### `organelle_specificity/`
Quantifies how often mitochondrial, chloroplast, and eukaryotic single-copy
genes are classified as bacterial by BBERT (reviewer request). Simulates reads
with InSilicoSeq, scores with BBERT, computes per-category/per-gene rates, and
checks overlap with the Parks single-copy-marker set.
- Script: `scripts/plot_organelle_bbert2.py` (refs/ and rate scripts upstream).
- **Produces:** `organelle_euk_bbert_bact_fraction.{pdf,svg,png}` → **Fig S8**
  (5 panels).

### `family_before_after_ordination/`
Family-level community-composition ordination before vs. after BBERT filtering.
Standalone graphic — **no plotting script**.
- **Produces:** `BBERT_family_before_after_ordination_c.svg` → **Fig 4, panel c**.

### `blastp_vs_blastx/`
KO profiling of reads by DIAMOND `blastx` (six-frame read search) vs. `blastp`
(search of BBERT-translated bacterial-coding reads) on ten soil/rhizosphere
metagenomes: protein search is several-fold faster/cheaper at a statistically
indistinguishable KO answer.
- Script: `analyze.py`.
- Inputs: `data/metrics/*.json` (timing/cost), `data/out/*/*_normalized.tsv` (normalized KO vectors).
- **Produces:** `figs/fig1_improvement_bars`, `figs/fig2_agreement_density`,
  `figs/fig3_ordination_pcoa` (PDF/PNG) → **Fig 5**; plus `results.json`, `equivalence.tsv`.

### `binning_ani_comparison/`
Standard vs. BBERT-filtered coassembly of the carR legume root-nodule
metagenomes — assembly stats, MAG quality (Binette/CheckM2), GTDB-Tk taxonomy,
and fastANI between matched MAGs.
- Scripts: `scripts/01`–`06` (+ `07_finalize_v2.sbatch`); table via `report/export_table1.py`.
- Inputs: `data/*.csv`, `quast/*/report.tsv`, `fastani/ani_results.txt`.
- **Produces:** `figures/fig1_assembly_stats`, `fig2_mag_quality`, `fig3_matched_quality`,
  `fig4_ani`, `fig5_summary` → **Fig 6 (binning/ANI panels)**; `report/table1_mag_quality.*`
  (MAG-quality / binning table). External collaborator `moshe_*` files pending.


## Figures and tables handled by this code

| Output | Generated by |
|---|---|
| **Fig 1** (SingleM vs Kraken scatter) | `compare_singlem_kraken/` |
| **Fig 3** (model metric comparison) | `plot_model_metrics/` |
| **Fig 4a** (bases before/after BBERT) | `plot_prokbases/` |
| **Fig 4b** (classification-category histograms) | `compare_bbert/` |
| **Fig 4c** (family before/after ordination) | `family_before_after_ordination/` |
| **Fig 5** (blastp-vs-blastx improvement / agreement / PCoA) | `blastp_vs_blastx/` |
| **Fig 6 a–d + legend** (coverage/gap/mismatch/histogram/ranking) | `BBERT_experiments/assembly_analysis/` (step 05) |
| **Fig 6 binning/ANI panels + MAG-quality table** | `binning_ani_comparison/` |
| **Fig S2** (prok/euk fracs, default PFP) | `compare_singlem_kraken/` |
| **Fig S4** (alignment windows) | `BBERT_experiments/assembly_analysis/` (step 06) |
| **Fig S5** (coding vs noncoding FNR) | `BBERT_experiments/plasmid_and_coding_noncoding_analysis/` (04) |
| **Fig S6** (GO enrichment volcanoes) | `BBERT_experiments/go_term_analysis/` (03) |
| **Fig S7** (plasmid FNR + stats table) | `BBERT_experiments/plasmid_and_coding_noncoding_analysis/` (02, 03) |
| **Fig S8** (organelle bacterial fraction) | `organelle_specificity/` |
| **Table S4** (MetaQUAST summary) | `BBERT_experiments/assembly_analysis/` (steps 09–10; renamed for submission) |
| **Table S7** (assembly stats) | `BBERT_experiments/assembly_analysis/` (step 04; renamed for submission) |
| **Table S9** (GO enrichment) | `BBERT_experiments/go_term_analysis/` (02) |

