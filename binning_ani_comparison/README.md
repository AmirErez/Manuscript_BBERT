# Effect of BBERT host-read filtering on assembly & binning quality (binning / ANI panels)

**Fig 6 — binning / ANI panels** (complements the assembly panels a–d produced by
`BBERT_experiments/assembly_analysis/`). Standard vs. BBERT-filtered coassembly of the four
**carR** legume root-nodule metagenomes (Efrat dataset, Novogene): SPAdes coassembly → binning
with MetaBAT2/MaxBin2/CONCOCT/SemiBin/COMEBin → Binette consensus → CheckM2 quality → GTDB-Tk
(r220) taxonomy → fastANI between taxonomically matched MAGs.

## Contents
- **Scripts (`scripts/`):**
  - `01_quast.slurm`, `02_fastani.slurm` — QUAST assembly QC and fastANI between matched bins.
  - `03_parse_data.py` — parses QUAST + fastANI + binning/taxonomy into `data/*.csv`.
  - `04_figures.py`, `05_summary_figure.py`, `06_barplot_pdfs.py` — panel figures.
  - `07_finalize_v2.sbatch` — driver.
- **Data (`data/`):** `assembly_stats.csv`, `binette_quality.csv` (MAG completeness/contamination —
  the binning table), `taxonomy.csv`, `taxonomy_matches.csv`, `ani_matched.csv`.
- **Raw inputs kept:** `quast/{bbert,nobbrt}/report.tsv` (+ transposed), `fastani/ani_results.txt`
  with `bbert_bins.txt` / `nobbrt_bins.txt` bin lists.
- **Figures (`figures/`):** `fig1_assembly_stats`, `fig2_mag_quality`, `fig3_matched_quality`,
  `fig4_ani`, `fig5_summary` → **Fig 6 binning/ANI panels**.
- **Report / table (`report/`):** `bbert_comparison_report.{tex,pdf}`, and
  `table1_mag_quality.{tex,xlsx,svg,pdf,png}` (the **MAG-quality / binning table**) built by
  `export_table1.py`.

## Note
The external collaborator's `moshe_*` files were **not** located on the cluster and are **not**
included here; drop them into this folder and reference them from the report when available.
