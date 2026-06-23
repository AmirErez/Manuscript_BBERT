# Plasmid and coding/noncoding BBERT analyses

This directory contains two downstream analyses that use the shared paired-read
annotation CSVs created by `shared_bbert_processing`:

1. Figure S10 plasmid/chromosome false-negative-rate analysis.
2. Figure S8 coding versus noncoding false-negative-rate analysis.

The shared preprocessing step must already have produced this file for each of
the four datasets:

```text
bbert_results${DS}_size128_new_bbert/
  new_bbert_read_pair_truth_cds_annotations.csv
```

## Files

```text
plasmid_and_coding_noncoding_analysis/
├── 01_build_bacterial_plasmid_reference_map.py
├── 02_compute_plasmid_fn_rates_from_new_bbert.py
├── 03_plot_plasmid_fn_rates_and_statistics.py
├── 04_plot_coding_vs_noncoding_fnr.py
├── plasmid_and_coding_noncoding_analysis.config.sh
├── run_plasmid_and_coding_noncoding_analysis.sh
└── README.md
```


## Run

From this directory:

```bash
sbatch run_plasmid_and_coding_noncoding_analysis.sh
```

All source paths, settings, table paths, and figure prefixes are defined in
`plasmid_and_coding_noncoding_analysis.config.sh`.

## Outputs

Plasmid and coding/noncoding CSV outputs are written to `results/`. PNG, PDF,
and SVG figures are written to `figures/`. Generated plasmid reference maps
are written to `data/`.
