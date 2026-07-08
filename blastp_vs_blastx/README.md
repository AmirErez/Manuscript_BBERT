# blastp on BBERT proteins vs. blastx on reads — speed/cost gain at equal answer

**Fig 5.** KEGG Orthology (KO) profiling of metagenomic reads by two DIAMOND strategies —
translated-nucleotide search of reads (`blastx`) vs. protein search of BBERT-translated,
bacterial-coding reads (`blastp`) — on **ten soil/rhizosphere metagenomes** (44–503 M reads).
Treating the BBERT step as already performed (its cost excluded), protein search was **2.6×**
faster/cheaper than six-frame read search in the production fast mode (**6.3×** in sensitive mode)
while producing a statistically indistinguishable KO profile (median Spearman ρ = 0.997,
Bray–Curtis 0.030, top-50 KO Jaccard 0.92; ordination PERMANOVA pseudo-F = 0.48, p = 0.77).

## Contents
- **Script:** `analyze.py` — computes the improvement, per-KO agreement, and truth-anchored
  PCoA ordination; writes `results.json`, `equivalence.tsv`, and the three figures.
- **Inputs (`data/`):**
  - `data/metrics/<arm>_<acc>.json` — per-run DIAMOND timing/cost metrics (drives the speed/cost bars).
  - `data/out/<arm>/<acc>_normalized.tsv` — per-run KO abundance vectors, normalized by the mean of
    108 single-copy KOs (drives the agreement + ordination panels). Arms: `full`/`clust` × `fast`/`sensitive`
    for both engines, plus `kofam` reference.
- **Produces:**
  - `figs/fig1_improvement_bars.{pdf,png}` → **Fig 5**, improvement (speed/cost) bars.
  - `figs/fig2_agreement_density.{pdf,png}` → **Fig 5**, per-KO agreement density (log–log / Bland–Altman).
  - `figs/fig3_ordination_pcoa.{pdf,png}` → **Fig 5**, Bray–Curtis PCoA ordination (samples vs. engines).
  - `results.json`, `equivalence.tsv` — the reported numbers.
- **Report:** `report.tex` / `report.pdf` (uses `scientific_report.sty`).

## Notes
- `analyze.py` uses **absolute paths** (`MET`, `OUT`, `FIG`) pointing at the original Moriah working
  directory. To re-run from this repo, set `MET=data/metrics`, `OUT=data/out`, `FIG=figs`.
- The raw upstream inputs (`*_hits.parquet`, BBERT `_bact.faa`, QC FASTQs; hundreds of GB) are **not**
  included — only the small per-run metrics JSONs and normalized KO tables the figure code reads.
