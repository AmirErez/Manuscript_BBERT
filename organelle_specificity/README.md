# Organelle & eukaryotic single-copy genes classified as bacterial by BBERT (v2, 50 genomes/group)

**Reviewer request.** Quantify how often mitochondrial, chloroplast, and eukaryotic single-copy genes
are classified as **bacterial** by BBERT; note which organelle genes also belong to the Parks
single-copy-marker set used elsewhere in the manuscript.

**Figure:** `../organelle_euk_bbert_bact_fraction.{pdf,svg,png}` (5 panels).

> v2 supersedes v1 (5 genomes/group). Changes: **50 genomes/group**, no per-genome name labels,
> "other organelle" dropped, **eukaryote negative-control** group added, **error bars (95% CI across
> genomes)**, and a **per-gene mito/chloroplast analysis** (point 6) with a compositional explanation.

## Design
Mock metagenome simulated with **InSilicoSeq 2.0.1** (HiSeq error model, 2×~126 bp, uniform abundance,
~0.5 M read pairs/category) from **protein-coding CDS**, so every read traces to a named gene. Five
groups, ≈50 source genomes each:

| Category | Source | genomes | CDS |
|---|---|---|---|
| Bacteria (positive control) | 50 diverse bacteria across 14 phyla, ~20 CDS/genome | 50 | 1000 |
| Mitochondria | 48 diverse mt genomes (metazoa/fungi/plants/algae/protists), all CDS | 48 (45 with reads) | 814 |
| Chloroplast/plastid | 49 diverse plastid genomes (land plants/algae/diatoms), all CDS | 49 | 4716 |
| Eukaryotic SCG | BUSCO `eukaryota_odb10` single-copy nuclear genes from 52 genomes | 52 | 2080 |
| Eukaryote negative control | random nuclear CDS from the **same** 52 genomes (non-SCG) | 52 | 2080 |

Reads scored with **BBERT** (env `BBERT_CUDA12.4.1`, `--hidden-size 384`); a read is "bacterial" at
`bact_prob ≥ 0.5` (and, stringently, `≥ 0.9`). **4.90 M reads scored, 0 unmapped.**

## Headline result — % reads classified bacterial (mean of ≈50 genomes ± 95% CI)

| Category | n genomes | % bact ≥0.5 (mean ± CI) | % bact ≥0.9 | pooled ≥0.5 |
|---|---|---|---|---|
| **Bacteria (control)** | 50 | **87.0 ± 2.6** | 63.7 | 87.0 |
| Chloroplast/plastid | 49 | **73.6 ± 3.4** | 43.4 | 75.7 |
| Mitochondria | 45 | **45.3 ± 6.6** | 20.8 | 47.0 |
| Eukaryotic nuclear SCG | 52 | **31.4 ± 4.3** | 10.1 | 31.4 |
| Eukaryote negative control | 52 | **28.0 ± 3.4** | 8.8 | 28.0 |

Gradient: **bacteria > chloroplast > mitochondria > eukaryotic SCG ≈ eukaryote negative control.**
- **Chloroplast** is the strongest organelle offender (74%), reflecting its conserved, gene-rich,
  cyanobacteria-derived genome.
- **Mitochondria** (45%) sit between the chloroplast and the eukaryotic floor, with a very wide
  per-genome spread (±6.6 CI; range ~10–87%).
- **Eukaryotic SCG (31%)** is only marginally above the **eukaryote negative control (28%)** — the
  nuclear single-copy markers are *not* a special source of bacterial false-positives beyond generic
  eukaryotic coding sequence. The ~3-point gap (SCG slightly higher) is consistent with SCGs being more
  conserved/universal than random nuclear genes.

## Point 6 — which genes look bacterial, and why (mito & chloroplast)
Per-gene rates were aggregated across genomes after re-deriving a **canonical gene symbol** from the
GenBank `/product` text (records carry inconsistent `/gene` symbols). Genes were classed as
*bioenergetic* (OXPHOS / photosynthesis core), *informational* (ribosomal proteins, RNA polymerase,
translation factors), or *other* (maturases, cytochrome-c maturation, transport, NDH, ORFs).

**Read-weighted % bacterial by functional class:**

| | bioenergetic | informational | other |
|---|---|---|---|
| Mitochondria | **47.7** | 35.1 | 52.4 |
| Chloroplast | **82.0** | 71.0 | 74.5 |

Restricting to **named genes present in ≥3 genomes** (Fig. B/C):
- **Predominantly bacterial:** the conserved endosymbiont-derived **bioenergetic core** — mt `atp9, atp1,
  cox1, cox2, nad6/7`; cp `psbJ, psbX, psbZ, petM, cbbX` — plus conserved translation factors (`tufA`,
  `infC`, `tsf`).
- **Predominantly non-bacterial:** **organelle-specific accessory machinery** with no free-living
  bacterial counterpart or that is highly derived — maturases (`matR`, `matK`), cytochrome-c maturation
  (`ccmB/C`), twin-arginine transport (`mttB`), NADH-dehydrogenase-like (`ndhB/I`) — and the **reduced,
  fast-evolving organellar ribosomal proteins** (`rps4/14/15/19`, `rpl2/5/28/33/36`).

**Clean, data-grounded reasoning (Fig. D/E).** BBERT scores bacterial identity from short-read
**nucleotide composition**, and that is the dominant axis here: per-genome % bacterial tracks **genome GC
content** strongly and negatively — **mitochondria Spearman ρ = −0.79 (p = 2e-10)**, **chloroplast
ρ = −0.58 (p = 1e-05)** (per-CDS ρ = −0.62 and −0.12). AT-rich organelle sequences fall inside the
composition range of the many AT-rich bacteria in BBERT's training distribution and are called bacterial;
GC-rich organelle genomes are not. On top of this genome-level composition effect, **conservation** acts
within a genome: the bioenergetic core retained the ancestral bacterial sequence (so it stays bacterial),
whereas lineage-specific innovations and the divergent organellar ribosomal proteins have eroded it.
The earlier intuition that *informational* genes would look most bacterial is **not** supported — at the
organelle level those ribosomal proteins are among the *most* derived and score *lower* than the
bioenergetic core.

## Parks-set overlap — the actual specificity concern
Organelle CDS proteins were HMM-searched against the **108 Parks KO profiles** (KOfam, adaptive
thresholds). Distinct organelle genes overlapping the Parks set:

- **Chloroplast: 37 distinct Parks markers**, classified mostly bacterial (range 47–96%, median ~72%):
  `infC 96, tsf 96, dnaK 94, rpl9 94, rps5 93, atpB 92, secA 90, rps7 90, rps6 89, rpoA 71, rpoB 76,
  rpoC1/2 69–70, rpl2 66, rpl16 72, secY 86, …`. **This is the real risk:** plastid reads carry a third
  of the Parks markers and they classify as bacterial at high rates — they *can* inflate the bacterial
  single-copy-marker pool in a plant/algal-rich sample.
- **Mitochondria: only 4 distinct Parks markers** — `rps7 58%, rpl16 50%, rps11 32%, rpl2 19%` — and at
  modest rates. Mitochondrial reads contribute little to the marker pool.

Per-gene table with class, GC, n_genomes, Parks KO: `mito_chloro_gene_ranking.tsv`.

## Interpretation for the rebuttal
1. Organelle reads *are* classified bacterial at appreciable rates, but the effect is **chloroplast ≫
   mitochondria** and is driven by **nucleotide composition (GC)**, not by gene function per se.
2. The reviewer's specific worry — that the conserved single-copy **Parks markers** are mis-counted —
   is realized in **chloroplasts** (37 markers, mostly bacterial-classified) far more than in
   mitochondria (4 markers). Plant/algal-rich samples are where an **organelle-depletion / host-removal**
   step would matter most.
3. **Eukaryotic nuclear single-copy genes are essentially indistinguishable from generic nuclear
   sequence** (31% vs 28%) and are the cleanest category — nuclear euk contamination is not a
   special false-positive source for the marker set.

## Reproduce
```
cd /sci/backup/ofinkel/moshea/Revision_Figures/organelle_bbert
# refs:   refs2/download_organelles50.py, refs2/extract_organelle_cds2.py,
#         refs2/select_{euk,bact}.py, refs2/build_{bacteria_ctrl,euk_refs}.py, run_busco_proteins_array.sbatch
# sim:    sbatch run_iss_array.sbatch            (env iss)        -> reads2/
# score:  sbatch run_bbert2.sbatch               (env BBERT_CUDA12.4.1, GPU) -> bbert_out2/
# rates:  conda run -n BBERT_CUDA12.4.1 python compute_bbert_rates2.py
# KO:     hmmsearch organelle proteins vs annot/parks108.hmm -> annot2/organelle_vs_parks.tbl
# genes:  conda run -n BBERT_CUDA12.4.1 python rank_genes.py    (point 6 + per-genome GC)
# figure: conda run -n BBERT_CUDA12.4.1 python plot_organelle_bbert2.py
```
Outputs: `bbert_rate_by_category2.tsv`, `bbert_rate_by_organism2.tsv`, `bbert_rate_by_gene2.tsv`,
`mito_chloro_gene_ranking.tsv`, `organelle_genome_gc.tsv`.

## Cost
| Job | Resources | Wall | Tier | $ |
|---|---|---|---|---|
| BUSCO proteins (52-array) | 4 c × 8 G | ~0.5 min/task | base | ~0.014 |
| ISS reads (5-array) | 16 c × 24 G | ~2.5 min/task | base | ~0.027 |
| BBERT (L4 GPU, completed) | 8 c + 1×L4 | 14.1 min | base+L4 | ~0.039 |
| BBERT (L4 GPU, cancelled rerun) | 8 c + 1×L4 | 8.6 min | base+L4 | ~0.023 |

Downloads/annotation ran on the interactive allocation. **Total ≈ $0.10** (well under the $0.50 estimate).
