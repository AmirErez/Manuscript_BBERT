# Response to Reviewer — organelle and deep-homology housekeeping genes

> **Reviewer comment.** "I would want to see if mitochondrial and chloroplast sequences, as
> well as conserved housekeeping genes with deep homology across all domains, are also being
> flagged as bacteria."

We thank the reviewer for this excellent specificity check. Because mitochondria and plastids
are endosymbiotic descendants of α-proteobacteria and cyanobacteria respectively, and because
the most conserved housekeeping genes share deep homology across all domains, there is a
legitimate concern that reads from these sources could be mis-classified as bacterial and
artificially inflate the bacterial pool — and, more specifically, the single-copy-marker pool
on which the manuscript relies. We agree this needed to be quantified directly, and we have done
so with a new controlled experiment (new Supplementary Figure SX and accompanying text).

**What we did.** We simulated a mock metagenome with InSilicoSeq (HiSeq error model, 2 × ~126 bp,
≈0.5 M read pairs per category) from the protein-coding sequences of five groups of ≈50 source
genomes each, designed so that every simulated read traces back to a named source gene:
(i) diverse bacteria spanning 14 phyla (positive control); (ii) complete **mitochondrial**
genomes across metazoa, fungi, plants, algae and protists; (iii) complete **chloroplast/plastid**
genomes across land plants, algae and diatoms; (iv) **eukaryotic nuclear single-copy genes**
(BUSCO `eukaryota_odb10`) — the operational stand-in for "conserved housekeeping genes with deep
homology across all domains"; and (v) random non-single-copy nuclear CDS from the same eukaryotic
genomes (negative control). We then scored all 4.90 M reads with BBERT and report the fraction
called bacterial at `bact_prob ≥ 0.5` (and, stringently, `≥ 0.9`).

**What we found.** Bacterial-classification rates fall along a clear, interpretable gradient
(mean across genomes ± 95 % CI):

| Category | % reads bacterial (≥ 0.5) | % bacterial (≥ 0.9) |
|---|---|---|
| Bacteria (positive control) | 87.0 ± 2.6 | 63.7 |
| Chloroplast / plastid | 73.6 ± 3.4 | 43.4 |
| Mitochondria | 45.3 ± 6.6 | 20.8 |
| Eukaryotic nuclear single-copy genes | 31.4 ± 4.3 | 10.1 |
| Eukaryote negative control | 28.0 ± 3.4 | 8.8 |

We address the reviewer's three points in turn.

1. **Mitochondrial and chloroplast sequences are flagged as bacterial at appreciable but very
   different rates.** Chloroplast reads are classified bacterial about as often as bona-fide
   bacteria (74 % vs 87 %), consistent with the conserved, gene-rich, cyanobacteria-derived
   plastid genome. Mitochondria are markedly lower (45 %) and show a very wide per-genome spread
   (range ≈10–87 %). So the concern is real but is overwhelmingly a **chloroplast** phenomenon,
   not a uniform "organelle" one.

2. **Conserved housekeeping genes with deep homology are *not* a special false-positive source.**
   The eukaryotic nuclear single-copy genes — the most conserved, universally distributed nuclear
   genes — are classified bacterial only 31 % of the time, essentially identical to the
   eukaryote **negative control** of random nuclear CDS (28 %). In other words, deep
   cross-domain conservation per se does not push eukaryotic reads into the bacterial class; the
   single-copy markers behave like generic eukaryotic coding sequence. The classification signal
   tracks the **endosymbiotic ancestry** of organelle genomes, not homology depth.

3. **Mechanism — composition, not function.** Because BBERT scores bacterial identity from
   short-read nucleotide composition, the dominant axis is GC content: per-genome
   bacterial-classification rate tracks genome mean GC strongly and negatively (mitochondria
   Spearman ρ = −0.79, p = 2 × 10⁻¹⁰; chloroplast ρ = −0.58, p = 1 × 10⁻⁵). AT-rich organelle
   sequence falls within the compositional range of the many AT-rich bacteria in BBERT's training
   distribution and is called bacterial; GC-rich organelle genomes are not. Within a genome,
   conservation acts secondarily: the endosymbiont-derived **bioenergetic core** (mt `atp9, atp1,
   cox1/2, nad6/7`; cp `psbJ/X/Z, petM, cbbX`, plus `tufA, infC, tsf`) retains the ancestral
   bacterial signal and classifies as bacterial most often, whereas the highly derived organellar
   ribosomal proteins and organelle-specific accessory machinery (maturases `matR/matK`,
   cytochrome-c maturation `ccmB/C`, transport `mttB`, NDH-like `ndhB/I`) classify as bacterial
   least often (Fig. SX B,C).

**Direct relevance to the single-copy-marker analysis.** We mapped the organelle proteins onto
the 108-gene Parks single-copy-marker set used in the manuscript. **Chloroplasts carry 37 of the
Parks markers**, and these classify as bacterial at high rates (median ≈72 %, range 47–96 %;
e.g. `infC` 96 %, `tsf` 96 %, `dnaK` 94 %, `rpl9` 94 %, `rps5` 93 %, `atpB` 92 %, `secA` 90 %,
`rpoA/B/C1/2` 69–76 %) — so plastid reads can genuinely inflate the bacterial single-copy-marker
pool in plant/algal-rich samples. **Mitochondria carry only 4 Parks markers** (`rps7` 58 %,
`rpl16` 50 %, `rps11` 32 %, `rpl2` 19 %) and at modest rates, so their contribution is
negligible. The practical implication, which we now state explicitly, is that an
**organelle-depletion / host-removal step matters most for chloroplast-rich (plant/algal)
samples**, whereas mitochondrial and nuclear eukaryotic contamination contribute little to the
marker pool.

**Changes to the manuscript.** We have added the new analysis as Supplementary Figure SX (panels
A–E, described above) and a paragraph in the Results/Discussion summarising the gradient
(chloroplast ≫ mitochondria, single-copy genes ≈ negative control), the compositional (GC)
mechanism, and the Parks-marker overlap with its recommendation regarding plant/algal-rich
samples. All scripts and intermediate tables for this experiment are available in the manuscript
code repository.
