# Caption — organelle_euk_bbert_bact_fraction.pdf

**Figure SX. Mitochondrial, chloroplast and eukaryotic single-copy genes classified as
bacterial by BBERT.** A mock metagenome was simulated with InSilicoSeq (HiSeq error model,
2 × ~126 bp, uniform abundance, ≈0.5 M read pairs per category) from the protein-coding
sequences of five groups of ≈50 source genomes each, so that every simulated read traces back
to a named source gene: diverse bacteria (positive control, 14 phyla), complete mitochondrial
genomes (metazoa/fungi/plants/algae/protists), complete chloroplast/plastid genomes (land
plants/algae/diatoms), eukaryotic nuclear single-copy genes (BUSCO `eukaryota_odb10`), and
random non-single-copy nuclear CDS from the same eukaryotic genomes (negative control). Reads
were scored with BBERT (`--hidden-size 384`); a read is called *bacterial* at a predicted
probability `bact_prob ≥ 0.5` and, stringently, `≥ 0.9` (4.90 M reads scored, 0 unmapped).

**(A)** Percentage of reads classified bacterial per category (mean across genomes ± 95 % CI;
grey bars, `bact_prob ≥ 0.5`; black overlay, `≥ 0.9`; open circles, per-genome values). The
classification rate falls along a clear gradient — bacteria (87 %) > chloroplast (74 %) >
mitochondria (45 %) > eukaryotic single-copy genes (31 %) ≈ eukaryote negative control (28 %).
Eukaryotic nuclear single-copy genes are essentially indistinguishable from generic nuclear
coding sequence.

**(B, C)** Per-gene bacterial-classification rate (`bact_prob ≥ 0.5`) for mitochondrial **(B)**
and chloroplast **(C)** genes present in ≥ 3 genomes (the 12 most- and 12 least-bacterial shown).
Genes are coloured by functional class — orange, bioenergetic (OXPHOS / photosynthesis core);
blue, informational (ribosomal proteins, RNA polymerase, translation factors); grey, other
(maturases, cytochrome-c maturation, transport, NDH-like, ORFs). Ringed markers belong to the
108-gene Parks single-copy-marker set used elsewhere in the manuscript. The conserved,
endosymbiont-derived bioenergetic core classifies as bacterial most often, whereas the divergent
organellar ribosomal proteins and organelle-specific accessory machinery classify as bacterial
least often.

**(D, E)** Per-genome bacterial-classification rate versus genome mean GC content for
mitochondria **(D)** and chloroplast **(E)**. Bacterial classification tracks GC content strongly
and negatively (Spearman ρ = −0.79, p = 2 × 10⁻¹⁰ for mitochondria; ρ = −0.58, p = 1 × 10⁻⁵ for
chloroplast). AT-rich organelle sequences fall within the compositional range of the many AT-rich
bacteria in BBERT's training distribution and are called bacterial, while GC-rich organelle
genomes are not. Nucleotide composition (GC), rather than gene function, is the dominant driver of
the signal in panels A–C.
