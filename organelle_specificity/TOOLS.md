# TOOLS.md — Organelle/euk-SCG BBERT mis-classification analysis

One section per external tool: repo/docs, paper, on-disk version, key flags we rely on, caveats.

## InSilicoSeq (iss)
- Repo/docs: https://github.com/HadrienG/InSilicoSeq ; https://insilicoseq.readthedocs.io
- Paper: Gourlé H, Karlsson-Lindsjö O, Hayer J, Bongcam-Rudloff E. "Simulating Illumina data with
  InSilicoSeq." *Bioinformatics* (2018). doi:10.1093/bioinformatics/bty630
- On-disk: iss 2.0.1, conda env `iss` (`/sci/backup/ofinkel/moshea/miniforge3/envs/iss/bin/iss`)
- Usage: `iss generate --genomes <fa> --model hiseq --n_reads 0.5M --cpus 4 --abundance uniform
  --compress --output <prefix>` → `<prefix>_R1.fastq.gz`, `<prefix>_R2.fastq.gz`.
- Built-in error models: `hiseq` (2×125→produces 126 bp here), `novaseq` (2×150), `miseq` (2×300).
  We use `hiseq` to match the real rhizosphere data. Read headers encode source record id + start
  position (e.g. `NC_012920.1_<n>/1`) → enables mapping reads back to genome coordinates / genes.
- Caveats: `--n_reads` is total read count (pairs ≈ n_reads). `metagenomics` is default sequence_type.
  Default model read length is fixed by the model; do not also pass --fragment-length for built-ins.

## BUSCO
- Repo/docs: https://busco.ezlab.org/busco_userguide.html ; https://gitlab.com/ezlab/busco
- Paper: Manni M et al. "BUSCO update v5" *Mol Biol Evol* 2021; Tegenfeldt F et al. "OrthoDB and BUSCO
  update" *NAR* 2024.
- On-disk: system `/usr/bin/busco` 5.4.4 lacks metaeuk → created conda env `busco` with
  `busco=5.4.4 metaeuk` (conda-forge/bioconda).
- Usage: `busco -i <genome.fna> -m genome -l eukaryota_odb10 -c 4 -o <name> --out_path <dir>`.
  Pre-download lineage with `busco --download eukaryota_odb10`.
- Output we consume: `<out>/run_eukaryota_odb10/busco_sequences/single_copy_busco_sequences/*.fna`
  (nucleotide single-copy ortholog CDS) — concatenated across genomes = euk-SCG reference for ISS.
- Caveats: genome mode requires metaeuk (gene predictor); proteins mode (hmmer-only) gives no .fna.
  eukaryota_odb10 = 255 markers.

## BBERT
- Repo: `/sci/backup/ofinkel/moshea/Tools/BBERT/` (internal). Env `BBERT_CUDA12.4.1`.
- Usage: `bbert infer <reads.fastq.gz> --output-dir <D> --hidden-size 384 --batch-size <BS>` →
  `<name>_scores_len.parquet` with columns incl. `bact_prob` (0..1). Bacterial = `bact_prob >= 0.5`
  (also report 0.9). GPU required (request `--gres=gpu:1`).
- Caveats: in sbatch, `module load cuda/12.4.1`, `source .../conda.sh`, then `conda activate`. Parquet
  basename strips trailing `.gz` only (e.g. `mito_R1.fastq.gz` → `mito_R1.fastq_scores_len.parquet`).

## kofamscan / DIAMOND (KO annotation for Parks-set overlap)
- kofamscan: env `kofamscan` (KEGG KOfam HMMs). DIAMOND in several envs (e.g. checkm2, bakta).
- Used to assign KOs to organelle CDS proteins, then intersect with the Parks KO list in
  `Revision_Figures/parks_scg_nonbac_vs_bac_subset.tsv` (column `KO`).

## NCBI datasets / Entrez
- `datasets` 16.26.0 (env `datasets`) for euk genome assemblies; Bio.Entrez (env `base`) efetch for
  organelle RefSeq accessions (FASTA + GenBank).
