#!/bin/bash
#SBATCH --job-name=quast_bbert_cmp
#SBATCH --output=/sci/backup/ofinkel/moshea/bbert_comparison/quast/quast_%j.log
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00

set -euo pipefail
source /sci/backup/ofinkel/moshea/miniforge3/etc/profile.d/conda.sh
conda activate base

if ! command -v quast.py &>/dev/null; then
    conda install -y -c bioconda quast || { echo "QUAST install failed"; exit 1; }
fi

NOBBRT_ASM="/sci/backup/ofinkel/moshea/Efrat_Metagenomes_Novogene/coassembly/coassembly/carR/scaffolds.fasta"
BBERT_ASM="/sci/backup/ofinkel/moshea/Efrat_Metagenomes_Novogene/carR_BBERT_assembly_v2/coassembly/coassembly_QC_output/scaffolds.fasta"
OUTBASE="/sci/backup/ofinkel/moshea/bbert_comparison/quast"

quast.py --threads 8 --no-html -l "Standard" -o "${OUTBASE}/nobbrt" "${NOBBRT_ASM}" \
    || { echo "QUAST Standard failed"; exit 1; }

quast.py --threads 8 --no-html -l "BBERT" -o "${OUTBASE}/bbert" "${BBERT_ASM}" \
    || { echo "QUAST BBERT failed"; exit 1; }

echo "QUAST complete"
exit 0
