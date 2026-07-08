#!/bin/bash
#SBATCH --job-name=fastani_bbert_cmp
#SBATCH --output=/sci/backup/ofinkel/moshea/bbert_comparison/fastani/fastani_%j.log
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00

set -euo pipefail
source /sci/backup/ofinkel/moshea/miniforge3/etc/profile.d/conda.sh

# Use dedicated env to avoid base env conflicts
if ! conda env list | grep -q "^fastani "; then
    conda create -y -n fastani -c bioconda fastani || { echo "env create failed"; exit 1; }
fi
conda activate fastani

fastANI \
    --ql /sci/backup/ofinkel/moshea/bbert_comparison/fastani/nobbrt_bins.txt \
    --rl /sci/backup/ofinkel/moshea/bbert_comparison/fastani/bbert_bins.txt \
    -t 8 \
    -o /sci/backup/ofinkel/moshea/bbert_comparison/fastani/ani_results.txt \
    || { echo "FastANI failed"; exit 1; }

echo "FastANI complete"
exit 0
