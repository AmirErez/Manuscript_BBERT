#!/bin/bash
#SBATCH --job-name=iss2
#SBATCH --partition=glacier
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=/sci/backup/ofinkel/moshea/Revision_Figures/organelle_bbert/logs/%x.%A_%a.out
set -e
source /sci/backup/ofinkel/moshea/miniforge3/etc/profile.d/conda.sh
WD=/sci/backup/ofinkel/moshea/Revision_Figures/organelle_bbert
cd "$WD"; mkdir -p reads2
GRP=$(sed -n "${SLURM_ARRAY_TASK_ID}p" refs2/iss_groups.txt)
echo "group: $GRP ($(grep -c '>' refs2/${GRP}_cds.fna) CDS) on $(hostname)"
if [ -f "reads2/${GRP}_R1.fastq.gz" ]; then echo "skip $GRP"; exit 0; fi
conda run -n iss iss generate --genomes "refs2/${GRP}_cds.fna" --model hiseq \
  --n_reads 1M --cpus 16 --abundance uniform --compress --output "reads2/${GRP}"
echo "  ${GRP} pairs: $(zcat reads2/${GRP}_R1.fastq.gz | wc -l | awk '{print $1/4}')"
echo "ISS2_DONE ${GRP}"
exit 0
