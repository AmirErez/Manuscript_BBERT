#!/bin/bash
#SBATCH --job-name=organelle_bbert2
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=/sci/backup/ofinkel/moshea/Revision_Figures/organelle_bbert/logs/%x.%j.out
set -eo pipefail   # NOT -u: conda MKL activate.d references unbound vars
WD=/sci/backup/ofinkel/moshea/Revision_Figures/organelle_bbert
cd "$WD"
module load cuda/12.4.1 2>/dev/null || module load cuda/12.8.1 2>/dev/null || true
export LD_LIBRARY_PATH="${CUDA_HOME:-}/lib64:${LD_LIBRARY_PATH:-}"
source /sci/backup/ofinkel/moshea/miniforge3/etc/profile.d/conda.sh
conda activate BBERT_CUDA12.4.1
nvidia-smi -L || true
OUT="$WD/bbert_out2"; mkdir -p "$OUT"
shopt -s nullglob
for r1 in reads2/*_R1.fastq.gz; do
  base=$(basename "$r1" _R1.fastq.gz); r2="reads2/${base}_R2.fastq.gz"
  pq1="$OUT/${base}_R1.fastq_scores_len.parquet"
  if [ -f "$pq1" ]; then echo "### skip $base ###"; continue; fi
  echo "### BBERT infer: $base ###"
  bbert infer "$r1" --output-dir "$OUT" --hidden-size 384 --batch-size 4096
  [ -f "$r2" ] && bbert infer "$r2" --output-dir "$OUT" --hidden-size 384 --batch-size 4096
done
echo "=== parquet ==="; ls "$OUT"/*_scores_len.parquet | wc -l
echo "BBERT_DONE"
exit 0
