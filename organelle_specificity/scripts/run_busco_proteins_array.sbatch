#!/bin/bash
#SBATCH --job-name=euk_busco_prot
#SBATCH --partition=glacier
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --array=1-52%24
#SBATCH --output=/sci/backup/ofinkel/moshea/Revision_Figures/organelle_bbert/logs/%x.%A_%a.out
set -eo pipefail
source /sci/backup/ofinkel/moshea/miniforge3/etc/profile.d/conda.sh
WD=/sci/backup/ofinkel/moshea/Revision_Figures/organelle_bbert
cd "$WD"
DLP="$WD/refs/busco/busco_downloads"
OUT="$WD/refs2/busco"; mkdir -p "$OUT"

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" refs2/euk_proteomes.tsv)
ACC=$(echo "$LINE" | cut -f1); FAA=$(echo "$LINE" | cut -f3)
echo "task $SLURM_ARRAY_TASK_ID : $ACC"
# skip if already done
if [ -d "$OUT/${ACC}_busco/run_eukaryota_odb10/busco_sequences/single_copy_busco_sequences" ]; then
  echo "already done $ACC"; exit 0
fi
conda run -n busco busco -i "$FAA" -m proteins -l eukaryota_odb10 -c 4 \
  -o ${ACC}_busco --out_path "$OUT" --download_path "$DLP" --offline -f 2>&1 | tail -4
echo "BUSCO_PROT_DONE $ACC"
exit 0
