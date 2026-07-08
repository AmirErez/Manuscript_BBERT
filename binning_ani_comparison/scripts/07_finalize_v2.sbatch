#!/bin/bash
#SBATCH --account=ofinkel
#SBATCH --partition=glacier
#SBATCH --job-name=cmp_finalize_v2
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --exclude=glacier-01,glacier-15,glacier-21,glacier-24,glacier-32
#SBATCH --output=/sci/backup/ofinkel/moshea/bbert_comparison/scripts/finalize_%j.log
#SBATCH --error=/sci/backup/ofinkel/moshea/bbert_comparison/scripts/finalize_%j.log
set -eo pipefail
cd /sci/backup/ofinkel/moshea/bbert_comparison/scripts
source /sci/backup/ofinkel/moshea/miniforge3/etc/profile.d/conda.sh
conda activate base
python --version; python -c "import pandas, matplotlib; print('pandas',pandas.__version__,'mpl ok')"
echo "=== 03 parse ==="; python 03_parse_data.py
echo "=== 04 figures ==="; python 04_figures.py
echo "=== 05 summary ==="; python 05_summary_figure.py
echo "=== 06 barplot pdfs ==="; python 06_barplot_pdfs.py
echo "=== generated CSVs ==="; ls -la /sci/backup/ofinkel/moshea/bbert_comparison/data/
echo "=== figures ==="; ls -la /sci/backup/ofinkel/moshea/bbert_comparison/figures/
exit 0
