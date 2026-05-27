"""
Plot metagenome size vs prokaryotic bases (SingleM) before and after BBERT filtering.
Unweighted regression through origin.

Colors, point size, figure size, and font match BBERT_family_before_after_ordination.svg.
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

before = pd.read_csv(os.path.join(SCRIPT_DIR, 'collected_prokfrac_before.tsv'), sep='\t')
after  = pd.read_csv(os.path.join(SCRIPT_DIR, 'collected_prokfrac_after.tsv'),  sep='\t')

merged = before.merge(after, on='sra', suffixes=('_before', '_after'))
print(f'{len(merged)} samples in merged table')

x  = merged['bacterial_archaeal_bases_before'].values.astype(float) / 1e9  # Gbp
y1 = merged['metagenome_size_before'].values.astype(float) / 1e9
y2 = merged['metagenome_size_after'].values.astype(float) / 1e9

def regression_through_origin(x, y):
    slope = np.sum(x * y) / np.sum(x ** 2)
    residuals = y - slope * x
    se = np.sqrt(np.sum(residuals ** 2) / ((len(x) - 1) * np.sum(x ** 2)))
    return slope, 1.96 * se

slope1, slope1_ci = regression_through_origin(x, y1)
slope2, slope2_ci = regression_through_origin(x, y2)

print(f'Before BBERT slope: {slope1:.4f} ± {slope1_ci:.4f} (95% CI)')
print(f'After  BBERT slope: {slope2:.4f} ± {slope2_ci:.4f} (95% CI)')

# Colors match the reference ordination SVG exactly
COLOR_BEFORE = '#ffa500'  # orange  – rgb(100%, 64.71%, 0%)
COLOR_AFTER  = '#1e90ff'  # dodgerblue – rgb(11.76%, 56.47%, 100%)

matplotlib.rcParams['font.family'] = 'Arial'

mx = x.max()

fig, ax = plt.subplots(figsize=(7, 7))

ax.scatter(x, y1, s=20, alpha=0.5, color=COLOR_BEFORE, linewidths=0, label='Before BBERT')
ax.scatter(x, y2, s=20, alpha=0.5, color=COLOR_AFTER,  linewidths=0, label='After BBERT')

ax.plot([0, mx], [0, slope1 * mx], color=COLOR_BEFORE, linewidth=1.5,
        label=f'Before: {slope1:.2f} ± {slope1_ci:.2f}')
ax.plot([0, mx], [0, slope2 * mx], color=COLOR_AFTER,  linewidth=1.5,
        label=f'After: {slope2:.2f} ± {slope2_ci:.2f}')

ax.set_xlabel('Prokaryotic bases, SingleM estimate (Gbp)', fontsize=10)
ax.set_ylabel('Metagenome size (Gbp)', fontsize=10)
ax.tick_params(labelsize=9)
ax.set_xlim(left=0, right=mx * 1.02)
ax.set_ylim(bottom=0)
ax.grid(False)
ax.legend(loc='lower right', fontsize=8, frameon=False)

plt.tight_layout()
out_svg = os.path.join(SCRIPT_DIR, 'num_bases_before_after_BBERT_unweighted.svg')
plt.savefig(out_svg, format='svg')
print(f'Saved {out_svg}')
