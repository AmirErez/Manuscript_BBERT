#!/usr/bin/env python3
"""Generate four publication-quality comparison figures for the BBERT vs standard pipeline report.

Follows scientific-visualization skill guidelines:
- Okabe-Ito colorblind-safe palette
- seaborn ticks/paper theme, despined axes
- Panel labels (A, B, C, ...)
- 300 DPI PNG output
- Minimum 7pt font at final size
"""
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from string import ascii_uppercase

DATA = "/sci/backup/ofinkel/moshea/bbert_comparison/data"
FIGS = "/sci/backup/ofinkel/moshea/bbert_comparison/figures"
os.makedirs(FIGS, exist_ok=True)

# ── Publication style (Okabe-Ito, colorblind-safe) ───────────────────────────
OKABE_ITO = {
    'blue':      '#0072B2',
    'vermillion':'#D55E00',
    'green':     '#009E73',
    'sky':       '#56B4E9',
    'black':     '#000000',
}
COLORS = {'Standard': OKABE_ITO['blue'], 'BBERT': OKABE_ITO['vermillion']}

sns.set_theme(style='ticks', context='paper', font_scale=1.15)
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'axes.linewidth': 0.8,
})

def add_panel_label(ax, letter, x=-0.12, y=1.05):
    ax.text(x, y, letter, transform=ax.transAxes,
            fontsize=11, fontweight='bold', va='top', ha='right')

# ── Figure 1: Assembly statistics ────────────────────────────────────────────
asm_path = f"{DATA}/assembly_stats.csv"
if os.path.exists(asm_path):
    asm = pd.read_csv(asm_path)
    PANELS = [
        ('total_length_bp',   'Total length (Mbp)', 1e6),
        ('n_contigs',         'Number of contigs (×10³)', 1e3),
        ('N50_bp',            'N50 (kbp)', 1e3),
        ('largest_contig_bp', 'Largest contig (kbp)', 1e3),
    ]
    pipes = ['Standard', 'BBERT']

    fig, axes = plt.subplots(1, 4, figsize=(10, 3.5))
    for ax, letter, (metric, label, divisor) in zip(axes, 'ABCD', PANELS):
        subset = asm[asm['metric'] == metric]
        vals = {}
        for _, row in subset.iterrows():
            try:
                vals[row['pipeline']] = float(row['value']) / divisor
            except (ValueError, TypeError):
                pass
        heights = [vals.get(p, 0) for p in pipes]
        bar_colors = [COLORS[p] for p in pipes]
        bars = ax.bar(pipes, heights, color=bar_colors,
                      width=0.5, edgecolor='black', linewidth=0.6, zorder=3)
        ax.set_ylabel(label, fontsize=8)
        ax.set_ylim(0, max(heights) * 1.25 if max(heights) > 0 else 1)
        ax.tick_params(axis='x', labelsize=8)
        ax.tick_params(axis='y', labelsize=7)
        for bar, h in zip(bars, heights):
            ax.text(bar.get_x() + bar.get_width() / 2, h + max(heights) * 0.02,
                    f'{h:.1f}', ha='center', va='bottom', fontsize=7)
        add_panel_label(ax, letter)
        sns.despine(ax=ax)

    fig.suptitle('Assembly statistics: standard vs. BBERT-filtered coassembly (carR)',
                 fontsize=10, y=1.03)
    plt.tight_layout(w_pad=1.5)
    plt.savefig(f"{FIGS}/fig1_assembly_stats.png")
    plt.close()
    print("Fig 1 saved.")
else:
    print("SKIP fig1: assembly_stats.csv not found")

# ── Figure 2: MAG quality scatter (completeness vs contamination) ─────────────
quality = pd.read_csv(f"{DATA}/binette_quality.csv")
tax     = pd.read_csv(f"{DATA}/taxonomy.csv")
label_map = {}
for _, row in tax.iterrows():
    label_map[(row['pipeline'], row['user_genome'])] = row['taxon_label']
quality['taxon_label'] = quality.apply(
    lambda r: label_map.get((r['pipeline'], r['name']), r['name']), axis=1)

fig, ax = plt.subplots(figsize=(5.5, 4.5))
for pipe, grp in quality.groupby('pipeline'):
    ax.scatter(grp['completeness'], grp['contamination'],
               color=COLORS[pipe], s=70, label=pipe, zorder=4,
               alpha=0.9, edgecolors='black', linewidths=0.5)
ax.axvline(90, color='dimgray', linestyle='--', linewidth=0.9,
           label='HQ: ≥90% completeness', zorder=2)
ax.axhline(5,  color='firebrick', linestyle='--', linewidth=0.9,
           label='HQ: ≤5% contamination', zorder=2)
ax.set_xlabel('Completeness (%)', fontsize=9)
ax.set_ylabel('Contamination (%)', fontsize=9)
ax.set_title('MAG quality overview', fontsize=10)
ax.set_xlim(45, 106)
ax.set_ylim(-0.5, max(quality['contamination'].max() + 1.5, 7))
ax.tick_params(labelsize=8)
ax.legend(fontsize=8, frameon=False)
sns.despine(ax=ax)
add_panel_label(ax, 'A')
plt.tight_layout()
plt.savefig(f"{FIGS}/fig2_mag_quality.png")
plt.close()
print("Fig 2 saved.")

# ── Figure 3: Matched MAG quality comparison ─────────────────────────────────
matches = pd.read_csv(f"{DATA}/taxonomy_matches.csv")
nb_q = quality[quality['pipeline'] == 'Standard'].set_index('name')
bb_q = quality[quality['pipeline'] == 'BBERT'].set_index('name')

rows = []
for _, m in matches.iterrows():
    if m['nobbrt_bin'] in nb_q.index and m['bbert_bin'] in bb_q.index:
        rows.append({
            'taxon': m['taxon'],
            'Standard_comp': nb_q.loc[m['nobbrt_bin'], 'completeness'],
            'BBERT_comp':    bb_q.loc[m['bbert_bin'],  'completeness'],
            'Standard_cont': nb_q.loc[m['nobbrt_bin'], 'contamination'],
            'BBERT_cont':    bb_q.loc[m['bbert_bin'],  'contamination'],
        })
df_m = pd.DataFrame(rows)

x = np.arange(len(df_m))
w = 0.36

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 7), sharex=True)

bars1a = ax1.bar(x - w/2, df_m['Standard_comp'], w,
                 color=COLORS['Standard'], label='Standard',
                 edgecolor='black', linewidth=0.6, zorder=3)
bars1b = ax1.bar(x + w/2, df_m['BBERT_comp'], w,
                 color=COLORS['BBERT'], label='BBERT',
                 edgecolor='black', linewidth=0.6, zorder=3)
ax1.axhline(90, color='dimgray', linestyle='--', linewidth=0.9,
            label='HQ threshold (90%)', zorder=2)
ax1.set_ylabel('Completeness (%)', fontsize=9)
ax1.set_ylim(0, 118)
ax1.tick_params(labelsize=8)
ax1.legend(fontsize=8, frameon=False)
for bars in [bars1a, bars1b]:
    for bar in bars:
        h = bar.get_height()
        ax1.text(bar.get_x() + bar.get_width() / 2, h + 0.5,
                 f'{h:.0f}', ha='center', va='bottom', fontsize=6.5)
sns.despine(ax=ax1)
add_panel_label(ax1, 'A')

bars2a = ax2.bar(x - w/2, df_m['Standard_cont'], w,
                 color=COLORS['Standard'], edgecolor='black', linewidth=0.6, zorder=3)
bars2b = ax2.bar(x + w/2, df_m['BBERT_cont'], w,
                 color=COLORS['BBERT'], edgecolor='black', linewidth=0.6, zorder=3)
ax2.axhline(5, color='firebrick', linestyle='--', linewidth=0.9,
            label='HQ threshold (5%)', zorder=2)
ax2.set_ylabel('Contamination (%)', fontsize=9)
ax2.set_ylim(0, max(df_m[['Standard_cont', 'BBERT_cont']].values.max() * 1.3, 7))
ax2.tick_params(labelsize=8)
ax2.legend(fontsize=8, frameon=False)
for bars in [bars2a, bars2b]:
    for bar in bars:
        h = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width() / 2, h + 0.05,
                 f'{h:.2f}', ha='center', va='bottom', fontsize=6.5)
ax2.set_xticks(x)
short_labels = [t.replace('Bradyrhizobium ', 'B. ')
                 .replace('Allorhizobium ', 'A. ')
                 .replace('Cellvibrio ', 'C. ')
                 .replace('Neorhizobium ', 'N. ')
                 .replace('Piscinibacter ', 'Pi. ')
                 .replace('Caulobacteraceae (novel)', 'Caulobacteraceae\n(novel)')
                 for t in df_m['taxon']]
ax2.set_xticklabels(short_labels, fontsize=8, rotation=25, ha='right')
sns.despine(ax=ax2)
add_panel_label(ax2, 'B')

fig.suptitle('Quality of taxonomically matched MAG pairs', fontsize=10, y=1.01)
plt.tight_layout(h_pad=1.5)
plt.savefig(f"{FIGS}/fig3_matched_quality.png")
plt.close()
print("Fig 3 saved.")

# ── Figure 4: ANI between matched pairs ──────────────────────────────────────
ani_path = f"{DATA}/ani_matched.csv"
if os.path.exists(ani_path):
    ani = pd.read_csv(ani_path).sort_values('ANI', ascending=True)
    short_taxa = [t.replace('Bradyrhizobium ', 'B. ')
                   .replace('Allorhizobium ', 'A. ')
                   .replace('Cellvibrio ', 'C. ')
                   .replace('Neorhizobium ', 'N. ')
                   .replace('Piscinibacter ', 'Pi. ')
                   for t in ani['taxon']]
    fig, ax = plt.subplots(figsize=(6, 4.5))
    bars = ax.barh(short_taxa, ani['ANI'],
                   color=OKABE_ITO['green'], edgecolor='black',
                   linewidth=0.6, height=0.55, zorder=3)
    ax.axvline(95, color='firebrick', linestyle='--', linewidth=1.0,
               label='Species boundary (95% ANI)', zorder=2)
    ax.set_xlabel('Average Nucleotide Identity (%)', fontsize=9)
    ax.set_title('ANI between matched MAGs\n(standard vs. BBERT pipeline)', fontsize=10)
    ax.set_xlim(70, 103)
    ax.tick_params(labelsize=8)
    for bar, v in zip(bars, ani['ANI']):
        ax.text(v + 0.2, bar.get_y() + bar.get_height() / 2,
                f'{v:.2f}%', va='center', fontsize=7.5)
    ax.legend(fontsize=8, frameon=False)
    sns.despine(ax=ax)
    add_panel_label(ax, 'A')
    plt.tight_layout()
    plt.savefig(f"{FIGS}/fig4_ani.png")
    plt.close()
    print("Fig 4 saved.")
else:
    print("SKIP fig4: ani_matched.csv not found — will generate after FastANI job completes")

print(f"\nFigures written to: {FIGS}")
