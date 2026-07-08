#!/usr/bin/env python3
"""
Generate comprehensive 6-panel summary figure (PDF + PNG) for the BBERT report.

Panels:
  A – Assembly runtime (time + peak RAM)
  B – Assembly statistics (3 sub-bars: total length, N50, contig count)
  C – MAG quality scatter (completeness vs contamination)
  D – MAG quality-tier breakdown (stacked bars: HQ / MQ / LQ)
  E – Full FastANI heatmap: all Standard bins × all BBERT bins
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import seaborn as sns

DATA    = "/sci/backup/ofinkel/moshea/bbert_comparison/data"
FIGS    = "/sci/backup/ofinkel/moshea/bbert_comparison/figures"
ANI_RAW = "/sci/backup/ofinkel/moshea/bbert_comparison/fastani/ani_results.txt"

COLORS = {'Standard': '#0072B2', 'BBERT': '#D55E00'}   # Okabe-Ito blue / vermillion
OKABE  = {'green': '#009E73', 'yellow': '#F0E442', 'sky': '#56B4E9'}

sns.set_theme(style='ticks', context='paper', font_scale=1.0)
plt.rcParams.update({
    'font.family':      'sans-serif',
    'font.sans-serif':  ['Arial', 'Helvetica', 'DejaVu Sans'],
    'axes.linewidth':   0.8,
    'savefig.bbox':     'tight',
})

def panel_label(ax, letter, x=-0.14, y=1.07):
    ax.text(x, y, letter, transform=ax.transAxes,
            fontsize=12, fontweight='bold', va='top', ha='right')

# ── Data loading ──────────────────────────────────────────────────────────────
quality = pd.read_csv(f"{DATA}/binette_quality.csv")
tax     = pd.read_csv(f"{DATA}/taxonomy.csv")
asm     = pd.read_csv(f"{DATA}/assembly_stats.csv")

label_map = {(r['pipeline'], r['user_genome']): r['taxon_label']
             for _, r in tax.iterrows()}

def short(t):
    return (t.replace('Bradyrhizobium ', 'B. ')
             .replace('Allorhizobium ',  'A. ')
             .replace('Cellvibrio ',     'C. ')
             .replace('Neorhizobium ',   'N. ')
             .replace('Piscinibacter ',  'Pi. ')
             .replace('Methylophilus ',  'Me. ')
             .replace('Caulobacteraceae (novel)', 'Caulobact.\n(novel)'))

def get_stat(pipeline, metric):
    r = asm[(asm['pipeline'] == pipeline) & (asm['metric'] == metric)]
    return float(r['value'].iloc[0]) if len(r) else 0.0

def tier(row):
    if row['completeness'] >= 90 and row['contamination'] <= 5:
        return 'HQ'
    if row['completeness'] >= 50 and row['contamination'] <= 10:
        return 'MQ'
    return 'LQ'

quality['tier'] = quality.apply(tier, axis=1)

# Runtime values extracted from spades.log
RUNTIME = pd.DataFrame({
    'pipeline': ['Standard', 'BBERT'],
    'time_h':   [7 + 39/60 + 10/3600,  3 + 55/60 + 26/3600],
    'ram_gb':   [188, 82],
})

# FastANI matrix (9 Standard × 8 BBERT)
std_bins   = [f'binette_bin{i}' for i in range(1, 10)]
bbert_bins = [f'binette_bin{i}' for i in range(1, 9)]

ani_raw = pd.read_csv(ANI_RAW, sep='\t', header=None,
                      names=['query', 'ref', 'ANI', 'matched', 'total'])
ani_raw['std_bin']   = ani_raw['query'].apply(
    lambda p: os.path.splitext(os.path.basename(p))[0])
ani_raw['bbert_bin'] = ani_raw['ref'].apply(
    lambda p: os.path.splitext(os.path.basename(p))[0])

mat = np.full((len(std_bins), len(bbert_bins)), np.nan)
for _, row in ani_raw.iterrows():
    if row['std_bin'] in std_bins and row['bbert_bin'] in bbert_bins:
        r = std_bins.index(row['std_bin'])
        c = bbert_bins.index(row['bbert_bin'])
        mat[r, c] = row['ANI']

mask = np.isnan(mat)

# Axis labels with taxon name + bin index
std_labels   = [f"{short(label_map.get(('Standard', b), b))} (S{b[-1]})"
                for b in std_bins]
bbert_labels = [f"{short(label_map.get(('BBERT', b), b))} (B{b[-1]})"
                for b in bbert_bins]

# Replace newlines in std_labels for heatmap y-axis
std_labels   = [l.replace('\n', ' ') for l in std_labels]
bbert_labels = [l.replace('\n', ' ') for l in bbert_labels]

ani_df = pd.DataFrame(mat, index=std_labels, columns=bbert_labels)

# ── Figure layout ─────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(13, 18))

outer = gridspec.GridSpec(3, 1, figure=fig,
                           height_ratios=[1.5, 2.0, 3.8],
                           hspace=0.52, left=0.07, right=0.96,
                           top=0.965, bottom=0.03)

# Row 0: [A Runtime (narrow)] [B Assembly stats (3 mini-bars)]
gs_r0  = gridspec.GridSpecFromSubplotSpec(
    1, 2, subplot_spec=outer[0], wspace=0.42, width_ratios=[1, 2.3])
ax_rt  = fig.add_subplot(gs_r0[0])
gs_asm = gridspec.GridSpecFromSubplotSpec(
    1, 3, subplot_spec=gs_r0[1], wspace=0.70)
axes_b = [fig.add_subplot(gs_asm[i]) for i in range(3)]

# Row 1: [C Quality scatter] [D Quality tier stacked bar]
gs_r1   = gridspec.GridSpecFromSubplotSpec(
    1, 2, subplot_spec=outer[1], wspace=0.40)
ax_sc   = fig.add_subplot(gs_r1[0])
ax_tier = fig.add_subplot(gs_r1[1])

# Row 2: FastANI heatmap (full width)
ax_heat = fig.add_subplot(outer[2])

pipes = ['Standard', 'BBERT']

# ── Panel A: Runtime ──────────────────────────────────────────────────────────
x  = np.array([0.0, 1.0])
w  = 0.28
ax_rt2 = ax_rt.twinx()

bars_t = ax_rt.bar(x - w/2, RUNTIME['time_h'], w,
                    color=[COLORS[p] for p in pipes],
                    edgecolor='black', linewidth=0.6, zorder=3)
bars_r = ax_rt2.bar(x + w/2, RUNTIME['ram_gb'], w,
                     color=[COLORS[p] for p in pipes],
                     edgecolor='black', linewidth=0.6,
                     hatch='///', alpha=0.70, zorder=3)

ax_rt.set_ylabel('Assembly time (h)', fontsize=8)
ax_rt2.set_ylabel('Peak RAM (GB)', fontsize=8, color='#555555')
ax_rt.set_xticks(x)
ax_rt.set_xticklabels(pipes, fontsize=8)
ax_rt.tick_params(labelsize=7)
ax_rt2.tick_params(labelsize=7, labelcolor='#555555')
ax_rt.set_ylim(0, 12)
ax_rt2.set_ylim(0, 290)

for bar, h in zip(bars_t, RUNTIME['time_h']):
    ax_rt.text(bar.get_x() + bar.get_width()/2, h + 0.2,
               f'{h:.1f} h', ha='center', va='bottom', fontsize=6.5)
for bar, h in zip(bars_r, RUNTIME['ram_gb']):
    ax_rt2.text(bar.get_x() + bar.get_width()/2, h + 3,
                f'{int(h)} GB', ha='center', va='bottom', fontsize=6.5)

solid_p = mpatches.Patch(facecolor='#888888', label='Time (h)')
hatch_p = mpatches.Patch(facecolor='#888888', hatch='///', alpha=0.7,
                          label='Peak RAM (GB)')
ax_rt.legend(handles=[solid_p, hatch_p], fontsize=6.5, frameon=False,
             loc='upper right')
sns.despine(ax=ax_rt, right=False)
ax_rt.set_title('Runtime & memory', fontsize=8, pad=4)
panel_label(ax_rt, 'A')

# ── Panel B: Assembly stats (3 mini-bars) ─────────────────────────────────────
metrics_b = [
    ('total_length_bp', 'Total length\n(Mbp)', 1e6),
    ('N50_bp',          'N50 (kbp)',            1e3),
    ('n_contigs',       'Contigs (×10³)',        1e3),
]
for i, (ax_b, (metric, label, div)) in enumerate(zip(axes_b, metrics_b)):
    vals = [get_stat(p, metric) / div for p in pipes]
    bars = ax_b.bar(pipes, vals, color=[COLORS[p] for p in pipes],
                    width=0.52, edgecolor='black', linewidth=0.6, zorder=3)
    ax_b.set_ylabel(label, fontsize=7)
    ax_b.set_ylim(0, max(vals) * 1.30 if max(vals) > 0 else 1)
    ax_b.tick_params(axis='x', labelsize=7.5)
    ax_b.tick_params(axis='y', labelsize=6.5)
    for bar, v in zip(bars, vals):
        fmt = f'{v:.0f}' if v >= 10 else f'{v:.1f}'
        ax_b.text(bar.get_x() + bar.get_width()/2, v + max(vals)*0.03,
                  fmt, ha='center', va='bottom', fontsize=6.5)
    sns.despine(ax=ax_b)
    if i == 0:
        ax_b.set_title('Assembly statistics', fontsize=8, pad=4)

panel_label(axes_b[0], 'B', x=-0.28, y=1.07)

# ── Panel C: Quality scatter ───────────────────────────────────────────────────
for pipe, grp in quality.groupby('pipeline'):
    ax_sc.scatter(grp['completeness'], grp['contamination'],
                  color=COLORS[pipe], s=65, label=pipe, zorder=4,
                  alpha=0.9, edgecolors='black', linewidths=0.5)
ax_sc.axvline(90, color='dimgray', linestyle='--', linewidth=0.8,
              label='HQ: ≥90% complete')
ax_sc.axhline(5,  color='firebrick', linestyle='--', linewidth=0.8,
              label='HQ: ≤5% contam.')
ax_sc.set_xlabel('Completeness (%)', fontsize=8)
ax_sc.set_ylabel('Contamination (%)', fontsize=8)
ax_sc.set_title('MAG quality overview', fontsize=8, pad=4)
ax_sc.set_xlim(43, 107)
ax_sc.set_ylim(-0.4, max(quality['contamination'].max() + 1.5, 7.5))
ax_sc.tick_params(labelsize=7)
ax_sc.legend(fontsize=6.5, frameon=False, loc='upper left')
sns.despine(ax=ax_sc)
panel_label(ax_sc, 'C')

# ── Panel D: Quality-tier stacked bar ─────────────────────────────────────────
tier_colors = {'HQ': OKABE['green'], 'MQ': OKABE['sky'], 'LQ': '#E87070'}
tier_order  = ['HQ', 'MQ', 'LQ']
tc = quality.groupby(['pipeline', 'tier']).size().unstack(fill_value=0)
for t in tier_order:
    if t not in tc.columns:
        tc[t] = 0
tc = tc.reindex(pipes).fillna(0)

x_d    = np.arange(len(pipes))
bottoms = np.zeros(len(pipes))
for t in tier_order:
    vals = tc[t].values.astype(float)
    ax_tier.bar(x_d, vals, bottom=bottoms,
                color=tier_colors[t], edgecolor='black', linewidth=0.6,
                label=t, zorder=3)
    for xi, (v, b) in enumerate(zip(vals, bottoms)):
        if v > 0:
            ax_tier.text(xi, b + v/2, str(int(v)),
                         ha='center', va='center', fontsize=9, fontweight='bold')
    bottoms += vals

ax_tier.set_xticks(x_d)
ax_tier.set_xticklabels(pipes, fontsize=8)
ax_tier.set_ylabel('Number of MAGs', fontsize=8)
ax_tier.set_ylim(0, max(tc.sum(axis=1).max() * 1.22, 6))
ax_tier.set_title('MAG quality tiers', fontsize=8, pad=4)
ax_tier.tick_params(labelsize=7)
ax_tier.legend(title='Tier', fontsize=7, title_fontsize=7,
               frameon=False, loc='upper right')
sns.despine(ax=ax_tier)
panel_label(ax_tier, 'D')

# ── Panel E: FastANI heatmap ───────────────────────────────────────────────────
cmap = plt.cm.YlOrRd.copy()
cmap.set_bad(color='#cccccc')     # grey for no-hit pairs

# Annotation: value string for non-masked cells, empty for masked
annot = np.where(~mask, np.round(mat, 1), np.nan)
annot_s = [[f'{v:.1f}' if not np.isnan(v) else '' for v in row]
            for row in annot]

hm = sns.heatmap(
    ani_df, ax=ax_heat, mask=mask,
    cmap=cmap, vmin=88, vmax=100,
    annot=annot_s, fmt='',
    annot_kws={'size': 8.0, 'weight': 'bold', 'color': 'black'},
    linewidths=0.6, linecolor='white',
    cbar_kws={'label': 'ANI (%)', 'shrink': 0.55, 'pad': 0.02},
)

# Separator line between matched bins and Methylophilus block
ax_heat.axhline(7, color='#222222', linewidth=1.8, linestyle='--')
ax_heat.text(len(bbert_bins) + 0.06, 7.5,
             'Methylophilus\n(2 Std ↔ 1 BBERT)',
             fontsize=7, va='center', ha='left', style='italic',
             color='#444444')

# Species-boundary note on colorbar
cbar = ax_heat.collections[0].colorbar
cbar.ax.tick_params(labelsize=7.5)
cbar.set_label('ANI (%)', fontsize=8)
cbar.ax.axhline(95, color='firebrick', linewidth=1.5, linestyle='--')
cbar.ax.text(3.0, 95, '95%\nspecies\nboundary',
             transform=cbar.ax.get_yaxis_transform(),
             fontsize=6, va='center', ha='left', color='firebrick')

ax_heat.set_xlabel('BBERT pipeline bins', fontsize=9, labelpad=6)
ax_heat.set_ylabel('Standard pipeline bins', fontsize=9, labelpad=6)
ax_heat.set_title('Pairwise Average Nucleotide Identity: all Standard vs. all BBERT bins',
                   fontsize=9, pad=6)
ax_heat.tick_params(axis='x', labelsize=7.5, rotation=22)
ax_heat.tick_params(axis='y', labelsize=7.5, rotation=0)

panel_label(ax_heat, 'E', x=-0.04, y=1.03)

# ── Overall figure title ───────────────────────────────────────────────────────
fig.suptitle(
    'Summary: BBERT-filtered vs. standard coassembly — carR legume nodule metagenome',
    fontsize=11, fontweight='bold',
)

# ── Save ──────────────────────────────────────────────────────────────────────
os.makedirs(FIGS, exist_ok=True)
plt.savefig(f"{FIGS}/fig5_summary.pdf", dpi=300)
plt.savefig(f"{FIGS}/fig5_summary.png", dpi=300)
plt.close()
print(f"Fig 5 saved to {FIGS}/fig5_summary.pdf and .png")
