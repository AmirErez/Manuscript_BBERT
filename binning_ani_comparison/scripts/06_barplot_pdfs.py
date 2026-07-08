#!/usr/bin/env python3
"""
Export each bar-plot figure from the report as a standalone vector PDF.

Outputs:
  figures/fig1_assembly_stats.pdf
  figures/fig3_matched_quality.pdf   (includes Methylophilus 2-bin→1-bin group)
  figures/fig4_ani.pdf
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

DATA = "/sci/backup/ofinkel/moshea/bbert_comparison/data"
FIGS = "/sci/backup/ofinkel/moshea/bbert_comparison/figures"

COLORS = {'Standard': '#0072B2', 'BBERT': '#D55E00'}   # Okabe-Ito
OKABE_GREEN = '#009E73'

sns.set_theme(style='ticks', context='paper', font_scale=1.15)
plt.rcParams.update({
    'font.family':     'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'axes.linewidth':  0.8,
    'savefig.bbox':    'tight',
})

def panel_label(ax, letter, x=-0.12, y=1.05):
    ax.text(x, y, letter, transform=ax.transAxes,
            fontsize=11, fontweight='bold', va='top', ha='right')

# ── Load shared data ──────────────────────────────────────────────────────────
quality = pd.read_csv(f"{DATA}/binette_quality.csv")
matches = pd.read_csv(f"{DATA}/taxonomy_matches.csv")

nb_q = quality[quality['pipeline'] == 'Standard'].set_index('name')
bb_q = quality[quality['pipeline'] == 'BBERT'].set_index('name')

def short(t):
    return (t.replace('Bradyrhizobium ', 'B. ')
             .replace('Allorhizobium ',  'A. ')
             .replace('Cellvibrio ',     'C. ')
             .replace('Neorhizobium ',   'N. ')
             .replace('Piscinibacter ',  'Pi. ')
             .replace('Caulobacteraceae (novel)', 'Caulobacteraceae\n(novel)'))

# ── Fig 1: Assembly statistics + computational cost ───────────────────────────
asm_path = f"{DATA}/assembly_stats.csv"
if os.path.exists(asm_path):
    asm   = pd.read_csv(asm_path)
    pipes = ['Standard', 'BBERT']

    def get_stat(pipeline, metric):
        r = asm[(asm['pipeline'] == pipeline) & (asm['metric'] == metric)]
        return float(r['value'].iloc[0]) if len(r) else 0.0

    # Row 1: assembly quality panels (A–D)
    ROW1 = [
        ('total_length_bp', 'Total length (Mbp)', 1e6,  False),
        ('N50_bp',          'N50 (kbp)',           1e3,  False),
        ('n_contigs',       'Contigs (×10³)',       1e3,  False),
        ('GC_pct',          'GC content (%)',       1,    False),
    ]

    # Row 2: computational cost panels (E–G) — hardcoded from spades.log + ls
    COMP = {
        'time_h':    {'Standard': 7 + 39/60 + 10/3600,  'BBERT': 3 + 55/60 + 26/3600},
        'ram_gb':    {'Standard': 188.0,                  'BBERT': 82.0},
        'disk_mb':   {'Standard': 611.0,                  'BBERT': 233.0},
    }
    ROW2 = [
        ('time_h',  'Assembly time (h)',        'E'),
        ('ram_gb',  'Peak RAM (GB)',             'F'),
        ('disk_mb', 'FASTA size on disk (MB)',   'G'),
    ]

    fig, axes = plt.subplots(2, 4, figsize=(12, 7),
                              gridspec_kw={'hspace': 0.55, 'wspace': 0.45})

    # Row 1
    for ax, letter, (metric, label, divisor, _) in zip(axes[0], 'ABCD', ROW1):
        vals = [get_stat(p, metric) / divisor for p in pipes]
        bars = ax.bar(pipes, vals,
                      color=[COLORS[p] for p in pipes],
                      width=0.50, edgecolor='black', linewidth=0.6, zorder=3)
        ax.set_ylabel(label, fontsize=8)
        ax.set_ylim(0, max(vals) * 1.28 if max(vals) > 0 else 1)
        ax.tick_params(axis='x', labelsize=8)
        ax.tick_params(axis='y', labelsize=7)
        for bar, h in zip(bars, vals):
            fmt = f'{h:.1f}' if h < 100 else f'{h:.0f}'
            ax.text(bar.get_x() + bar.get_width() / 2,
                    h + max(vals) * 0.03,
                    fmt, ha='center', va='bottom', fontsize=7)
        panel_label(ax, letter)
        sns.despine(ax=ax)

    # Row 2: computational cost (3 panels; 4th cell hidden)
    axes[1, 3].set_visible(False)
    for ax, (metric, label, letter) in zip(axes[1, :3], ROW2):
        vals = [COMP[metric][p] for p in pipes]
        bars = ax.bar(pipes, vals,
                      color=[COLORS[p] for p in pipes],
                      width=0.50, edgecolor='black', linewidth=0.6, zorder=3)
        ax.set_ylabel(label, fontsize=8)
        ax.set_ylim(0, max(vals) * 1.28)
        ax.tick_params(axis='x', labelsize=8)
        ax.tick_params(axis='y', labelsize=7)
        for bar, h in zip(bars, vals):
            fmt = f'{h:.1f}'
            ax.text(bar.get_x() + bar.get_width() / 2,
                    h + max(vals) * 0.03,
                    fmt, ha='center', va='bottom', fontsize=7)
        panel_label(ax, letter)
        sns.despine(ax=ax)

    # Row labels
    axes[0, 0].annotate('Assembly quality', xy=(-0.35, 0.5),
                         xycoords='axes fraction', fontsize=8.5,
                         fontweight='bold', rotation=90, va='center', ha='right')
    axes[1, 0].annotate('Computational cost', xy=(-0.35, 0.5),
                         xycoords='axes fraction', fontsize=8.5,
                         fontweight='bold', rotation=90, va='center', ha='right')

    fig.suptitle(
        'Assembly quality and computational cost:\nstandard vs. BBERT-filtered coassembly (carR)',
        fontsize=10, y=1.01)
    plt.savefig(f"{FIGS}/fig1_assembly_stats.pdf", bbox_inches='tight')
    plt.close()
    print("Fig 1 PDF saved.")
else:
    print("SKIP fig1: assembly_stats.csv not found")

# ── Fig 3: Matched MAG quality + Methylophilus merge group ───────────────────

# 7 matched pairs
rows = []
for _, m in matches.iterrows():
    if m['nobbrt_bin'] in nb_q.index and m['bbert_bin'] in bb_q.index:
        rows.append({
            'taxon':         m['taxon'],
            'Standard_comp': nb_q.loc[m['nobbrt_bin'], 'completeness'],
            'BBERT_comp':    bb_q.loc[m['bbert_bin'],  'completeness'],
            'Standard_cont': nb_q.loc[m['nobbrt_bin'], 'contamination'],
            'BBERT_cont':    bb_q.loc[m['bbert_bin'],  'contamination'],
        })
df_m = pd.DataFrame(rows)

# Methylophilus special case (v1): 2 Standard bins → 1 BBERT bin.
# v2 BBERT did NOT recover a Methylophilus bin, so guard on its presence.
me_std_bins  = ['binette_bin8', 'binette_bin9']   # Standard
me_bbert_bin = 'binette_bin7'                      # BBERT
HAS_ME = (me_bbert_bin in bb_q.index) and all(b in nb_q.index for b in me_std_bins)

if HAS_ME:
    me_comp_s1 = nb_q.loc[me_std_bins[0], 'completeness']
    me_comp_s2 = nb_q.loc[me_std_bins[1], 'completeness']
    me_comp_b  = bb_q.loc[me_bbert_bin,   'completeness']
    me_cont_s1 = nb_q.loc[me_std_bins[0], 'contamination']
    me_cont_s2 = nb_q.loc[me_std_bins[1], 'contamination']
    me_cont_b  = bb_q.loc[me_bbert_bin,   'contamination']
else:
    me_comp_s1 = me_comp_s2 = me_comp_b = 0
    me_cont_s1 = me_cont_s2 = me_cont_b = 0

# x positions: 7 matched pairs at 0‥6, Methylophilus group centred at 8.0
n_pairs  = len(df_m)
x_pairs  = np.arange(n_pairs)          # 0..6
w        = 0.36                         # bar half-width for matched pairs

me_cx    = n_pairs + 1.8               # centre of Methylophilus group = 8.8
w3       = 0.23                         # bar width for the 3-bar group
x_me_s1  = me_cx - w3                  # Standard bin8
x_me_s2  = me_cx                       # Standard bin9
x_me_b   = me_cx + w3                  # BBERT bin7

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8), sharex=True)

xlim = (-0.6, (me_cx + w3 + 0.8) if HAS_ME else (n_pairs - 0.4))

def draw_panel(ax, std_vals, bbt_vals, me_s1, me_s2, me_b,
               ylabel, thresh_y, thresh_color, thresh_label,
               fmt_fn, y_pad, panel_letter):
    """Draw one quality panel (completeness or contamination)."""
    # 7 matched-pair bars
    bars_s = ax.bar(x_pairs - w/2, std_vals, w,
                    color=COLORS['Standard'], label='Standard',
                    edgecolor='black', linewidth=0.6, zorder=3)
    bars_b = ax.bar(x_pairs + w/2, bbt_vals, w,
                    color=COLORS['BBERT'], label='BBERT',
                    edgecolor='black', linewidth=0.6, zorder=3)
    for bar in list(bars_s) + list(bars_b):
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, h + y_pad,
                fmt_fn(h), ha='center', va='bottom', fontsize=6.2)

    if HAS_ME:
        # Vertical separator before Methylophilus group
        ax.axvline(n_pairs + 0.6, color='#aaaaaa', linewidth=0.8,
                   linestyle=':', zorder=1)

        # Methylophilus 3-bar group
        bar_w3 = w3 * 0.88
        ax.bar(x_me_s1, me_s1, bar_w3, color=COLORS['Standard'],
               edgecolor='black', linewidth=0.6, zorder=3)
        ax.bar(x_me_s2, me_s2, bar_w3, color=COLORS['Standard'],
               edgecolor='black', linewidth=0.6, hatch='///', alpha=0.85,
               zorder=3, label='Standard (2nd bin)')
        ax.bar(x_me_b,  me_b,  bar_w3, color=COLORS['BBERT'],
               edgecolor='black', linewidth=0.6, zorder=3)
        for xpos, val in [(x_me_s1, me_s1), (x_me_s2, me_s2), (x_me_b, me_b)]:
            ax.text(xpos, val + y_pad, fmt_fn(val),
                    ha='center', va='bottom', fontsize=6.2)

    # HQ threshold line
    ax.axhline(thresh_y, color=thresh_color, linestyle='--', linewidth=0.9,
               label=thresh_label, zorder=2)

    ax.set_ylabel(ylabel, fontsize=9)
    ax.set_xlim(*xlim)
    ax.tick_params(labelsize=8)
    sns.despine(ax=ax)
    panel_label(ax, panel_letter)
    return bars_s, bars_b

# ── Panel A: Completeness ─────────────────────────────────────────────────────
all_comp = list(df_m['Standard_comp']) + list(df_m['BBERT_comp']) + \
           ([me_comp_s1, me_comp_s2, me_comp_b] if HAS_ME else [])
comp_ylim = max(all_comp) * 1.22   # e.g. 100 * 1.22 = 122

bars_s1, bars_b1 = draw_panel(
    ax1,
    df_m['Standard_comp'].values, df_m['BBERT_comp'].values,
    me_comp_s1, me_comp_s2, me_comp_b,
    ylabel='Completeness (%)',
    thresh_y=90, thresh_color='dimgray',
    thresh_label='HQ threshold (90%)',
    fmt_fn=lambda h: f'{h:.0f}',
    y_pad=0.6,
    panel_letter='A',
)
ax1.set_ylim(0, comp_ylim)

# Bracket over the 2 Standard Methylophilus bars in completeness panel
if HAS_ME:
    y_br = max(me_comp_s1, me_comp_s2) + 3.5
    ax1.annotate('', xy=(x_me_s1 - w3*0.44, y_br),
                 xytext=(x_me_s2 + w3*0.44, y_br),
                 arrowprops=dict(arrowstyle='-', lw=1.0, color='#333333'))
    ax1.text((x_me_s1 + x_me_s2) / 2, y_br + 0.8,
             '2 Std bins', ha='center', va='bottom',
             fontsize=6.5, color='#333333', style='italic')

# ── Panel B: Contamination ────────────────────────────────────────────────────
all_cont = list(df_m['Standard_cont']) + list(df_m['BBERT_cont']) + \
           [me_cont_s1, me_cont_s2, me_cont_b]
cont_ylim = max(all_cont) * 1.40

bars_s2, bars_b2 = draw_panel(
    ax2,
    df_m['Standard_cont'].values, df_m['BBERT_cont'].values,
    me_cont_s1, me_cont_s2, me_cont_b,
    ylabel='Contamination (%)',
    thresh_y=5, thresh_color='firebrick',
    thresh_label='HQ threshold (5%)',
    fmt_fn=lambda h: f'{h:.2f}',
    y_pad=0.08,
    panel_letter='B',
)
ax2.set_ylim(0, cont_ylim)

# ── X-axis ticks (shared, shown on bottom panel) ──────────────────────────────
short_labels = [short(t) for t in df_m['taxon']]
tick_pos     = list(x_pairs) + ([me_cx] if HAS_ME else [])
tick_labels  = short_labels + (['Methylophilus sp.'] if HAS_ME else [])
ax2.set_xticks(tick_pos)
ax2.set_xticklabels(tick_labels, fontsize=8, rotation=30, ha='right')

# Sub-labels for the 3 Methylophilus bars (below the x-tick label)
for xpos, sub in ([(x_me_s1, 'bin8'), (x_me_s2, 'bin9'), (x_me_b, 'B-bin7')] if HAS_ME else []):
    ax2.annotate(sub, xy=(xpos, 0), xycoords=('data', 'axes fraction'),
                 xytext=(0, -28), textcoords='offset points',
                 ha='center', va='top', fontsize=6.0, color='#555555',
                 annotation_clip=False)

# ── Single shared legend above both panels ────────────────────────────────────
handles, labels = ax1.get_legend_handles_labels()
fig.legend(handles, labels,
           loc='upper center', bbox_to_anchor=(0.5, 1.00),
           ncol=4, fontsize=8, frameon=False)

fig.suptitle('Quality of taxonomically matched MAG pairs'
             + ('\n(Methylophilus: 2 Standard bins → 1 BBERT bin)' if HAS_ME else ''),
             fontsize=10, y=1.04)
plt.subplots_adjust(left=0.07, right=0.97, top=0.88, bottom=0.22, hspace=0.15)
plt.savefig(f"{FIGS}/fig3_matched_quality.pdf", bbox_inches='tight')
plt.close()
print("Fig 3 PDF saved.")

# ── Fig 4: ANI horizontal bar chart ───────────────────────────────────────────
ani_path = f"{DATA}/ani_matched.csv"
if os.path.exists(ani_path):
    ani = pd.read_csv(ani_path).sort_values('ANI', ascending=True)
    short_taxa = [short(t).replace('\n', ' ') for t in ani['taxon']]

    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    bars = ax.barh(short_taxa, ani['ANI'],
                   color=OKABE_GREEN, edgecolor='black',
                   linewidth=0.6, height=0.55, zorder=3)
    ax.axvline(95, color='firebrick', linestyle='--', linewidth=1.0,
               label='Species boundary (95% ANI)', zorder=2)
    ax.set_xlabel('Average Nucleotide Identity (%)', fontsize=9)
    ax.set_title('ANI between matched MAGs\n(standard vs. BBERT pipeline)',
                 fontsize=10)
    ax.set_xlim(70, 103)
    ax.tick_params(labelsize=8)
    for bar, v in zip(bars, ani['ANI']):
        ax.text(v + 0.2, bar.get_y() + bar.get_height() / 2,
                f'{v:.2f}%', va='center', fontsize=7.5)
    ax.legend(fontsize=8, frameon=False)
    sns.despine(ax=ax)
    panel_label(ax, 'A')
    plt.tight_layout()
    plt.savefig(f"{FIGS}/fig4_ani.pdf")
    plt.close()
    print("Fig 4 PDF saved.")
else:
    print("SKIP fig4: ani_matched.csv not found")

print(f"\nPDFs written to: {FIGS}")
