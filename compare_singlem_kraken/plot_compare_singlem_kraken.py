import warnings
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from scipy.stats import gaussian_kde
from newfig import newfig

prok_fracs_singlem_df = pd.read_csv('./singlem_v022_prok_fraction.tsv', sep='\t').rename(
    columns={'sample': 'run_accession'}).set_index('run_accession')
prok_fracs_singlem_df['prok_percent'] = prok_fracs_singlem_df['read_fraction']
prok_fracs_singlem_df['euk_percent'] = 100 - prok_fracs_singlem_df['prok_percent']
prok_fracs_kraken_df = pd.read_csv('./Kraken2_200Kproks_with_archaea_conf01.tsv', sep='\t').rename(
    columns={'sample': 'run_accession'}).set_index('run_accession')
df = prok_fracs_singlem_df.rename(columns={x: f'singlem_{x}' for x in prok_fracs_singlem_df.columns})
prok_fracs_kraken_df = prok_fracs_kraken_df.rename(columns={'prok_fraction': 'kraken_prok_percent'})
df = df.join(prok_fracs_kraken_df)

# Read metadata, select only samples in the metadata
df_meta = pd.read_csv('./all_SRAs.tsv', sep='\t').set_index('run_accession')
missing = df_meta.index.difference(df.index)
if len(missing) > 0:
    warnings.warn(f"Missing samples (not in data, skipping): {missing.tolist()}")
df = df.loc[df.index.intersection(df_meta.index)]

# Plot density scatterplot of prokaryote fractions
df = df.loc[df['singlem_prok_percent'].notnull()]
df = df.loc[df['kraken_prok_percent'].notnull()]
xy = np.vstack([df['singlem_prok_percent'], df['kraken_prok_percent']])
z = gaussian_kde(xy)(xy)
fig, ax = newfig(6, 6)
plt.rcParams['text.usetex'] = False
ax.grid(False)
# cmapname = 'Blues'
cmapname = 'coolwarm'
scatter = sns.scatterplot(x='singlem_prok_percent', y='kraken_prok_percent', data=df,
                          hue=z, palette=cmapname, legend=False, s=8)
norm = plt.Normalize(vmin=z.min(), vmax=z.max())
sm = plt.cm.ScalarMappable(cmap=cmapname, norm=norm)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax)
cbar.ax.set_yticklabels([])
plt.xlabel('SingleM Prokaryote %', fontsize=9)
plt.ylabel('Kraken Prokaryote %', fontsize=9)
plt.xlim([-5, 100])
plt.ylim([-5, 100])
plt.plot([0, 100], [0, 100], 'k--')
plt.xticks([0, 25, 50, 75, 100])
plt.yticks([0, 25, 50, 75, 100])
plt.tight_layout()
plt.savefig('./prok_fracs_curated200K.png', dpi=300)
plt.savefig('./prok_fracs_curated200K.svg')
plt.savefig('./prok_fracs_curated200K.pdf')
plt.show()

# Now proks vs default database
prok_fracs_kraken_df = pd.read_csv('./Kraken2_PlusPFP_202409_conf01.tsv', sep='\t').rename(
    columns={'sample': 'run_accession'}).set_index('run_accession')
prok_fracs_kraken_df = prok_fracs_kraken_df.rename(columns={'prok_percent': 'kraken_prok_percent'})
df = prok_fracs_singlem_df.rename(columns={x: f'singlem_{x}' for x in prok_fracs_singlem_df.columns})
df = df.join(prok_fracs_kraken_df)
# Plot density scatterplot of prokaryote fractions
df = df.loc[df['singlem_prok_percent'].notnull()]
df = df.loc[df['kraken_prok_percent'].notnull()]
xy = np.vstack([df['singlem_prok_percent'], df['kraken_prok_percent']])
z = gaussian_kde(xy)(xy)
fig, ax = newfig(6, 6)
plt.rcParams['text.usetex'] = False
ax.grid(False)
# cmapname = 'Blues'
cmapname = 'coolwarm'
scatter = sns.scatterplot(x='singlem_prok_percent', y='kraken_prok_percent', data=df,
                          hue=z, palette=cmapname, legend=False, s=8)
norm = plt.Normalize(vmin=z.min(), vmax=z.max())
sm = plt.cm.ScalarMappable(cmap=cmapname, norm=norm)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax)
cbar.ax.set_yticklabels([])
plt.xlabel('SingleM Prokaryote %', fontsize=9)
plt.ylabel('Kraken Prokaryote %', fontsize=9)
plt.xlim([-5, 100])
plt.ylim([-5, 100])
plt.plot([0, 100], [0, 100], 'k--')
plt.xticks([0, 25, 50, 75, 100])
plt.yticks([0, 25, 50, 75, 100])
plt.tight_layout()
plt.savefig('./prok_fracs_defaultPFP_conf01.png', dpi=300)
plt.savefig('./prok_fracs_defaultPFP_conf01.svg')
plt.savefig('./prok_fracs_defaultPFP_conf01.pdf')
plt.show()


# Now euks vs default database
prok_fracs_kraken_df = pd.read_csv('./Kraken2_PlusPFP_202409_conf01.tsv', sep='\t').rename(
    columns={'sample': 'run_accession'}).set_index('run_accession')
prok_fracs_kraken_df = prok_fracs_kraken_df.rename(columns={'eukaryota_percent': 'kraken_euk_percent'})
df = prok_fracs_singlem_df.rename(columns={x: f'singlem_{x}' for x in prok_fracs_singlem_df.columns})
df = df.join(prok_fracs_kraken_df)
# Plot density scatterplot of prokaryote fractions
df = df.loc[df['singlem_euk_percent'].notnull()]
df = df.loc[df['kraken_euk_percent'].notnull()]
xy = np.vstack([df['singlem_euk_percent'], df['kraken_euk_percent']])
z = gaussian_kde(xy)(xy)
fig, ax = newfig(6, 6)
plt.rcParams['text.usetex'] = False
ax.grid(False)
# cmapname = 'Blues'
cmapname = 'coolwarm'
scatter = sns.scatterplot(x='singlem_euk_percent', y='kraken_euk_percent', data=df,
                          hue=z, palette=cmapname, legend=False, s=8)
norm = plt.Normalize(vmin=z.min(), vmax=z.max())
sm = plt.cm.ScalarMappable(cmap=cmapname, norm=norm)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax)
cbar.ax.set_yticklabels([])
plt.xlabel('SingleM Eukaryote %', fontsize=9)
plt.ylabel('Kraken Eukaryote %', fontsize=9)
plt.xlim([-5, 100])
plt.ylim([-5, 100])
plt.plot([0, 100], [0, 100], 'k--')
plt.xticks([0, 25, 50, 75, 100])
plt.yticks([0, 25, 50, 75, 100])
plt.tight_layout()
plt.savefig('./euk_fracs_defaultPFP_conf01.png', dpi=300)
plt.savefig('./euk_fracs_defaultPFP_conf01.svg')
plt.savefig('./euk_fracs_defaultPFP_conf01.pdf')
plt.show()


# Now prok bases estimate by singlem vs. BBERT bacterial bases
# Plot C: Compare 'bacterial_archaeal_bases' between the two files for common samples
# fig, ax = newfig(6, 6)
# sns.regplot(x='bacterial_archaeal_bases_before', y='bacterial_archaeal_bases_after', data=merged_df, ax=ax, scatter_kws={'s': 1})
# plt.tight_layout()
# ax.set_xlabel('Prok Bases Before')
# ax.set_ylabel('Prok Bases After')
# ax.xaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))  # Use scientific notation
# plt.xticks(rotation=45)  # Rotate labels to improve readability
# outprefix = os.path.join(plotdir, 'bacterial_archaeal_bases_before_after')
# plt.savefig(f'{outprefix}.png', dpi=600)
# plt.savefig(f'{outprefix}.svg')
# plt.show()
