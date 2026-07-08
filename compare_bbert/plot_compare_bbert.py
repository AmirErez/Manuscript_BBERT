#!/usr/bin/env python3
"""Plot histograms of the four read-classification categories from compare_bbert.tsv.

Each row is a metagenomic sample. For every sample we compute the fraction of
bacterial reads falling into one of four categories:

    both_bact     - called bacterial by BOTH kraken2 and BBERT
    bbert_only    - called bacterial by BBERT only
    kraken_only   - called bacterial by kraken2 only
    both_nonbact  - called non-bacterial by both

Fractions are recomputed from the integer count columns (the precomputed
frac_* columns in the TSV contain a few malformed/merged values), then one
histogram per category is drawn showing the distribution across samples.
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---- style ----------------------------------------------------------------
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.size"] = 12
plt.rcParams["axes.grid"] = False

HERE = os.path.dirname(os.path.abspath(__file__))
TSV = os.path.join(HERE, "compare_bbert.tsv")
OUT_BASE = os.path.join(HERE, "compare_bbert_histograms")

# ---- load -----------------------------------------------------------------
# Integer count columns are clean; recompute fractions from them.
count_cols = ["both_bact", "bbert_only", "kraken_only", "both_nonbact"]
df = pd.read_csv(TSV, sep="\t", usecols=["sample"] + count_cols)

totals = df[count_cols].sum(axis=1)
fracs = df[count_cols].div(totals, axis=0)

categories = [
    ("both_bact", "Bacterial by both\n(kraken2 & BBERT)"),
    ("bbert_only", "Bacterial by BBERT only"),
    ("kraken_only", "Bacterial by kraken2 only"),
    ("both_nonbact", "Non-bacterial by both"),
]
colors = ["#4C72B0", "#55A868", "#C44E52", "#8172B3"]

# ---- plot -----------------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(6, 6))
bins = np.linspace(0, 1, 41)

for ax, (col, title), color in zip(axes.flat, categories, colors):
    ax.hist(fracs[col].values, bins=bins, color=color, edgecolor="white", linewidth=0.3)
    ax.set_title(title, fontsize=12)
    ax.set_xlabel("Fraction of reads", fontsize=12)
    ax.set_ylabel("Number of samples", fontsize=12)
    ax.set_xlim(0, 1)
    ax.grid(False)
    ax.tick_params(labelsize=10)

fig.tight_layout()

for ext in ("png", "svg", "pdf"):
    fig.savefig(f"{OUT_BASE}.{ext}", dpi=300, bbox_inches="tight")
    print(f"wrote {OUT_BASE}.{ext}")
