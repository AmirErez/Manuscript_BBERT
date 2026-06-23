#!/usr/bin/env python3
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

STACK_COLUMNS = [
    ("bacterial_aligned_bases", "bacterial-aligned bases"),
    ("fully_unaligned_bases", "fully unaligned contig bases"),
    ("terminal_unaligned_bases", "terminal unaligned bases"),
    ("internal_unaligned_bases", "internal unaligned bases"),
]


def save_plot(fig, outbase: Path):
    fig.savefig(str(outbase) + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(str(outbase) + ".pdf", bbox_inches="tight")
    fig.savefig(str(outbase) + ".svg", bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] wrote: {outbase}.png/.pdf/.svg")


def plot_one(sub: pd.DataFrame, dataset, profile: str, outdir: Path, percent: bool):
    conditions = ["unfiltered", "bbert_filtered"]
    sub = sub.set_index("condition")
    if not all(c in sub.index for c in conditions):
        print(f"[WARN] skipping dataset={dataset} profile={profile}: missing one condition")
        return

    x = np.arange(len(conditions))
    bottom = np.zeros(len(conditions), dtype=float)

    fig, ax = plt.subplots(figsize=(7, 5))

    for col, label in STACK_COLUMNS:
        vals = np.array([float(sub.loc[c, col]) for c in conditions], dtype=float)
        if percent:
            totals = np.array([float(sub.loc[c, "total_assembly_bases"]) for c in conditions], dtype=float)
            vals = np.where(totals > 0, 100.0 * vals / totals, np.nan)
        else:
            vals = vals / 1_000_000.0
        ax.bar(x, vals, bottom=bottom, label=label)
        bottom += np.nan_to_num(vals, nan=0.0)

    ax.set_xticks(x)
    ax.set_xticklabels(["unfiltered", "BBERT-filtered"])
    ax.set_ylabel("% of assembly bases" if percent else "Mbp")
    ax.set_title(f"Dataset {dataset} — {profile}\nunaligned-sequence decomposition")
    ax.legend(loc="best", fontsize=9)
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()

    suffix = "percent" if percent else "absolute_mbp"
    save_plot(fig, outdir / f"dataset_{dataset}_{profile}_stacked_{suffix}")


def write_interpretation_table(summary: pd.DataFrame, outdir: Path):
    rows = []
    for (profile, dataset), sub in summary.groupby(["profile", "dataset"], sort=True):
        pivot = sub.set_index("condition")
        if "unfiltered" not in pivot.index or "bbert_filtered" not in pivot.index:
            continue
        before = pivot.loc["unfiltered"]
        after = pivot.loc["bbert_filtered"]
        full_drop = before["fully_unaligned_bases"] - after["fully_unaligned_bases"]
        terminal_drop = before["terminal_unaligned_bases"] - after["terminal_unaligned_bases"]
        internal_drop = before["internal_unaligned_bases"] - after["internal_unaligned_bases"]
        aligned_drop = before["bacterial_aligned_bases"] - after["bacterial_aligned_bases"]
        total_unaligned_drop = full_drop + terminal_drop + internal_drop
        rows.append({
            "profile": profile,
            "dataset": dataset,
            "fully_unaligned_drop_bases": full_drop,
            "terminal_unaligned_drop_bases": terminal_drop,
            "internal_unaligned_drop_bases": internal_drop,
            "bacterial_aligned_drop_bases": aligned_drop,
            "internal_share_of_unaligned_drop": internal_drop / total_unaligned_drop if total_unaligned_drop > 0 else np.nan,
            "fully_unaligned_share_of_unaligned_drop": full_drop / total_unaligned_drop if total_unaligned_drop > 0 else np.nan,
            "aligned_signal_loss_fraction": aligned_drop / before["bacterial_aligned_bases"] if before["bacterial_aligned_bases"] > 0 else np.nan,
        })
    out = pd.DataFrame(rows)
    path = outdir / "metaquast_decomposition_interpretation_table.csv"
    out.to_csv(path, index=False)
    print(f"[OK] wrote: {path}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--summary", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--profiles", default="identity95_use_all,identity80_use_all")
    args = parser.parse_args()

    summary = pd.read_csv(args.summary)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    profiles = [x.strip() for x in args.profiles.split(",") if x.strip()] if args.profiles else []
    if profiles:
        summary = summary[summary["profile"].isin(profiles)].copy()

    for (profile, dataset), sub in summary.groupby(["profile", "dataset"], sort=True):
        plot_one(sub, dataset=dataset, profile=profile, outdir=outdir, percent=False)
        plot_one(sub, dataset=dataset, profile=profile, outdir=outdir, percent=True)

    write_interpretation_table(summary, outdir)
    print("[OK] complete")


if __name__ == "__main__":
    main()
