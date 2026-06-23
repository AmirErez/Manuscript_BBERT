#!/usr/bin/env python3

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def safe_divide_percent(numerator, denominator):
    numerator = pd.to_numeric(numerator, errors="coerce")
    denominator = pd.to_numeric(denominator, errors="coerce")
    return np.where(denominator > 0, 100.0 * numerator / denominator, np.nan)


def add_derived_columns(df):
    required = [
        "Full_Coverage (%)",
        "Classified_Coverage (%)",
        "Full_Mismatch (%)",
        "Classified_Mismatch (%)",
        "Full_Gap (%)",
        "Classified_Gap (%)",
        "Full_Only_Coverage (%)",
    ]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    df = df.copy()

    df["Full_Mismatch_from_covered (%)"] = safe_divide_percent(
        df["Full_Mismatch (%)"],
        df["Full_Coverage (%)"],
    )
    df["Classified_Mismatch_from_covered (%)"] = safe_divide_percent(
        df["Classified_Mismatch (%)"],
        df["Classified_Coverage (%)"],
    )
    df["Full_Gap_from_covered (%)"] = safe_divide_percent(
        df["Full_Gap (%)"],
        df["Full_Coverage (%)"],
    )
    df["Classified_Gap_from_covered (%)"] = safe_divide_percent(
        df["Classified_Gap (%)"],
        df["Classified_Coverage (%)"],
    )

    return df


def load_all_datasets(base_dir, datasets, size):
    frames = []

    for ds in datasets:
        csv_path = (
            Path(base_dir)
            / f"bbert_results{ds}_size{size}_new_bbert"
            / f"new_bbert_384H_genome_coverage_comparison_{ds}_{size}.csv"
        )

        if not csv_path.exists():
            raise FileNotFoundError(csv_path)

        print(f"Loading dataset {ds}: {csv_path}")
        df = pd.read_csv(csv_path)
        df["Dataset"] = f"Dataset {ds}"
        df["Dataset_ID"] = ds
        frames.append(df)

    combined = pd.concat(frames, ignore_index=True)
    combined = add_derived_columns(combined)

    print(f"Total rows loaded: {len(combined)}")
    print(combined["Dataset"].value_counts().sort_index())

    return combined


def fit_through_origin(x, y):
    valid = np.isfinite(x) & np.isfinite(y)
    x = x[valid]
    y = y[valid]

    if len(x) < 2:
        return np.nan, np.nan, np.array([]), np.array([]), np.array([])

    denom = np.sum(x * x)
    if denom == 0:
        return np.nan, np.nan, np.array([]), np.array([]), np.array([])

    slope = np.sum(x * y) / denom
    y_pred = slope * x

    ss_res = np.sum((y - y_pred) ** 2)
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    r2 = np.nan if ss_tot == 0 else 1 - ss_res / ss_tot

    x_line = np.linspace(0, max(np.nanmax(x), np.nanmax(y)) * 1.05, 300)
    y_line = slope * x_line

    dof = max(len(x) - 1, 1)
    sigma2 = ss_res / dof
    se_line = np.sqrt(sigma2 * (x_line ** 2) / denom)
    ci = 1.96 * se_line

    return slope, r2, x_line, y_line, ci


def save_multi_formats(fig, outbase, dpi=300):
    fig.savefig(f"{outbase}.png", dpi=dpi, bbox_inches="tight")
    fig.savefig(f"{outbase}.pdf", bbox_inches="tight")
    fig.savefig(f"{outbase}.svg", bbox_inches="tight")


def scatter_plot(
    df,
    x_col,
    y_col,
    xlabel,
    ylabel,
    outbase,
    colors,
    fixed_max=None,
):
    data = df[[x_col, y_col, "Dataset"]].replace([np.inf, -np.inf], np.nan).dropna()

    x_all = data[x_col].to_numpy(dtype=float)
    y_all = data[y_col].to_numpy(dtype=float)

    fig, ax = plt.subplots(figsize=(6.4, 5.6))

    for dataset, sub in data.groupby("Dataset", sort=True):
        ax.scatter(
            sub[x_col],
            sub[y_col],
            s=18,
            alpha=0.55,
            color=colors.get(dataset, "gray"),
            edgecolors="none",
        )

    slope, r2, x_line, y_line, ci = fit_through_origin(x_all, y_all)

    if fixed_max is not None:
        max_val = fixed_max
    else:
        max_val = np.nanmax([np.nanmax(x_all), np.nanmax(y_all)]) * 1.08
        if not np.isfinite(max_val) or max_val <= 0:
            max_val = 1.0

    ax.plot(
        [0, max_val],
        [0, max_val],
        linestyle="--",
        linewidth=1.4,
    )

    if np.isfinite(slope):
        valid_line = x_line <= max_val
        ax.plot(
            x_line[valid_line],
            y_line[valid_line],
            linewidth=1.8,
        )
        ax.fill_between(
            x_line[valid_line],
            (y_line - ci)[valid_line],
            (y_line + ci)[valid_line],
            alpha=0.16,
            linewidth=0,
        )

        txt = f"y = {slope:.2f}x + 0.00\n$R^2$ = {r2:.3f}"
    else:
        txt = "fit unavailable"

    ax.text(
        0.05,
        0.94,
        txt,
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=12,
        bbox=dict(facecolor="white", edgecolor="lightgray", alpha=0.85),
    )

    ax.set_xlim(0, max_val)
    ax.set_ylim(0, max_val)
    ax.set_xlabel(xlabel, fontsize=13)
    ax.set_ylabel(ylabel, fontsize=13)
    ax.tick_params(labelsize=11)

    plt.tight_layout()
    save_multi_formats(fig, outbase)
    plt.close(fig)

    print(f"Saved: {outbase}.png/.pdf/.svg")


def histogram_plot(df, outbase):
    col = "Full_Only_Coverage (%)"
    data = pd.to_numeric(df[col], errors="coerce").replace([np.inf, -np.inf], np.nan).dropna()

    fig, ax = plt.subplots(figsize=(6.4, 5.2))

    weights = np.ones(len(data)) * 100.0 / len(data)

    ax.hist(
        data,
        bins=50,
        range=(0, 50),
        weights=weights,
        color="gray",
        edgecolor="black",
        linewidth=0.7,
    )

    ax.set_xlim(0, 50)
    ax.set_xlabel("Unfiltered (coverage %)", fontsize=13)
    ax.set_ylabel("Frequency (%)", fontsize=13)
    ax.tick_params(labelsize=11)

    plt.tight_layout()
    save_multi_formats(fig, outbase)
    plt.close(fig)

    print(f"Saved: {outbase}.png/.pdf/.svg")


def ranking_plot(df, outbase):
    col = "Full_Only_Coverage (%)"
    data = pd.to_numeric(df[col], errors="coerce").replace([np.inf, -np.inf], np.nan).dropna()
    ranked = np.sort(data.to_numpy(dtype=float))
    ranks = np.arange(1, len(ranked) + 1)

    fig, ax = plt.subplots(figsize=(6.0, 4.6))

    ax.plot(ranks, ranked, linewidth=1.6)
    ax.axhline(5, linestyle="--", linewidth=1.4)

    ax.set_xlabel("Rank", fontsize=13)
    ax.set_ylabel("Unfiltered (coverage %)", fontsize=13)
    ax.tick_params(labelsize=11)

    plt.tight_layout()
    save_multi_formats(fig, outbase)
    plt.close(fig)

    print(f"Saved: {outbase}.png/.pdf/.svg")


def legend_only(outbase, colors):
    handles = [
        Line2D(
            [0], [0],
            marker="o",
            linestyle="none",
            markersize=8,
            markerfacecolor=colors["Dataset 1"],
            markeredgecolor="none",
            label="Dataset 1",
        ),
        Line2D(
            [0], [0],
            marker="o",
            linestyle="none",
            markersize=8,
            markerfacecolor=colors["Dataset 2"],
            markeredgecolor="none",
            label="Dataset 2",
        ),
        Line2D(
            [0], [0],
            marker="o",
            linestyle="none",
            markersize=8,
            markerfacecolor=colors["Dataset 3"],
            markeredgecolor="none",
            label="Dataset 3",
        ),
        Line2D(
            [0], [0],
            marker="o",
            linestyle="none",
            markersize=8,
            markerfacecolor=colors["Dataset 4"],
            markeredgecolor="none",
            label="Dataset 4",
        ),
        Line2D(
            [0], [0],
            linewidth=1.8,
            label="Regression line",
        ),
        Line2D(
            [0], [0],
            linestyle="--",
            linewidth=1.4,
            label="Y=X",
        ),
    ]

    fig, ax = plt.subplots(figsize=(4.8, 2.3))
    ax.axis("off")
    ax.legend(
        handles=handles,
        loc="center",
        frameon=True,
        ncol=1,
        fontsize=11,
    )

    plt.tight_layout()
    save_multi_formats(fig, outbase)
    plt.close(fig)

    print(f"Saved: {outbase}.png/.pdf/.svg")


def main():
    parser = argparse.ArgumentParser(
        description="Create separate alignment comparison plots from all four datasets."
    )
    parser.add_argument("--base-dir", required=True)
    parser.add_argument(
        "--datasets",
        nargs="+",
        type=int,
        default=[1, 2, 3, 4],
    )
    parser.add_argument(
        "--size",
        type=int,
        default=128,
    )
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = load_all_datasets(
        base_dir=args.base_dir,
        datasets=args.datasets,
        size=args.size,
    )

    combined_csv = outdir / "new_bbert_384H_genome_coverage_comparison_all_datasets_with_derived_columns.csv"
    df.to_csv(combined_csv, index=False)
    print(f"Saved combined CSV: {combined_csv}")

    colors = {
        "Dataset 1": "#9ecae1",
        "Dataset 2": "#fdae6b",
        "Dataset 3": "#74c476",
        "Dataset 4": "#fb6a4a",
    }

    scatter_plot(
        df=df,
        x_col="Full_Coverage (%)",
        y_col="Classified_Coverage (%)",
        xlabel="Unfiltered (coverage %)",
        ylabel="After BBERT (coverage %)",
        outbase=outdir / "panel_a_coverage_scatter",
        colors=colors,
        fixed_max=105,
    )

    histogram_plot(
        df=df,
        outbase=outdir / "panel_b_full_only_coverage_histogram",
    )

    ranking_plot(
        df=df,
        outbase=outdir / "panel_b_inset_full_only_coverage_ranking",
    )

    scatter_plot(
        df=df,
        x_col="Full_Gap_from_covered (%)",
        y_col="Classified_Gap_from_covered (%)",
        xlabel="Unfiltered (gap %)",
        ylabel="After BBERT (gap %)",
        outbase=outdir / "panel_c_gap_scatter",
        colors=colors,
    )

    scatter_plot(
        df=df,
        x_col="Full_Mismatch_from_covered (%)",
        y_col="Classified_Mismatch_from_covered (%)",
        xlabel="Unfiltered (mismatch %)",
        ylabel="After BBERT (mismatch %)",
        outbase=outdir / "panel_d_mismatch_scatter",
        colors=colors,
    )

    legend_only(
        outbase=outdir / "panel_legend_only",
        colors=colors,
    )

    print("Done.")


if __name__ == "__main__":
    main()
