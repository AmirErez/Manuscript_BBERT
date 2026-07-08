#!/usr/bin/env python3
"""
Plot classifier performance comparisons from TableS3-BBERT_BERTAX_TIARA_REMME_comparison.xlsx.

The script reads bacterial-read classification results from the four *_bac sheets:
BBERT_bac, REMME_bac, BERTax_bac and Tiara_bac. It plots accuracy, precision,
recall and AUROC as four panels. Each bar is the mean across the 10 datasets,
with individual dataset values overlaid as scatter points and the mean ± sample
standard deviation annotated on the bar.

The bottom row adds dataset-level coding and frame comparisons for BBERT and
REMME:
  * coding: accuracy, precision and recall from BBERT_coding and REMME_coding
  * frame: accuracy, precision and recall from BBERT_frame and REMME_frame

Outputs are written as PNG, SVG and PDF.

Example:
    python plot_four_model_metrics.py \
        --input TableS3-BBERT_BERTAX_TIARA_REMME_comparison.xlsx \
        --output-prefix BBERT_REMME_BERTax_Tiara_metric_comparison
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# Keep text editable in vector graphics where possible.
matplotlib.rcParams["font.family"] = "Arial"
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["pdf.fonttype"] = 42


BAC_MODELS = ["BBERT", "REMME", "BERTax", "Tiara"]
BAC_SHEETS = {
    "BBERT": "BBERT_bac",
    "REMME": "REMME_bac",
    "BERTax": "BERTax_bac",
    "Tiara": "Tiara_bac",
}
BAC_METRICS = ["accuracy", "precision", "recall", "AUROC"]
METRIC_TITLES = {
    "accuracy": "Accuracy",
    "precision": "Precision",
    "recall": "Recall",
    "AUROC": "AUROC",
    "f1": "F1",
}

PAIR_MODELS = ["BBERT", "REMME"]
CODING_SHEETS = {"BBERT": "BBERT_coding", "REMME": "REMME_coding"}
FRAME_SHEETS = {"BBERT": "BBERT_frame", "REMME": "REMME_frame"}
CODING_METRICS = ["accuracy", "precision", "recall"]
FRAME_METRICS = ["accuracy", "precision", "recall"]

# Model color families. The top-row bars use these base colors; bottom-row
# paired metrics use lighter/darker variants within the same model family.
BASE_COLORS = {
    "BBERT": (0.20, 0.46, 0.65),
    "REMME": (0.20, 0.62, 0.58),
    "BERTax": (0.88, 0.39, 0.38),
    "Tiara": (0.88, 0.50, 0.17),
}


def lighten(rgb: tuple[float, float, float], amount: float) -> tuple[float, float, float]:
    """Blend an RGB color with white by the given amount, where 0 leaves it unchanged."""
    return tuple((1.0 - amount) * c + amount for c in rgb)


PAIR_COLORS = {
    "BBERT": {
        "accuracy": BASE_COLORS["BBERT"],
        "precision": lighten(BASE_COLORS["BBERT"], 0.28),
        "recall": lighten(BASE_COLORS["BBERT"], 0.50),
        "f1": lighten(BASE_COLORS["BBERT"], 0.42),
    },
    "REMME": {
        "accuracy": BASE_COLORS["REMME"],
        "precision": lighten(BASE_COLORS["REMME"], 0.28),
        "recall": lighten(BASE_COLORS["REMME"], 0.50),
        "f1": lighten(BASE_COLORS["REMME"], 0.42),
    },
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create a 3x2 metric comparison figure for BBERT, REMME, BERTax and Tiara."
    )
    parser.add_argument(
        "--input",
        default="TableS3-BBERT_BERTAX_TIARA_REMME_comparison.xlsx",
        help="Input Excel workbook containing *_bac, *_coding and *_frame tabs.",
    )
    parser.add_argument(
        "--output-prefix",
        default="BBERT_REMME_BERTax_Tiara_metric_comparison",
        help="Output prefix; .png, .svg and .pdf will be appended.",
    )
    parser.add_argument("--dpi", type=int, default=300, help="DPI for PNG output.")
    parser.add_argument("--fig-width", type=float, default=12.0, help="Figure width in inches.")
    parser.add_argument("--fig-height", type=float, default=13.5, help="Figure height in inches.")
    return parser.parse_args()


def load_long_table(workbook: Path, sheet_map: dict[str, str], metrics: list[str]) -> pd.DataFrame:
    """Load a set of model sheets into a validated long-format table."""
    if not workbook.exists():
        raise FileNotFoundError(f"Input workbook not found: {workbook}")

    frames = []
    for model, sheet in sheet_map.items():
        df = pd.read_excel(workbook, sheet_name=sheet)
        missing = [col for col in metrics if col not in df.columns]
        if missing:
            raise ValueError(f"Sheet {sheet!r} is missing required columns: {missing}")

        id_col = "dataset" if "dataset" in df.columns else df.columns[0]
        sub = df[[id_col, *metrics]].copy()
        sub = sub.rename(columns={id_col: "dataset"})
        sub["model"] = model
        frames.append(sub)

    long_df = pd.concat(frames, ignore_index=True)
    for metric in metrics:
        long_df[metric] = pd.to_numeric(long_df[metric], errors="raise")

    dataset_counts = long_df.groupby("model")["dataset"].nunique()
    if not (dataset_counts == dataset_counts.iloc[0]).all():
        raise ValueError(f"Different numbers of datasets per model: {dataset_counts.to_dict()}")

    return long_df


def mean_std(long_df: pd.DataFrame, model: str, metric: str) -> tuple[float, float]:
    vals = long_df.loc[long_df["model"] == model, metric].to_numpy(dtype=float)
    return float(vals.mean()), float(vals.std(ddof=1))


def annotate_value(ax: plt.Axes, y: float, mean: float, std: float, fontsize: int = 9) -> None:
    label = f"{mean * 100:.1f}% ± {std * 100:.1f}%"
    if mean >= 0.34:
        text_x = 0.035
        color = "white"
    else:
        text_x = min(mean + 0.025, 0.95)
        color = "black"
    ax.text(
        text_x,
        y,
        label,
        color=color,
        fontsize=fontsize,
        fontweight="bold",
        va="center",
        ha="left",
        zorder=6,
    )


def finish_score_axis(ax: plt.Axes, title: str) -> None:
    ax.set_title(title, fontsize=15, pad=9)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0", "0.25", "0.50", "0.75", "1.00"], fontsize=10)
    ax.grid(axis="x", color="0.85", linewidth=0.8, zorder=1)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlabel("Score", fontsize=11, labelpad=6)


def add_bac_metric_panel(ax: plt.Axes, long_df: pd.DataFrame, metric: str) -> None:
    y = np.arange(len(BAC_MODELS) - 1, -1, -1)
    means = []
    stds = []
    for model in BAC_MODELS:
        m, s = mean_std(long_df, model, metric)
        means.append(m)
        stds.append(s)

    ax.barh(
        y,
        means,
        xerr=stds,
        capsize=4,
        color=[BASE_COLORS[model] for model in BAC_MODELS],
        edgecolor="black",
        linewidth=1.0,
        height=0.68,
        zorder=2,
    )

    rng = np.random.default_rng(7)
    for i, model in enumerate(BAC_MODELS):
        vals = long_df.loc[long_df["model"] == model, metric].to_numpy(dtype=float)
        jitter = rng.uniform(-0.16, 0.16, size=len(vals))
        ax.scatter(
            vals,
            np.full_like(vals, y[i], dtype=float) + jitter,
            color="black",
            alpha=0.65,
            s=25,
            zorder=5,
            edgecolors="none",
            linewidths=0,
        )
        annotate_value(ax, y[i], means[i], stds[i])

    ax.set_yticks(y)
    ax.set_yticklabels(BAC_MODELS, fontsize=11)
    finish_score_axis(ax, METRIC_TITLES[metric])


def add_pair_metric_panel(
    ax: plt.Axes,
    long_df: pd.DataFrame,
    metrics: list[str],
    title: str,
) -> None:
    """Plot two-model, multi-metric dataset-level comparison in one panel."""
    entries: list[tuple[str, str]] = []
    labels: list[str] = []
    raw_y: list[float] = []

    # Order within these two-model panels is metric-first, model-second:
    # BBERT accuracy, REMME accuracy, BBERT precision, REMME precision, etc.
    # Because horizontal-bar axes place larger y values higher, we build positions
    # from top to bottom and then invert them.
    pos = 0.0
    for metric in metrics:
        for model in PAIR_MODELS:
            entries.append((model, metric))
            labels.append(f"{model} {METRIC_TITLES[metric]}")
            raw_y.append(pos)
            pos += 1.0
        pos += 0.65  # visual gap between metric groups

    raw_y_arr = np.asarray(raw_y, dtype=float)
    y = raw_y_arr.max() - raw_y_arr

    means = []
    stds = []
    colors = []
    for model, metric in entries:
        m, s = mean_std(long_df, model, metric)
        means.append(m)
        stds.append(s)
        colors.append(PAIR_COLORS[model][metric])

    ax.barh(
        y,
        means,
        xerr=stds,
        capsize=4,
        color=colors,
        edgecolor="black",
        linewidth=1.0,
        height=0.58,
        zorder=2,
    )

    rng = np.random.default_rng(17)
    for i, (model, metric) in enumerate(entries):
        vals = long_df.loc[long_df["model"] == model, metric].to_numpy(dtype=float)
        jitter = rng.uniform(-0.13, 0.13, size=len(vals))
        ax.scatter(
            vals,
            np.full_like(vals, y[i], dtype=float) + jitter,
            color="black",
            alpha=0.65,
            s=24,
            zorder=5,
            edgecolors="none",
            linewidths=0,
        )
        annotate_value(ax, y[i], means[i], stds[i], fontsize=8)

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=10)
    finish_score_axis(ax, title)


def make_figure(
    bac_df: pd.DataFrame,
    coding_df: pd.DataFrame,
    frame_df: pd.DataFrame,
    fig_width: float,
    fig_height: float,
) -> plt.Figure:
    fig, axes = plt.subplots(
        3,
        2,
        figsize=(fig_width, fig_height),
        constrained_layout=False,
    )

    upper_axes = [axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]]
    for ax, metric in zip(upper_axes, BAC_METRICS):
        add_bac_metric_panel(ax, bac_df, metric)

    add_pair_metric_panel(axes[2, 0], coding_df, CODING_METRICS, "Coding: accuracy, precision and recall")
    add_pair_metric_panel(axes[2, 1], frame_df, FRAME_METRICS, "Frame: accuracy, precision and recall")

    axes[0, 0].set_ylabel("Bacterial reads", fontsize=12, labelpad=10)
    axes[1, 0].set_ylabel("Bacterial reads", fontsize=12, labelpad=10)
    axes[2, 0].set_ylabel("Coding", fontsize=12, labelpad=10)
    axes[2, 1].set_ylabel("Frame", fontsize=12, labelpad=10)

    fig.suptitle(
        "Classifier performance across 10 benchmark datasets",
        fontsize=18,
        y=0.99,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.965), h_pad=2.1, w_pad=2.4)
    return fig


def main() -> None:
    args = parse_args()
    workbook = Path(args.input)
    output_prefix = Path(args.output_prefix)

    bac_df = load_long_table(workbook, BAC_SHEETS, BAC_METRICS)
    coding_df = load_long_table(workbook, CODING_SHEETS, CODING_METRICS)
    frame_df = load_long_table(workbook, FRAME_SHEETS, FRAME_METRICS)

    fig = make_figure(bac_df, coding_df, frame_df, args.fig_width, args.fig_height)

    for ext in ["png", "svg", "pdf"]:
        fig.savefig(f"{output_prefix}.{ext}", format=ext, bbox_inches="tight", dpi=args.dpi)

    plt.close(fig)


if __name__ == "__main__":
    main()
