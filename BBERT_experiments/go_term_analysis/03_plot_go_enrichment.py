#!/usr/bin/env python3
"""Create 15 GO-enrichment volcano panels for TP/FN or TN/FP statistics.

The correct-classification group is blue/right. The error group is red/left.
Terms that do not pass both the fold-change and BH-FDR cutoffs are grey.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


ONTOLOGY_ORDER = ["process", "component", "function"]
ONTOLOGY_TITLES = {
    "process": "Biological Process",
    "component": "Cellular Component",
    "function": "Molecular Function",
}
ONTOLOGY_FILE_NAMES = {
    "process": "biological_process",
    "component": "cellular_component",
    "function": "molecular_function",
}

COLOR_ERROR = "#e41a1c"
COLOR_CORRECT = "#1f78b4"
COLOR_OTHER = "#bdbdbd"
CUTOFF_COLOR = "#6baed6"

REQUIRED_COLUMNS = {
    "ontology",
    "level",
    "go_id",
    "go_name",
    "correct_group",
    "error_group",
    "log2_fold_change",
    "fisher_p_value",
    "fdr_bh",
    "minus_log10_fdr",
    "enrichment_category",
    "label_rank_within_direction",
}


def save_all_formats(figure: plt.Figure, prefix: Path) -> None:
    prefix.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(prefix.with_suffix(".png"), dpi=300, bbox_inches="tight")
    figure.savefig(prefix.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(prefix.with_suffix(".svg"), bbox_inches="tight")


def choose_axis_limits(statistics: pd.DataFrame) -> tuple[float, float]:
    finite_x = (
        statistics["log2_fold_change"]
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
    )
    finite_y = (
        statistics["minus_log10_fdr"]
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
    )
    if finite_x.empty or finite_y.empty:
        raise ValueError("No finite values are available for plotting")

    x_limit = float(
        np.ceil(max(abs(float(finite_x.min())), abs(float(finite_x.max())), 1.0))
    )
    y_max = max(2.0, float(finite_y.max()))
    y_step = 10.0 if y_max >= 50 else 5.0 if y_max >= 20 else 1.0
    y_limit = float(np.ceil(y_max / y_step) * y_step)
    return x_limit, y_limit


def wrap_term_name(name: str, width: int = 30) -> str:
    return "\n".join(textwrap.wrap(str(name), width=width))


def selected_labels(
    panel: pd.DataFrame,
    category: str,
    top_n: int,
) -> pd.DataFrame:
    return (
        panel[panel["enrichment_category"].eq(category)]
        .sort_values(
            ["fdr_bh", "fisher_p_value", "go_id"],
            kind="mergesort",
        )
        .head(top_n)
    )


def add_direction_labels(
    axis: plt.Axes,
    panel: pd.DataFrame,
    category: str,
    top_n: int,
    x_limit: float,
    y_limit: float,
    left_side: bool,
) -> None:
    labels = selected_labels(panel, category, top_n)
    if labels.empty:
        return

    labels = labels.sort_values(
        ["minus_log10_fdr", "log2_fold_change"],
        ascending=[False, True],
        kind="mergesort",
    )
    text_x = -0.97 * x_limit if left_side else 0.97 * x_limit
    horizontal_alignment = "right" if left_side else "left"
    top_y = 0.95 * y_limit
    bottom_y = 0.10 * y_limit
    text_y_positions = (
        np.array([top_y])
        if len(labels) == 1
        else np.linspace(top_y, bottom_y, len(labels))
    )

    for text_y, row in zip(text_y_positions, labels.itertuples(index=False)):
        axis.annotate(
            wrap_term_name(row.go_name),
            xy=(row.log2_fold_change, row.minus_log10_fdr),
            xytext=(text_x, text_y),
            textcoords="data",
            fontsize=8,
            ha=horizontal_alignment,
            va="center",
            arrowprops={
                "arrowstyle": "-",
                "linewidth": 0.55,
                "color": "0.45",
            },
            annotation_clip=False,
        )


def draw_panel(
    axis: plt.Axes,
    panel: pd.DataFrame,
    level: int,
    correct_group: str,
    error_group: str,
    fdr_threshold: float,
    fold_change_threshold: float,
    top_n_per_direction: int,
    x_limit: float,
    y_limit: float,
    show_legend: bool,
) -> None:
    correct_category = f"{correct_group}-Enriched"
    error_category = f"{error_group}-Enriched"

    other = panel["enrichment_category"].eq("Neither")
    error_enriched = panel["enrichment_category"].eq(error_category)
    correct_enriched = panel["enrichment_category"].eq(correct_category)

    axis.scatter(
        panel.loc[other, "log2_fold_change"],
        panel.loc[other, "minus_log10_fdr"],
        s=14,
        color=COLOR_OTHER,
        alpha=0.70,
        linewidths=0,
        rasterized=True,
        zorder=1,
    )
    axis.scatter(
        panel.loc[error_enriched, "log2_fold_change"],
        panel.loc[error_enriched, "minus_log10_fdr"],
        s=22,
        color=COLOR_ERROR,
        alpha=0.90,
        linewidths=0,
        rasterized=True,
        zorder=2,
    )
    axis.scatter(
        panel.loc[correct_enriched, "log2_fold_change"],
        panel.loc[correct_enriched, "minus_log10_fdr"],
        s=22,
        color=COLOR_CORRECT,
        alpha=0.90,
        linewidths=0,
        rasterized=True,
        zorder=2,
    )

    axis.axvline(
        -fold_change_threshold,
        color=CUTOFF_COLOR,
        linestyle="--",
        linewidth=1.0,
    )
    axis.axvline(
        fold_change_threshold,
        color=CUTOFF_COLOR,
        linestyle="--",
        linewidth=1.0,
    )
    axis.axhline(
        -np.log10(fdr_threshold),
        color=CUTOFF_COLOR,
        linestyle="--",
        linewidth=1.0,
    )

    axis.set_xlim(-x_limit, x_limit)
    axis.set_ylim(0, y_limit)
    axis.set_xlabel(
        f"log2({correct_group}_norm / {error_group}_norm)",
        fontsize=11,
    )
    axis.set_ylabel("−log10(BH-FDR)", fontsize=11)
    axis.set_title(f"Level {level}", fontsize=15, loc="left", pad=8)
    axis.tick_params(labelsize=9)
    axis.grid(False)

    add_direction_labels(
        axis=axis,
        panel=panel,
        category=error_category,
        top_n=top_n_per_direction,
        x_limit=x_limit,
        y_limit=y_limit,
        left_side=True,
    )
    add_direction_labels(
        axis=axis,
        panel=panel,
        category=correct_category,
        top_n=top_n_per_direction,
        x_limit=x_limit,
        y_limit=y_limit,
        left_side=False,
    )

    if show_legend:
        axis.legend(
            handles=[
                Line2D(
                    [0],
                    [0],
                    marker="o",
                    linestyle="none",
                    markerfacecolor=COLOR_ERROR,
                    markeredgecolor="none",
                    markersize=6,
                    label=f"{error_group}-enriched",
                ),
                Line2D(
                    [0],
                    [0],
                    marker="o",
                    linestyle="none",
                    markerfacecolor=COLOR_CORRECT,
                    markeredgecolor="none",
                    markersize=6,
                    label=f"{correct_group}-enriched",
                ),
                Line2D(
                    [0],
                    [0],
                    marker="o",
                    linestyle="none",
                    markerfacecolor=COLOR_OTHER,
                    markeredgecolor="none",
                    markersize=6,
                    label="Inside cutoff / not significant",
                ),
            ],
            loc="upper center",
            frameon=False,
            fontsize=8,
            ncol=3,
        )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--statistics", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--figure-prefix", required=True)
    parser.add_argument("--fdr-threshold", type=float, default=0.05)
    parser.add_argument("--fold-change-threshold", type=float, default=1.0)
    parser.add_argument("--top-n-per-direction", type=int, default=10)
    parser.add_argument("--no-legend", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not 0 < args.fdr_threshold < 1:
        raise ValueError("--fdr-threshold must be between 0 and 1")
    if args.fold_change_threshold <= 0:
        raise ValueError("--fold-change-threshold must be positive")
    if args.top_n_per_direction < 0:
        raise ValueError("--top-n-per-direction cannot be negative")

    statistics = pd.read_csv(args.statistics)
    missing = REQUIRED_COLUMNS - set(statistics.columns)
    if missing:
        raise ValueError(
            f"{args.statistics} is missing columns: {sorted(missing)}"
        )

    correct_groups = statistics["correct_group"].dropna().astype(str).unique()
    error_groups = statistics["error_group"].dropna().astype(str).unique()
    if len(correct_groups) != 1 or len(error_groups) != 1:
        raise ValueError(
            "Statistics must contain exactly one correct_group and one error_group"
        )
    correct_group = correct_groups[0]
    error_group = error_groups[0]

    statistics["ontology"] = statistics["ontology"].astype(str)
    statistics["level"] = pd.to_numeric(
        statistics["level"], errors="raise"
    ).astype(int)
    statistics["go_id"] = statistics["go_id"].astype(str)
    statistics["go_name"] = statistics["go_name"].fillna("UNKNOWN").astype(str)
    for column in (
        "log2_fold_change",
        "fisher_p_value",
        "fdr_bh",
        "minus_log10_fdr",
    ):
        statistics[column] = pd.to_numeric(statistics[column], errors="raise")

    expected_panels = {
        (ontology, level)
        for ontology in ONTOLOGY_ORDER
        for level in range(1, 6)
    }
    observed_panels = set(
        statistics[["ontology", "level"]].itertuples(index=False, name=None)
    )
    missing_panels = sorted(expected_panels - observed_panels)
    if missing_panels:
        raise ValueError(f"Missing ontology/level panels: {missing_panels}")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    x_limit, y_limit = choose_axis_limits(statistics)
    manifest_rows: list[dict[str, object]] = []

    for ontology in ONTOLOGY_ORDER:
        for level in range(1, 6):
            panel = statistics[
                statistics["ontology"].eq(ontology)
                & statistics["level"].eq(level)
            ].copy()

            figure, axis = plt.subplots(
                figsize=(9.0, 6.4), constrained_layout=True
            )
            draw_panel(
                axis=axis,
                panel=panel,
                level=level,
                correct_group=correct_group,
                error_group=error_group,
                fdr_threshold=args.fdr_threshold,
                fold_change_threshold=args.fold_change_threshold,
                top_n_per_direction=args.top_n_per_direction,
                x_limit=x_limit,
                y_limit=y_limit,
                show_legend=not args.no_legend,
            )

            prefix = args.output_dir / (
                f"{args.figure_prefix}_"
                f"{ONTOLOGY_FILE_NAMES[ontology]}_level_{level}"
            )
            save_all_formats(figure, prefix)
            plt.close(figure)

            correct_category = f"{correct_group}-Enriched"
            error_category = f"{error_group}-Enriched"
            manifest_rows.append(
                {
                    "ontology": ontology,
                    "ontology_title": ONTOLOGY_TITLES[ontology],
                    "level": level,
                    "correct_group": correct_group,
                    "error_group": error_group,
                    "number_of_terms": len(panel),
                    "correct_enriched_terms": int(
                        panel["enrichment_category"].eq(correct_category).sum()
                    ),
                    "error_enriched_terms": int(
                        panel["enrichment_category"].eq(error_category).sum()
                    ),
                    "fold_change_threshold": args.fold_change_threshold,
                    "fdr_threshold": args.fdr_threshold,
                    "shared_x_limit": x_limit,
                    "shared_y_limit": y_limit,
                    "png": str(prefix.with_suffix(".png")),
                    "pdf": str(prefix.with_suffix(".pdf")),
                    "svg": str(prefix.with_suffix(".svg")),
                }
            )
            print(
                f"[DONE] {ONTOLOGY_TITLES[ontology]}, level {level}: "
                f"{prefix}.{{png,pdf,svg}}"
            )

    manifest_path = (
        args.output_dir / f"{args.figure_prefix}_panels_manifest.csv"
    )
    pd.DataFrame(manifest_rows).to_csv(manifest_path, index=False)
    print(f"[DONE] Panel manifest: {manifest_path}")


if __name__ == "__main__":
    main()
