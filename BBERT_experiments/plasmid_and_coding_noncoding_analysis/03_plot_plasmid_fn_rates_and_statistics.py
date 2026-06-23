#!/usr/bin/env python3
"""Plot Figure S10 and calculate the corresponding statistical tests."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from scipy.stats import (
    fisher_exact,
    ks_2samp,
    mannwhitneyu,
    shapiro,
    ttest_ind,
)


GROUP_PLASMID = "Plasmid"
GROUP_CHROM_WITH = "Chromosome from organism with plasmid"
GROUP_CHROM_WITHOUT = "Chromosome from organism without plasmid"

GROUP_ORDER = [
    GROUP_PLASMID,
    GROUP_CHROM_WITH,
    GROUP_CHROM_WITHOUT,
]

DISPLAY_LABELS = {
    GROUP_PLASMID: "Plasmid",
    GROUP_CHROM_WITH: "Chromosome in organisms\nwith plasmid",
    GROUP_CHROM_WITHOUT: "Chromosome in organisms\nwithout plasmid",
}

PAIR_ORDER = [
    (GROUP_PLASMID, GROUP_CHROM_WITH),
    (GROUP_PLASMID, GROUP_CHROM_WITHOUT),
    (GROUP_CHROM_WITH, GROUP_CHROM_WITHOUT),
]

COLORS = ["#66c2a5", "#fc8d62", "#8da0cb"]


def p_text(p_value: float) -> str:
    if np.isnan(p_value):
        return "NA"
    if p_value == 0 or p_value < 1e-300:
        return "<1e-300"
    return f"{p_value:.2e}"


def stars(p_value: float) -> str:
    if np.isnan(p_value):
        return "NA"
    if p_value < 1e-4:
        return "****"
    if p_value < 1e-3:
        return "***"
    if p_value < 1e-2:
        return "**"
    if p_value < 0.05:
        return "*"
    return "ns"


def run_statistics(
    rates: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    values = {
        group: (
            rates.loc[
                rates["analysis_group"].eq(group),
                "FN_rate",
            ]
            .dropna()
            .astype(float)
            .to_numpy()
        )
        for group in GROUP_ORDER
    }

    shapiro_rows = []
    for group in GROUP_ORDER:
        group_values = values[group]
        if len(group_values) >= 3:
            statistic, p_value = shapiro(group_values)
        else:
            statistic, p_value = np.nan, np.nan

        shapiro_rows.append(
            {
                "analysis_group": group,
                "number_of_organisms": len(group_values),
                "shapiro_wilk_statistic": statistic,
                "shapiro_wilk_p_value": p_value,
            }
        )

    pairwise_rows = []
    pooled = (
        rates.groupby("analysis_group", observed=True)[
            ["FN_count", "TP_count"]
        ]
        .sum()
        .reindex(GROUP_ORDER)
    )

    for group_a, group_b in PAIR_ORDER:
        values_a = values[group_a]
        values_b = values[group_b]

        t_statistic, t_p = ttest_ind(
            values_a,
            values_b,
            equal_var=False,
        )
        mw_statistic, mw_p = mannwhitneyu(
            values_a,
            values_b,
            alternative="two-sided",
        )
        ks_statistic, ks_p = ks_2samp(
            values_a,
            values_b,
            alternative="two-sided",
            method="auto",
        )

        fn_a = int(pooled.loc[group_a, "FN_count"])
        tp_a = int(pooled.loc[group_a, "TP_count"])
        fn_b = int(pooled.loc[group_b, "FN_count"])
        tp_b = int(pooled.loc[group_b, "TP_count"])

        odds_ratio, fisher_p = fisher_exact(
            [[fn_a, tp_a], [fn_b, tp_b]],
            alternative="two-sided",
        )

        pairwise_rows.extend(
            [
                {
                    "group_a": group_a,
                    "group_b": group_b,
                    "test": "Welch t-test",
                    "analysis_unit": "organism-level FN rates",
                    "statistic": t_statistic,
                    "odds_ratio": np.nan,
                    "p_value": t_p,
                },
                {
                    "group_a": group_a,
                    "group_b": group_b,
                    "test": "Mann-Whitney U",
                    "analysis_unit": "organism-level FN rates",
                    "statistic": mw_statistic,
                    "odds_ratio": np.nan,
                    "p_value": mw_p,
                },
                {
                    "group_a": group_a,
                    "group_b": group_b,
                    "test": "Kolmogorov-Smirnov",
                    "analysis_unit": "organism-level FN rates",
                    "statistic": ks_statistic,
                    "odds_ratio": np.nan,
                    "p_value": ks_p,
                },
                {
                    "group_a": group_a,
                    "group_b": group_b,
                    "test": "Fisher exact",
                    "analysis_unit": "pooled FN/TP read-pair counts",
                    "statistic": np.nan,
                    "odds_ratio": odds_ratio,
                    "p_value": fisher_p,
                    "FN_group_a": fn_a,
                    "TP_group_a": tp_a,
                    "FN_group_b": fn_b,
                    "TP_group_b": tp_b,
                },
            ]
        )

    return pd.DataFrame(shapiro_rows), pd.DataFrame(pairwise_rows)


def add_bracket(
    axis: plt.Axes,
    x1: float,
    x2: float,
    y: float,
    height: float,
    label: str,
) -> None:
    axis.plot(
        [x1, x1, x2, x2],
        [y, y + height, y + height, y],
        color="black",
        linewidth=1.2,
        clip_on=False,
    )
    axis.text(
        (x1 + x2) / 2,
        y + height + 0.005,
        label,
        ha="center",
        va="bottom",
        fontsize=12,
    )


def draw_boxplot(
    axis: plt.Axes,
    rates: pd.DataFrame,
    pairwise: pd.DataFrame,
    random_seed: int,
) -> None:
    rng = np.random.default_rng(random_seed)

    data = [
        rates.loc[
            rates["analysis_group"].eq(group),
            "FN_rate",
        ].to_numpy(dtype=float)
        for group in GROUP_ORDER
    ]

    boxplot = axis.boxplot(
        data,
        positions=np.arange(3),
        widths=0.55,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#555555", "linewidth": 1.5},
        whiskerprops={"color": "#666666", "linewidth": 1.1},
        capprops={"color": "#666666", "linewidth": 1.1},
        boxprops={"color": "#666666", "linewidth": 1.1},
    )

    for patch, color in zip(boxplot["boxes"], COLORS):
        patch.set_facecolor(color)
        patch.set_alpha(0.9)

    for position, group_values in enumerate(data):
        jitter = rng.normal(0, 0.055, size=len(group_values))
        axis.scatter(
            np.full(len(group_values), position) + jitter,
            group_values,
            s=18,
            color="black",
            alpha=0.55,
            linewidths=0,
            zorder=3,
        )

    mann_whitney = pairwise[
        pairwise["test"].eq("Mann-Whitney U")
    ].set_index(["group_a", "group_b"])

    bracket_y = [1.00, 1.075, 1.15]
    positions = {group: index for index, group in enumerate(GROUP_ORDER)}

    for (group_a, group_b), y in zip(PAIR_ORDER, bracket_y):
        p_value = float(
            mann_whitney.loc[(group_a, group_b), "p_value"]
        )
        add_bracket(
            axis,
            positions[group_a],
            positions[group_b],
            y,
            0.012,
            stars(p_value),
        )

    axis.set_ylabel("False negative rate", fontsize=13)
    axis.set_xticks(
        np.arange(3),
        [DISPLAY_LABELS[group] for group in GROUP_ORDER],
        rotation=-55,
        ha="left",
        rotation_mode="anchor",
        fontsize=10,
    )
    axis.set_ylim(0, 1.23)
    axis.set_yticks(np.arange(0, 1.01, 0.2))
    axis.tick_params(axis="y", labelsize=10)
    axis.grid(False)

    for spine in axis.spines.values():
        spine.set_linewidth(1.0)


def table_contents(
    pairwise: pd.DataFrame,
) -> tuple[list[str], list[str], list[list[str]]]:
    row_tests = [
        ("Welch t-test", "Welch t-test"),
        ("Mann-Whitney U", "Mann-Whitney U"),
        ("Kolmogorov-Smirnov", "Kolmogorov-Smirnov"),
        ("Fisher exact", "Fisher exact"),
    ]
    column_labels = [
        "Plasmid vs\nchromosome with plasmid",
        "Plasmid vs\nchromosome without plasmid",
        "Chromosome with vs\nwithout plasmid",
    ]

    lookup = pairwise.set_index(["group_a", "group_b", "test"])
    values = []

    for test_key, _row_label in row_tests:
        row = []
        for group_a, group_b in PAIR_ORDER:
            result = lookup.loc[(group_a, group_b, test_key)]
            value = f"p = {p_text(float(result['p_value']))}"
            if test_key == "Fisher exact":
                value += (
                    f"\nOR = {float(result['odds_ratio']):.3g}"
                )
            row.append(value)
        values.append(row)

    return (
        [label for _key, label in row_tests],
        column_labels,
        values,
    )


def draw_table(
    axis: plt.Axes,
    pairwise: pd.DataFrame,
) -> None:
    row_labels, column_labels, values = table_contents(pairwise)
    axis.axis("off")

    table = axis.table(
        cellText=values,
        rowLabels=row_labels,
        colLabels=column_labels,
        cellLoc="left",
        rowLoc="left",
        loc="center",
        bbox=[0, 0, 1, 1],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9.5)
    table.scale(1, 1.5)

    for cell in table.get_celld().values():
        cell.set_edgecolor("black")
        cell.set_linewidth(0.9)
        cell.PAD = 0.03


def save_all_formats(
    figure: plt.Figure,
    output_prefix: Path,
) -> None:
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(
        output_prefix.with_suffix(".png"),
        dpi=300,
        bbox_inches="tight",
    )
    figure.savefig(
        output_prefix.with_suffix(".pdf"),
        bbox_inches="tight",
    )
    figure.savefig(
        output_prefix.with_suffix(".svg"),
        bbox_inches="tight",
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--organism-rates", required=True, type=Path)
    parser.add_argument("--shapiro-output", required=True, type=Path)
    parser.add_argument("--pairwise-output", required=True, type=Path)
    parser.add_argument("--plot-prefix", required=True, type=Path)
    parser.add_argument("--table-prefix", required=True, type=Path)
    parser.add_argument("--combined-prefix", required=True, type=Path)
    parser.add_argument("--random-seed", type=int, default=42)
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    rates = pd.read_csv(args.organism_rates)
    required = {
        "organism_name",
        "analysis_group",
        "TP_count",
        "FN_count",
        "FN_rate",
    }
    missing = required - set(rates.columns)
    if missing:
        raise ValueError(
            f"{args.organism_rates} is missing columns: {sorted(missing)}"
        )

    missing_groups = [
        group
        for group in GROUP_ORDER
        if group not in set(rates["analysis_group"])
    ]
    if missing_groups:
        raise ValueError(
            f"Missing Figure S10 groups: {missing_groups}"
        )

    shapiro_results, pairwise_results = run_statistics(rates)

    args.shapiro_output.parent.mkdir(parents=True, exist_ok=True)
    args.pairwise_output.parent.mkdir(parents=True, exist_ok=True)
    shapiro_results.to_csv(args.shapiro_output, index=False)
    pairwise_results.to_csv(args.pairwise_output, index=False)

    plot_figure, plot_axis = plt.subplots(figsize=(5.2, 5.8))
    draw_boxplot(
        plot_axis,
        rates,
        pairwise_results,
        args.random_seed,
    )
    plot_figure.subplots_adjust(
        left=0.16,
        right=0.98,
        top=0.98,
        bottom=0.32,
    )
    save_all_formats(plot_figure, args.plot_prefix)
    plt.close(plot_figure)

    table_figure, table_axis = plt.subplots(figsize=(9.4, 3.9))
    draw_table(table_axis, pairwise_results)
    save_all_formats(table_figure, args.table_prefix)
    plt.close(table_figure)

    combined_figure = plt.figure(figsize=(13.4, 5.8))
    grid = GridSpec(
        1,
        2,
        figure=combined_figure,
        width_ratios=[0.9, 1.8],
        wspace=0.1,
    )
    combined_plot = combined_figure.add_subplot(grid[0, 0])
    combined_table = combined_figure.add_subplot(grid[0, 1])

    draw_boxplot(
        combined_plot,
        rates,
        pairwise_results,
        args.random_seed,
    )
    draw_table(combined_table, pairwise_results)

    combined_figure.subplots_adjust(
        left=0.06,
        right=0.99,
        top=0.98,
        bottom=0.31,
    )
    save_all_formats(combined_figure, args.combined_prefix)
    plt.close(combined_figure)

    print("[DONE] Shapiro-Wilk tests:")
    print(shapiro_results.to_string(index=False))
    print("\n[DONE] Pairwise tests:")
    print(pairwise_results.to_string(index=False))
    print(f"\n[DONE] Wrote: {args.shapiro_output}")
    print(f"[DONE] Wrote: {args.pairwise_output}")
    print(f"[DONE] Figure prefix: {args.plot_prefix}")
    print(f"[DONE] Table prefix: {args.table_prefix}")
    print(f"[DONE] Combined prefix: {args.combined_prefix}")


if __name__ == "__main__":
    main()
