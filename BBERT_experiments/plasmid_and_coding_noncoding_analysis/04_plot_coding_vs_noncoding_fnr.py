#!/usr/bin/env python3

"""Compute and plot organism-level coding versus noncoding false-negative rates.

For each bacterial organism and coding category:

    false_negative_rate = FN / (TP + FN)

The statistical tests reproduce those described for Figure S8: independent
Student t-test, Mann-Whitney U test, and two-sample Kolmogorov-Smirnov test.
The plotted significance label is based on the Mann-Whitney U p-value.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import ks_2samp, mannwhitneyu, ttest_ind


CATEGORY_ORDER = ["Coding", "Non-coding"]
CATEGORY_COLORS = ["#E99675", "#93A4C8"]
REQUIRED_COLUMNS = {
    "source",
    "true_label",
    "coding_status",
    "confusion_type",
}


def load_annotated_datasets(paths: list[Path]) -> pd.DataFrame:
    frames = []
    usecols = [
        "dataset",
        "source",
        "true_label",
        "coding_status",
        "confusion_type",
    ]

    for index, path in enumerate(paths, start=1):
        if not path.is_file():
            raise FileNotFoundError(path)

        header = pd.read_csv(path, nrows=0)
        missing = sorted(REQUIRED_COLUMNS - set(header.columns))
        if missing:
            raise ValueError(f"{path} is missing required columns: {missing}")

        current_usecols = [column for column in usecols if column in header.columns]
        print(f"Loading annotated pairs: {path}")
        frame = pd.read_csv(path, usecols=current_usecols)
        if "dataset" not in frame.columns:
            frame.insert(0, "dataset", index)
        frames.append(frame)

    combined = pd.concat(frames, ignore_index=True)
    print(f"Combined annotated pairs: {len(combined):,}")
    return combined


def compute_organism_false_negative_rates(
    annotated: pd.DataFrame,
    min_reads_per_group: int,
) -> pd.DataFrame:
    required = {
        "dataset",
        "source",
        "true_label",
        "coding_status",
        "confusion_type",
    }
    missing = sorted(required - set(annotated.columns))
    if missing:
        raise ValueError(f"Missing required annotated columns: {missing}")

    bacterial = annotated.loc[
        annotated["true_label"].eq("Bacteria")
        & annotated["coding_status"].isin(CATEGORY_ORDER)
        & annotated["confusion_type"].isin(["TP", "FN"]),
        ["dataset", "source", "coding_status", "confusion_type"],
    ].copy()

    if bacterial.empty:
        raise ValueError("No bacterial TP/FN observations with coding annotations")

    bacterial["is_tp"] = bacterial["confusion_type"].eq("TP").astype(int)
    bacterial["is_fn"] = bacterial["confusion_type"].eq("FN").astype(int)

    rates = (
        bacterial.groupby(
            ["dataset", "source", "coding_status"],
            as_index=False,
            observed=True,
        )
        .agg(
            true_positives=("is_tp", "sum"),
            false_negatives=("is_fn", "sum"),
            total_bacterial_pairs=("confusion_type", "size"),
        )
    )

    expected_total = rates["true_positives"] + rates["false_negatives"]
    if not expected_total.equals(rates["total_bacterial_pairs"]):
        raise AssertionError("TP + FN does not equal total bacterial pairs")

    rates = rates.loc[
        rates["total_bacterial_pairs"].ge(min_reads_per_group)
    ].copy()

    rates["false_negative_rate"] = (
        rates["false_negatives"]
        / (rates["true_positives"] + rates["false_negatives"])
    )

    rates["coding_status"] = pd.Categorical(
        rates["coding_status"],
        categories=CATEGORY_ORDER,
        ordered=True,
    )
    rates.sort_values(
        ["coding_status", "dataset", "source"],
        inplace=True,
    )
    rates.reset_index(drop=True, inplace=True)

    return rates


def run_statistical_tests(rates: pd.DataFrame) -> pd.DataFrame:
    coding = rates.loc[
        rates["coding_status"].eq("Coding"), "false_negative_rate"
    ].dropna().to_numpy(dtype=float)
    noncoding = rates.loc[
        rates["coding_status"].eq("Non-coding"), "false_negative_rate"
    ].dropna().to_numpy(dtype=float)

    if len(coding) < 2 or len(noncoding) < 2:
        raise ValueError(
            "At least two organism-level values are required in each category"
        )

    student = ttest_ind(coding, noncoding, equal_var=True)
    mwu = mannwhitneyu(coding, noncoding, alternative="two-sided")
    ks = ks_2samp(coding, noncoding)

    return pd.DataFrame(
        [
            {
                "test": "Independent Student t-test",
                "statistic": float(student.statistic),
                "p_value": float(student.pvalue),
                "n_coding": len(coding),
                "n_noncoding": len(noncoding),
            },
            {
                "test": "Mann-Whitney U",
                "statistic": float(mwu.statistic),
                "p_value": float(mwu.pvalue),
                "n_coding": len(coding),
                "n_noncoding": len(noncoding),
            },
            {
                "test": "Kolmogorov-Smirnov",
                "statistic": float(ks.statistic),
                "p_value": float(ks.pvalue),
                "n_coding": len(coding),
                "n_noncoding": len(noncoding),
            },
        ]
    )


def make_pvalue_label(p_value: float) -> str:
    if not np.isfinite(p_value):
        return "p unavailable"
    if p_value == 0:
        return "p<1e-300"
    if p_value < 1e-100:
        exponent = int(math.floor((-math.log10(p_value)) / 10.0) * 10)
        exponent = max(exponent, 1)
        return f"p<1e-{exponent}"
    if p_value < 0.001:
        return f"p={p_value:.1e}"
    return f"p={p_value:.3g}"


def plot_rates(
    rates: pd.DataFrame,
    mwu_p_value: float,
    output_prefix: Path,
    random_seed: int,
    p_label: str | None,
) -> None:
    values = [
        rates.loc[
            rates["coding_status"].eq(category), "false_negative_rate"
        ].dropna().to_numpy(dtype=float)
        for category in CATEGORY_ORDER
    ]

    fig, ax = plt.subplots(figsize=(4.6, 6.2))

    box = ax.boxplot(
        values,
        positions=[0, 1],
        widths=0.82,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#6f6f6f", "linewidth": 2.0},
        whiskerprops={"color": "#777777", "linewidth": 1.8},
        capprops={"color": "#777777", "linewidth": 1.8},
        boxprops={"edgecolor": "#777777", "linewidth": 1.8},
    )

    for patch, color in zip(box["boxes"], CATEGORY_COLORS):
        patch.set_facecolor(color)
        patch.set_alpha(0.95)

    rng = np.random.default_rng(random_seed)
    for position, y_values in enumerate(values):
        jitter = rng.uniform(-0.13, 0.13, size=len(y_values))
        ax.scatter(
            position + jitter,
            y_values,
            s=8,
            c="#202020",
            alpha=0.55,
            linewidths=0,
            zorder=3,
        )

    label = p_label if p_label is not None else make_pvalue_label(mwu_p_value)
    ax.text(
        0.02,
        0.985,
        label,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=22,
    )

    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(0, 1.0)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(CATEGORY_ORDER, fontsize=20)
    ax.set_yticks(np.arange(0.2, 1.01, 0.2))
    ax.tick_params(axis="y", labelsize=17, width=1.6, length=5)
    ax.tick_params(axis="x", width=1.6, length=5)
    ax.set_ylabel("False negative rate", fontsize=22)
    ax.set_xlabel("")
    ax.grid(False)

    for spine in ax.spines.values():
        spine.set_linewidth(1.8)

    fig.tight_layout()
    output_prefix.parent.mkdir(parents=True, exist_ok=True)

    for suffix in ["png", "pdf", "svg"]:
        path = output_prefix.with_suffix(f".{suffix}")
        if suffix == "png":
            fig.savefig(path, dpi=300, bbox_inches="tight")
        else:
            fig.savefig(path, bbox_inches="tight")
        print(f"Saved: {path}")

    plt.close(fig)


def save_summary(rates: pd.DataFrame, output_path: Path) -> None:
    summary = (
        rates.groupby("coding_status", observed=True)
        .agg(
            n_organism_values=("false_negative_rate", "size"),
            mean_false_negative_rate=("false_negative_rate", "mean"),
            median_false_negative_rate=("false_negative_rate", "median"),
            q1_false_negative_rate=(
                "false_negative_rate",
                lambda values: values.quantile(0.25),
            ),
            q3_false_negative_rate=(
                "false_negative_rate",
                lambda values: values.quantile(0.75),
            ),
            min_false_negative_rate=("false_negative_rate", "min"),
            max_false_negative_rate=("false_negative_rate", "max"),
            total_bacterial_pairs=("total_bacterial_pairs", "sum"),
            total_false_negatives=("false_negatives", "sum"),
        )
        .reset_index()
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(output_path, index=False)
    print(f"Saved: {output_path}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Calculate organism-level coding/noncoding false-negative rates "
            "from shared new-BBERT truth/CDS annotations."
        )
    )
    parser.add_argument(
        "--truth-csv",
        action="append",
        required=True,
        type=Path,
        help="Annotation CSV from shared_bbert_processing. Repeat per dataset.",
    )
    parser.add_argument("--rates-output", required=True, type=Path)
    parser.add_argument("--wide-rates-output", required=True, type=Path)
    parser.add_argument("--statistics-output", required=True, type=Path)
    parser.add_argument("--summary-output", required=True, type=Path)
    parser.add_argument("--plot-prefix", required=True, type=Path)
    parser.add_argument("--min-reads-per-group", type=int, default=1)
    parser.add_argument("--random-seed", type=int, default=1)
    parser.add_argument(
        "--p-label",
        default=None,
        help="Optional literal plot label, for example p<1e-150.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    if args.min_reads_per_group < 1:
        raise ValueError("--min-reads-per-group must be positive")

    annotated = load_annotated_datasets(args.truth_csv)
    rates = compute_organism_false_negative_rates(
        annotated=annotated,
        min_reads_per_group=args.min_reads_per_group,
    )

    args.rates_output.parent.mkdir(parents=True, exist_ok=True)
    rates.to_csv(args.rates_output, index=False)
    print(f"Saved: {args.rates_output}")

    paired = rates.pivot_table(
        index=["dataset", "source"],
        columns="coding_status",
        values="false_negative_rate",
        observed=True,
    ).reset_index()
    paired.columns.name = None
    args.wide_rates_output.parent.mkdir(parents=True, exist_ok=True)
    paired.to_csv(args.wide_rates_output, index=False)
    print(f"Saved: {args.wide_rates_output}")

    statistics = run_statistical_tests(rates)
    args.statistics_output.parent.mkdir(parents=True, exist_ok=True)
    statistics.to_csv(args.statistics_output, index=False)
    print(f"Saved: {args.statistics_output}")
    print(statistics.to_string(index=False))

    save_summary(rates, args.summary_output)

    mwu_p_value = float(
        statistics.loc[
            statistics["test"].eq("Mann-Whitney U"),
            "p_value",
        ].iloc[0]
    )
    plot_rates(
        rates=rates,
        mwu_p_value=mwu_p_value,
        output_prefix=args.plot_prefix,
        random_seed=args.random_seed,
        p_label=args.p_label,
    )

    print("Organism-level values by category:")
    print(rates["coding_status"].value_counts(sort=False).to_string())
    print(
        "Total bacterial paired observations used: "
        f"{rates['total_bacterial_pairs'].sum():,}"
    )


if __name__ == "__main__":
    main()
