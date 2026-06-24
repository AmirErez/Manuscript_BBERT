#!/usr/bin/env python3
"""Compute GO enrichment statistics for TP/FN or TN/FP count tables.

The correct-classification group is always the numerator/right/blue group:

* bacterial analysis: TP versus FN
* eukaryotic analysis: TN versus FP

Benjamini-Hochberg correction is applied independently inside each ontology and
GO-depth panel.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


BASE_REQUIRED_COLUMNS = {"ontology", "level", "go_id", "go_name"}
ONTOLOGY_ORDER = {"process": 0, "component": 1, "function": 2}


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    p_values = np.asarray(p_values, dtype=float)
    if p_values.ndim != 1:
        raise ValueError("p_values must be one-dimensional")
    if np.isnan(p_values).any() or ((p_values < 0) | (p_values > 1)).any():
        raise ValueError("p_values must be finite values between 0 and 1")

    number_of_tests = len(p_values)
    if number_of_tests == 0:
        return np.array([], dtype=float)

    order = np.argsort(p_values, kind="mergesort")
    ranked = p_values[order]
    adjusted_ranked = ranked * number_of_tests / np.arange(
        1, number_of_tests + 1
    )
    adjusted_ranked = np.minimum.accumulate(adjusted_ranked[::-1])[::-1]
    adjusted_ranked = np.clip(adjusted_ranked, 0.0, 1.0)

    adjusted = np.empty(number_of_tests, dtype=float)
    adjusted[order] = adjusted_ranked
    return adjusted


def compute_panel_statistics(
    panel: pd.DataFrame,
    correct_group: str,
    error_group: str,
    pseudocount: float,
    fdr_threshold: float,
    fold_change_threshold: float,
) -> pd.DataFrame:
    panel = panel.copy()
    for column in (correct_group, error_group):
        panel[column] = pd.to_numeric(panel[column], errors="raise").astype(int)

    if (panel[[correct_group, error_group]] < 0).any().any():
        raise ValueError(
            f"{correct_group} and {error_group} counts must be non-negative"
        )

    correct_total = int(panel[correct_group].sum())
    error_total = int(panel[error_group].sum())
    if correct_total == 0 or error_total == 0:
        raise ValueError(
            f"Panel {panel['ontology'].iloc[0]} level {panel['level'].iloc[0]} "
            f"has {correct_group}_total={correct_total} and "
            f"{error_group}_total={error_total}"
        )

    panel["correct_group"] = correct_group
    panel["error_group"] = error_group
    panel["correct_count"] = panel[correct_group]
    panel["error_count"] = panel[error_group]
    panel["correct_total_at_level"] = correct_total
    panel["error_total_at_level"] = error_total
    panel["correct_other"] = correct_total - panel["correct_count"]
    panel["error_other"] = error_total - panel["error_count"]
    panel["correct_norm"] = panel["correct_count"] / correct_total
    panel["error_norm"] = panel["error_count"] / error_total

    panel["log2_fold_change"] = np.log2(
        (panel["correct_norm"] + pseudocount)
        / (panel["error_norm"] + pseudocount)
    )

    odds_ratios: list[float] = []
    two_sided_p_values: list[float] = []
    one_sided_p_values: list[float] = []
    directions: list[str] = []

    for row in panel.itertuples(index=False):
        table = [
            [int(row.correct_count), int(row.correct_other)],
            [int(row.error_count), int(row.error_other)],
        ]
        odds_ratio, two_sided_p = fisher_exact(
            table,
            alternative="two-sided",
        )

        if odds_ratio > 1:
            direction = f"{correct_group}_enriched"
            one_sided_alternative = "greater"
        elif odds_ratio < 1:
            direction = f"{error_group}_enriched"
            one_sided_alternative = "less"
        else:
            direction = "no_direction"
            one_sided_alternative = None

        if one_sided_alternative is None:
            one_sided_p = 1.0
        else:
            _one_sided_or, one_sided_p = fisher_exact(
                table,
                alternative=one_sided_alternative,
            )

        odds_ratios.append(float(odds_ratio))
        two_sided_p_values.append(float(two_sided_p))
        one_sided_p_values.append(float(one_sided_p))
        directions.append(direction)

    panel["fisher_odds_ratio_correct_vs_error"] = odds_ratios
    panel["fisher_p_value"] = two_sided_p_values
    panel["fdr_bh"] = benjamini_hochberg(panel["fisher_p_value"].to_numpy())

    panel["direction"] = directions
    panel["p_enrich_one_sided"] = one_sided_p_values
    panel["q_enrich_BH"] = benjamini_hochberg(
        panel["p_enrich_one_sided"].to_numpy()
    )

    tiny = np.finfo(float).tiny
    panel["minus_log10_p_value"] = -np.log10(
        panel["fisher_p_value"].clip(lower=tiny)
    )
    panel["minus_log10_fdr"] = -np.log10(
        panel["fdr_bh"].clip(lower=tiny)
    )
    panel["significant_fdr"] = panel["fdr_bh"].lt(fdr_threshold)

    correct_category = f"{correct_group}-Enriched"
    error_category = f"{error_group}-Enriched"
    panel["enrichment_category"] = "Neither"
    panel.loc[
        panel["significant_fdr"]
        & panel["log2_fold_change"].gt(fold_change_threshold),
        "enrichment_category",
    ] = correct_category
    panel.loc[
        panel["significant_fdr"]
        & panel["log2_fold_change"].lt(-fold_change_threshold),
        "enrichment_category",
    ] = error_category

    panel["label_rank_within_direction"] = pd.Series(
        pd.NA,
        index=panel.index,
        dtype="Int64",
    )
    for category in (error_category, correct_category):
        category_index = (
            panel.loc[panel["enrichment_category"].eq(category)]
            .sort_values(
                ["fdr_bh", "fisher_p_value", "go_id"],
                kind="mergesort",
            )
            .index
        )
        panel.loc[category_index, "label_rank_within_direction"] = np.arange(
            1, len(category_index) + 1
        )

    return panel


def make_summary(statistics: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    correct_group = str(statistics["correct_group"].iloc[0])
    error_group = str(statistics["error_group"].iloc[0])
    correct_category = f"{correct_group}-Enriched"
    error_category = f"{error_group}-Enriched"

    for (ontology, level), panel in statistics.groupby(
        ["ontology", "level"], sort=False
    ):
        rows.append(
            {
                "ontology": ontology,
                "level": int(level),
                "correct_group": correct_group,
                "error_group": error_group,
                "number_of_terms": len(panel),
                "correct_total_at_level": int(
                    panel["correct_total_at_level"].iloc[0]
                ),
                "error_total_at_level": int(
                    panel["error_total_at_level"].iloc[0]
                ),
                "significant_fdr_terms": int(panel["significant_fdr"].sum()),
                "correct_enriched_terms": int(
                    panel["enrichment_category"].eq(correct_category).sum()
                ),
                "error_enriched_terms": int(
                    panel["enrichment_category"].eq(error_category).sum()
                ),
                "minimum_fisher_p_value": float(
                    panel["fisher_p_value"].min()
                ),
                "minimum_fdr_bh": float(panel["fdr_bh"].min()),
            }
        )
    return pd.DataFrame(rows)


def make_top_terms(statistics: pd.DataFrame, top_n: int) -> pd.DataFrame:
    enriched = statistics[statistics["enrichment_category"].ne("Neither")].copy()
    enriched = enriched[
        enriched["label_rank_within_direction"].notna()
        & enriched["label_rank_within_direction"].le(top_n)
    ].copy()
    return enriched.sort_values(
        [
            "ontology_order",
            "level",
            "enrichment_category",
            "label_rank_within_direction",
        ],
        kind="mergesort",
    )


def make_publication_table(
    statistics: pd.DataFrame,
    correct_group: str,
    error_group: str,
) -> pd.DataFrame:
    """Create the combined exact-format Table S9 output."""
    table = statistics.copy()
    table["panel"] = (
        "GO_" + table["ontology"].astype(str)
        + "_level" + table["level"].astype(int).astype(str)
    )
    table["GO_term"] = table["go_name"]
    table["count_total"] = table[correct_group] + table[error_group]

    output = pd.DataFrame(
        {
            "panel": table["panel"],
            "GO_term": table["GO_term"],
            "go_id": table["go_id"],
            "count_total": table["count_total"],
            f"count_{correct_group}": table[correct_group],
            f"count_{error_group}": table[error_group],
            f"{correct_group}_total_all_categories": (
                table["correct_total_at_level"]
            ),
            f"{error_group}_total_all_categories": (
                table["error_total_at_level"]
            ),
            f"odds_ratio_{correct_group}_vs_{error_group}": (
                table["fisher_odds_ratio_correct_vs_error"]
            ),
            "direction": table["direction"],
            "p_two_sided": table["fisher_p_value"],
            "p_enrich_one_sided": table["p_enrich_one_sided"],
            "q_enrich_BH": table["q_enrich_BH"],
        }
    )

    output["ontology_order"] = table["ontology"].map(ONTOLOGY_ORDER)
    output["level"] = table["level"].to_numpy()
    output = output.sort_values(
        ["ontology_order", "level", "q_enrich_BH", "p_enrich_one_sided", "go_id"],
        kind="mergesort",
    ).drop(columns=["ontology_order", "level"])
    return output.reset_index(drop=True)


def write_panel_tables(
    statistics: pd.DataFrame,
    panel_tables_dir: Path,
    correct_group: str,
    error_group: str,
) -> None:
    """Write one exact-format CSV per ontology/depth panel."""
    panel_tables_dir.mkdir(parents=True, exist_ok=True)

    for (ontology, level), panel in statistics.groupby(
        ["ontology", "level"],
        sort=False,
    ):
        panel = panel.copy().sort_values(
            ["q_enrich_BH", "p_enrich_one_sided", "go_id"],
            kind="mergesort",
        )
        term_column = f"GO_{ontology}_level{int(level)}"
        output = pd.DataFrame(
            {
                term_column: panel["go_name"],
                "count_total": panel[correct_group] + panel[error_group],
                f"count_{correct_group}": panel[correct_group],
                f"count_{error_group}": panel[error_group],
                f"{correct_group}_total_all_categories": (
                    panel["correct_total_at_level"]
                ),
                f"{error_group}_total_all_categories": (
                    panel["error_total_at_level"]
                ),
                f"odds_ratio_{correct_group}_vs_{error_group}": (
                    panel["fisher_odds_ratio_correct_vs_error"]
                ),
                "direction": panel["direction"],
                "p_two_sided": panel["fisher_p_value"],
                "p_enrich_one_sided": panel["p_enrich_one_sided"],
                "q_enrich_BH": panel["q_enrich_BH"],
            }
        )
        output_path = panel_tables_dir / f"{term_column}.csv"
        output.to_csv(output_path, index=False)
        print(f"[DONE] Wrote panel Table S9: {output_path}")

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True, type=Path)
    parser.add_argument("--correct-group", required=True)
    parser.add_argument("--error-group", required=True)
    parser.add_argument("--statistics-output", required=True, type=Path)
    parser.add_argument("--summary-output", required=True, type=Path)
    parser.add_argument("--top-output", required=True, type=Path)
    parser.add_argument("--table-output", required=True, type=Path)
    parser.add_argument(
        "--panel-tables-dir",
        type=Path,
        default=None,
        help=(
            "Optional directory for 15 separate exact-format Table S9 CSVs, "
            "one per ontology/depth panel."
        ),
    )
    parser.add_argument("--fdr-threshold", type=float, default=0.05)
    parser.add_argument("--fold-change-threshold", type=float, default=1.0)
    parser.add_argument("--pseudocount", type=float, default=1e-10)
    parser.add_argument("--top-n", type=int, default=10)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not 0 < args.fdr_threshold < 1:
        raise ValueError("--fdr-threshold must be between 0 and 1")
    if args.fold_change_threshold <= 0:
        raise ValueError("--fold-change-threshold must be positive")
    if args.pseudocount <= 0:
        raise ValueError("--pseudocount must be positive")
    if args.top_n < 1:
        raise ValueError("--top-n must be positive")

    correct_group = args.correct_group.strip().upper()
    error_group = args.error_group.strip().upper()
    if correct_group == error_group:
        raise ValueError("--correct-group and --error-group must differ")

    counts = pd.read_csv(args.counts)
    required_columns = BASE_REQUIRED_COLUMNS | {correct_group, error_group}
    missing = required_columns - set(counts.columns)
    if missing:
        raise ValueError(f"{args.counts} is missing columns: {sorted(missing)}")

    counts["ontology"] = counts["ontology"].astype(str)
    counts["level"] = pd.to_numeric(counts["level"], errors="raise").astype(int)
    counts["go_id"] = counts["go_id"].astype(str)
    counts["go_name"] = counts["go_name"].fillna("UNKNOWN").astype(str)

    unknown_ontologies = sorted(set(counts["ontology"]) - set(ONTOLOGY_ORDER))
    if unknown_ontologies:
        raise ValueError(f"Unknown ontology values: {unknown_ontologies}")

    panels: list[pd.DataFrame] = []
    for (_ontology, _level), panel in counts.groupby(
        ["ontology", "level"], sort=False
    ):
        panels.append(
            compute_panel_statistics(
                panel=panel,
                correct_group=correct_group,
                error_group=error_group,
                pseudocount=args.pseudocount,
                fdr_threshold=args.fdr_threshold,
                fold_change_threshold=args.fold_change_threshold,
            )
        )

    statistics = pd.concat(panels, ignore_index=True)
    statistics["ontology_order"] = statistics["ontology"].map(ONTOLOGY_ORDER)
    statistics = statistics.sort_values(
        ["ontology_order", "level", "fdr_bh", "fisher_p_value", "go_id"],
        kind="mergesort",
    ).reset_index(drop=True)

    summary = make_summary(statistics)
    summary["ontology_order"] = summary["ontology"].map(ONTOLOGY_ORDER)
    summary = summary.sort_values(
        ["ontology_order", "level"], kind="mergesort"
    ).drop(columns="ontology_order")

    top_terms = make_top_terms(statistics, args.top_n)
    publication_table = make_publication_table(
        statistics=statistics,
        correct_group=correct_group,
        error_group=error_group,
    )

    statistics_output = statistics.drop(columns="ontology_order")
    top_output = top_terms.drop(columns="ontology_order")

    for output in (
        args.statistics_output,
        args.summary_output,
        args.top_output,
        args.table_output,
    ):
        output.parent.mkdir(parents=True, exist_ok=True)

    statistics_output.to_csv(args.statistics_output, index=False)
    summary.to_csv(args.summary_output, index=False)
    top_output.to_csv(args.top_output, index=False)
    publication_table.to_csv(args.table_output, index=False)
    if args.panel_tables_dir is not None:
        write_panel_tables(
            statistics=statistics,
            panel_tables_dir=args.panel_tables_dir,
            correct_group=correct_group,
            error_group=error_group,
        )

    print("[DONE] GO enrichment summary:")
    print(summary.to_string(index=False))
    print(f"\n[DONE] Wrote: {args.statistics_output}")
    print(f"[DONE] Wrote: {args.summary_output}")
    print(f"[DONE] Wrote: {args.top_output}")
    print(f"[DONE] Wrote: {args.table_output}")


if __name__ == "__main__":
    main()
