#!/usr/bin/env python3
"""Compute organism-level plasmid/chromosome BBERT false-negative rates.

The script reads BBERT truth/classification CSV in chunks. For every
coding bacterial read pair it:

1. Uses confusion_type (and verifies it against is_bact).
2. Extracts the source replicon accession from normalized_id.
3. Looks up whether the replicon is a plasmid.
4. Looks up whether the source organism has any plasmid.
5. Assigns one of the three Figure S10 groups.
6. Adds the read pair to the organism-level TP/FN counts.

"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd


GROUP_PLASMID = "Plasmid"
GROUP_CHROM_WITH = "Chromosome from organism with plasmid"
GROUP_CHROM_WITHOUT = "Chromosome from organism without plasmid"

GROUP_ORDER = [
    GROUP_PLASMID,
    GROUP_CHROM_WITH,
    GROUP_CHROM_WITHOUT,
]

REQUIRED_TRUTH_COLUMNS = {
    "normalized_id",
    "source",
    "coding_status",
    "true_label",
    "confusion_type",
    "is_bact",
}

REQUIRED_REFERENCE_COLUMNS = {
    "organism_name",
    "sequence_header",
    "is_plasmid",
}

REQUIRED_ORGANISM_COLUMNS = {
    "organism_name",
    "has_plasmid",
}


def require_columns(
    columns: list[str] | pd.Index,
    required: set[str],
    description: str,
) -> None:
    missing = required - set(columns)
    if missing:
        raise ValueError(
            f"{description} is missing required columns: {sorted(missing)}"
        )


def parse_bool(series: pd.Series, column_name: str) -> pd.Series:
    """Parse Boolean values without treating the string 'False' as true."""
    if pd.api.types.is_bool_dtype(series):
        return series.astype(bool)

    normalized = series.astype(str).str.strip().str.lower()
    mapping = {
        "true": True,
        "false": False,
        "1": True,
        "0": False,
    }
    invalid = sorted(set(normalized) - set(mapping))
    if invalid:
        raise ValueError(
            f"Column {column_name!r} contains invalid Boolean values: "
            f"{invalid[:10]}"
        )
    return normalized.map(mapping).astype(bool)


def extract_replicon_accession(normalized_ids: pd.Series) -> pd.Series:
    """Remove the final read-number and suffix fields from normalized_id."""
    parts = normalized_ids.astype(str).str.strip().str.rsplit(
        "_",
        n=2,
        expand=True,
    )

    if parts.shape[1] != 3:
        raise ValueError(
            "normalized_id values must end with two underscore-delimited fields."
        )

    invalid = (
        parts[0].isna()
        | parts[1].isna()
        | parts[2].isna()
        | parts[0].eq("")
        | parts[1].eq("")
        | parts[2].eq("")
    )
    if invalid.any():
        examples = normalized_ids.loc[invalid].head(10).tolist()
        raise ValueError(
            "Could not extract reference replicon accessions from normalized_id. "
            f"Examples: {examples}"
        )

    return parts[0]


def load_reference_tables(
    reference_map_path: Path,
    organism_status_path: Path,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    reference_map = pd.read_csv(
        reference_map_path,
        usecols=["organism_name", "sequence_header", "is_plasmid"],
    )
    organism_status = pd.read_csv(
        organism_status_path,
        usecols=["organism_name", "has_plasmid"],
    )

    require_columns(
        reference_map.columns,
        REQUIRED_REFERENCE_COLUMNS,
        str(reference_map_path),
    )
    require_columns(
        organism_status.columns,
        REQUIRED_ORGANISM_COLUMNS,
        str(organism_status_path),
    )

    reference_map = reference_map.rename(
        columns={
            "organism_name": "source",
            "sequence_header": "replicon",
        }
    )
    reference_map["source"] = reference_map["source"].astype(str)
    reference_map["replicon"] = reference_map["replicon"].astype(str)
    reference_map["is_plasmid"] = parse_bool(
        reference_map["is_plasmid"],
        "is_plasmid",
    )

    duplicate_reference_keys = reference_map.duplicated(
        ["source", "replicon"],
        keep=False,
    )
    if duplicate_reference_keys.any():
        examples = reference_map.loc[
            duplicate_reference_keys,
            ["source", "replicon"],
        ].head(10)
        raise ValueError(
            "The plasmid reference map contains duplicate source/replicon keys. "
            f"Examples: {examples.to_dict(orient='records')}"
        )

    organism_status = organism_status.rename(
        columns={"organism_name": "source"}
    )
    organism_status["source"] = organism_status["source"].astype(str)
    organism_status["has_plasmid"] = parse_bool(
        organism_status["has_plasmid"],
        "has_plasmid",
    )

    duplicate_organisms = organism_status["source"].duplicated(keep=False)
    if duplicate_organisms.any():
        examples = (
            organism_status.loc[duplicate_organisms, "source"]
            .head(10)
            .tolist()
        )
        raise ValueError(
            "The organism plasmid-status table contains duplicate organisms. "
            f"Examples: {examples}"
        )

    recomputed = (
        reference_map.groupby("source", as_index=False, sort=False)["is_plasmid"]
        .any()
        .rename(columns={"is_plasmid": "recomputed_has_plasmid"})
    )
    consistency = organism_status.merge(
        recomputed,
        on="source",
        how="outer",
        validate="one_to_one",
        indicator=True,
    )
    inconsistent = consistency[
        consistency["_merge"].ne("both")
        | (
            consistency["has_plasmid"]
            != consistency["recomputed_has_plasmid"]
        )
    ]
    if not inconsistent.empty:
        raise ValueError(
            "bacterial_organism_plasmid_status.csv is inconsistent with the "
            "sequence-level plasmid map. Examples: "
            f"{inconsistent.head(10).to_dict(orient='records')}"
        )

    return reference_map, organism_status


def assign_analysis_group(
    is_plasmid: pd.Series,
    has_plasmid: pd.Series,
) -> np.ndarray:
    return np.select(
        [
            is_plasmid,
            (~is_plasmid) & has_plasmid,
        ],
        [
            GROUP_PLASMID,
            GROUP_CHROM_WITH,
        ],
        default=GROUP_CHROM_WITHOUT,
    )


def append_unmapped(
    unmapped: pd.DataFrame,
    output_path: Path,
    first_write: bool,
) -> bool:
    if unmapped.empty:
        return first_write

    output_path.parent.mkdir(parents=True, exist_ok=True)
    columns = [
        "truth_csv",
        "normalized_id",
        "source",
        "replicon",
        "coding_status",
        "true_label",
        "confusion_type",
        "mapping_problem",
    ]
    unmapped[columns].to_csv(
        output_path,
        mode="w" if first_write else "a",
        header=first_write,
        index=False,
    )
    return False


def make_long_rate_table(
    counts: Counter,
) -> pd.DataFrame:
    keys = sorted(
        {
            (source, analysis_group, has_plasmid, is_plasmid)
            for (
                source,
                analysis_group,
                has_plasmid,
                is_plasmid,
                _confusion,
            ) in counts
        },
        key=lambda item: (GROUP_ORDER.index(item[1]), item[0]),
    )

    rows = []
    for source, group, has_plasmid, is_plasmid in keys:
        tp = int(
            counts[
                (
                    source,
                    group,
                    has_plasmid,
                    is_plasmid,
                    "TP",
                )
            ]
        )
        fn = int(
            counts[
                (
                    source,
                    group,
                    has_plasmid,
                    is_plasmid,
                    "FN",
                )
            ]
        )
        total = tp + fn
        if total == 0:
            continue

        rows.append(
            {
                "organism_name": source,
                "analysis_group": group,
                "has_plasmid": bool(has_plasmid),
                "is_plasmid": bool(is_plasmid),
                "TP_count": tp,
                "FN_count": fn,
                "classified_bacterial_read_pairs": total,
                "FN_rate": fn / total,
            }
        )

    return pd.DataFrame(rows)


def make_wide_rate_table(long_rates: pd.DataFrame) -> pd.DataFrame:
    organisms = (
        long_rates[["organism_name", "has_plasmid"]]
        .drop_duplicates()
        .sort_values("organism_name")
    )

    duplicated_status = organisms["organism_name"].duplicated(keep=False)
    if duplicated_status.any():
        raise ValueError(
            "Some organisms have conflicting has_plasmid values in the "
            "aggregated results."
        )

    result = organisms.copy()

    for is_plasmid_value in (True, False):
        suffix = str(is_plasmid_value)
        subset = long_rates[
            long_rates["is_plasmid"].eq(is_plasmid_value)
        ][
            [
                "organism_name",
                "TP_count",
                "FN_count",
                "classified_bacterial_read_pairs",
                "FN_rate",
            ]
        ].rename(
            columns={
                "TP_count": f"TP_is_plasmid_{suffix}",
                "FN_count": f"FN_is_plasmid_{suffix}",
                "classified_bacterial_read_pairs":
                    f"total_is_plasmid_{suffix}",
                "FN_rate": f"FN_rate_is_plasmid_{suffix}",
            }
        )

        result = result.merge(
            subset,
            on="organism_name",
            how="left",
            validate="one_to_one",
        )

    return result


def make_group_summary(long_rates: pd.DataFrame) -> pd.DataFrame:
    summary = (
        long_rates.groupby(
            "analysis_group",
            as_index=False,
            observed=True,
        )
        .agg(
            organisms=("organism_name", "nunique"),
            TP_count=("TP_count", "sum"),
            FN_count=("FN_count", "sum"),
            classified_bacterial_read_pairs=(
                "classified_bacterial_read_pairs",
                "sum",
            ),
            mean_organism_FN_rate=("FN_rate", "mean"),
            median_organism_FN_rate=("FN_rate", "median"),
            standard_deviation_organism_FN_rate=("FN_rate", "std"),
        )
    )
    summary["pooled_FN_rate"] = (
        summary["FN_count"]
        / summary["classified_bacterial_read_pairs"]
    )
    summary["group_order"] = summary["analysis_group"].map(
        {group: index for index, group in enumerate(GROUP_ORDER)}
    )
    return (
        summary.sort_values("group_order")
        .drop(columns="group_order")
        .reset_index(drop=True)
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--truth-csv",
        action="append",
        required=True,
        type=Path,
        help="New-BBERT truth/classification CSV. Repeat to combine datasets.",
    )
    parser.add_argument("--reference-map", required=True, type=Path)
    parser.add_argument("--organism-status", required=True, type=Path)
    parser.add_argument("--organism-rates-output", required=True, type=Path)
    parser.add_argument("--wide-rates-output", required=True, type=Path)
    parser.add_argument("--group-summary-output", required=True, type=Path)
    parser.add_argument("--qc-output", required=True, type=Path)
    parser.add_argument("--unmapped-output", required=True, type=Path)
    parser.add_argument("--chunk-size", type=int, default=250_000)
    parser.add_argument(
        "--coding-only",
        action="store_true",
        help="Use only rows with coding_status == Coding.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    if args.chunk_size < 1:
        raise ValueError("--chunk-size must be positive")

    reference_map, organism_status = load_reference_tables(
        args.reference_map,
        args.organism_status,
    )

    use_columns = [
        "normalized_id",
        "source",
        "coding_status",
        "true_label",
        "confusion_type",
        "is_bact",
    ]

    counts: Counter = Counter()
    qc_rows: list[dict[str, object]] = []

    total_unmapped = 0
    first_unmapped_write = True
    args.unmapped_output.parent.mkdir(parents=True, exist_ok=True)
    args.unmapped_output.unlink(missing_ok=True)

    for truth_csv in args.truth_csv:
        if not truth_csv.is_file():
            raise FileNotFoundError(f"Missing truth CSV: {truth_csv}")

        header = pd.read_csv(truth_csv, nrows=0)
        require_columns(
            header.columns,
            REQUIRED_TRUTH_COLUMNS,
            str(truth_csv),
        )

        dataset_values: set[str] = set()
        truth_rows = 0
        bacterial_rows = 0
        analyzed_rows = 0
        mapped_rows = 0
        unmapped_rows = 0
        confusion_mismatches = 0

        if "dataset" in header.columns:
            current_use_columns = ["dataset", *use_columns]
        else:
            current_use_columns = use_columns

        for chunk_number, chunk in enumerate(
            pd.read_csv(
                truth_csv,
                usecols=current_use_columns,
                chunksize=args.chunk_size,
            ),
            start=1,
        ):
            truth_rows += len(chunk)

            if "dataset" in chunk.columns:
                dataset_values.update(
                    chunk["dataset"]
                    .dropna()
                    .astype(str)
                    .unique()
                    .tolist()
                )

            chunk["source"] = chunk["source"].astype(str)
            chunk["true_label"] = (
                chunk["true_label"].astype(str).str.strip().str.lower()
            )
            chunk["coding_status"] = (
                chunk["coding_status"].astype(str).str.strip().str.lower()
            )
            chunk["confusion_type"] = (
                chunk["confusion_type"].astype(str).str.strip().str.upper()
            )
            chunk["is_bact"] = parse_bool(
                chunk["is_bact"],
                "is_bact",
            )

            bacteria = chunk[
                chunk["true_label"].eq("bacteria")
            ].copy()
            bacterial_rows += len(bacteria)

            expected_confusion = np.where(
                bacteria["is_bact"],
                "TP",
                "FN",
            )
            mismatch = (
                bacteria["confusion_type"].to_numpy()
                != expected_confusion
            )
            if mismatch.any():
                confusion_mismatches += int(mismatch.sum())
                examples = bacteria.loc[
                    mismatch,
                    [
                        "normalized_id",
                        "source",
                        "is_bact",
                        "confusion_type",
                    ],
                ].head(10)
                raise ValueError(
                    "Bacterial confusion_type values disagree with is_bact in "
                    f"{truth_csv}, chunk {chunk_number}. Examples: "
                    f"{examples.to_dict(orient='records')}"
                )

            if args.coding_only:
                bacteria = bacteria[
                    bacteria["coding_status"].eq("coding")
                ].copy()

            analyzed_rows += len(bacteria)
            if bacteria.empty:
                continue

            bacteria["replicon"] = extract_replicon_accession(
                bacteria["normalized_id"]
            )
            bacteria["truth_csv"] = str(truth_csv)

            bacteria = bacteria.merge(
                reference_map,
                on=["source", "replicon"],
                how="left",
                validate="many_to_one",
            )
            bacteria = bacteria.merge(
                organism_status,
                on="source",
                how="left",
                validate="many_to_one",
            )

            bacteria["mapping_problem"] = ""
            missing_organism = bacteria["has_plasmid"].isna()
            missing_replicon = bacteria["is_plasmid"].isna()

            bacteria.loc[
                missing_organism,
                "mapping_problem",
            ] = "source_missing_from_organism_status"
            bacteria.loc[
                ~missing_organism & missing_replicon,
                "mapping_problem",
            ] = "source_replicon_missing_from_reference_map"

            unmapped = bacteria[
                missing_organism | missing_replicon
            ].copy()
            current_unmapped = len(unmapped)
            unmapped_rows += current_unmapped
            total_unmapped += current_unmapped

            first_unmapped_write = append_unmapped(
                unmapped,
                args.unmapped_output,
                first_unmapped_write,
            )

            mapped = bacteria[
                ~(missing_organism | missing_replicon)
            ].copy()
            mapped_rows += len(mapped)

            if mapped.empty:
                continue

            mapped["is_plasmid"] = parse_bool(
                mapped["is_plasmid"],
                "is_plasmid",
            )
            mapped["has_plasmid"] = parse_bool(
                mapped["has_plasmid"],
                "has_plasmid",
            )

            impossible = (
                mapped["is_plasmid"]
                & ~mapped["has_plasmid"]
            )
            if impossible.any():
                examples = mapped.loc[
                    impossible,
                    [
                        "normalized_id",
                        "source",
                        "replicon",
                        "is_plasmid",
                        "has_plasmid",
                    ],
                ].head(10)
                raise ValueError(
                    "A plasmid read was assigned to an organism marked as "
                    f"lacking plasmids. Examples: "
                    f"{examples.to_dict(orient='records')}"
                )

            mapped["analysis_group"] = assign_analysis_group(
                mapped["is_plasmid"],
                mapped["has_plasmid"],
            )

            chunk_counts = (
                mapped.groupby(
                    [
                        "source",
                        "analysis_group",
                        "has_plasmid",
                        "is_plasmid",
                        "confusion_type",
                    ],
                    observed=True,
                )
                .size()
            )

            for key, value in chunk_counts.items():
                counts[key] += int(value)

            print(
                f"[INFO] {truth_csv.name}, chunk {chunk_number}: "
                f"{truth_rows:,} total rows read; "
                f"{analyzed_rows:,} analyzed bacterial rows; "
                f"{mapped_rows:,} mapped; "
                f"{unmapped_rows:,} unmapped"
            )

        if len(dataset_values) > 1:
            raise ValueError(
                f"{truth_csv} contains multiple dataset values: "
                f"{sorted(dataset_values)}"
            )

        qc_rows.append(
            {
                "truth_csv": str(truth_csv),
                "dataset_values": ";".join(sorted(dataset_values)),
                "truth_rows": truth_rows,
                "bacterial_rows": bacterial_rows,
                "analyzed_bacterial_rows": analyzed_rows,
                "mapped_analyzed_rows": mapped_rows,
                "unmapped_analyzed_rows": unmapped_rows,
                "confusion_mismatches": confusion_mismatches,
                "coding_only": args.coding_only,
            }
        )

    args.qc_output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(qc_rows).to_csv(args.qc_output, index=False)

    if first_unmapped_write:
        pd.DataFrame(
            columns=[
                "truth_csv",
                "normalized_id",
                "source",
                "replicon",
                "coding_status",
                "true_label",
                "confusion_type",
                "mapping_problem",
            ]
        ).to_csv(args.unmapped_output, index=False)

    if total_unmapped:
        raise ValueError(
            f"{total_unmapped:,} analyzed bacterial read pairs could not be "
            f"mapped exactly. Inspect {args.unmapped_output}. No FN-rate tables "
            "were written."
        )

    long_rates = make_long_rate_table(counts)
    if long_rates.empty:
        raise ValueError("No bacterial TP/FN counts were produced.")

    missing_groups = [
        group
        for group in GROUP_ORDER
        if group not in set(long_rates["analysis_group"])
    ]
    if missing_groups:
        raise ValueError(
            f"The following Figure S10 groups contain no observations: "
            f"{missing_groups}"
        )

    wide_rates = make_wide_rate_table(long_rates)
    group_summary = make_group_summary(long_rates)

    for output in (
        args.organism_rates_output,
        args.wide_rates_output,
        args.group_summary_output,
    ):
        output.parent.mkdir(parents=True, exist_ok=True)

    long_rates.to_csv(args.organism_rates_output, index=False)
    wide_rates.to_csv(args.wide_rates_output, index=False)
    group_summary.to_csv(args.group_summary_output, index=False)

    print("\n[DONE] Figure S10 organism-level rates:")
    print(group_summary.to_string(index=False))
    print(f"\n[DONE] Wrote: {args.organism_rates_output}")
    print(f"[DONE] Wrote: {args.wide_rates_output}")
    print(f"[DONE] Wrote: {args.group_summary_output}")
    print(f"[DONE] Wrote: {args.qc_output}")
    print(f"[DONE] Wrote: {args.unmapped_output}")


if __name__ == "__main__":
    main()
