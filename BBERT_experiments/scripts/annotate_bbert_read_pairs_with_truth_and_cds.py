#!/usr/bin/env python3

"""Annotate paired new-BBERT predictions with source truth and CDS metadata.

This script produces one record per read pair with the true domain, predicted domain, TP/FP/FN/TN class,
source organism, and CDS information from the preserved R1 FASTQ header.
"""

import argparse
import gzip
import re
from pathlib import Path

import pandas as pd


SOURCE_RE = re.compile(r"(?:^|\s)Source:([^\s]+)")
CDS_RE = re.compile(
    r"(?:^|\s)CDS_info:((?:CDS|Non-CDS)_([0-9]+(?:\.[0-9]+)?)%_coding)"
)


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open("r")


def normalize_read_id(header_or_id: str) -> str:
    return str(header_or_id).split()[0].lstrip("@").removesuffix("/1").removesuffix("/2")


def parse_bool(value) -> bool:
    if isinstance(value, bool):
        return value
    if pd.isna(value):
        raise ValueError("Missing value in is_bact")

    text = str(value).strip().lower()
    if text in {"true", "1"}:
        return True
    if text in {"false", "0"}:
        return False
    raise ValueError(f"Unexpected Boolean value: {value!r}")


def load_source_sets(
    bacterial_csv: Path,
    eukaryotic_csv: Path,
) -> tuple[set[str], set[str]]:
    bacterial_df = pd.read_csv(bacterial_csv, usecols=["organism_name"])
    eukaryotic_df = pd.read_csv(eukaryotic_csv, usecols=["organism_name"])

    bacterial_sources = set(
        bacterial_df["organism_name"].dropna().astype(str).str.strip()
    )
    eukaryotic_sources = set(
        eukaryotic_df["organism_name"].dropna().astype(str).str.strip()
    )

    overlap = bacterial_sources & eukaryotic_sources
    if overlap:
        raise ValueError(
            "Some organism_name values occur in both source tables. "
            f"Examples: {sorted(overlap)[:10]}"
        )

    return bacterial_sources, eukaryotic_sources


def parse_split_r1_fastq(path: Path, split_is_bact: bool) -> pd.DataFrame:
    records: list[dict[str, object]] = []
    missing_source = 0
    missing_cds = 0

    print(f"Reading metadata from: {path}")

    with open_text(path) as handle:
        record_number = 0
        while True:
            header = handle.readline()
            if not header:
                break

            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            record_number += 1

            if not sequence or not plus or not quality:
                raise ValueError(
                    f"Truncated FASTQ record {record_number:,} in {path}"
                )
            if not header.startswith("@"):
                raise ValueError(
                    f"Invalid FASTQ header at record {record_number:,} in {path}"
                )
            if not plus.startswith("+"):
                raise ValueError(
                    f"Invalid FASTQ plus line at record {record_number:,} in {path}"
                )
            if len(sequence.rstrip("\n")) != len(quality.rstrip("\n")):
                raise ValueError(
                    f"Sequence/quality length mismatch at record "
                    f"{record_number:,} in {path}"
                )

            read_id = normalize_read_id(header)
            source_match = SOURCE_RE.search(header)
            cds_match = CDS_RE.search(header)

            if source_match:
                source = source_match.group(1)
            else:
                source = "Unknown"
                missing_source += 1

            if cds_match:
                cds_info = cds_match.group(1)
                cds_percent = float(cds_match.group(2))
                coding_status = (
                    "Non-coding"
                    if cds_info.startswith("Non-CDS_")
                    else "Coding"
                )
            else:
                cds_info = "Unknown"
                cds_percent = float("nan")
                coding_status = "Unknown"
                missing_cds += 1

            records.append(
                {
                    "normalized_id": read_id,
                    "source": source,
                    "cds_info": cds_info,
                    "cds_percent": cds_percent,
                    "coding_status": coding_status,
                    "split_is_bact": split_is_bact,
                }
            )

    print(f"  R1 records: {len(records):,}")
    print(f"  Missing Source fields: {missing_source:,}")
    print(f"  Missing CDS_info fields: {missing_cds:,}")

    return pd.DataFrame.from_records(records)


def build_fastq_metadata(
    bacterial_r1: Path,
    nonbacterial_r1: Path,
) -> pd.DataFrame:
    bacterial = parse_split_r1_fastq(bacterial_r1, split_is_bact=True)
    nonbacterial = parse_split_r1_fastq(nonbacterial_r1, split_is_bact=False)
    metadata = pd.concat([bacterial, nonbacterial], ignore_index=True)

    duplicated = metadata["normalized_id"].duplicated(keep=False)
    if duplicated.any():
        examples = metadata.loc[duplicated, "normalized_id"].head(10).tolist()
        raise ValueError(
            f"Found {int(duplicated.sum()):,} duplicated normalized IDs across "
            f"the split R1 FASTQs. Examples: {examples}"
        )

    return metadata


def annotate_dataset(
    dataset: int,
    predictions_csv: Path,
    bacterial_r1: Path,
    nonbacterial_r1: Path,
    bacterial_sources_csv: Path,
    eukaryotic_sources_csv: Path,
    output_csv: Path,
) -> None:
    bacterial_sources, eukaryotic_sources = load_source_sets(
        bacterial_sources_csv,
        eukaryotic_sources_csv,
    )
    metadata = build_fastq_metadata(bacterial_r1, nonbacterial_r1)

    predictions = pd.read_csv(predictions_csv)
    required = {"normalized_id", "is_bact"}
    missing = sorted(required - set(predictions.columns))
    if missing:
        raise ValueError(f"Missing required prediction columns: {missing}")

    predictions = predictions.copy()
    predictions["normalized_id"] = (
        predictions["normalized_id"].astype(str).map(normalize_read_id)
    )
    predictions["is_bact"] = predictions["is_bact"].map(parse_bool)

    duplicated = predictions["normalized_id"].duplicated(keep=False)
    if duplicated.any():
        examples = predictions.loc[duplicated, "normalized_id"].head(10).tolist()
        raise ValueError(
            "Merged predictions contain duplicated normalized IDs. "
            f"Examples: {examples}"
        )

    if len(metadata) != len(predictions):
        raise ValueError(
            "The split R1 FASTQs and merged prediction CSV contain different "
            f"numbers of paired reads: FASTQ={len(metadata):,}, "
            f"predictions={len(predictions):,}"
        )

    annotated = predictions.merge(
        metadata,
        on="normalized_id",
        how="left",
        validate="one_to_one",
        indicator=True,
    )

    missing_metadata = annotated["_merge"].ne("both")
    if missing_metadata.any():
        examples = annotated.loc[missing_metadata, "normalized_id"].head(10).tolist()
        raise ValueError(
            f"{int(missing_metadata.sum()):,} predictions have no matching "
            f"split-R1 FASTQ record. Examples: {examples}"
        )
    annotated.drop(columns="_merge", inplace=True)

    split_disagreement = annotated["is_bact"].ne(annotated["split_is_bact"])
    if split_disagreement.any():
        examples = annotated.loc[
            split_disagreement,
            ["normalized_id", "is_bact", "split_is_bact"],
        ].head(10)
        raise ValueError(
            "Merged predictions disagree with the bacterial/nonbacterial split "
            f"for {int(split_disagreement.sum()):,} pairs. Examples:\n{examples}"
        )

    annotated.insert(0, "dataset", dataset)

    annotated["true_label"] = "Unknown"
    annotated.loc[
        annotated["source"].isin(bacterial_sources),
        "true_label",
    ] = "Bacteria"
    annotated.loc[
        annotated["source"].isin(eukaryotic_sources),
        "true_label",
    ] = "Eukaryote"

    annotated["predicted_label"] = annotated["is_bact"].map(
        {True: "Bacteria", False: "Eukaryote"}
    )

    annotated["confusion_type"] = "Unknown"
    annotated.loc[
        annotated["true_label"].eq("Bacteria")
        & annotated["predicted_label"].eq("Bacteria"),
        "confusion_type",
    ] = "TP"
    annotated.loc[
        annotated["true_label"].eq("Bacteria")
        & annotated["predicted_label"].eq("Eukaryote"),
        "confusion_type",
    ] = "FN"
    annotated.loc[
        annotated["true_label"].eq("Eukaryote")
        & annotated["predicted_label"].eq("Bacteria"),
        "confusion_type",
    ] = "FP"
    annotated.loc[
        annotated["true_label"].eq("Eukaryote")
        & annotated["predicted_label"].eq("Eukaryote"),
        "confusion_type",
    ] = "TN"

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    annotated.to_csv(output_csv, index=False)

    print(f"Saved: {output_csv}")
    print("Confusion counts:")
    print(annotated["confusion_type"].value_counts(dropna=False).to_string())
    print("Bacterial coding-status counts:")
    print(
        annotated.loc[
            annotated["true_label"].eq("Bacteria"),
            "coding_status",
        ].value_counts(dropna=False).to_string()
    )
    print(
        "Unknown source labels: "
        f"{int(annotated['true_label'].eq('Unknown').sum()):,}"
    )
    print(
        "Unknown CDS labels: "
        f"{int(annotated['coding_status'].eq('Unknown').sum()):,}"
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Annotate paired new-BBERT classifications with organism truth, "
            "CDS percentage, coding status, and TP/FP/FN/TN labels."
        )
    )
    parser.add_argument("--dataset", type=int, required=True)
    parser.add_argument("--predictions-csv", type=Path, required=True)
    parser.add_argument("--bacterial-r1", type=Path, required=True)
    parser.add_argument("--nonbacterial-r1", type=Path, required=True)
    parser.add_argument("--bacterial-sources-csv", type=Path, required=True)
    parser.add_argument("--eukaryotic-sources-csv", type=Path, required=True)
    parser.add_argument("--output-csv", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    for path in (
        args.predictions_csv,
        args.bacterial_r1,
        args.nonbacterial_r1,
        args.bacterial_sources_csv,
        args.eukaryotic_sources_csv,
    ):
        if not path.is_file():
            raise FileNotFoundError(path)

    print(f"Dataset: {args.dataset}")
    print(f"Predictions: {args.predictions_csv}")
    print(f"Bacterial R1: {args.bacterial_r1}")
    print(f"Nonbacterial R1: {args.nonbacterial_r1}")
    print(f"Output: {args.output_csv}")

    annotate_dataset(
        dataset=args.dataset,
        predictions_csv=args.predictions_csv,
        bacterial_r1=args.bacterial_r1,
        nonbacterial_r1=args.nonbacterial_r1,
        bacterial_sources_csv=args.bacterial_sources_csv,
        eukaryotic_sources_csv=args.eukaryotic_sources_csv,
        output_csv=args.output_csv,
    )


if __name__ == "__main__":
    main()
