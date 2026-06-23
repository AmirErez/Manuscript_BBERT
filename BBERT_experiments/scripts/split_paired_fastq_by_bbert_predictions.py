#!/usr/bin/env python3

"""Combine mate-level BBERT predictions and split paired FASTQ files.

The final paired-read decision is intentionally identical to the original
pipeline:

* A mate is bacterial when ``bact_prob > threshold``.
* If both mates agree, their shared label is used.
* If they disagree, the pair is bacterial when the mean of the two
  ``bact_prob`` values is greater than the same threshold.
"""

import argparse
import gzip
from itertools import zip_longest
from pathlib import Path

import pandas as pd
from Bio import SeqIO


def normalize_read_id(raw_id: str) -> str:
    """Remove FASTQ mate suffixes while preserving the original base read ID."""
    return str(raw_id).split()[0].lstrip("@").removesuffix("/1").removesuffix("/2")


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open("r")


def load_mate_predictions(path: Path, mate_name: str, threshold: float) -> pd.DataFrame:
    frame = pd.read_parquet(path, columns=["id", "bact_prob"])
    frame = frame.copy()
    frame["normalized_id"] = frame["id"].astype(str).map(normalize_read_id)
    frame["bact_prob"] = pd.to_numeric(frame["bact_prob"], errors="raise")
    frame["pred_bact"] = frame["bact_prob"].gt(threshold)

    duplicated = frame["normalized_id"].duplicated(keep=False)
    if duplicated.any():
        examples = frame.loc[duplicated, "normalized_id"].head(10).tolist()
        raise ValueError(
            f"{mate_name} parquet contains duplicated normalized IDs. "
            f"Examples: {examples}"
        )

    return frame[["normalized_id", "bact_prob", "pred_bact"]]


def combine_mate_predictions(
    parquet_r1: Path,
    parquet_r2: Path,
    output_prefix: Path,
    threshold: float,
) -> dict[str, bool]:
    r1 = load_mate_predictions(parquet_r1, "R1", threshold)
    r2 = load_mate_predictions(parquet_r2, "R2", threshold)

    merged = r1.merge(
        r2,
        on="normalized_id",
        suffixes=("_R1", "_R2"),
        how="outer",
        validate="one_to_one",
        indicator=True,
    )

    unmatched = merged["_merge"].ne("both")
    if unmatched.any():
        examples = merged.loc[unmatched, ["normalized_id", "_merge"]].head(10)
        raise ValueError(
            "The R1 and R2 parquet files do not contain the same normalized IDs. "
            f"Unmatched rows: {int(unmatched.sum()):,}. Examples:\n{examples}"
        )

    merged.drop(columns="_merge", inplace=True)

    agreement = merged["pred_bact_R1"].eq(merged["pred_bact_R2"])
    mean_probability = (
        merged["bact_prob_R1"] + merged["bact_prob_R2"]
    ) / 2.0
    merged["is_bact"] = merged["pred_bact_R1"].where(
        agreement,
        mean_probability.gt(threshold),
    )
    merged["is_bact"] = merged["is_bact"].astype(bool)

    output_csv = Path(f"{output_prefix}_merged_predictions.csv")
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    merged[
        [
            "normalized_id",
            "bact_prob_R1",
            "bact_prob_R2",
            "pred_bact_R1",
            "pred_bact_R2",
            "is_bact",
        ]
    ].to_csv(output_csv, index=False)

    print(f"Saved merged prediction CSV: {output_csv}")
    print(f"R1 predictions: {len(r1):,}")
    print(f"R2 predictions: {len(r2):,}")
    print(f"Merged pairs: {len(merged):,}")
    print(f"Bacterial pairs: {int(merged['is_bact'].sum()):,}")
    print(f"Nonbacterial pairs: {int((~merged['is_bact']).sum()):,}")

    return merged.set_index("normalized_id")["is_bact"].to_dict()


def split_fastq_pairs(
    input_r1: Path,
    input_r2: Path,
    predictions: dict[str, bool],
    output_prefix: Path,
) -> None:
    output_paths = {
        "bacterial_r1": Path(f"{output_prefix}_bacteria_R1.fastq"),
        "bacterial_r2": Path(f"{output_prefix}_bacteria_R2.fastq"),
        "nonbacterial_r1": Path(f"{output_prefix}_nonbacterial_R1.fastq"),
        "nonbacterial_r2": Path(f"{output_prefix}_nonbacterial_R2.fastq"),
    }
    output_prefix.parent.mkdir(parents=True, exist_ok=True)

    print("Writing split FASTQ files:")
    for path in output_paths.values():
        print(f"  {path}")

    total_pairs = 0
    bacterial_pairs = 0
    nonbacterial_pairs = 0
    seen_ids: set[str] = set()

    with (
        open_text(input_r1) as r1_handle,
        open_text(input_r2) as r2_handle,
        output_paths["bacterial_r1"].open("w") as bacterial_r1_out,
        output_paths["bacterial_r2"].open("w") as bacterial_r2_out,
        output_paths["nonbacterial_r1"].open("w") as nonbacterial_r1_out,
        output_paths["nonbacterial_r2"].open("w") as nonbacterial_r2_out,
    ):
        r1_records = SeqIO.parse(r1_handle, "fastq")
        r2_records = SeqIO.parse(r2_handle, "fastq")

        for record_number, pair in enumerate(
            zip_longest(r1_records, r2_records),
            start=1,
        ):
            record_r1, record_r2 = pair
            if record_r1 is None or record_r2 is None:
                raise ValueError(
                    "The paired FASTQ files contain different numbers of records. "
                    f"Mismatch detected at pair {record_number:,}."
                )

            r1_id = normalize_read_id(record_r1.id)
            r2_id = normalize_read_id(record_r2.id)
            if r1_id != r2_id:
                raise ValueError(
                    f"R1/R2 ID mismatch at pair {record_number:,}: "
                    f"R1={record_r1.id!r}, R2={record_r2.id!r}"
                )
            if r1_id in seen_ids:
                raise ValueError(f"Duplicated FASTQ normalized ID: {r1_id}")
            if r1_id not in predictions:
                raise ValueError(
                    f"No merged BBERT prediction exists for FASTQ pair {r1_id}"
                )

            seen_ids.add(r1_id)
            total_pairs += 1

            if predictions[r1_id]:
                SeqIO.write(record_r1, bacterial_r1_out, "fastq")
                SeqIO.write(record_r2, bacterial_r2_out, "fastq")
                bacterial_pairs += 1
            else:
                SeqIO.write(record_r1, nonbacterial_r1_out, "fastq")
                SeqIO.write(record_r2, nonbacterial_r2_out, "fastq")
                nonbacterial_pairs += 1

    predictions_without_fastq = set(predictions) - seen_ids
    if predictions_without_fastq:
        examples = sorted(predictions_without_fastq)[:10]
        raise ValueError(
            f"{len(predictions_without_fastq):,} merged predictions have no FASTQ "
            f"pair. Examples: {examples}"
        )

    print(f"Total FASTQ pairs: {total_pairs:,}")
    print(f"Bacterial FASTQ pairs written: {bacterial_pairs:,}")
    print(f"Nonbacterial FASTQ pairs written: {nonbacterial_pairs:,}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Combine R1/R2 new-BBERT bact_prob predictions and split paired "
            "FASTQ files into bacterial and nonbacterial subsets."
        )
    )
    parser.add_argument("--r1", required=True, type=Path)
    parser.add_argument("--r2", required=True, type=Path)
    parser.add_argument("--parquet-r1", required=True, type=Path)
    parser.add_argument("--parquet-r2", required=True, type=Path)
    parser.add_argument("--output-prefix", required=True, type=Path)
    parser.add_argument("--threshold", type=float, default=0.5)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not 0.0 <= args.threshold <= 1.0:
        raise ValueError("--threshold must be between 0 and 1")

    for path in (args.r1, args.r2, args.parquet_r1, args.parquet_r2):
        if not path.is_file():
            raise FileNotFoundError(path)

    predictions = combine_mate_predictions(
        parquet_r1=args.parquet_r1,
        parquet_r2=args.parquet_r2,
        output_prefix=args.output_prefix,
        threshold=args.threshold,
    )
    split_fastq_pairs(
        input_r1=args.r1,
        input_r2=args.r2,
        predictions=predictions,
        output_prefix=args.output_prefix,
    )

    print("Paired FASTQ splitting completed.")


if __name__ == "__main__":
    main()
