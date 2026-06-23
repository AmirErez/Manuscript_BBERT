#!/usr/bin/env python3
"""Build an exact organism/sequence-to-plasmid map from bacterial reference FASTA headers."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
from typing import TextIO

import pandas as pd
from Bio import SeqIO


REQUIRED_METADATA_COLUMNS = {"organism_name", "fna_path"}


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("rt")


def parse_bool_series(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series
    normalized = series.astype(str).str.strip().str.lower()
    mapping = {"true": True, "false": False, "1": True, "0": False}
    invalid = sorted(set(normalized) - set(mapping))
    if invalid:
        raise ValueError(f"Invalid Boolean values: {invalid[:10]}")
    return normalized.map(mapping).astype(bool)


def build_reference_map(metadata_csv: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    metadata = pd.read_csv(metadata_csv)
    missing = REQUIRED_METADATA_COLUMNS - set(metadata.columns)
    if missing:
        raise ValueError(
            f"{metadata_csv} is missing required columns: {sorted(missing)}"
        )

    duplicate_orgs = metadata["organism_name"].duplicated(keep=False)
    if duplicate_orgs.any():
        examples = metadata.loc[duplicate_orgs, "organism_name"].head(10).tolist()
        raise ValueError(
            "organism_name must be unique in the bacterial metadata CSV. "
            f"Examples of duplicates: {examples}"
        )

    rows: list[dict[str, object]] = []
    missing_fastas: list[dict[str, str]] = []

    for record in metadata[["organism_name", "fna_path"]].itertuples(index=False):
        organism = str(record.organism_name)
        fasta_path = Path(str(record.fna_path))

        if not fasta_path.is_file():
            missing_fastas.append(
                {"organism_name": organism, "fna_path": str(fasta_path)}
            )
            continue

        with open_text(fasta_path) as handle:
            for fasta_record in SeqIO.parse(handle, "fasta"):
                rows.append(
                    {
                        "organism_name": organism,
                        "sequence_header": fasta_record.id,
                        "full_fasta_description": fasta_record.description,
                        "is_plasmid": "plasmid" in fasta_record.description.lower(),
                        "fna_path": str(fasta_path),
                    }
                )

    if missing_fastas:
        missing_df = pd.DataFrame(missing_fastas)
        examples = missing_df.head(10).to_dict(orient="records")
        raise FileNotFoundError(
            f"{len(missing_df)} bacterial FASTA files were not found. "
            f"Examples: {examples}"
        )

    reference_map = pd.DataFrame(rows)
    if reference_map.empty:
        raise ValueError("No FASTA records were parsed from the bacterial genomes.")

    key_columns = ["organism_name", "sequence_header"]
    conflicting = (
        reference_map.groupby(key_columns, dropna=False)["is_plasmid"]
        .nunique()
        .reset_index(name="n_statuses")
    )
    conflicting = conflicting[conflicting["n_statuses"] > 1]
    if not conflicting.empty:
        raise ValueError(
            "Some organism/sequence keys have conflicting plasmid assignments. "
            f"Examples: {conflicting.head(10).to_dict(orient='records')}"
        )

    reference_map = (
        reference_map.sort_values(key_columns)
        .drop_duplicates(key_columns, keep="first")
        .reset_index(drop=True)
    )
    reference_map["is_plasmid"] = parse_bool_series(reference_map["is_plasmid"])

    organism_status = (
        reference_map.groupby("organism_name", as_index=False, sort=True)
        .agg(
            has_plasmid=("is_plasmid", "any"),
            number_of_reference_sequences=("sequence_header", "size"),
            number_of_plasmid_sequences=("is_plasmid", "sum"),
        )
    )
    organism_status["number_of_plasmid_sequences"] = organism_status[
        "number_of_plasmid_sequences"
    ].astype(int)

    expected_organisms = set(metadata["organism_name"].astype(str))
    mapped_organisms = set(organism_status["organism_name"].astype(str))
    absent = sorted(expected_organisms - mapped_organisms)
    if absent:
        raise ValueError(
            "No FASTA sequences were parsed for some bacterial organisms. "
            f"Examples: {absent[:10]}"
        )

    return reference_map, organism_status


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bacteria-metadata", required=True, type=Path)
    parser.add_argument("--reference-map-output", required=True, type=Path)
    parser.add_argument("--organism-status-output", required=True, type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.reference_map_output.parent.mkdir(parents=True, exist_ok=True)
    args.organism_status_output.parent.mkdir(parents=True, exist_ok=True)

    reference_map, organism_status = build_reference_map(args.bacteria_metadata)
    reference_map.to_csv(args.reference_map_output, index=False)
    organism_status.to_csv(args.organism_status_output, index=False)

    print(f"[DONE] Reference sequences: {len(reference_map):,}")
    print(f"[DONE] Bacterial organisms: {len(organism_status):,}")
    print(
        "[DONE] Organisms with at least one plasmid: "
        f"{int(organism_status['has_plasmid'].sum()):,}"
    )
    print(f"[DONE] Wrote: {args.reference_map_output}")
    print(f"[DONE] Wrote: {args.organism_status_output}")


if __name__ == "__main__":
    main()
