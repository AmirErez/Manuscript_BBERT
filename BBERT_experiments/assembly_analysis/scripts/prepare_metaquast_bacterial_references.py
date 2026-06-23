#!/usr/bin/env python3

import argparse
import gzip
import re
import sys
from pathlib import Path

import pandas as pd


def sanitize(text: str) -> str:
    text = str(text)
    text = re.sub(r"\.gz$", "", text)
    text = re.sub(r"\.fna$", "", text)
    text = re.sub(r"[^A-Za-z0-9_.-]+", "_", text)
    return text.strip("_")


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def rewrite_fasta_with_prefixed_headers(src: Path, dst: Path, prefix: str) -> int:
    nseq = 0
    with open_text(src) as inp, open(dst, "w") as out:
        for line in inp:
            if line.startswith(">"):
                nseq += 1
                header = line[1:].strip()
                out.write(f">{prefix}__seq{nseq} {header}\n")
            else:
                out.write(line.upper())
    return nseq


def pick_ref_id(row, row_index: int, fna_path: Path) -> str:
    for col in [
        "assembly_accession",
        "Assembly Accession",
        "accession",
        "asm_acc",
        "GCF",
        "gcf",
        "organism_name",
        "Organism Name",
        "species",
        "tax_name",
    ]:
        if col in row and pd.notna(row[col]):
            value = str(row[col]).strip()
            if value:
                return sanitize(value)
    return sanitize(f"row{row_index}_{fna_path.name}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--bact_csv",
        required=True,
        help="CSV containing the bacterial source genomes. Must contain fna_path.",
    )
    parser.add_argument("--out_dir", required=True)
    parser.add_argument("--datasets", type=int, default=4)
    parser.add_argument("--size", type=int, default=128)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.bact_csv)
    if "fna_path" not in df.columns:
        raise SystemExit(f"ERROR: fna_path column not found in {args.bact_csv}")

    needed = args.datasets * args.size
    if len(df) < needed:
        raise SystemExit(f"ERROR: {args.bact_csv} has {len(df)} rows, but {needed} are needed")

    # This intentionally matches your current create_master_blast_db.sh logic:
    # first 512 bacteria, split into four datasets of 128.
    df = df.head(needed).reset_index(drop=True)

    source_rows = []

    for ds in range(1, args.datasets + 1):
        start = (ds - 1) * args.size
        end = ds * args.size
        ds_df = df.iloc[start:end].copy()

        ds_ref_dir = out_dir / f"ds{ds}_bacterial_refs"
        ds_ref_dir.mkdir(parents=True, exist_ok=True)

        list_path = out_dir / f"ds{ds}_bacterial_refs.list"
        combined_path = out_dir / f"ds{ds}_bacterial_combined.fna"

        ref_paths = []

        for local_i, (_, row) in enumerate(ds_df.iterrows(), start=1):
            global_i = start + local_i
            fna_path = Path(str(row["fna_path"]).strip())

            if not fna_path.exists():
                raise SystemExit(f"ERROR: missing FASTA for ds={ds}: {fna_path}")

            ref_id = pick_ref_id(row, global_i, fna_path)
            out_fna = ds_ref_dir / f"{ref_id}.fna"

            if not out_fna.exists() or out_fna.stat().st_size == 0:
                nseq = rewrite_fasta_with_prefixed_headers(fna_path, out_fna, ref_id)
                if nseq == 0:
                    raise SystemExit(f"ERROR: no FASTA records found in {fna_path}")
            else:
                nseq = None

            ref_paths.append(out_fna)

            source_rows.append({
                "dataset": ds,
                "local_index": local_i,
                "global_index_in_first_512": global_i,
                "ref_id": ref_id,
                "source_fna_path": str(fna_path),
                "metaquast_ref_fna": str(out_fna),
                "num_sequences_written": nseq,
            })

        with open(list_path, "w") as f:
            for p in ref_paths:
                f.write(str(p) + "\n")

        with open(combined_path, "w") as out:
            for p in ref_paths:
                with open(p) as inp:
                    for line in inp:
                        out.write(line)

        print(f"[OK] ds={ds}: wrote {len(ref_paths)} references")
        print(f"     list:     {list_path}")
        print(f"     combined: {combined_path}")

    source_map = out_dir / "metaquast_reference_source_map.csv"
    pd.DataFrame(source_rows).to_csv(source_map, index=False)
    print(f"[OK] wrote source map: {source_map}")


if __name__ == "__main__":
    main()
