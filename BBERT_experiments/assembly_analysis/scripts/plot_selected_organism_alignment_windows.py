import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


BLAST_COLUMNS_14 = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qseq", "sseq"
]


def sanitize_filename(text):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text)


def normalize_sseqid(x):
    return str(x).split(".")[0]


def load_organism_sseqids(genome_csv, organism):
    genome_df = pd.read_csv(genome_csv)
    row = genome_df[genome_df["organism_name"] == organism]

    if row.empty:
        raise ValueError(f"Organism not found: {organism}")

    return [
        normalize_sseqid(s.strip())
        for s in str(row.iloc[0]["sequence_headers"]).split(";")
        if s.strip()
    ]


def load_and_filter_raw_blast(path, sseqids, label):
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(path, sep="\t", header=None)

    if df.shape[1] != 14:
        raise ValueError(
            f"{label} raw BLAST file must have 14 columns including qseq/sseq. "
            f"Got {df.shape[1]} columns: {path}"
        )

    df.columns = BLAST_COLUMNS_14
    df["sseqid_short"] = df["sseqid"].astype(str).str.split(".").str[0]
    df = df[df["sseqid_short"].isin(set(sseqids))].copy()

    print(f"{label} alignments loaded after filtering: {len(df)}")

    return df


def compute_offsets_like_original(sseqids, mix_df, class_df):
    offset_map = {}
    offset = 0

    print("Computing contig offsets like original script:")

    for sid in sseqids:
        max_len = 0

        for df in [mix_df, class_df]:
            sub = df[df["sseqid_short"] == sid]
            if not sub.empty:
                max_len = max(max_len, int(sub[["sstart", "send"]].max().max()))

        offset_map[sid] = offset
        print(f"  {sid}: offset={offset}, max_len={max_len}")
        offset += max_len + 1000

    return offset_map


def add_global_coords_like_original(df, offset_map, label):
    starts = []
    ends = []

    for _, row in df.iterrows():
        off = offset_map[row["sseqid_short"]]
        start = min(int(row["sstart"]), int(row["send"])) + off
        end = max(int(row["sstart"]), int(row["send"])) + off
        starts.append(start)
        ends.append(end)

    df = df.copy()
    df["global_start"] = starts
    df["global_end"] = ends

    if len(df):
        print(f"{label} coordinate range: {df['global_start'].min()} - {df['global_end'].max()}")
    else:
        print(f"{label} coordinate range: no alignments")

    return df


def build_track_like_original(df, window_start, window_end, label):
    arr = np.full(window_end - window_start, "white", dtype=object)

    relevant = df[
        (df["global_start"] < window_end)
        & (df["global_end"] > window_start)
    ]

    print(f"{label}: alignments in window: {len(relevant)}")

    for _, row in relevant.iterrows():
        base = int(row["global_start"])

        for i, (q, s) in enumerate(zip(str(row["qseq"]), str(row["sseq"]))):
            gpos = base + i

            if gpos < window_start or gpos >= window_end:
                continue

            local = gpos - window_start

            if q == "-" or s == "-":
                arr[local] = "black"
            elif q != s:
                if arr[local] != "black":
                    arr[local] = "red"
            else:
                if arr[local] not in ("black", "red"):
                    arr[local] = "gray"

    return arr


def plot_window(organism, mix_colors, class_colors, window_start, window_end, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(10, 2))

    color_map = {
        "white": "#ffffff",
        "gray": "#cccccc",
        "red": "#ff0000",
        "black": "#000000",
    }

    for i, (m, c) in enumerate(zip(mix_colors, class_colors)):
        ax.add_patch(Rectangle((window_start + i, 0.6), 1, 0.35, color=color_map[m]))
        ax.add_patch(Rectangle((window_start + i, 0.1), 1, 0.35, color=color_map[c]))

    ax.set_xlim(window_start, window_end)
    ax.set_ylim(0, 1)

    ax.set_yticks([0.275, 0.775])
    ax.set_yticklabels(["After BBERT", "Unclassified"], fontsize=16)

    ax.set_title(
        f"{organism}\nPositions {window_start:,} to {window_end:,}",
        fontsize=20,
    )

    ax.set_xlabel("Genome coordinate", fontsize=16)

    plt.tight_layout()

    safe_org = sanitize_filename(organism)
    png_path = outdir / f"legacy_window_{safe_org}_{window_start}_{window_end}.png"
    pdf_path = outdir / f"legacy_window_{safe_org}_{window_start}_{window_end}.pdf"

    plt.savefig(png_path, dpi=150)
    plt.savefig(pdf_path)
    plt.close()

    print(f"Saved: {png_path}")
    print(f"Saved: {pdf_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Reproduce original single-organism alignment window plots using new BBERT classified BLAST outputs."
    )

    parser.add_argument("--organism", required=True)
    parser.add_argument("--ds", type=int, required=True)
    parser.add_argument("--size", type=int, default=128)
    parser.add_argument("--window-start", type=int, default=0)
    parser.add_argument("--window-size", type=int, default=10000)
    parser.add_argument("--num-windows", type=int, default=1)

    parser.add_argument("--base-dir", required=True)

    parser.add_argument("--genome-csv", required=True)

    parser.add_argument("--mix-raw-blast", default=None)
    parser.add_argument("--classified-raw-blast", default=None)
    parser.add_argument("--outdir", default=None)

    args = parser.parse_args()

    ds = args.ds
    size = args.size
    base_dir = Path(args.base_dir)

    if args.mix_raw_blast is None:
        mix_raw_blast = (
            base_dir
            / f"bbert_results{ds}_{size}"
            / "blast_results_adj_errors"
            / f"mix_{ds}_{size}bact_{size}euk_blast_raw.tsv"
        )
    else:
        mix_raw_blast = Path(args.mix_raw_blast)

    if args.classified_raw_blast is None:
        classified_raw_blast = (
            base_dir
            / f"bbert_results{ds}_size{size}_new_bbert"
            / "blast_results_adj_errors"
            / f"new_bbert_384H_classified_bact_{ds}_{size}bact_{size}euk_blast_raw.tsv"
        )
    else:
        classified_raw_blast = Path(args.classified_raw_blast)

    if args.outdir is None:
        outdir = (
            base_dir
            / f"bbert_results{ds}_size{size}_new_bbert"
            / "window_plots_legacy_coords"
        )
    else:
        outdir = Path(args.outdir)

    print("Organism:", args.organism)
    print("Dataset:", ds)
    print("Size:", size)
    print("Mix raw BLAST:", mix_raw_blast)
    print("Classified raw BLAST:", classified_raw_blast)
    print("Outdir:", outdir)

    sseqids = load_organism_sseqids(args.genome_csv, args.organism)
    print("Found organism sseqids:", len(sseqids))

    mix_df = load_and_filter_raw_blast(mix_raw_blast, sseqids, "Mix")
    class_df = load_and_filter_raw_blast(classified_raw_blast, sseqids, "Classified")

    offset_map = compute_offsets_like_original(sseqids, mix_df, class_df)

    mix_df = add_global_coords_like_original(mix_df, offset_map, "Mix")
    class_df = add_global_coords_like_original(class_df, offset_map, "Classified")

    for i in range(args.num_windows):
        window_start = args.window_start + i * args.window_size
        window_end = window_start + args.window_size

        print(f"Plotting window {window_start:,}-{window_end:,}")

        mix_colors = build_track_like_original(mix_df, window_start, window_end, "Mix")
        class_colors = build_track_like_original(class_df, window_start, window_end, "Classified")

        plot_window(
            organism=args.organism,
            mix_colors=mix_colors,
            class_colors=class_colors,
            window_start=window_start,
            window_end=window_end,
            outdir=outdir,
        )


if __name__ == "__main__":
    main()
