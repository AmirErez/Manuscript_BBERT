import os
import pickle
from collections import defaultdict

import pandas as pd
from intervaltree import Interval, IntervalTree


def normalize_sseqid(x):
    return str(x).split(".")[0]


def tree_len(tree):
    tree_copy = tree.copy()
    tree_copy.merge_overlaps()
    return sum(iv.end - iv.begin for iv in tree_copy)


def subtract_and_merge(tree1, tree2):
    result = IntervalTree()

    for iv in tree1:
        overlaps = tree2.overlap(iv.begin, iv.end)

        if not overlaps:
            result.add(iv)
            continue

        current = [iv]

        for ov in overlaps:
            next_current = []

            for seg in current:
                if seg.end <= ov.begin or seg.begin >= ov.end:
                    next_current.append(seg)
                else:
                    if seg.begin < ov.begin:
                        next_current.append(Interval(seg.begin, ov.begin))
                    if seg.end > ov.end:
                        next_current.append(Interval(ov.end, seg.end))

            current = next_current

        for seg in current:
            if seg.begin < seg.end:
                result.add(seg)

    result.merge_overlaps()
    return result


def load_annotation_mappings(csv_path, ds, size):
    df = pd.read_csv(csv_path)

    start_row = (ds - 1) * size
    end_row = ds * size
    df = df.iloc[start_row:end_row]

    print("Annotation mapping rows loaded:", len(df))
    print("Rows selected:", start_row, "to", end_row)

    sseqid_to_annotation = {}
    annotation_to_length = {}

    for _, row in df.iterrows():
        annotation = row["organism_name"]
        genome_length = int(row["genome_length"])

        sseqids = str(row["sequence_headers"]).split(";")
        sseqids = [normalize_sseqid(s) for s in sseqids if str(s).strip()]

        annotation_to_length[annotation] = genome_length

        for sseqid in sseqids:
            sseqid_to_annotation[sseqid] = annotation

    print("Total sseqid_to_annotation entries:", len(sseqid_to_annotation))
    print("Total organisms:", len(annotation_to_length))

    return sseqid_to_annotation, annotation_to_length


def build_trees_and_errors(df):
    trees = defaultdict(IntervalTree)
    mismatches = defaultdict(int)
    gaps = defaultdict(int)

    required_cols = ["sseqid", "sstart", "send", "mismatch", "gapopen"]
    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    for _, row in df.iterrows():
        sseqid = normalize_sseqid(row["sseqid"])

        sstart = int(row["sstart"])
        send = int(row["send"])

        start = min(sstart, send)
        end = max(sstart, send) + 1

        if start < end:
            trees[sseqid].add(Interval(start, end))

        mismatches[sseqid] += int(row["mismatch"])
        gaps[sseqid] += int(row["gapopen"])

    for tree in trees.values():
        tree.merge_overlaps()

    print("Trees built for sseqids:", len(trees))
    return trees, mismatches, gaps


def save_pickle(obj, filename):
    with open(filename, "wb") as f:
        pickle.dump(obj, f)


def load_pickle(filename):
    with open(filename, "rb") as f:
        return pickle.load(f)


def load_or_compute_pickle_triplet(prefix, df):
    paths = {
        "trees": f"{prefix}_trees.pkl",
        "mismatch": f"{prefix}_mismatch.pkl",
        "gaps": f"{prefix}_gaps.pkl",
    }

    if all(os.path.exists(p) for p in paths.values()):
        print(f"Loading pickles for prefix: {prefix}")
        trees = load_pickle(paths["trees"])
        mismatch = load_pickle(paths["mismatch"])
        gaps = load_pickle(paths["gaps"])
    else:
        print(f"Computing pickles for prefix: {prefix}")
        trees, mismatch, gaps = build_trees_and_errors(df)
        save_pickle(trees, paths["trees"])
        save_pickle(mismatch, paths["mismatch"])
        save_pickle(gaps, paths["gaps"])

    return trees, mismatch, gaps


def adjusted_tree_len(tree, mismatch_dict, gap_dict, sseqids):
    tree_copy = tree.copy()
    tree_copy.merge_overlaps()

    total_len = sum(iv.end - iv.begin for iv in tree_copy)
    mismatches = sum(mismatch_dict.get(sid, 0) for sid in sseqids)
    gaps = sum(gap_dict.get(sid, 0) for sid in sseqids)

    return max(0, total_len - mismatches - gaps)


def extract_error_intervals(row):
    qseq = str(row["qseq"])
    sseq = str(row["sseq"])

    sstart = int(row["sstart"])
    send = int(row["send"])

    step = 1 if send >= sstart else -1
    pos = sstart

    mismatch_intervals = []
    gap_intervals = []

    for q, s in zip(qseq, sseq):
        if s == "-":
            continue

        interval_start = min(pos, pos + step)
        interval_end = max(pos, pos + step)

        if q == "-":
            gap_intervals.append(f"{interval_start}-{interval_end}")
        elif q != s:
            mismatch_intervals.append(f"{interval_start}-{interval_end}")

        pos += step

    return pd.Series([";".join(mismatch_intervals), ";".join(gap_intervals)])


def parse_interval_string(interval_string):
    intervals = []

    if pd.isna(interval_string):
        return intervals

    for entry in str(interval_string).split(";"):
        if "-" not in entry:
            continue

        try:
            start, end = map(int, entry.split("-"))
        except ValueError:
            continue

        if start < end:
            intervals.append((start, end))

    return intervals


def parse_mismatch_intervals(df_rows, sseqids):
    tree = IntervalTree()
    wanted = set(sseqids)

    for _, row in df_rows.iterrows():
        if normalize_sseqid(row["sseqid"]) not in wanted:
            continue

        for start, end in parse_interval_string(row.get("Mismatch_Intervals", "")):
            tree.addi(start, end)

    tree.merge_overlaps()
    return tree


def parse_gap_intervals(df_rows, sseqids):
    tree = IntervalTree()
    wanted = set(sseqids)

    for _, row in df_rows.iterrows():
        if normalize_sseqid(row["sseqid"]) not in wanted:
            continue

        for start, end in parse_interval_string(row.get("Gap_Intervals", "")):
            tree.addi(start, end)

    tree.merge_overlaps()
    return tree


def total_overlap_len(tree1, tree2):
    total = 0

    for iv1 in tree1:
        for iv2 in tree2.overlap(iv1.begin, iv1.end):
            start = max(iv1.begin, iv2.begin)
            end = min(iv1.end, iv2.end)

            if start < end:
                total += end - start

    return total


def merge_trees(tree_dict, ids):
    merged = IntervalTree()

    for sid in ids:
        merged |= tree_dict.get(sid, IntervalTree())

    merged.merge_overlaps()
    return merged


def main():
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--ds", type=int, required=True)
    parser.add_argument("--size", type=int, default=128)
    parser.add_argument("--base-dir", required=True)
    parser.add_argument("--genome-info-csv", required=True)
    args = parser.parse_args()

    ds = args.ds
    size = args.size
    base_dir = args.base_dir
    genome_info_csv = args.genome_info_csv

    old_full_adj_dir = os.path.join(
        base_dir,
        f"bbert_results{ds}_{size}",
        "blast_results_adj_errors",
    )

    new_bbert_outdir = os.path.join(
        base_dir,
        f"bbert_results{ds}_size{size}_new_bbert",
    )

    new_bbert_adj_dir = os.path.join(
        new_bbert_outdir,
        "blast_results_adj_errors",
    )

    full_name = f"mix_{ds}_{size}bact_{size}euk"
    classified_name = f"new_bbert_384H_classified_bact_{ds}_{size}bact_{size}euk"

    full_file = os.path.join(
        old_full_adj_dir,
        f"{full_name}_blast_with_error_types.csv",
    )

    full_raw_file = os.path.join(
        old_full_adj_dir,
        f"{full_name}_blast_raw.tsv",
    )

    classified_file = os.path.join(
        new_bbert_adj_dir,
        f"{classified_name}_blast_with_error_types.csv",
    )

    intervals_file = os.path.join(
        new_bbert_adj_dir,
        f"{full_name}_blast_with_intervals.csv",
    )

    output_file = os.path.join(
        new_bbert_outdir,
        f"new_bbert_384H_genome_coverage_comparison_{ds}_{size}.csv",
    )

    pickle_dir = os.path.join(new_bbert_outdir, "coverage_pickles")
    os.makedirs(pickle_dir, exist_ok=True)

    print("Full error file:", full_file)
    print("Full raw file:", full_raw_file)
    print("Classified error file:", classified_file)
    print("Genome info CSV:", genome_info_csv)
    print("Intervals file:", intervals_file)
    print("Output file:", output_file)
    print("Pickle dir:", pickle_dir)

    required_files = [
        full_file,
        full_raw_file,
        classified_file,
        genome_info_csv,
    ]

    for path in required_files:
        if not os.path.exists(path):
            raise FileNotFoundError(path)

    if not os.path.exists(intervals_file):
        print("Creating mismatch/gap interval file from full raw BLAST TSV...")

        df_raw = pd.read_csv(full_raw_file, sep="\t", header=None)

        if df_raw.shape[1] != 14:
            raise ValueError(
                f"Expected 14 columns in raw BLAST file with qseq and sseq, "
                f"but got {df_raw.shape[1]} columns: {full_raw_file}"
            )

        df_raw.columns = [
            "qseqid",
            "sseqid",
            "pident",
            "length",
            "mismatch",
            "gapopen",
            "qstart",
            "qend",
            "sstart",
            "send",
            "evalue",
            "bitscore",
            "qseq",
            "sseq",
        ]

        df_raw[["Mismatch_Intervals", "Gap_Intervals"]] = df_raw.apply(
            extract_error_intervals,
            axis=1,
        )

        df_raw.drop(columns=["qseq", "sseq"], inplace=True)
        df_raw.to_csv(intervals_file, index=False)

        print("Saved interval file:", intervals_file)
    else:
        print("Using existing interval file:", intervals_file)

    df_full = pd.read_csv(full_file)
    df_classified = pd.read_csv(classified_file)

    print("Loaded rows from full:", len(df_full))
    print("Loaded rows from classified:", len(df_classified))

    sseqid_to_annotation, annotation_to_length = load_annotation_mappings(
        genome_info_csv,
        ds,
        size,
    )

    full_trees, full_mismatch, full_gaps = load_or_compute_pickle_triplet(
        os.path.join(pickle_dir, f"old_full_mix_{ds}_{size}"),
        df_full,
    )

    class_trees, class_mismatch, class_gaps = load_or_compute_pickle_triplet(
        os.path.join(pickle_dir, f"new_bbert_384H_classified_{ds}_{size}"),
        df_classified,
    )

    annotation_to_sseqids = defaultdict(list)

    for sseqid, annot in sseqid_to_annotation.items():
        annotation_to_sseqids[annot].append(sseqid)

    print("Total annotations:", len(annotation_to_sseqids))

    intervals_df = pd.read_csv(intervals_file)
    intervals_df["sseqid"] = intervals_df["sseqid"].astype(str).str.split(".").str[0]

    results = []

    for annot, sseqids in annotation_to_sseqids.items():
        genome_length = annotation_to_length.get(annot)

        if not genome_length:
            continue

        full_tree = merge_trees(full_trees, sseqids)
        class_tree = merge_trees(class_trees, sseqids)

        union_tree = (full_tree | class_tree).copy()
        union_tree.merge_overlaps()

        full_only_tree = subtract_and_merge(full_tree, class_tree)
        class_only_tree = subtract_and_merge(class_tree, full_tree)

        full_covered_len = adjusted_tree_len(
            full_tree,
            full_mismatch,
            full_gaps,
            sseqids,
        )

        class_covered_len = adjusted_tree_len(
            class_tree,
            class_mismatch,
            class_gaps,
            sseqids,
        )

        union_covered_len = adjusted_tree_len(
            union_tree,
            full_mismatch,
            full_gaps,
            sseqids,
        )

        full_only_coverage = adjusted_tree_len(
            full_only_tree,
            full_mismatch,
            full_gaps,
            sseqids,
        )

        classified_only_coverage = adjusted_tree_len(
            class_only_tree,
            class_mismatch,
            class_gaps,
            sseqids,
        )

        full_mismatch_len = sum(full_mismatch.get(sid, 0) for sid in sseqids)
        full_gaps_len = sum(full_gaps.get(sid, 0) for sid in sseqids)

        class_mismatch_len = sum(class_mismatch.get(sid, 0) for sid in sseqids)
        class_gaps_len = sum(class_gaps.get(sid, 0) for sid in sseqids)

        genome_rows = intervals_df[intervals_df["sseqid"].isin(sseqids)]

        mismatch_tree = parse_mismatch_intervals(genome_rows, sseqids)
        gap_tree = parse_gap_intervals(genome_rows, sseqids)

        full_only_mismatches = total_overlap_len(mismatch_tree, full_only_tree)
        full_only_gaps = total_overlap_len(gap_tree, full_only_tree)

        class_only_mismatches = total_overlap_len(mismatch_tree, class_only_tree)
        class_only_gaps = total_overlap_len(gap_tree, class_only_tree)

        full_errors_total = full_mismatch_len + full_gaps_len
        class_errors_total = class_mismatch_len + class_gaps_len

        errors_outof_coverage_full_only = (
            0
            if full_only_coverage == 0
            else (full_only_mismatches + full_only_gaps) / full_only_coverage
        )

        errors_outof_coverage_full = (
            0
            if full_covered_len == 0
            else full_errors_total / full_covered_len
        )

        errors_outof_coverage_full_dist = (
            0
            if errors_outof_coverage_full == 0
            else errors_outof_coverage_full_only / errors_outof_coverage_full
        )

        errors_outof_coverage_classified_only = (
            0
            if classified_only_coverage == 0
            else (class_only_mismatches + class_only_gaps) / classified_only_coverage
        )

        errors_outof_coverage_classified = (
            0
            if class_covered_len == 0
            else class_errors_total / class_covered_len
        )

        errors_outof_coverage_classified_dist = (
            0
            if errors_outof_coverage_classified == 0
            else errors_outof_coverage_classified_only / errors_outof_coverage_classified
        )

        result = {
            "Annotation": annot,
            "Genome_Length": genome_length,

            "Full_Coverage (%)": round(100 * full_covered_len / genome_length, 2),
            "Classified_Coverage (%)": round(100 * class_covered_len / genome_length, 2),
            "Union_Coverage (%)": round(100 * union_covered_len / genome_length, 2),

            "Full_Only_Coverage (%)": round(100 * full_only_coverage / genome_length, 2),
            "Classified_Only_Coverage (%)": round(
                100 * classified_only_coverage / genome_length,
                2,
            ),

            "Full_Mismatch (%)": round(100 * full_mismatch_len / genome_length, 4),
            "Classified_Mismatch (%)": round(100 * class_mismatch_len / genome_length, 4),

            "Full_Gap (%)": round(100 * full_gaps_len / genome_length, 4),
            "Classified_Gap (%)": round(100 * class_gaps_len / genome_length, 4),

            "Full_Errors (%)": round(100 * full_errors_total / genome_length, 4),
            "Classified_Errors (%)": round(100 * class_errors_total / genome_length, 4),

            "Full_only_mismatches_outof_full_cov (%)": round(
                100 * full_only_mismatches / full_covered_len,
                4,
            ) if full_covered_len else 0,

            "Full_only_gaps_outof_full_cov (%)": round(
                100 * full_only_gaps / full_covered_len,
                4,
            ) if full_covered_len else 0,

            "Classified_only_mismatches_outof_class_cov (%)": round(
                100 * class_only_mismatches / class_covered_len,
                4,
            ) if class_covered_len else 0,

            "Classified_only_gaps_outof_class_cov (%)": round(
                100 * class_only_gaps / class_covered_len,
                4,
            ) if class_covered_len else 0,

            "errors_outof_coverage_full_only": errors_outof_coverage_full_only,
            "errors_outof_coverage_full": errors_outof_coverage_full,
            "errors_outof_coverage_full_dist": errors_outof_coverage_full_dist,

            "errors_outof_coverage_classified_only": errors_outof_coverage_classified_only,
            "errors_outof_coverage_classified": errors_outof_coverage_classified,
            "errors_outof_coverage_classified_dist": errors_outof_coverage_classified_dist,
        }

        results.append(result)

    output_df = pd.DataFrame(results)
    output_df.to_csv(output_file, index=False)

    print("Total genomes processed:", len(results))
    print("Saved:", output_file)


if __name__ == "__main__":
    main()
