#!/usr/bin/env python3
import argparse
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPORT_ALIASES = {
    "total_assembly_length": [
        "Total length (>= 100 bp)", "Total length (≥ 100 bp)",
        "Total length", "Total length (>= 500 bp)", "Total length (≥ 500 bp)",
    ],
    "genome_fraction_percent": ["Genome fraction (%)"],
    "fully_unaligned_contigs": ["# fully unaligned contigs"],
    "fully_unaligned_length": ["Fully unaligned length"],
    "partially_unaligned_contigs": ["# partially unaligned contigs"],
    "partially_unaligned_length": ["Partially unaligned length"],
    "total_unaligned_length": ["Unaligned length"],
}


def clean_number(x):
    if x is None:
        return np.nan
    if isinstance(x, float) and math.isnan(x):
        return np.nan
    s = str(x).strip().replace(",", "").replace("%", "")
    if s in {"", "-", "NA", "NaN", "nan", "None"}:
        return np.nan
    m = re.search(r"-?\d+(?:\.\d+)?", s)
    if not m:
        return np.nan
    return float(m.group(0))


def read_metadata(run_dir: Path) -> dict:
    path = run_dir / "run_metadata.tsv"
    if not path.exists():
        return {}
    df = pd.read_csv(path, sep="\t", dtype=str)
    return {str(r["key"]): str(r["value"]) for _, r in df.iterrows()}


def profile_min_identity(profile: str, metadata: dict) -> float:
    text = f"{profile} {metadata.get('extra_args', '')}"
    m = re.search(r"--min-identity\s+(\d+(?:\.\d+)?)", text)
    if m:
        return float(m.group(1))
    if "identity80" in profile:
        return 80.0
    if "identity95" in profile:
        return 95.0
    return 90.0


def discover_run_dirs(sweep_dir: Path, profiles: list[str] | None, datasets: int | None) -> list[Path]:
    candidates = sorted(p.parent for p in sweep_dir.rglob("run_metadata.tsv"))
    out = []
    for run_dir in candidates:
        md = read_metadata(run_dir)
        profile = md.get("profile", run_dir.parts[-3] if len(run_dir.parts) >= 3 else "")
        ds = str(md.get("dataset", ""))
        condition = md.get("condition", "")
        if profiles and profile not in profiles:
            continue
        if datasets is not None and ds and int(ds) > datasets:
            continue
        if condition not in {"unfiltered", "bbert_filtered"}:
            continue
        out.append(run_dir)
    return out


def report_score(path: Path) -> int:
    s = 0
    p = str(path)
    if "combined_reference" in p:
        s += 1000
    if path.name == "transposed_report.tsv":
        s += 100
    if "runs_per_reference" in p:
        s -= 500
    if "summary" in p:
        s -= 100
    return s


def find_report(run_dir: Path) -> Path | None:
    candidates = list(run_dir.rglob("transposed_report.tsv")) + list(run_dir.rglob("report.tsv"))
    candidates = [p for p in candidates if "report.tex" not in str(p)]
    if not candidates:
        return None
    return sorted(candidates, key=report_score, reverse=True)[0]


def read_quast_report(report_path: Path) -> pd.DataFrame:
    raw = pd.read_csv(report_path, sep="\t", dtype=str, comment="#")
    if raw.empty:
        raise ValueError(f"Empty report: {report_path}")
    first_col = raw.columns[0]
    if report_path.name == "transposed_report.tsv":
        df = raw.rename(columns={first_col: "Assembly"}).set_index("Assembly")
    else:
        df = raw.set_index(first_col).T
        df.index.name = "Assembly"
    df.columns = [str(c).strip() for c in df.columns]
    return df


def pick_metric(row: pd.Series, aliases: list[str]):
    cols = {str(c).lower().strip(): c for c in row.index}
    for alias in aliases:
        key = alias.lower().strip()
        if key in cols:
            return clean_number(row[cols[key]])
    for alias in aliases:
        key = alias.lower().strip()
        for lower, original in cols.items():
            if key in lower:
                return clean_number(row[original])
    return np.nan


def infer_condition(assembly_name: str, metadata: dict) -> str:
    if metadata.get("condition") in {"unfiltered", "bbert_filtered"}:
        return metadata["condition"]
    s = str(assembly_name).lower()
    if "bbert" in s or "classified" in s:
        return "bbert_filtered"
    if "unfiltered" in s or "mix" in s:
        return "unfiltered"
    return str(assembly_name)


def parse_fasta_lengths(path: Path, min_len: int) -> dict[str, int]:
    lengths = {}
    cur = None
    n = 0
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None and n >= min_len:
                    lengths[cur] = n
                cur = line[1:].strip().split()[0]
                n = 0
            else:
                n += len(line.strip())
        if cur is not None and n >= min_len:
            lengths[cur] = n
    return lengths


REAL_ALIGNMENT_RE = re.compile(
    r"Real Alignment\s+\d+:\s+"
    r"(\d+)\s+(\d+)\s*\|\s*"
    r"(\d+)\s+(\d+)\s*\|\s*"
    r"(\d+)\s+(\d+)\s*\|\s*"
    r"([0-9.]+)\s*\|\s*(.+)$"
)
CONTIG_RE = re.compile(r"^\s*CONTIG:\s+(.+?)\s+\((\d+)bp\)")


def ref_genome_id(text: str) -> str:
    token = str(text).strip().split()[0] if str(text).strip() else "unknown_reference"
    return token.split("__seq")[0]


def parse_stdout_alignments(run_dir: Path, min_identity: float) -> pd.DataFrame:
    records = []
    files = sorted(run_dir.rglob("contigs_report*.stdout")) + sorted(run_dir.rglob("*.stdout"))
    seen = set()
    for path in files:
        if path in seen:
            continue
        seen.add(path)
        cur_contig = None
        cur_len = None
        try:
            handle = open(path, errors="replace")
        except OSError:
            continue
        with handle:
            for line in handle:
                mc = CONTIG_RE.search(line)
                if mc:
                    cur_contig = mc.group(1).strip().split()[0]
                    cur_len = int(mc.group(2))
                    continue
                ma = REAL_ALIGNMENT_RE.search(line)
                if not ma or cur_contig is None:
                    continue
                r_start, r_end, q_start, q_end, len_ref, len_q, pident, ref_text = ma.groups()
                pident = float(pident)
                if pident < min_identity:
                    continue
                records.append({
                    "contig_id": cur_contig,
                    "contig_length_from_report": cur_len,
                    "query_start": int(q_start),
                    "query_end": int(q_end),
                    "reference_start": int(r_start),
                    "reference_end": int(r_end),
                    "pident": pident,
                    "reference_genome": ref_genome_id(ref_text),
                    "alignment_source": str(path),
                })
    return pd.DataFrame(records)


def norm_col(c: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(c).lower()).strip("_")


def first_col(df: pd.DataFrame, names: list[str]) -> str | None:
    cmap = {norm_col(c): c for c in df.columns}
    for name in names:
        key = norm_col(name)
        if key in cmap:
            return cmap[key]
    return None


def parse_tsv_alignments(run_dir: Path, min_identity: float) -> pd.DataFrame:
    records = []
    files = sorted(run_dir.rglob("all_alignments*.tsv")) + sorted(run_dir.rglob("*alignment*.tsv"))
    for path in files:
        try:
            df = pd.read_csv(path, sep="\t", dtype=str, comment="#")
        except Exception:
            continue
        if df.empty:
            continue
        qid = first_col(df, ["contig", "contig_id", "qseqid", "query", "query_id", "name"])
        ref = first_col(df, ["reference", "reference_id", "sseqid", "target", "target_id", "ref"])
        qs = first_col(df, ["qstart", "query_start", "start2", "s2", "start_on_contig"])
        qe = first_col(df, ["qend", "query_end", "end2", "e2", "end_on_contig"])
        rs = first_col(df, ["sstart", "reference_start", "start1", "s1", "start_on_ref"])
        re_ = first_col(df, ["send", "reference_end", "end1", "e1", "end_on_ref"])
        pid = first_col(df, ["pident", "idy", "% idy", "identity", "id"])
        if not all([qid, qs, qe, pid]):
            continue
        for _, r in df.iterrows():
            pident = clean_number(r[pid])
            if pd.isna(pident) or pident < min_identity:
                continue
            records.append({
                "contig_id": str(r[qid]).strip().split()[0],
                "contig_length_from_report": np.nan,
                "query_start": int(clean_number(r[qs])),
                "query_end": int(clean_number(r[qe])),
                "reference_start": int(clean_number(r[rs])) if rs else np.nan,
                "reference_end": int(clean_number(r[re_])) if re_ else np.nan,
                "pident": float(pident),
                "reference_genome": ref_genome_id(r[ref]) if ref else "unknown_reference",
                "alignment_source": str(path),
            })
    return pd.DataFrame(records)


def parse_coords_alignments(run_dir: Path, min_identity: float) -> pd.DataFrame:
    records = []
    files = sorted(run_dir.rglob("*.coords")) + sorted(run_dir.rglob("*.coords.filtered"))
    numline = re.compile(r"^\s*\d+")
    for path in files:
        try:
            lines = path.read_text(errors="replace").splitlines()
        except OSError:
            continue
        for line in lines:
            if not numline.match(line):
                continue
            parts = re.split(r"\s+\|\s+|\s+", line.strip())
            vals = [p for p in parts if p != "|"]
            nums = []
            rest_start = 0
            for i, p in enumerate(vals):
                if re.fullmatch(r"-?\d+(?:\.\d+)?", p):
                    nums.append(p)
                    rest_start = i + 1
                else:
                    break
            # nucmer show-coords usually begins:
            # S1 E1 S2 E2 LEN1 LEN2 %IDY ... REF QUERY
            if len(nums) < 7:
                continue
            try:
                r_start, r_end = int(float(nums[0])), int(float(nums[1]))
                q_start, q_end = int(float(nums[2])), int(float(nums[3]))
                pident = float(nums[6])
            except Exception:
                continue
            if pident < min_identity:
                continue
            tail = vals[rest_start:]
            ref_name = tail[-2] if len(tail) >= 2 else "unknown_reference"
            q_name = tail[-1] if len(tail) >= 1 else "unknown_contig"
            records.append({
                "contig_id": q_name.strip().split()[0],
                "contig_length_from_report": np.nan,
                "query_start": q_start,
                "query_end": q_end,
                "reference_start": r_start,
                "reference_end": r_end,
                "pident": pident,
                "reference_genome": ref_genome_id(ref_name),
                "alignment_source": str(path),
            })
    return pd.DataFrame(records)


def load_alignments(run_dir: Path, min_identity: float) -> pd.DataFrame:
    frames = [
        parse_stdout_alignments(run_dir, min_identity),
        parse_tsv_alignments(run_dir, min_identity),
        parse_coords_alignments(run_dir, min_identity),
    ]
    frames = [f for f in frames if f is not None and not f.empty]
    if not frames:
        return pd.DataFrame(columns=[
            "contig_id", "contig_length_from_report", "query_start", "query_end",
            "reference_start", "reference_end", "pident", "reference_genome", "alignment_source",
        ])
    df = pd.concat(frames, ignore_index=True)
    df = df.drop_duplicates(subset=["contig_id", "query_start", "query_end", "reference_genome", "pident"])
    return df


def merge_intervals(intervals):
    clean = []
    for a, b in intervals:
        s, e = min(int(a), int(b)), max(int(a), int(b))
        if s <= e:
            clean.append((s, e))
    if not clean:
        return []
    clean.sort()
    merged = [clean[0]]
    for s, e in clean[1:]:
        ls, le = merged[-1]
        if s <= le + 1:
            merged[-1] = (ls, max(le, e))
        else:
            merged.append((s, e))
    return merged


def decompose_contig(contig_id: str, length: int, sub: pd.DataFrame) -> dict:
    refs = set()
    intervals = []
    sources = set()
    if not sub.empty:
        for _, r in sub.iterrows():
            intervals.append((r["query_start"], r["query_end"]))
            refs.add(str(r.get("reference_genome", "unknown_reference")))
            sources.add(str(r.get("alignment_source", "")))
    merged = merge_intervals(intervals)
    if not merged:
        return {
            "contig_id": contig_id,
            "contig_length": length,
            "aligned_bases": 0,
            "fully_unaligned_bases": length,
            "terminal_unaligned_bases": 0,
            "internal_unaligned_bases": 0,
            "n_alignment_blocks": 0,
            "n_reference_genomes_hit": 0,
            "is_multireference_contig": False,
            "alignment_source": "",
        }
    aligned = sum(e - s + 1 for s, e in merged)
    terminal = max(0, merged[0][0] - 1) + max(0, length - merged[-1][1])
    internal = sum(max(0, nxt_s - prev_e - 1) for (_, prev_e), (nxt_s, _) in zip(merged, merged[1:]))
    return {
        "contig_id": contig_id,
        "contig_length": length,
        "aligned_bases": aligned,
        "fully_unaligned_bases": 0,
        "terminal_unaligned_bases": terminal,
        "internal_unaligned_bases": internal,
        "n_alignment_blocks": len(merged),
        "n_reference_genomes_hit": len(refs),
        "is_multireference_contig": len(refs) > 1,
        "alignment_source": ";".join(sorted(s for s in sources if s)),
    }


def safe_div(a, b):
    return a / b if b and pd.notna(a) and pd.notna(b) else np.nan


def collect_report_rows(run_dirs: list[Path]) -> pd.DataFrame:
    rows = []
    for run_dir in run_dirs:
        md = read_metadata(run_dir)
        report_path = find_report(run_dir)
        if report_path is None:
            rows.append({"run_dir": str(run_dir), "problem": "missing report"})
            continue
        report = read_quast_report(report_path)
        profile = md.get("profile", "unknown_profile")
        dataset = int(md.get("dataset", -1))
        min_identity = profile_min_identity(profile, md)
        for assembly_name, row in report.iterrows():
            condition = infer_condition(str(assembly_name), md)
            if condition not in {"unfiltered", "bbert_filtered"}:
                continue
            out = {
                "dataset": dataset,
                "condition": condition,
                "profile": profile,
                "assembly_name": str(assembly_name),
                "min_identity": min_identity,
                "run_dir": str(run_dir),
                "report_path": str(report_path),
                "extra_args": md.get("extra_args", ""),
                "ref_dir": md.get("ref_dir", ""),
                "contigs": md.get("contigs", ""),
            }
            for key, aliases in REPORT_ALIASES.items():
                out[key] = pick_metric(row, aliases)
            if pd.isna(out["total_unaligned_length"]):
                a = out.get("fully_unaligned_length", np.nan)
                b = out.get("partially_unaligned_length", np.nan)
                out["total_unaligned_length"] = a + b if pd.notna(a) and pd.notna(b) else np.nan
            out["partial_fraction_of_unaligned"] = safe_div(out.get("partially_unaligned_length"), out.get("total_unaligned_length"))
            rows.append(out)
    return pd.DataFrame(rows)


def collect_decomposition_rows(run_dirs: list[Path], min_contig: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    warnings = []
    for run_dir in run_dirs:
        md = read_metadata(run_dir)
        profile = md.get("profile", "unknown_profile")
        dataset = int(md.get("dataset", -1))
        condition = md.get("condition", "")
        min_identity = profile_min_identity(profile, md)
        fasta = Path(md.get("contigs", ""))
        if condition not in {"unfiltered", "bbert_filtered"}:
            warnings.append({"run_dir": str(run_dir), "problem": "missing/invalid condition in metadata"})
            continue
        if not fasta.exists():
            warnings.append({"run_dir": str(run_dir), "profile": profile, "dataset": dataset, "condition": condition, "problem": f"missing FASTA: {fasta}"})
            continue
        lengths = parse_fasta_lengths(fasta, min_contig)
        alignments = load_alignments(run_dir, min_identity)
        if alignments.empty:
            warnings.append({"run_dir": str(run_dir), "profile": profile, "dataset": dataset, "condition": condition, "problem": "no parseable alignments; all contigs treated as fully unaligned"})
        grouped = {k: v for k, v in alignments.groupby("contig_id")} if not alignments.empty else {}
        print(f"[INFO] profile={profile} dataset={dataset} condition={condition} contigs={len(lengths)} alignments={len(alignments)}")
        for contig_id, L in lengths.items():
            row = decompose_contig(contig_id, L, grouped.get(contig_id, pd.DataFrame()))
            row.update({
                "dataset": dataset,
                "condition": condition,
                "profile": profile,
                "min_identity": min_identity,
                "run_dir": str(run_dir),
                "contig_fasta": str(fasta),
            })
            rows.append(row)
    return pd.DataFrame(rows), pd.DataFrame(warnings)


def summarize(contigs: pd.DataFrame) -> pd.DataFrame:
    rows = []
    if contigs.empty:
        return pd.DataFrame()
    for (profile, dataset, condition), sub in contigs.groupby(["profile", "dataset", "condition"], sort=True):
        total = int(sub["contig_length"].sum())
        aligned = int(sub["aligned_bases"].sum())
        full = int(sub["fully_unaligned_bases"].sum())
        terminal = int(sub["terminal_unaligned_bases"].sum())
        internal = int(sub["internal_unaligned_bases"].sum())
        unaligned = full + terminal + internal
        rows.append({
            "dataset": dataset,
            "condition": condition,
            "profile": profile,
            "total_contigs": len(sub),
            "total_assembly_bases": total,
            "bacterial_aligned_bases": aligned,
            "fully_unaligned_bases": full,
            "terminal_unaligned_bases": terminal,
            "internal_unaligned_bases": internal,
            "n_fully_unaligned_contigs": int((sub["fully_unaligned_bases"] > 0).sum()),
            "n_partially_aligned_contigs": int(((sub["aligned_bases"] > 0) & ((sub["terminal_unaligned_bases"] + sub["internal_unaligned_bases"]) > 0)).sum()),
            "n_contigs_with_internal_unaligned_blocks": int((sub["internal_unaligned_bases"] > 0).sum()),
            "n_multireference_contigs": int(sub["is_multireference_contig"].astype(bool).sum()),
            "fully_unaligned_fraction": safe_div(full, total),
            "terminal_unaligned_fraction": safe_div(terminal, total),
            "internal_unaligned_fraction": safe_div(internal, total),
            "internal_fraction_of_unaligned": safe_div(internal, unaligned),
            "aligned_fraction": safe_div(aligned, total),
        })
    return pd.DataFrame(rows)


def before_after(summary: pd.DataFrame) -> pd.DataFrame:
    metrics = [
        "total_assembly_bases", "bacterial_aligned_bases", "fully_unaligned_bases",
        "terminal_unaligned_bases", "internal_unaligned_bases",
        "n_fully_unaligned_contigs", "n_partially_aligned_contigs",
        "n_contigs_with_internal_unaligned_blocks", "n_multireference_contigs",
        "fully_unaligned_fraction", "terminal_unaligned_fraction", "internal_unaligned_fraction",
        "internal_fraction_of_unaligned", "aligned_fraction",
    ]
    rows = []
    if summary.empty:
        return pd.DataFrame()
    for (profile, dataset), sub in summary.groupby(["profile", "dataset"], sort=True):
        pivot = sub.set_index("condition")
        if "unfiltered" not in pivot.index or "bbert_filtered" not in pivot.index:
            continue
        row = {"profile": profile, "dataset": dataset}
        for m in metrics:
            before = pivot.loc["unfiltered", m]
            after = pivot.loc["bbert_filtered", m]
            row[f"{m}_unfiltered"] = before
            row[f"{m}_bbert_filtered"] = after
            row[f"{m}_delta_after_minus_before"] = after - before
            row[f"{m}_ratio_after_div_before"] = after / before if pd.notna(before) and before != 0 else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sweep_dir", required=True)
    parser.add_argument("--out_dir", required=True)
    parser.add_argument("--profiles", default="identity95_use_all,identity80_use_all")
    parser.add_argument("--datasets", type=int, default=4)
    parser.add_argument("--min-contig", type=int, default=100)
    parser.add_argument("--strict", action="store_true")
    args = parser.parse_args()

    sweep_dir = Path(args.sweep_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    profiles = [x.strip() for x in args.profiles.split(",") if x.strip()] if args.profiles else None
    run_dirs = discover_run_dirs(sweep_dir, profiles, args.datasets)
    if not run_dirs:
        raise SystemExit(f"ERROR: no run_metadata.tsv files found under {sweep_dir}")

    expected = len(profiles or []) * args.datasets * 2 if profiles else None
    if expected and len(run_dirs) < expected:
        msg = f"Only found {len(run_dirs)} completed/attempted run dirs; expected {expected}. Missing jobs may still be running or failed."
        if args.strict:
            raise SystemExit("ERROR: " + msg)
        print("[WARN] " + msg)

    reports = collect_report_rows(run_dirs)
    reports_path = out_dir / "metaquast_unaligned_report_summary.csv"
    reports.to_csv(reports_path, index=False)
    print(f"[OK] wrote: {reports_path}")

    contigs, warnings = collect_decomposition_rows(run_dirs, args.min_contig)
    contigs_path = out_dir / "metaquast_contig_level_unaligned_decomposition.csv"
    contigs.to_csv(contigs_path, index=False)
    print(f"[OK] wrote: {contigs_path}")

    if not warnings.empty:
        warnings_path = out_dir / "metaquast_decomposition_warnings.csv"
        warnings.to_csv(warnings_path, index=False)
        print(f"[WARN] wrote: {warnings_path}")

    summary = summarize(contigs)
    summary_path = out_dir / "metaquast_decomposition_summary.csv"
    summary.to_csv(summary_path, index=False)
    print(f"[OK] wrote: {summary_path}")

    paired = before_after(summary)
    paired_path = out_dir / "metaquast_decomposition_before_after_delta.csv"
    paired.to_csv(paired_path, index=False)
    print(f"[OK] wrote: {paired_path}")

    if not summary.empty and not reports.empty:
        cols = [
            "dataset", "condition", "profile", "total_assembly_length", "genome_fraction_percent",
            "fully_unaligned_contigs", "fully_unaligned_length", "partially_unaligned_contigs",
            "partially_unaligned_length", "total_unaligned_length", "partial_fraction_of_unaligned",
        ]
        usable = [c for c in cols if c in reports.columns]
        merged = summary.merge(reports[usable], on=["dataset", "condition", "profile"], how="left")
        merged_path = out_dir / "metaquast_decomposition_summary_with_quast_report_metrics.csv"
        merged.to_csv(merged_path, index=False)
        print(f"[OK] wrote: {merged_path}")

    print("[OK] complete")


if __name__ == "__main__":
    main()
