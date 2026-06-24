#!/usr/bin/env python3
"""Count GO terms in bacterial coding TP and FN reads from New-BBERT outputs.

1. Read the New-BBERT truth/classification CSV in chunks.
2. Retain bacterial coding read pairs classified as TP or FN.
3. Stream the two classified R1 FASTQ files and recover genomic coordinates.
4. For each source organism, load its GTF once and annotate its reads.
5. Propagate each assigned GO term to GO ancestors at depths 1-5.
6. Increment TP/FN counters directly.

"""

from __future__ import annotations

import argparse
import gzip
import re
from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, TextIO

import numpy as np
import pandas as pd
from goatools.obo_parser import GODag
from intervaltree import Interval, IntervalTree


TRUTH_FILENAME = "new_bbert_read_pair_truth_cds_annotations.csv"
BACTERIA_FASTQ = "new_classification_output_bacteria_R1.fastq"
NONBACTERIA_FASTQ = "new_classification_output_nonbacterial_R1.fastq"

REQUIRED_TRUTH_COLUMNS = {
    "normalized_id",
    "source",
    "cds_info",
    "cds_percent",
    "coding_status",
    "true_label",
    "confusion_type",
    "is_bact",
}

REQUIRED_METADATA_COLUMNS = {"organism_name", "gtf_path"}

ONTOLOGY_ATTRIBUTES = {
    "process": "go_process",
    "component": "go_component",
    "function": "go_function",
}

ONTOLOGY_NAMESPACES = {
    "process": "biological_process",
    "component": "cellular_component",
    "function": "molecular_function",
}

HEADER_FIELD_RE = re.compile(r"([A-Za-z_]+):([^\s]+)")
GO_ID_RE = re.compile(r"GO:\d{7}", re.IGNORECASE)
BARE_GO_ID_RE = re.compile(r"(?<!\d)(\d{7})(?!\d)")


@dataclass(frozen=True)
class TruthRecord:
    source: str
    confusion_type: str
    is_bact: bool
    cds_info: str


@dataclass(frozen=True)
class ReadRecord:
    normalized_id: str
    source: str
    chromosome: str
    start: int
    end: int
    confusion_type: str


@dataclass(frozen=True)
class CdsAnnotation:
    process: frozenset[str]
    component: frozenset[str]
    function: frozenset[str]

    def terms(self, ontology: str) -> frozenset[str]:
        return getattr(self, ontology)


def open_text(path: Path) -> TextIO:
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open("rt")


def normalize_read_id(raw_id: str) -> str:
    return str(raw_id).strip().lstrip("@").split()[0].split("/")[0]


def parse_bool(series: pd.Series, column_name: str) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.astype(bool)

    normalized = series.astype(str).str.strip().str.lower()
    mapping = {"true": True, "false": False, "1": True, "0": False}
    invalid = sorted(set(normalized) - set(mapping))
    if invalid:
        raise ValueError(
            f"Column {column_name!r} contains invalid Boolean values: "
            f"{invalid[:10]}"
        )
    return normalized.map(mapping).astype(bool)


def parse_gtf_attributes(text: str) -> dict[str, list[str]]:
    """Parse repeated GTF attributes and tolerate GFF3-style key=value fields."""
    attributes: dict[str, list[str]] = defaultdict(list)

    for raw_field in text.strip().strip(";").split(";"):
        field = raw_field.strip()
        if not field:
            continue

        if "=" in field and (" " not in field.split("=", 1)[0]):
            key, value = field.split("=", 1)
            values = [item.strip().strip('"') for item in value.split(",")]
        else:
            parts = field.split(None, 1)
            if len(parts) != 2:
                continue
            key, value = parts
            values = [value.strip().strip('"')]

        for value in values:
            if value:
                attributes[key].append(value)

    return dict(attributes)


def extract_go_ids(values: Iterable[str]) -> set[str]:
    go_ids: set[str] = set()
    for value in values:
        value = str(value)
        explicit = {match.upper() for match in GO_ID_RE.findall(value)}
        if explicit:
            go_ids.update(explicit)
            continue
        for digits in BARE_GO_ID_RE.findall(value):
            go_ids.add(f"GO:{digits}")
    return go_ids


def go_terms_from_attributes(attributes: dict[str, list[str]]) -> dict[str, set[str]]:
    return {
        ontology: extract_go_ids(attributes.get(attribute_name, []))
        for ontology, attribute_name in ONTOLOGY_ATTRIBUTES.items()
    }


def feature_ids(feature_type: str, attributes: dict[str, list[str]]) -> set[str]:
    ids: set[str] = set(attributes.get("ID", []))
    if feature_type == "gene":
        ids.update(attributes.get("gene_id", []))
    if feature_type in {"transcript", "mRNA"}:
        ids.update(attributes.get("transcript_id", []))
    return {value for value in ids if value}


def parent_ids(feature_type: str, attributes: dict[str, list[str]]) -> set[str]:
    parents: set[str] = set(attributes.get("Parent", []))
    if feature_type != "gene":
        parents.update(attributes.get("gene_id", []))
    if feature_type == "CDS":
        parents.update(attributes.get("transcript_id", []))
    return {value for value in parents if value}


def merge_go_sets(
    destination: dict[str, set[str]],
    source: dict[str, set[str]],
) -> None:
    for ontology in ONTOLOGY_ATTRIBUTES:
        destination[ontology].update(source[ontology])


def inherited_go_terms(
    initial_parents: set[str],
    feature_go: dict[str, dict[str, set[str]]],
    feature_parents: dict[str, set[str]],
) -> dict[str, set[str]]:
    inherited = {ontology: set() for ontology in ONTOLOGY_ATTRIBUTES}
    queue = deque(initial_parents)
    visited: set[str] = set()

    while queue:
        feature_id = queue.popleft()
        if feature_id in visited:
            continue
        visited.add(feature_id)

        if feature_id in feature_go:
            merge_go_sets(inherited, feature_go[feature_id])
        queue.extend(feature_parents.get(feature_id, ()))

    return inherited


def load_cds_trees(gtf_path: Path) -> tuple[dict[str, IntervalTree], dict[str, int]]:
    """Load one organism's CDS annotations from a GTF/GFF file."""
    if not gtf_path.is_file():
        raise FileNotFoundError(f"Missing GTF: {gtf_path}")

    feature_go: dict[str, dict[str, set[str]]] = {}
    feature_parents: dict[str, set[str]] = defaultdict(set)
    cds_rows: list[
        tuple[str, int, int, dict[str, set[str]], set[str]]
    ] = []

    parsed_features = 0
    parsed_cds = 0

    with open_text(gtf_path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(
                    f"Malformed GTF/GFF line {line_number} in {gtf_path}: "
                    f"expected 9 tab-delimited fields"
                )

            chromosome, _source, feature_type, start_text, end_text, _score, _strand, _phase, attribute_text = fields
            attributes = parse_gtf_attributes(attribute_text)
            parsed_features += 1

            direct_go = go_terms_from_attributes(attributes)
            ids = feature_ids(feature_type, attributes)
            parents = parent_ids(feature_type, attributes)

            for feature_id in ids:
                stored = feature_go.setdefault(
                    feature_id,
                    {ontology: set() for ontology in ONTOLOGY_ATTRIBUTES},
                )
                merge_go_sets(stored, direct_go)
                feature_parents[feature_id].update(parents - {feature_id})

            if feature_type != "CDS":
                continue

            start_1based = int(start_text)
            end_1based = int(end_text)
            if start_1based < 1 or end_1based < start_1based:
                raise ValueError(
                    f"Invalid CDS coordinates on line {line_number} in {gtf_path}: "
                    f"{start_1based}-{end_1based}"
                )

            # GTF/GFF coordinates are 1-based inclusive. FASTQ Start/End values
            # are treated as 0-based half-open, as shown by 151-bp reads having
            # End - Start == 151.
            start_0based = start_1based - 1
            end_0based = end_1based
            cds_rows.append(
                (
                    chromosome,
                    start_0based,
                    end_0based,
                    direct_go,
                    parents,
                )
            )
            parsed_cds += 1

    trees: dict[str, IntervalTree] = defaultdict(IntervalTree)
    cds_with_any_go = 0

    for chromosome, start, end, direct_go, parents in cds_rows:
        combined = {ontology: set(values) for ontology, values in direct_go.items()}
        merge_go_sets(
            combined,
            inherited_go_terms(parents, feature_go, feature_parents),
        )

        annotation = CdsAnnotation(
            process=frozenset(combined["process"]),
            component=frozenset(combined["component"]),
            function=frozenset(combined["function"]),
        )
        if any(annotation.terms(ontology) for ontology in ONTOLOGY_ATTRIBUTES):
            cds_with_any_go += 1

        trees[chromosome].addi(start, end, annotation)

    qc = {
        "gtf_features": parsed_features,
        "gtf_cds_features": parsed_cds,
        "gtf_cds_with_any_go": cds_with_any_go,
        "gtf_chromosomes_with_cds": len(trees),
    }
    return dict(trees), qc


def select_best_cds(
    tree: IntervalTree | None,
    start: int,
    end: int,
) -> Interval | None:
    if tree is None:
        return None

    hits = tree.overlap(start, end)
    if not hits:
        return None

    return min(
        hits,
        key=lambda interval: (
            -max(0, min(end, interval.end) - max(start, interval.begin)),
            interval.begin,
            interval.end,
            repr(interval.data),
        ),
    )


def load_bacteria_gtf_map(metadata_path: Path) -> dict[str, Path]:
    metadata = pd.read_csv(metadata_path)
    missing = REQUIRED_METADATA_COLUMNS - set(metadata.columns)
    if missing:
        raise ValueError(
            f"{metadata_path} is missing required columns: {sorted(missing)}"
        )

    duplicated = metadata["organism_name"].duplicated(keep=False)
    if duplicated.any():
        examples = metadata.loc[duplicated, "organism_name"].head(10).tolist()
        raise ValueError(
            "organism_name must be unique in the bacterial metadata. "
            f"Examples: {examples}"
        )

    return {
        str(row.organism_name): Path(str(row.gtf_path))
        for row in metadata[["organism_name", "gtf_path"]].itertuples(index=False)
    }


def load_selected_truth(
    truth_path: Path,
    chunk_size: int,
) -> tuple[dict[str, TruthRecord], dict[str, object]]:
    header = pd.read_csv(truth_path, nrows=0)
    missing = REQUIRED_TRUTH_COLUMNS - set(header.columns)
    if missing:
        raise ValueError(
            f"{truth_path} is missing required columns: {sorted(missing)}"
        )

    usecols = [
        "normalized_id",
        "source",
        "cds_info",
        "cds_percent",
        "coding_status",
        "true_label",
        "confusion_type",
        "is_bact",
    ]
    if "dataset" in header.columns:
        usecols.insert(0, "dataset")

    selected: dict[str, TruthRecord] = {}
    total_rows = 0
    bacterial_rows = 0
    coding_rows = 0
    tp_rows = 0
    fn_rows = 0
    dataset_values: set[str] = set()

    for chunk_number, chunk in enumerate(
        pd.read_csv(truth_path, usecols=usecols, chunksize=chunk_size),
        start=1,
    ):
        total_rows += len(chunk)
        if "dataset" in chunk.columns:
            dataset_values.update(
                chunk["dataset"].dropna().astype(str).unique().tolist()
            )

        chunk["normalized_id"] = chunk["normalized_id"].map(normalize_read_id)
        chunk["source"] = chunk["source"].astype(str)
        chunk["true_label"] = chunk["true_label"].astype(str).str.strip().str.lower()
        chunk["coding_status"] = chunk["coding_status"].astype(str).str.strip().str.lower()
        chunk["confusion_type"] = chunk["confusion_type"].astype(str).str.strip().str.upper()
        chunk["is_bact"] = parse_bool(chunk["is_bact"], "is_bact")
        chunk["cds_percent"] = pd.to_numeric(chunk["cds_percent"], errors="coerce")

        bacteria = chunk[chunk["true_label"].eq("bacteria")].copy()
        bacterial_rows += len(bacteria)

        expected = np.where(bacteria["is_bact"], "TP", "FN")
        mismatches = bacteria["confusion_type"].to_numpy() != expected
        if mismatches.any():
            examples = bacteria.loc[
                mismatches,
                ["normalized_id", "source", "is_bact", "confusion_type"],
            ].head(10)
            raise ValueError(
                "Bacterial confusion_type values disagree with is_bact in "
                f"{truth_path}, chunk {chunk_number}. Examples: "
                f"{examples.to_dict(orient='records')}"
            )

        coding = bacteria[
            bacteria["coding_status"].eq("coding")
            & bacteria["cds_percent"].gt(0)
            & bacteria["confusion_type"].isin(["TP", "FN"])
        ].copy()
        coding_rows += len(coding)
        tp_rows += int(coding["confusion_type"].eq("TP").sum())
        fn_rows += int(coding["confusion_type"].eq("FN").sum())

        duplicate_ids = [
            normalized_id
            for normalized_id in coding["normalized_id"]
            if normalized_id in selected
        ]
        if duplicate_ids:
            raise ValueError(
                f"Duplicate selected normalized_id values in {truth_path}. "
                f"Examples: {duplicate_ids[:10]}"
            )

        for row in coding[
            ["normalized_id", "source", "confusion_type", "is_bact", "cds_info"]
        ].itertuples(index=False):
            selected[str(row.normalized_id)] = TruthRecord(
                source=str(row.source),
                confusion_type=str(row.confusion_type),
                is_bact=bool(row.is_bact),
                cds_info=str(row.cds_info),
            )

    if len(dataset_values) > 1:
        raise ValueError(
            f"{truth_path} contains multiple dataset values: {sorted(dataset_values)}"
        )

    qc = {
        "truth_rows": total_rows,
        "bacterial_truth_rows": bacterial_rows,
        "selected_bacterial_coding_rows": coding_rows,
        "selected_tp_rows": tp_rows,
        "selected_fn_rows": fn_rows,
        "dataset_values": ";".join(sorted(dataset_values)),
    }
    return selected, qc


def parse_fastq_header(header: str, path: Path, record_number: int) -> dict[str, object]:
    if not header.startswith("@"):
        raise ValueError(
            f"Malformed FASTQ header at record {record_number} in {path}"
        )

    fields = dict(HEADER_FIELD_RE.findall(header))
    required = {"Start", "End", "Chromosome", "CDS_info", "Source"}
    missing = required - set(fields)
    if missing:
        raise ValueError(
            f"FASTQ record {record_number} in {path} is missing fields: "
            f"{sorted(missing)}"
        )

    start = int(fields["Start"])
    end = int(fields["End"])
    if end <= start:
        raise ValueError(
            f"Non-positive read length at record {record_number} in {path}: "
            f"{start}-{end}"
        )

    return {
        "normalized_id": normalize_read_id(header),
        "start": start,
        "end": end,
        "chromosome": fields["Chromosome"],
        "source": fields["Source"],
        "cds_info": fields["CDS_info"],
    }


def collect_selected_fastq_reads(
    fastq_path: Path,
    selected: dict[str, TruthRecord],
    expected_is_bact: bool,
    seen: set[str],
    reads_by_organism: dict[str, list[ReadRecord]],
) -> int:
    selected_found = 0

    with open_text(fastq_path) as handle:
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
                    f"Truncated FASTQ record {record_number} in {fastq_path}"
                )
            if not plus.startswith("+"):
                raise ValueError(
                    f"Malformed FASTQ separator at record {record_number} in {fastq_path}"
                )

            normalized_id = normalize_read_id(header)
            truth = selected.get(normalized_id)
            if truth is None:
                continue

            if normalized_id in seen:
                raise ValueError(
                    f"Selected read {normalized_id} occurs more than once across "
                    "the classified R1 FASTQ files"
                )

            metadata = parse_fastq_header(header, fastq_path, record_number)
            if truth.is_bact != expected_is_bact:
                raise ValueError(
                    f"Read {normalized_id} is in {fastq_path.name}, but is_bact="
                    f"{truth.is_bact} in the truth CSV"
                )
            if metadata["source"] != truth.source:
                raise ValueError(
                    f"Source mismatch for {normalized_id}: truth={truth.source}, "
                    f"FASTQ={metadata['source']}"
                )
            if metadata["cds_info"] != truth.cds_info:
                raise ValueError(
                    f"CDS_info mismatch for {normalized_id}: truth={truth.cds_info}, "
                    f"FASTQ={metadata['cds_info']}"
                )

            seen.add(normalized_id)
            selected_found += 1
            reads_by_organism[truth.source].append(
                ReadRecord(
                    normalized_id=normalized_id,
                    source=truth.source,
                    chromosome=str(metadata["chromosome"]),
                    start=int(metadata["start"]),
                    end=int(metadata["end"]),
                    confusion_type=truth.confusion_type,
                )
            )

    return selected_found


def propagated_levels(
    go_id: str,
    expected_namespace: str,
    go_dag: GODag,
    max_level: int,
    cache: dict[tuple[str, str, int], tuple[frozenset[str], ...]],
) -> tuple[frozenset[str], ...]:
    cache_key = (go_id, expected_namespace, max_level)
    if cache_key in cache:
        return cache[cache_key]

    levels = [set() for _ in range(max_level)]
    if go_id not in go_dag:
        result = tuple(frozenset() for _ in range(max_level))
        cache[cache_key] = result
        return result

    source_term = go_dag[go_id]
    if source_term.namespace != expected_namespace:
        result = tuple(frozenset() for _ in range(max_level))
        cache[cache_key] = result
        return result

    propagated_ids = {source_term.id, *source_term.get_all_parents()}
    for propagated_id in propagated_ids:
        term = go_dag.get(propagated_id)
        if term is None or term.namespace != expected_namespace:
            continue
        if 1 <= term.depth <= max_level:
            levels[term.depth - 1].add(term.id)

    result = tuple(frozenset(level) for level in levels)
    cache[cache_key] = result
    return result


def annotate_organism_reads(
    dataset_label: str,
    organism: str,
    reads: list[ReadRecord],
    gtf_path: Path,
    go_dag: GODag,
    max_level: int,
    counts: Counter,
    propagation_cache: dict[tuple[str, str, int], tuple[frozenset[str], ...]],
) -> dict[str, object]:
    trees, gtf_qc = load_cds_trees(gtf_path)

    tp_reads = sum(read.confusion_type == "TP" for read in reads)
    fn_reads = sum(read.confusion_type == "FN" for read in reads)
    reads_with_cds_overlap = 0
    reads_with_any_go = 0
    reads_with_go = Counter()
    unknown_direct_go_ids = 0
    namespace_mismatches = 0

    for read in reads:
        interval = select_best_cds(
            trees.get(read.chromosome),
            read.start,
            read.end,
        )
        if interval is None:
            continue

        reads_with_cds_overlap += 1
        annotation: CdsAnnotation = interval.data
        read_has_any_go = False

        for ontology, expected_namespace in ONTOLOGY_NAMESPACES.items():
            direct_ids = annotation.terms(ontology)
            level_terms = [set() for _ in range(max_level)]

            for go_id in direct_ids:
                if go_id not in go_dag:
                    unknown_direct_go_ids += 1
                    continue
                if go_dag[go_id].namespace != expected_namespace:
                    namespace_mismatches += 1
                    continue

                propagated = propagated_levels(
                    go_id,
                    expected_namespace,
                    go_dag,
                    max_level,
                    propagation_cache,
                )
                for level_index, terms in enumerate(propagated):
                    level_terms[level_index].update(terms)

            if any(level_terms):
                reads_with_go[ontology] += 1
                read_has_any_go = True

            for level_index, terms in enumerate(level_terms, start=1):
                for term_id in terms:
                    counts[(ontology, level_index, term_id, read.confusion_type)] += 1

        if read_has_any_go:
            reads_with_any_go += 1

    return {
        "dataset": dataset_label,
        "organism_name": organism,
        "gtf_path": str(gtf_path),
        "selected_reads": len(reads),
        "selected_tp_reads": tp_reads,
        "selected_fn_reads": fn_reads,
        "reads_with_cds_overlap": reads_with_cds_overlap,
        "reads_with_any_go": reads_with_any_go,
        "reads_with_process_go": int(reads_with_go["process"]),
        "reads_with_component_go": int(reads_with_go["component"]),
        "reads_with_function_go": int(reads_with_go["function"]),
        "unknown_direct_go_ids": unknown_direct_go_ids,
        "namespace_mismatches": namespace_mismatches,
        **gtf_qc,
    }


def process_result_dir(
    result_dir: Path,
    gtf_map: dict[str, Path],
    go_dag: GODag,
    max_level: int,
    chunk_size: int,
    counts: Counter,
    propagation_cache: dict[tuple[str, str, int], tuple[frozenset[str], ...]],
) -> tuple[dict[str, object], list[dict[str, object]]]:
    truth_path = result_dir / TRUTH_FILENAME
    bacteria_fastq = result_dir / BACTERIA_FASTQ
    nonbacteria_fastq = result_dir / NONBACTERIA_FASTQ

    for path in (truth_path, bacteria_fastq, nonbacteria_fastq):
        if not path.is_file():
            raise FileNotFoundError(f"Missing required input: {path}")

    selected, truth_qc = load_selected_truth(truth_path, chunk_size)
    if not selected:
        raise ValueError(f"No bacterial coding TP/FN reads selected from {truth_path}")

    reads_by_organism: dict[str, list[ReadRecord]] = defaultdict(list)
    seen: set[str] = set()

    found_bacteria = collect_selected_fastq_reads(
        bacteria_fastq,
        selected,
        expected_is_bact=True,
        seen=seen,
        reads_by_organism=reads_by_organism,
    )
    found_nonbacteria = collect_selected_fastq_reads(
        nonbacteria_fastq,
        selected,
        expected_is_bact=False,
        seen=seen,
        reads_by_organism=reads_by_organism,
    )

    missing_ids = sorted(set(selected) - seen)
    if missing_ids:
        raise ValueError(
            f"{len(missing_ids):,} selected truth rows were absent from the two "
            f"classified R1 FASTQ files in {result_dir}. Examples: {missing_ids[:10]}"
        )

    missing_gtf_organisms = sorted(set(reads_by_organism) - set(gtf_map))
    if missing_gtf_organisms:
        raise ValueError(
            "Selected bacterial organisms are missing from the bacterial metadata: "
            f"{missing_gtf_organisms[:10]}"
        )

    dataset_label = truth_qc["dataset_values"] or result_dir.name
    organism_qc_rows: list[dict[str, object]] = []

    for organism_index, organism in enumerate(sorted(reads_by_organism), start=1):
        organism_reads = reads_by_organism[organism]
        print(
            f"[INFO] {result_dir.name}: organism {organism_index}/"
            f"{len(reads_by_organism)}: {organism} ({len(organism_reads):,} reads)"
        )
        organism_qc_rows.append(
            annotate_organism_reads(
                dataset_label=dataset_label,
                organism=organism,
                reads=organism_reads,
                gtf_path=gtf_map[organism],
                go_dag=go_dag,
                max_level=max_level,
                counts=counts,
                propagation_cache=propagation_cache,
            )
        )

    result_qc = {
        "result_dir": str(result_dir),
        **truth_qc,
        "selected_found_in_bacteria_fastq": found_bacteria,
        "selected_found_in_nonbacteria_fastq": found_nonbacteria,
        "selected_found_total": len(seen),
        "selected_organisms": len(reads_by_organism),
        "reads_with_cds_overlap": sum(
            int(row["reads_with_cds_overlap"]) for row in organism_qc_rows
        ),
        "reads_with_any_go": sum(
            int(row["reads_with_any_go"]) for row in organism_qc_rows
        ),
        "reads_with_process_go": sum(
            int(row["reads_with_process_go"]) for row in organism_qc_rows
        ),
        "reads_with_component_go": sum(
            int(row["reads_with_component_go"]) for row in organism_qc_rows
        ),
        "reads_with_function_go": sum(
            int(row["reads_with_function_go"]) for row in organism_qc_rows
        ),
        "unknown_direct_go_ids": sum(
            int(row["unknown_direct_go_ids"]) for row in organism_qc_rows
        ),
        "namespace_mismatches": sum(
            int(row["namespace_mismatches"]) for row in organism_qc_rows
        ),
    }
    return result_qc, organism_qc_rows


def counts_to_frame(counts: Counter, go_dag: GODag) -> pd.DataFrame:
    keys = sorted(
        {(ontology, level, term_id) for ontology, level, term_id, _ in counts},
        key=lambda item: (item[0], item[1], item[2]),
    )

    rows = []
    for ontology, level, term_id in keys:
        term = go_dag.get(term_id)
        rows.append(
            {
                "ontology": ontology,
                "level": level,
                "go_id": term_id,
                "go_name": term.name if term is not None else "UNKNOWN",
                "TP": int(counts[(ontology, level, term_id, "TP")]),
                "FN": int(counts[(ontology, level, term_id, "FN")]),
            }
        )

    return pd.DataFrame(rows)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--result-dir",
        action="append",
        required=True,
        type=Path,
        help="New-BBERT result directory. Repeat to combine datasets.",
    )
    parser.add_argument("--bacteria-metadata", required=True, type=Path)
    parser.add_argument("--go-obo", required=True, type=Path)
    parser.add_argument("--counts-output", required=True, type=Path)
    parser.add_argument("--qc-output", required=True, type=Path)
    parser.add_argument("--organism-qc-output", required=True, type=Path)
    parser.add_argument("--chunk-size", type=int, default=250_000)
    parser.add_argument("--max-go-level", type=int, default=5)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.chunk_size < 1:
        raise ValueError("--chunk-size must be positive")
    if args.max_go_level < 1:
        raise ValueError("--max-go-level must be positive")

    gtf_map = load_bacteria_gtf_map(args.bacteria_metadata)
    print(f"[INFO] Loading GO DAG: {args.go_obo}")
    go_dag = GODag(str(args.go_obo), load_obsolete=False)
    print(f"[INFO] GO DAG terms: {len(go_dag):,}")

    counts: Counter = Counter()
    propagation_cache: dict[
        tuple[str, str, int], tuple[frozenset[str], ...]
    ] = {}
    qc_rows: list[dict[str, object]] = []
    organism_qc_rows: list[dict[str, object]] = []

    for result_index, result_dir in enumerate(args.result_dir, start=1):
        print(
            f"\n[INFO] Processing result directory {result_index}/"
            f"{len(args.result_dir)}: {result_dir}"
        )
        result_qc, current_organism_qc = process_result_dir(
            result_dir=result_dir,
            gtf_map=gtf_map,
            go_dag=go_dag,
            max_level=args.max_go_level,
            chunk_size=args.chunk_size,
            counts=counts,
            propagation_cache=propagation_cache,
        )
        qc_rows.append(result_qc)
        organism_qc_rows.extend(current_organism_qc)

    counts_frame = counts_to_frame(counts, go_dag)
    if counts_frame.empty:
        raise ValueError("No GO term counts were produced")

    expected_panels = {
        (ontology, level)
        for ontology in ONTOLOGY_ATTRIBUTES
        for level in range(1, args.max_go_level + 1)
    }
    observed_panels = set(
        counts_frame[["ontology", "level"]].itertuples(index=False, name=None)
    )
    missing_panels = sorted(expected_panels - observed_panels)
    if missing_panels:
        raise ValueError(
            f"No GO counts were produced for these ontology/level panels: "
            f"{missing_panels}"
        )

    for output in (
        args.counts_output,
        args.qc_output,
        args.organism_qc_output,
    ):
        output.parent.mkdir(parents=True, exist_ok=True)

    counts_frame.to_csv(args.counts_output, index=False)
    pd.DataFrame(qc_rows).to_csv(args.qc_output, index=False)
    pd.DataFrame(organism_qc_rows).to_csv(
        args.organism_qc_output,
        index=False,
    )

    print(f"\n[DONE] GO term rows: {len(counts_frame):,}")
    print(f"[DONE] Wrote: {args.counts_output}")
    print(f"[DONE] Wrote: {args.qc_output}")
    print(f"[DONE] Wrote: {args.organism_qc_output}")


if __name__ == "__main__":
    main()
