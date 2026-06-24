#!/usr/bin/env python3
"""Count GO terms in eukaryotic coding TN and FP reads.

Eukaryotic functionality is derived through the validated production chain:

read coordinates -> overlapping CDS -> resolved NCBI GeneID ->
assembly-specific NCBI GAF -> direct GO terms -> GO ancestors at depths 1-5.

Organisms without a valid assembly-specific GAF are excluded completely from
both TN and FP GO counts and are recorded in the exclusion/QC outputs.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import math
import re
import shutil
import time
import urllib.error
import urllib.request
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
REQUIRED_MANIFEST_COLUMNS = {
    "organism_name",
    "assembly_accession",
    "gtf_path",
    "gaf_path",
    "gaf_status",
    "ftp_path",
}
REQUIRED_EUKARYOTE_METADATA_COLUMNS = {"organism_name", "gtf_path"}

ASSEMBLY_ACCESSION_RE = re.compile(r"(GCF_\d+\.\d+)")

ONTOLOGY_NAMESPACES = {
    "process": "biological_process",
    "component": "cellular_component",
    "function": "molecular_function",
}
ASPECT_TO_ONTOLOGY = {
    "P": "process",
    "C": "component",
    "F": "function",
}

HEADER_FIELD_RE = re.compile(r"([A-Za-z_]+):([^\s]+)")
GENEID_RE = re.compile(r"(?:GeneID:)?(\d+)", re.IGNORECASE)
STRICT_GENEID_RE = re.compile(r"GeneID:(\d+)", re.IGNORECASE)

IDENTIFIER_ATTRIBUTE_KEYS = {
    "ID",
    "Parent",
    "gene_id",
    "transcript_id",
    "protein_id",
    "locus_tag",
}

VALID_GAF_STATUSES = {"cached", "downloaded"}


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
class CdsRecord:
    strand: str
    product: str
    direct_geneids: frozenset[str]
    resolved_geneids: frozenset[str]
    gene_id: str
    transcript_id: str
    protein_id: str
    locus_tag: str
    stable_identifier: str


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


def open_assembly_summary_text(path: Path) -> TextIO:
    """Open an NCBI assembly summary, including a gzipped file."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing RefSeq assembly summary: {path}")
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace")
    return path.open("rt", encoding="utf-8-sig", errors="replace")


def load_assembly_summary(path: Path) -> pd.DataFrame:
    """Read assembly_accession and ftp_path from an NCBI RefSeq summary.

    Official NCBI files normally contain a tab-delimited comment header whose
    first field is ``# assembly_accession``. This parser does not depend on
    that exact prefix: it tolerates a UTF-8 BOM, leading whitespace, extra
    comment lines and headerless NCBI assembly-summary files.
    """
    header: list[str] | None = None
    first_nonempty_lines: list[str] = []
    first_data_field_count: int | None = None

    with open_assembly_summary_text(path) as handle:
        for raw_line in handle:
            line = raw_line.strip("\r\n")
            stripped = line.lstrip("\ufeff").strip()
            if not stripped:
                continue

            if len(first_nonempty_lines) < 8:
                first_nonempty_lines.append(stripped[:300])

            possible_header = stripped
            if possible_header.startswith("#"):
                possible_header = possible_header[1:].strip()

            fields = [field.strip() for field in possible_header.split("\t")]
            if "assembly_accession" in fields and "ftp_path" in fields:
                header = fields
                break

            if not stripped.startswith("#"):
                first_data_field_count = len(stripped.split("\t"))
                break

    if first_nonempty_lines and any(
        marker in first_nonempty_lines[0].lower()
        for marker in ("<!doctype html", "<html", "access denied")
    ):
        raise ValueError(
            f"{path} is not an NCBI assembly summary; it appears to contain "
            "HTML or an access-error page. Download assembly_summary_refseq.txt "
            "as plain text from NCBI."
        )

    if header is not None:
        summary = pd.read_csv(
            path,
            sep="\t",
            comment="#",
            names=header,
            dtype=str,
            low_memory=False,
            compression="infer",
        )
        required = {"assembly_accession", "ftp_path"}
        missing = required - set(summary.columns)
        if missing:
            raise ValueError(
                f"{path} is missing assembly-summary columns: {sorted(missing)}"
            )
        summary = summary[["assembly_accession", "ftp_path"]].copy()
    else:
        # In the standard NCBI assembly-summary layout, assembly_accession is
        # column 1 and ftp_path is column 20. This fallback supports files from
        # which the comment header was removed.
        if first_data_field_count is None or first_data_field_count < 20:
            preview = " | ".join(first_nonempty_lines)
            raise ValueError(
                f"Could not identify an NCBI assembly-summary header or a "
                f"standard headerless layout in {path}. First lines: {preview}"
            )
        summary = pd.read_csv(
            path,
            sep="\t",
            comment="#",
            header=None,
            usecols=[0, 19],
            names=["assembly_accession", "ftp_path"],
            dtype=str,
            low_memory=False,
            compression="infer",
        )

    summary["assembly_accession"] = (
        summary["assembly_accession"].fillna("").astype(str).str.strip()
    )
    summary["ftp_path"] = summary["ftp_path"].fillna("").astype(str).str.strip()
    summary = summary[
        summary["assembly_accession"].str.match(r"^GCF_\d+\.\d+$")
    ].copy()
    summary = summary.drop_duplicates("assembly_accession", keep="first")

    if summary.empty:
        preview = " | ".join(first_nonempty_lines)
        raise ValueError(
            f"No RefSeq GCF assembly rows were parsed from {path}. "
            f"First lines: {preview}"
        )

    return summary.set_index("assembly_accession", drop=False)


def extract_assembly_accession(gtf_path: str) -> str | None:
    match = ASSEMBLY_ACCESSION_RE.search(str(gtf_path))
    return match.group(1) if match else None


def ftp_to_https(ftp_path: str) -> str:
    """Convert an NCBI FTP path to an HTTPS directory URL."""
    url = str(ftp_path).strip().rstrip("/")
    if url.startswith("ftp://ftp.ncbi.nlm.nih.gov"):
        return url.replace(
            "ftp://ftp.ncbi.nlm.nih.gov",
            "https://ftp.ncbi.nlm.nih.gov",
            1,
        )
    if url.startswith("ftp://"):
        return "https://" + url[len("ftp://") :]
    return url


def fetch_bytes(
    url: str,
    timeout_seconds: int,
    retries: int,
) -> bytes:
    """Download a small remote resource with bounded retries."""
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        request = urllib.request.Request(
            url,
            headers={"User-Agent": "BBERT-eukaryotic-GO-analysis/2.0"},
        )
        try:
            with urllib.request.urlopen(
                request,
                timeout=timeout_seconds,
            ) as response:
                return response.read()
        except (
            urllib.error.HTTPError,
            urllib.error.URLError,
            TimeoutError,
            OSError,
        ) as error:
            last_error = error
            if attempt < retries:
                time.sleep(min(2**attempt, 10))

    assert last_error is not None
    raise last_error


def fetch_md5_map(
    ftp_path: str,
    timeout_seconds: int,
    retries: int,
) -> dict[str, str]:
    """Read the exact filenames and checksums listed by NCBI."""
    md5_url = f"{ftp_to_https(ftp_path)}/md5checksums.txt"
    text = fetch_bytes(
        md5_url,
        timeout_seconds=timeout_seconds,
        retries=retries,
    ).decode("utf-8", errors="replace")

    checksums: dict[str, str] = {}
    for line in text.splitlines():
        parts = line.strip().split()
        if len(parts) < 2:
            continue
        checksum = parts[0].strip().lower()
        filename = parts[-1].strip().lstrip("*./")
        if len(checksum) == 32:
            checksums[filename] = checksum
    return checksums


def choose_gaf_filename(
    md5_map: dict[str, str],
    assembly_accession: str,
) -> tuple[str | None, str]:
    """Select the assembly GAF filename listed by NCBI.

    NCBI eukaryotic GAF prefixes are not reliably identical to the assembly
    directory basename. Therefore, the filename is discovered from
    md5checksums.txt rather than guessed.
    """
    candidates = sorted(
        filename
        for filename in md5_map
        if filename.endswith("_gene_ontology.gaf.gz")
    )
    if not candidates:
        return None, "no_gene_ontology_gaf_listed"
    if len(candidates) == 1:
        return candidates[0], "single_gene_ontology_gaf_listed"

    accession_matches = [
        filename
        for filename in candidates
        if filename.startswith(f"{assembly_accession}_")
        or filename.startswith(f"{assembly_accession}-")
    ]
    if len(accession_matches) == 1:
        return accession_matches[0], "selected_unique_accession_match"

    return None, "ambiguous_gene_ontology_gaf_filenames:" + ";".join(candidates)


def md5sum(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_local_gaf(path: Path) -> bool:
    """Return True only for a nonempty, readable GAF gzip file."""
    if not path.is_file() or path.stat().st_size == 0:
        return False
    try:
        with gzip.open(
            path,
            "rt",
            encoding="utf-8",
            errors="replace",
        ) as handle:
            for line in handle:
                if not line.strip() or line.startswith("!"):
                    continue
                fields = line.rstrip("\n").split("\t")
                return len(fields) >= 15 and fields[4].startswith("GO:")
    except (OSError, EOFError):
        return False
    return False


def download_gaf(
    url: str,
    destination: Path,
    expected_md5: str,
    timeout_seconds: int,
    retries: int,
) -> tuple[str, str, str]:
    """Download, checksum and validate one assembly-specific GAF."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".part")
    temporary.unlink(missing_ok=True)
    last_error = "download_failed"

    for attempt in range(1, retries + 1):
        request = urllib.request.Request(
            url,
            headers={"User-Agent": "BBERT-eukaryotic-GO-analysis/2.0"},
        )
        try:
            with urllib.request.urlopen(
                request,
                timeout=timeout_seconds,
            ) as response:
                with temporary.open("wb") as output_handle:
                    shutil.copyfileobj(response, output_handle)

            actual_md5 = md5sum(temporary)
            if actual_md5.lower() != expected_md5.lower():
                last_error = (
                    "md5_mismatch:"
                    f"expected={expected_md5},actual={actual_md5}"
                )
                temporary.unlink(missing_ok=True)
            elif not validate_local_gaf(temporary):
                last_error = "downloaded_file_failed_gaf_validation"
                temporary.unlink(missing_ok=True)
            else:
                temporary.replace(destination)
                return "downloaded", "downloaded_and_verified", actual_md5

        except (
            urllib.error.HTTPError,
            urllib.error.URLError,
            TimeoutError,
            OSError,
        ) as error:
            last_error = f"{type(error).__name__}:{error}"
            temporary.unlink(missing_ok=True)

        if attempt < retries:
            time.sleep(min(2**attempt, 10))

    return "download_failed", last_error, ""


def build_eukaryotic_gaf_manifest(
    eukaryote_metadata: Path,
    assembly_summary_path: Path,
    gaf_dir: Path,
    manifest_output: Path,
    download_missing: bool,
    timeout_seconds: int,
    retries: int,
) -> pd.DataFrame:
    """Create the assembly-to-GAF manifest required by the eukaryotic count.

    Remote GAF filenames are discovered from each assembly directory's
    md5checksums.txt file. This permanently incorporates the logic that was
    previously performed by the one-time repair script.
    """
    metadata = pd.read_csv(eukaryote_metadata)
    missing = REQUIRED_EUKARYOTE_METADATA_COLUMNS - set(metadata.columns)
    if missing:
        raise ValueError(
            f"{eukaryote_metadata} is missing columns: {sorted(missing)}"
        )

    duplicated = metadata["organism_name"].duplicated(keep=False)
    if duplicated.any():
        examples = metadata.loc[duplicated, "organism_name"].head(10).tolist()
        raise ValueError(
            "organism_name must be unique in the eukaryotic metadata. "
            f"Examples: {examples}"
        )

    summary = load_assembly_summary(assembly_summary_path)
    gaf_dir.mkdir(parents=True, exist_ok=True)
    manifest_output.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, str]] = []
    metadata_rows = metadata[["organism_name", "gtf_path"]]
    total_organisms = len(metadata_rows)

    for index, row in enumerate(metadata_rows.itertuples(index=False), start=1):
        organism_name = str(row.organism_name).strip()
        gtf_path = str(row.gtf_path).strip()
        assembly_accession = extract_assembly_accession(gtf_path)

        manifest_row = {
            "organism_name": organism_name,
            "assembly_accession": assembly_accession or "",
            "gtf_path": gtf_path,
            "gaf_path": "",
            "gaf_status": "missing_assembly",
            "ftp_path": "",
            "gaf_url": "",
            "remote_gaf_filename": "",
            "expected_md5": "",
            "actual_md5": "",
            "gaf_discovery_detail": "",
        }

        if assembly_accession is None or assembly_accession not in summary.index:
            manifest_row["gaf_discovery_detail"] = (
                "assembly_accession_missing_from_refseq_summary"
            )
            rows.append(manifest_row)
            print(
                f"[GAF] {index}/{total_organisms} {organism_name}: "
                "missing_assembly"
            )
            continue

        ftp_path = str(summary.at[assembly_accession, "ftp_path"]).strip()
        if not ftp_path or ftp_path.lower() in {"na", "nan", "none"}:
            manifest_row["gaf_discovery_detail"] = "assembly_has_no_ftp_path"
            rows.append(manifest_row)
            print(
                f"[GAF] {index}/{total_organisms} {organism_name}: "
                "missing_assembly"
            )
            continue

        gaf_path = gaf_dir / f"{assembly_accession}_gene_ontology.gaf.gz"
        manifest_row.update(
            {
                "gaf_path": str(gaf_path),
                "ftp_path": ftp_path,
            }
        )

        if validate_local_gaf(gaf_path):
            manifest_row["gaf_status"] = "cached"
            manifest_row["actual_md5"] = md5sum(gaf_path)
            manifest_row["gaf_discovery_detail"] = "valid_local_gaf"
            rows.append(manifest_row)
            print(f"[GAF] {index}/{total_organisms} {organism_name}: cached")
            continue

        if not download_missing:
            manifest_row["gaf_status"] = "download_failed"
            manifest_row["gaf_discovery_detail"] = "download_disabled"
            rows.append(manifest_row)
            print(
                f"[GAF] {index}/{total_organisms} {organism_name}: "
                "download_failed"
            )
            continue

        try:
            md5_map = fetch_md5_map(
                ftp_path=ftp_path,
                timeout_seconds=timeout_seconds,
                retries=retries,
            )
            remote_filename, discovery_detail = choose_gaf_filename(
                md5_map=md5_map,
                assembly_accession=assembly_accession,
            )
            manifest_row["gaf_discovery_detail"] = discovery_detail

            if remote_filename is None:
                if discovery_detail == "no_gene_ontology_gaf_listed":
                    manifest_row["gaf_status"] = "http_404"
                else:
                    manifest_row["gaf_status"] = "download_failed"
                rows.append(manifest_row)
                print(
                    f"[GAF] {index}/{total_organisms} {organism_name}: "
                    f"{manifest_row['gaf_status']} ({discovery_detail})"
                )
                continue

            expected_md5 = md5_map[remote_filename]
            gaf_url = f"{ftp_to_https(ftp_path)}/{remote_filename}"
            manifest_row.update(
                {
                    "remote_gaf_filename": remote_filename,
                    "expected_md5": expected_md5,
                    "gaf_url": gaf_url,
                }
            )

            status, detail, actual_md5 = download_gaf(
                url=gaf_url,
                destination=gaf_path,
                expected_md5=expected_md5,
                timeout_seconds=timeout_seconds,
                retries=retries,
            )
            manifest_row["gaf_status"] = status
            manifest_row["actual_md5"] = actual_md5
            manifest_row["gaf_discovery_detail"] = (
                f"{discovery_detail};{detail}"
            )

        except Exception as error:
            manifest_row["gaf_status"] = "download_failed"
            manifest_row["gaf_discovery_detail"] = (
                f"{type(error).__name__}:{error}"
            )

        rows.append(manifest_row)
        print(
            f"[GAF] {index}/{total_organisms} {organism_name}: "
            f"{manifest_row['gaf_status']}"
        )

    manifest = pd.DataFrame(rows)
    manifest.to_csv(manifest_output, index=False)
    print("\n[INFO] Eukaryotic GAF manifest status counts:")
    print(manifest["gaf_status"].value_counts(dropna=False).to_string())
    print(f"[INFO] Wrote GAF manifest: {manifest_output}")
    return manifest


def parse_gtf_attributes(text: str) -> dict[str, list[str]]:
    """Parse repeated GTF attributes and tolerate GFF3 key=value syntax."""
    attributes: dict[str, list[str]] = defaultdict(list)

    for raw_field in text.strip().strip(";").split(";"):
        field = raw_field.strip()
        if not field:
            continue

        if "=" in field and " " not in field.split("=", 1)[0]:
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


def extract_direct_geneids(attributes: dict[str, list[str]]) -> set[str]:
    geneids: set[str] = set()
    for values in attributes.values():
        for value in values:
            geneids.update(STRICT_GENEID_RE.findall(str(value)))
    return geneids


def get_attribute_values(
    attributes: dict[str, list[str]],
    key: str,
) -> list[str]:
    values: list[str] = []
    for value in attributes.get(key, []):
        values.extend(item.strip() for item in str(value).split(",") if item.strip())
    return values


def all_feature_identifiers(attributes: dict[str, list[str]]) -> set[str]:
    identifiers: set[str] = set()
    for key in IDENTIFIER_ATTRIBUTE_KEYS:
        identifiers.update(get_attribute_values(attributes, key))
    return identifiers


def first_attribute(attributes: dict[str, list[str]], key: str) -> str:
    values = get_attribute_values(attributes, key)
    return values[0] if values else ""


def connect_identifiers(
    adjacency: dict[str, set[str]],
    identifiers: set[str],
) -> None:
    ordered = sorted(identifier for identifier in identifiers if identifier)
    if len(ordered) < 2:
        for identifier in ordered:
            adjacency.setdefault(identifier, set())
        return

    anchor = ordered[0]
    adjacency.setdefault(anchor, set())
    for identifier in ordered[1:]:
        adjacency[anchor].add(identifier)
        adjacency[identifier].add(anchor)


def resolve_identifier_components(
    adjacency: dict[str, set[str]],
    node_geneids: dict[str, set[str]],
) -> dict[str, frozenset[str]]:
    node_to_geneids: dict[str, frozenset[str]] = {}
    all_nodes = set(adjacency) | set(node_geneids)

    for start in sorted(all_nodes):
        if start in node_to_geneids:
            continue

        queue = deque([start])
        component: set[str] = set()
        component_geneids: set[str] = set()

        while queue:
            node = queue.popleft()
            if node in component:
                continue
            component.add(node)
            component_geneids.update(node_geneids.get(node, ()))
            queue.extend(adjacency.get(node, ()))

        frozen_geneids = frozenset(component_geneids)
        for node in component:
            node_to_geneids[node] = frozen_geneids

    return node_to_geneids


def load_cds_trees_with_geneids(
    gtf_path: Path,
) -> tuple[dict[str, IntervalTree], dict[str, object]]:
    """Load one eukaryotic GTF/GFF and resolve every CDS to NCBI GeneIDs."""
    if not gtf_path.is_file():
        raise FileNotFoundError(f"Missing GTF/GFF: {gtf_path}")

    adjacency: dict[str, set[str]] = defaultdict(set)
    node_geneids: dict[str, set[str]] = defaultdict(set)
    cds_rows: list[
        tuple[
            str,
            int,
            int,
            str,
            dict[str, list[str]],
            frozenset[str],
            frozenset[str],
        ]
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
                    "expected 9 tab-delimited fields"
                )

            (
                chromosome,
                _source,
                feature_type,
                start_text,
                end_text,
                _score,
                strand,
                _phase,
                attribute_text,
            ) = fields
            attributes = parse_gtf_attributes(attribute_text)
            parsed_features += 1

            identifiers = all_feature_identifiers(attributes)
            direct_geneids = extract_direct_geneids(attributes)
            connect_identifiers(adjacency, identifiers)
            for identifier in identifiers:
                node_geneids[identifier].update(direct_geneids)

            if feature_type != "CDS":
                continue

            start_1based = int(start_text)
            end_1based = int(end_text)
            if start_1based < 1 or end_1based < start_1based:
                raise ValueError(
                    f"Invalid CDS coordinates on line {line_number} in {gtf_path}: "
                    f"{start_1based}-{end_1based}"
                )

            cds_rows.append(
                (
                    chromosome,
                    start_1based - 1,
                    end_1based,
                    strand,
                    attributes,
                    frozenset(identifiers),
                    frozenset(direct_geneids),
                )
            )
            parsed_cds += 1

    node_to_geneids = resolve_identifier_components(adjacency, node_geneids)
    trees: dict[str, IntervalTree] = defaultdict(IntervalTree)

    cds_with_direct_geneid = 0
    cds_with_resolved_geneid = 0
    cds_without_resolved_geneid = 0
    multi_geneid_cds_records = 0

    for (
        chromosome,
        start,
        end,
        strand,
        attributes,
        identifiers,
        direct_geneids,
    ) in cds_rows:
        resolved_geneids = set(direct_geneids)
        for identifier in identifiers:
            resolved_geneids.update(node_to_geneids.get(identifier, ()))

        if direct_geneids:
            cds_with_direct_geneid += 1
        if resolved_geneids:
            cds_with_resolved_geneid += 1
        else:
            cds_without_resolved_geneid += 1
        if len(resolved_geneids) > 1:
            multi_geneid_cds_records += 1

        gene_id = first_attribute(attributes, "gene_id")
        transcript_id = first_attribute(attributes, "transcript_id")
        protein_id = first_attribute(attributes, "protein_id")
        locus_tag = first_attribute(attributes, "locus_tag")
        product = first_attribute(attributes, "product")
        feature_id = first_attribute(attributes, "ID")
        stable_identifier = "|".join(
            value
            for value in (
                feature_id,
                gene_id,
                transcript_id,
                protein_id,
                locus_tag,
            )
            if value
        )

        record = CdsRecord(
            strand=strand,
            product=product,
            direct_geneids=frozenset(direct_geneids),
            resolved_geneids=frozenset(resolved_geneids),
            gene_id=gene_id,
            transcript_id=transcript_id,
            protein_id=protein_id,
            locus_tag=locus_tag,
            stable_identifier=stable_identifier,
        )
        trees[chromosome].addi(start, end, record)

    qc = {
        "gtf_features": parsed_features,
        "gtf_cds_features": parsed_cds,
        "gtf_cds_with_direct_geneid": cds_with_direct_geneid,
        "gtf_cds_with_resolved_geneid": cds_with_resolved_geneid,
        "gtf_cds_without_resolved_geneid": cds_without_resolved_geneid,
        "multi_geneid_cds_records": multi_geneid_cds_records,
        "gtf_chromosomes_with_cds": len(trees),
    }
    return dict(trees), qc


def normalize_gaf_geneid(raw_value: str) -> str | None:
    value = str(raw_value).strip()
    if not value:
        return None
    match = GENEID_RE.fullmatch(value)
    if match:
        return match.group(1)
    strict = STRICT_GENEID_RE.search(value)
    return strict.group(1) if strict else None


def load_geneid_to_go(
    gaf_path: Path,
    go_dag: GODag,
) -> tuple[dict[str, dict[str, frozenset[str]]], dict[str, object]]:
    """Parse one assembly-specific NCBI GAF into GeneID-to-GO mappings."""
    if not gaf_path.is_file():
        raise FileNotFoundError(f"Missing GAF: {gaf_path}")

    mapping: dict[str, dict[str, set[str]]] = defaultdict(
        lambda: {ontology: set() for ontology in ONTOLOGY_NAMESPACES}
    )
    evidence_counts: Counter = Counter()

    gaf_data_rows = 0
    malformed_rows = 0
    not_qualified_annotations_excluded = 0
    unknown_go_ids = 0
    invalid_namespace_assignments = 0
    retained_annotations = 0

    with open_text(gaf_path) as handle:
        for line in handle:
            if not line or line.startswith("!"):
                continue

            gaf_data_rows += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                malformed_rows += 1
                continue

            geneid = normalize_gaf_geneid(fields[1])
            qualifier = fields[3].strip()
            go_id = fields[4].strip()
            evidence_code = fields[6].strip()
            aspect = fields[8].strip()

            if geneid is None or aspect not in ASPECT_TO_ONTOLOGY:
                malformed_rows += 1
                continue

            qualifiers = {
                token.strip().upper()
                for token in qualifier.split("|")
                if token.strip()
            }
            if "NOT" in qualifiers:
                not_qualified_annotations_excluded += 1
                continue

            ontology = ASPECT_TO_ONTOLOGY[aspect]
            expected_namespace = ONTOLOGY_NAMESPACES[ontology]
            if go_id not in go_dag:
                unknown_go_ids += 1
                continue
            if go_dag[go_id].namespace != expected_namespace:
                invalid_namespace_assignments += 1
                continue

            before = len(mapping[geneid][ontology])
            mapping[geneid][ontology].add(go_id)
            if len(mapping[geneid][ontology]) > before:
                retained_annotations += 1
                evidence_counts[evidence_code] += 1

    frozen_mapping = {
        geneid: {
            ontology: frozenset(terms)
            for ontology, terms in ontology_terms.items()
        }
        for geneid, ontology_terms in mapping.items()
    }

    qc = {
        "gaf_data_rows": gaf_data_rows,
        "gaf_malformed_rows": malformed_rows,
        "not_qualified_annotations_excluded": not_qualified_annotations_excluded,
        "unknown_go_ids": unknown_go_ids,
        "invalid_namespace_assignments": invalid_namespace_assignments,
        "gaf_retained_unique_geneid_go_annotations": retained_annotations,
        "gaf_geneids_with_go": len(frozen_mapping),
        "gaf_evidence_code_counts": ";".join(
            f"{code}:{count}" for code, count in sorted(evidence_counts.items())
        ),
    }
    return frozen_mapping, qc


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
            interval.data.stable_identifier,
            tuple(sorted(interval.data.resolved_geneids)),
        ),
    )


def load_gaf_manifest(manifest_path: Path) -> pd.DataFrame:
    manifest = pd.read_csv(manifest_path, dtype=str).fillna("")
    missing = REQUIRED_MANIFEST_COLUMNS - set(manifest.columns)
    if missing:
        raise ValueError(
            f"{manifest_path} is missing columns: {sorted(missing)}"
        )

    duplicated = manifest["organism_name"].duplicated(keep=False)
    if duplicated.any():
        examples = manifest.loc[duplicated, "organism_name"].head(10).tolist()
        raise ValueError(
            "organism_name must be unique in the GAF manifest. "
            f"Examples: {examples}"
        )

    manifest["organism_has_valid_gaf"] = manifest.apply(
        lambda row: (
            row["gaf_status"] in VALID_GAF_STATUSES
            and validate_local_gaf(Path(row["gaf_path"]))
        ),
        axis=1,
    )
    return manifest.set_index("organism_name", drop=False)


def load_selected_truth(
    truth_path: Path,
    chunk_size: int,
) -> tuple[
    dict[str, TruthRecord],
    dict[str, object],
    dict[str, Counter],
]:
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
    selected_by_organism: dict[str, Counter] = defaultdict(Counter)
    total_rows = 0
    eukaryotic_rows = 0
    selected_fp_rows = 0
    selected_tn_rows = 0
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
        chunk["true_label"] = (
            chunk["true_label"].astype(str).str.strip().str.lower()
        )
        chunk["coding_status"] = (
            chunk["coding_status"].astype(str).str.strip().str.lower()
        )
        chunk["confusion_type"] = (
            chunk["confusion_type"].astype(str).str.strip().str.upper()
        )
        chunk["is_bact"] = parse_bool(chunk["is_bact"], "is_bact")
        chunk["cds_percent"] = pd.to_numeric(
            chunk["cds_percent"], errors="coerce"
        )

        eukaryotes = chunk[chunk["true_label"].eq("eukaryote")].copy()
        eukaryotic_rows += len(eukaryotes)

        expected = np.where(eukaryotes["is_bact"], "FP", "TN")
        mismatches = eukaryotes["confusion_type"].to_numpy() != expected
        if mismatches.any():
            examples = eukaryotes.loc[
                mismatches,
                ["normalized_id", "source", "is_bact", "confusion_type"],
            ].head(10)
            raise ValueError(
                "Eukaryotic confusion_type values disagree with is_bact in "
                f"{truth_path}, chunk {chunk_number}. Examples: "
                f"{examples.to_dict(orient='records')}"
            )

        coding = eukaryotes[
            eukaryotes["coding_status"].eq("coding")
            & eukaryotes["cds_percent"].gt(0)
            & eukaryotes["confusion_type"].isin(["FP", "TN"])
        ].copy()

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

        selected_fp_rows += int(coding["confusion_type"].eq("FP").sum())
        selected_tn_rows += int(coding["confusion_type"].eq("TN").sum())

        for row in coding[
            ["normalized_id", "source", "confusion_type", "is_bact", "cds_info"]
        ].itertuples(index=False):
            normalized_id = str(row.normalized_id)
            source = str(row.source)
            confusion_type = str(row.confusion_type)
            selected[normalized_id] = TruthRecord(
                source=source,
                confusion_type=confusion_type,
                is_bact=bool(row.is_bact),
                cds_info=str(row.cds_info),
            )
            selected_by_organism[source][confusion_type] += 1

    if len(dataset_values) > 1:
        raise ValueError(
            f"{truth_path} contains multiple dataset values: "
            f"{sorted(dataset_values)}"
        )

    qc = {
        "total_truth_rows": total_rows,
        "eukaryotic_truth_rows": eukaryotic_rows,
        "selected_coding_fp_rows": selected_fp_rows,
        "selected_coding_tn_rows": selected_tn_rows,
        "dataset_values": ";".join(sorted(dataset_values)),
    }
    return selected, qc, selected_by_organism


def parse_fastq_header(
    header: str,
    path: Path,
    record_number: int,
) -> dict[str, object]:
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
    expected_confusion_type: str,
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
                    f"Malformed FASTQ separator at record {record_number} "
                    f"in {fastq_path}"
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
            if truth.confusion_type != expected_confusion_type:
                raise ValueError(
                    f"Read {normalized_id} is in {fastq_path.name}, but its "
                    f"confusion_type is {truth.confusion_type}, expected "
                    f"{expected_confusion_type}"
                )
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
                    f"CDS_info mismatch for {normalized_id}: "
                    f"truth={truth.cds_info}, FASTQ={metadata['cds_info']}"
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
    if go_id not in go_dag or go_dag[go_id].namespace != expected_namespace:
        result = tuple(frozenset() for _ in range(max_level))
        cache[cache_key] = result
        return result

    source_term = go_dag[go_id]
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


def safe_percentage(numerator: int, denominator: int) -> float:
    return float(numerator / denominator * 100.0) if denominator else math.nan


def annotate_organism_reads(
    dataset_label: str,
    organism: str,
    reads: list[ReadRecord],
    manifest_row: pd.Series,
    truth_qc: dict[str, object],
    go_dag: GODag,
    max_level: int,
    counts: Counter,
    propagation_cache: dict[tuple[str, str, int], tuple[frozenset[str], ...]],
) -> dict[str, object]:
    gtf_path = Path(str(manifest_row["gtf_path"]))
    gaf_path = Path(str(manifest_row["gaf_path"]))

    trees, gtf_qc = load_cds_trees_with_geneids(gtf_path)
    geneid_to_go, gaf_qc = load_geneid_to_go(gaf_path, go_dag)

    selected_fp_reads = sum(read.confusion_type == "FP" for read in reads)
    selected_tn_reads = sum(read.confusion_type == "TN" for read in reads)

    reads_with_cds_overlap = 0
    reads_with_resolved_geneid = 0
    reads_with_at_least_one_gaf_go_term = 0
    fp_reads_with_go = 0
    tn_reads_with_go = 0
    reads_without_cds_overlap = 0
    cds_without_resolved_geneid = 0
    geneid_without_gaf_go = 0

    for read in reads:
        interval = select_best_cds(
            trees.get(read.chromosome),
            read.start,
            read.end,
        )
        if interval is None:
            reads_without_cds_overlap += 1
            continue

        reads_with_cds_overlap += 1
        cds: CdsRecord = interval.data
        if not cds.resolved_geneids:
            cds_without_resolved_geneid += 1
            continue

        reads_with_resolved_geneid += 1
        direct_terms = {
            ontology: set() for ontology in ONTOLOGY_NAMESPACES
        }
        for geneid in cds.resolved_geneids:
            mapped = geneid_to_go.get(geneid)
            if mapped is None:
                continue
            for ontology in ONTOLOGY_NAMESPACES:
                direct_terms[ontology].update(mapped[ontology])

        if not any(direct_terms.values()):
            geneid_without_gaf_go += 1
            continue

        reads_with_at_least_one_gaf_go_term += 1
        if read.confusion_type == "FP":
            fp_reads_with_go += 1
        else:
            tn_reads_with_go += 1

        for ontology, expected_namespace in ONTOLOGY_NAMESPACES.items():
            read_terms = [set() for _ in range(max_level)]
            for go_id in direct_terms[ontology]:
                propagated = propagated_levels(
                    go_id=go_id,
                    expected_namespace=expected_namespace,
                    go_dag=go_dag,
                    max_level=max_level,
                    cache=propagation_cache,
                )
                for level_index, terms in enumerate(propagated):
                    read_terms[level_index].update(terms)

            for level_index, terms in enumerate(read_terms, start=1):
                for term_id in terms:
                    counts[
                        (ontology, level_index, term_id, read.confusion_type)
                    ] += 1

    return {
        "dataset": dataset_label,
        "organism_name": organism,
        "assembly_accession": str(manifest_row["assembly_accession"]),
        "gtf_path": str(gtf_path),
        "gaf_path": str(gaf_path),
        "gaf_status": str(manifest_row["gaf_status"]),
        "organism_has_valid_gaf": True,
        "organism_excluded_because_gaf_unavailable": False,
        "exclusion_reason": "",
        **truth_qc,
        "selected_coding_fp_rows_organism": selected_fp_reads,
        "selected_coding_tn_rows_organism": selected_tn_reads,
        "selected_reads_found_in_fastq": len(reads),
        "reads_with_cds_overlap": reads_with_cds_overlap,
        "reads_with_resolved_geneid": reads_with_resolved_geneid,
        "reads_with_at_least_one_gaf_go_term": (
            reads_with_at_least_one_gaf_go_term
        ),
        "fp_reads_with_go": fp_reads_with_go,
        "tn_reads_with_go": tn_reads_with_go,
        "fp_go_coverage_percentage": safe_percentage(
            fp_reads_with_go, selected_fp_reads
        ),
        "tn_go_coverage_percentage": safe_percentage(
            tn_reads_with_go, selected_tn_reads
        ),
        "reads_without_cds_overlap": reads_without_cds_overlap,
        "cds_without_resolved_geneid_read_outcomes": (
            cds_without_resolved_geneid
        ),
        "geneid_without_gaf_go_read_outcomes": geneid_without_gaf_go,
        **gtf_qc,
        **gaf_qc,
    }


def excluded_organism_qc_row(
    dataset_label: str,
    organism: str,
    reads: list[ReadRecord],
    manifest_row: pd.Series | None,
    truth_qc: dict[str, object],
    exclusion_reason: str,
) -> dict[str, object]:
    selected_fp_reads = sum(read.confusion_type == "FP" for read in reads)
    selected_tn_reads = sum(read.confusion_type == "TN" for read in reads)

    return {
        "dataset": dataset_label,
        "organism_name": organism,
        "assembly_accession": (
            str(manifest_row["assembly_accession"])
            if manifest_row is not None
            else ""
        ),
        "gtf_path": (
            str(manifest_row["gtf_path"]) if manifest_row is not None else ""
        ),
        "gaf_path": (
            str(manifest_row["gaf_path"]) if manifest_row is not None else ""
        ),
        "gaf_status": (
            str(manifest_row["gaf_status"])
            if manifest_row is not None
            else "missing_manifest"
        ),
        "organism_has_valid_gaf": False,
        "organism_excluded_because_gaf_unavailable": True,
        "exclusion_reason": exclusion_reason,
        **truth_qc,
        "selected_coding_fp_rows_organism": selected_fp_reads,
        "selected_coding_tn_rows_organism": selected_tn_reads,
        "selected_reads_found_in_fastq": len(reads),
        "reads_with_cds_overlap": 0,
        "reads_with_resolved_geneid": 0,
        "reads_with_at_least_one_gaf_go_term": 0,
        "fp_reads_with_go": 0,
        "tn_reads_with_go": 0,
        "fp_go_coverage_percentage": math.nan,
        "tn_go_coverage_percentage": math.nan,
        "reads_without_cds_overlap": 0,
        "cds_without_resolved_geneid_read_outcomes": 0,
        "geneid_without_gaf_go_read_outcomes": 0,
        "gtf_features": 0,
        "gtf_cds_features": 0,
        "gtf_cds_with_direct_geneid": 0,
        "gtf_cds_with_resolved_geneid": 0,
        "gtf_cds_without_resolved_geneid": 0,
        "multi_geneid_cds_records": 0,
        "gtf_chromosomes_with_cds": 0,
        "gaf_data_rows": 0,
        "gaf_malformed_rows": 0,
        "not_qualified_annotations_excluded": 0,
        "unknown_go_ids": 0,
        "invalid_namespace_assignments": 0,
        "gaf_retained_unique_geneid_go_annotations": 0,
        "gaf_geneids_with_go": 0,
        "gaf_evidence_code_counts": "",
    }


def exclusion_reason_for_manifest_row(
    manifest_row: pd.Series | None,
) -> str | None:
    if manifest_row is None:
        return "organism_missing_from_gaf_manifest"
    if not bool(manifest_row["organism_has_valid_gaf"]):
        return f"gaf_unavailable:{manifest_row['gaf_status']}"
    if not Path(str(manifest_row["gtf_path"])).is_file():
        return "gtf_unavailable"
    return None


def process_result_dir(
    result_dir: Path,
    manifest: pd.DataFrame,
    go_dag: GODag,
    max_level: int,
    chunk_size: int,
    counts: Counter,
    propagation_cache: dict[tuple[str, str, int], tuple[frozenset[str], ...]],
) -> tuple[
    dict[str, object],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    truth_path = result_dir / TRUTH_FILENAME
    bacteria_fastq = result_dir / BACTERIA_FASTQ
    nonbacteria_fastq = result_dir / NONBACTERIA_FASTQ

    for path in (truth_path, bacteria_fastq, nonbacteria_fastq):
        if not path.is_file():
            raise FileNotFoundError(f"Missing required input: {path}")

    selected, truth_qc, selected_by_organism = load_selected_truth(
        truth_path, chunk_size
    )
    if not selected:
        raise ValueError(
            f"No eukaryotic coding FP/TN reads selected from {truth_path}"
        )

    reads_by_organism: dict[str, list[ReadRecord]] = defaultdict(list)
    seen: set[str] = set()

    found_fp = collect_selected_fastq_reads(
        fastq_path=bacteria_fastq,
        selected=selected,
        expected_confusion_type="FP",
        expected_is_bact=True,
        seen=seen,
        reads_by_organism=reads_by_organism,
    )
    found_tn = collect_selected_fastq_reads(
        fastq_path=nonbacteria_fastq,
        selected=selected,
        expected_confusion_type="TN",
        expected_is_bact=False,
        seen=seen,
        reads_by_organism=reads_by_organism,
    )

    missing_ids = sorted(set(selected) - seen)
    if missing_ids:
        raise ValueError(
            f"{len(missing_ids):,} selected truth rows were absent from the two "
            f"classified R1 FASTQ files in {result_dir}. "
            f"Examples: {missing_ids[:10]}"
        )

    dataset_label = truth_qc["dataset_values"] or result_dir.name
    organism_qc_rows: list[dict[str, object]] = []
    exclusion_rows: list[dict[str, object]] = []

    for organism_index, organism in enumerate(
        sorted(reads_by_organism), start=1
    ):
        reads = reads_by_organism[organism]
        manifest_row = manifest.loc[organism] if organism in manifest.index else None
        exclusion_reason = exclusion_reason_for_manifest_row(manifest_row)

        print(
            f"[INFO] {result_dir.name}: organism {organism_index}/"
            f"{len(reads_by_organism)}: {organism} ({len(reads):,} reads)"
        )

        if exclusion_reason is not None:
            organism_qc_rows.append(
                excluded_organism_qc_row(
                    dataset_label=dataset_label,
                    organism=organism,
                    reads=reads,
                    manifest_row=manifest_row,
                    truth_qc=truth_qc,
                    exclusion_reason=exclusion_reason,
                )
            )
            exclusion_rows.append(
                {
                    "organism_name": organism,
                    "assembly_accession": (
                        str(manifest_row["assembly_accession"])
                        if manifest_row is not None
                        else ""
                    ),
                    "dataset": dataset_label,
                    "selected_FP_reads": int(
                        selected_by_organism[organism]["FP"]
                    ),
                    "selected_TN_reads": int(
                        selected_by_organism[organism]["TN"]
                    ),
                    "exclusion_reason": exclusion_reason,
                }
            )
            continue

        organism_qc_rows.append(
            annotate_organism_reads(
                dataset_label=dataset_label,
                organism=organism,
                reads=reads,
                manifest_row=manifest_row,
                truth_qc=truth_qc,
                go_dag=go_dag,
                max_level=max_level,
                counts=counts,
                propagation_cache=propagation_cache,
            )
        )

    eligible_rows = [
        row for row in organism_qc_rows if row["organism_has_valid_gaf"]
    ]
    eligible_selected_fp = sum(
        int(row["selected_coding_fp_rows_organism"]) for row in eligible_rows
    )
    eligible_selected_tn = sum(
        int(row["selected_coding_tn_rows_organism"]) for row in eligible_rows
    )
    fp_reads_with_go = sum(int(row["fp_reads_with_go"]) for row in eligible_rows)
    tn_reads_with_go = sum(int(row["tn_reads_with_go"]) for row in eligible_rows)

    result_qc = {
        "result_dir": str(result_dir),
        "dataset": dataset_label,
        **truth_qc,
        "selected_fp_found_in_bacteria_fastq": found_fp,
        "selected_tn_found_in_nonbacteria_fastq": found_tn,
        "selected_found_total": len(seen),
        "selected_organisms": len(reads_by_organism),
        "eligible_organisms_with_valid_gaf": len(eligible_rows),
        "excluded_organisms_without_valid_gaf": len(exclusion_rows),
        "eligible_selected_fp_rows": eligible_selected_fp,
        "eligible_selected_tn_rows": eligible_selected_tn,
        "reads_with_cds_overlap": sum(
            int(row["reads_with_cds_overlap"]) for row in eligible_rows
        ),
        "reads_with_resolved_geneid": sum(
            int(row["reads_with_resolved_geneid"]) for row in eligible_rows
        ),
        "reads_with_at_least_one_gaf_go_term": sum(
            int(row["reads_with_at_least_one_gaf_go_term"])
            for row in eligible_rows
        ),
        "fp_reads_with_go": fp_reads_with_go,
        "tn_reads_with_go": tn_reads_with_go,
        "fp_go_coverage_percentage": safe_percentage(
            fp_reads_with_go, eligible_selected_fp
        ),
        "tn_go_coverage_percentage": safe_percentage(
            tn_reads_with_go, eligible_selected_tn
        ),
        "unknown_go_ids": sum(
            int(row["unknown_go_ids"]) for row in eligible_rows
        ),
        "not_qualified_annotations_excluded": sum(
            int(row["not_qualified_annotations_excluded"])
            for row in eligible_rows
        ),
        "invalid_namespace_assignments": sum(
            int(row["invalid_namespace_assignments"])
            for row in eligible_rows
        ),
        "multi_geneid_cds_records": sum(
            int(row["multi_geneid_cds_records"]) for row in eligible_rows
        ),
    }
    return result_qc, organism_qc_rows, exclusion_rows


def counts_to_frame(counts: Counter, go_dag: GODag) -> pd.DataFrame:
    keys = sorted(
        {(ontology, level, term_id) for ontology, level, term_id, _ in counts},
        key=lambda item: (item[0], item[1], item[2]),
    )

    rows: list[dict[str, object]] = []
    for ontology, level, term_id in keys:
        term = go_dag.get(term_id)
        rows.append(
            {
                "ontology": ontology,
                "level": level,
                "go_id": term_id,
                "go_name": term.name if term is not None else "UNKNOWN",
                "TN": int(counts[(ontology, level, term_id, "TN")]),
                "FP": int(counts[(ontology, level, term_id, "FP")]),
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
    parser.add_argument(
        "--eukaryote-metadata",
        type=Path
        ),
        help=(
            "Eukaryotic metadata containing organism_name and gtf_path. "
            "The default matches the current BBERT data layout."
        ),
    )
    parser.add_argument(
        "--assembly-summary",
        type=Path,
        default=None,
        help=(
            "NCBI assembly_summary_refseq.txt. By default, use "
            "assembly_summary_refseq.txt beside --gaf-manifest."
        ),
    )
    parser.add_argument(
        "--gaf-dir",
        type=Path,
        default=None,
        help=(
            "Local assembly-GAF directory. By default, use "
            "ncbi_eukaryotic_gaf beside --gaf-manifest."
        ),
    )
    parser.add_argument("--gaf-manifest", required=True, type=Path)
    parser.add_argument(
        "--no-download-missing-gafs",
        action="store_true",
        help=(
            "Do not download absent assembly GAFs. Missing files will be "
            "recorded as download_failed and excluded from FP/TN counting."
        ),
    )
    parser.add_argument("--download-timeout-seconds", type=int, default=120)
    parser.add_argument("--download-retries", type=int, default=3)
    parser.add_argument("--go-obo", required=True, type=Path)
    parser.add_argument("--counts-output", required=True, type=Path)
    parser.add_argument("--qc-output", required=True, type=Path)
    parser.add_argument("--organism-qc-output", required=True, type=Path)
    parser.add_argument("--exclusion-output", required=True, type=Path)
    parser.add_argument("--chunk-size", type=int, default=250_000)
    parser.add_argument("--max-go-level", type=int, default=5)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.chunk_size < 1:
        raise ValueError("--chunk-size must be positive")
    if args.max_go_level < 1:
        raise ValueError("--max-go-level must be positive")
    if args.download_timeout_seconds < 1:
        raise ValueError("--download-timeout-seconds must be positive")
    if args.download_retries < 1:
        raise ValueError("--download-retries must be positive")

    assembly_summary = args.assembly_summary
    if assembly_summary is None:
        assembly_summary = args.gaf_manifest.parent / "assembly_summary_refseq.txt"

    gaf_dir = args.gaf_dir
    if gaf_dir is None:
        gaf_dir = args.gaf_manifest.parent / "ncbi_eukaryotic_gaf"

    print("[STEP] Preparing the eukaryotic assembly-to-GAF manifest")
    print(f"[INFO] Eukaryotic metadata: {args.eukaryote_metadata}")
    print(f"[INFO] RefSeq assembly summary: {assembly_summary}")
    print(f"[INFO] Local GAF directory: {gaf_dir}")
    build_eukaryotic_gaf_manifest(
        eukaryote_metadata=args.eukaryote_metadata,
        assembly_summary_path=assembly_summary,
        gaf_dir=gaf_dir,
        manifest_output=args.gaf_manifest,
        download_missing=not args.no_download_missing_gafs,
        timeout_seconds=args.download_timeout_seconds,
        retries=args.download_retries,
    )

    manifest = load_gaf_manifest(args.gaf_manifest)
    print(f"[INFO] GAF manifest organisms: {len(manifest):,}")
    print(
        "[INFO] Organisms with valid local GAF: "
        f"{int(manifest['organism_has_valid_gaf'].sum()):,}"
    )

    print(f"[INFO] Loading GO DAG: {args.go_obo}")
    go_dag = GODag(str(args.go_obo), load_obsolete=False)
    print(f"[INFO] GO DAG terms: {len(go_dag):,}")

    counts: Counter = Counter()
    propagation_cache: dict[
        tuple[str, str, int], tuple[frozenset[str], ...]
    ] = {}
    qc_rows: list[dict[str, object]] = []
    organism_qc_rows: list[dict[str, object]] = []
    exclusion_rows: list[dict[str, object]] = []

    for result_index, result_dir in enumerate(args.result_dir, start=1):
        print(
            f"\n[INFO] Processing result directory {result_index}/"
            f"{len(args.result_dir)}: {result_dir}"
        )
        result_qc, current_organism_qc, current_exclusions = process_result_dir(
            result_dir=result_dir,
            manifest=manifest,
            go_dag=go_dag,
            max_level=args.max_go_level,
            chunk_size=args.chunk_size,
            counts=counts,
            propagation_cache=propagation_cache,
        )
        qc_rows.append(result_qc)
        organism_qc_rows.extend(current_organism_qc)
        exclusion_rows.extend(current_exclusions)

    counts_frame = counts_to_frame(counts, go_dag)
    if counts_frame.empty:
        raise ValueError("No eukaryotic GO term counts were produced")

    expected_panels = {
        (ontology, level)
        for ontology in ONTOLOGY_NAMESPACES
        for level in range(1, args.max_go_level + 1)
    }
    observed_panels = set(
        counts_frame[["ontology", "level"]].itertuples(index=False, name=None)
    )
    missing_panels = sorted(expected_panels - observed_panels)
    if missing_panels:
        raise ValueError(
            "No eukaryotic GO counts were produced for these ontology/level "
            f"panels: {missing_panels}"
        )

    for output in (
        args.counts_output,
        args.qc_output,
        args.organism_qc_output,
        args.exclusion_output,
    ):
        output.parent.mkdir(parents=True, exist_ok=True)

    counts_frame.to_csv(args.counts_output, index=False)
    pd.DataFrame(qc_rows).to_csv(args.qc_output, index=False)
    pd.DataFrame(organism_qc_rows).to_csv(
        args.organism_qc_output, index=False
    )
    pd.DataFrame(
        exclusion_rows,
        columns=[
            "organism_name",
            "assembly_accession",
            "dataset",
            "selected_FP_reads",
            "selected_TN_reads",
            "exclusion_reason",
        ],
    ).to_csv(args.exclusion_output, index=False)

    print(f"\n[DONE] GO term rows: {len(counts_frame):,}")
    print(f"[DONE] Wrote: {args.counts_output}")
    print(f"[DONE] Wrote: {args.qc_output}")
    print(f"[DONE] Wrote: {args.organism_qc_output}")
    print(f"[DONE] Wrote: {args.exclusion_output}")


if __name__ == "__main__":
    main()
