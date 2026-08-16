#!/usr/bin/env python3
"""
Step 01 script:
Collect NB-ARC sequences from selected RefSeq NLRtracker datasets, rename RefSeq IDs,
and merge them with HREZ and RefPlantNLR NB-ARC references.
If one protein has multiple NB-ARC domain records, add _1, _2, ... suffixes.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path


MULTI_DOMAIN_SUFFIX_PATTERN = re.compile(r"^(.*)_\(\d+\)$")
REFPLANT_PAREN_SUFFIX_PATTERN = re.compile(r"^(.*)_\((\d+)\)$")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Collect NB-ARC sequences for accessions in RefSeq_list.txt, rename RefSeq IDs "
            "to <species>_<protein_id>_<simple_domain_architecture>, and merge with HREZ "
            "and RefPlantNLR NB-ARC FASTA. For multi-domain proteins, append _1, _2, ..."
        )
    )
    parser.add_argument(
        "--refseq-list",
        required=True,
        type=Path,
        help="Tab-separated file: accession<TAB>species name.",
    )
    parser.add_argument(
        "--refseq-root",
        required=True,
        type=Path,
        help="Root directory that contains nlrtracker_<accession>_protein.faa directories.",
    )
    parser.add_argument(
        "--hrez-nbarc",
        required=True,
        type=Path,
        help="HREZ NB-ARC FASTA file.",
    )
    parser.add_argument(
        "--hrez-nlrtracker-tsv",
        required=True,
        type=Path,
        help="HREZ NLRtracker TSV used to append domain architecture to HREZ IDs.",
    )
    parser.add_argument(
        "--refplant-nbarc",
        required=True,
        type=Path,
        help="RefPlantNLR NB-ARC FASTA file.",
    )
    parser.add_argument(
        "--refplant-nlrtracker-tsv",
        required=True,
        type=Path,
        help="RefPlantNLR NLRtracker TSV used to append domain architecture to RefPlant IDs.",
    )
    parser.add_argument(
        "--output-fasta",
        required=True,
        type=Path,
        help="Output FASTA path for merged records.",
    )
    parser.add_argument(
        "--report-tsv",
        required=True,
        type=Path,
        help="Output TSV path for per-accession collection statistics.",
    )
    return parser.parse_args()


def sanitize_token(value: str) -> str:
    token = value.strip().replace(" ", "_")
    token = re.sub(r"[^A-Za-z0-9._-]", "_", token)
    token = re.sub(r"_+", "_", token).strip("_")
    return token or "NA"


def read_refseq_list(path: Path) -> list[tuple[str, str]]:
    entries: list[tuple[str, str]] = []
    with path.open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                raise ValueError(
                    f"Invalid line in RefSeq list at {path}:{line_number}. "
                    "Expected: accession<TAB>species."
                )
            accession = fields[0].strip()
            species = fields[1].strip()
            if not accession or not species:
                raise ValueError(
                    f"Missing accession or species at {path}:{line_number}."
                )
            entries.append((accession, species))
    if not entries:
        raise ValueError(f"No entries found in {path}.")
    return entries


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    current_id: str | None = None
    sequence_chunks: list[str] = []

    with path.open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    records.append((current_id, "".join(sequence_chunks)))
                current_id = line[1:].split()[0]
                sequence_chunks = []
            else:
                if current_id is None:
                    raise ValueError(
                        f"FASTA sequence before header in {path}:{line_number}."
                    )
                sequence_chunks.append(line)

    if current_id is not None:
        records.append((current_id, "".join(sequence_chunks)))

    return records


def load_nlrtracker_map(path: Path) -> dict[str, str]:
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required_columns = {"seqname", "Status", "Domain architecture simplified"}
        if reader.fieldnames is None:
            raise ValueError(f"NLRtracker TSV has no header: {path}")
        missing_columns = required_columns.difference(reader.fieldnames)
        if missing_columns:
            missing_text = ", ".join(sorted(missing_columns))
            raise ValueError(f"Missing required columns in {path}: {missing_text}")

        mapping: dict[str, str] = {}
        for row in reader:
            seqname = (row.get("seqname") or "").strip()
            status = (row.get("Status") or "").strip()
            architecture = (row.get("Domain architecture simplified") or "").strip()
            if not seqname:
                continue
            if status != "NLR":
                continue
            if not architecture:
                architecture = "NA"
            previous = mapping.get(seqname)
            if previous is not None and previous != architecture:
                raise ValueError(
                    f"Conflicting architecture annotation for {seqname} in {path}: "
                    f"{previous} vs {architecture}"
                )
            mapping[seqname] = architecture
    return mapping


def find_lookup_id(seq_id: str, nlr_map: dict[str, str]) -> str | None:
    if seq_id in nlr_map:
        return seq_id
    match = MULTI_DOMAIN_SUFFIX_PATTERN.match(seq_id)
    if match:
        base_id = match.group(1)
        if base_id in nlr_map:
            return base_id
    return None


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for seq_id, seq in records:
            handle.write(f">{seq_id}\n{seq}\n")


def write_report(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "accession",
        "species",
        "nbarc_records",
        "nlr_rows_in_tsv",
        "selected_nbarc_records",
        "skipped_nbarc_records",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def normalize_refplant_id(seq_id: str) -> str:
    """
    Convert RefPlantNLR multi-domain suffixes from `_(1)` style to `_1`.
    Example: RGA4_(2) -> RGA4_2
    """
    match = REFPLANT_PAREN_SUFFIX_PATTERN.match(seq_id)
    if match:
        return f"{match.group(1)}_{match.group(2)}"
    return seq_id


def split_refplant_id(seq_id: str) -> tuple[str, str | None]:
    """
    Split RefPlant IDs into base_id and optional domain index.
    Example:
      Bph19-1_(2) -> (Bph19-1, 2)
      ADR1        -> (ADR1, None)
    """
    match = REFPLANT_PAREN_SUFFIX_PATTERN.match(seq_id)
    if match:
        return match.group(1), match.group(2)
    return seq_id, None


def rename_refplant_id_with_architecture(
    raw_id: str,
    architecture_map: dict[str, str],
) -> str:
    base_id, domain_index = split_refplant_id(raw_id)
    architecture = architecture_map.get(base_id)

    if architecture is None:
        return normalize_refplant_id(raw_id)

    architecture_token = sanitize_token(architecture)
    if domain_index is None:
        return f"{base_id}_{architecture_token}"
    return f"{base_id}_{architecture_token}_{domain_index}"


def rename_hrez_id_with_architecture(
    raw_id: str,
    architecture_map: dict[str, str],
) -> str:
    base_id, domain_index = split_refplant_id(raw_id)
    architecture = architecture_map.get(base_id)
    if architecture is None:
        architecture = architecture_map.get(raw_id)
    if architecture is None:
        return normalize_refplant_id(raw_id)
    architecture_token = sanitize_token(architecture)
    if domain_index is None:
        return f"{base_id}_{architecture_token}"
    return f"{base_id}_{architecture_token}_{domain_index}"


def main() -> int:
    args = parse_args()

    refseq_entries = read_refseq_list(args.refseq_list)
    merged_records: list[tuple[str, str]] = []
    used_refseq_ids: set[str] = set()
    report_rows: list[dict[str, str]] = []

    total_refseq_selected = 0
    for accession, species in refseq_entries:
        species_token = sanitize_token(species)
        dataset_dir = args.refseq_root / f"nlrtracker_{accession}_protein.faa"
        nbarc_path = dataset_dir / f"nlrtracker_{accession}_protein.faa_NBARC.fasta"
        tsv_path = dataset_dir / f"nlrtracker_{accession}_protein.faa_NLRtracker.tsv"

        if not dataset_dir.exists():
            raise FileNotFoundError(f"Dataset directory not found: {dataset_dir}")
        if not nbarc_path.exists():
            raise FileNotFoundError(f"NB-ARC FASTA not found: {nbarc_path}")
        if not tsv_path.exists():
            raise FileNotFoundError(f"NLRtracker TSV not found: {tsv_path}")

        nlr_map = load_nlrtracker_map(tsv_path)
        nbarc_records = read_fasta(nbarc_path)

        selected_count = 0
        skipped_count = 0
        selected_buffer: list[tuple[str, str]] = []
        base_id_counts: dict[str, int] = {}

        for raw_id, sequence in nbarc_records:
            lookup_id = find_lookup_id(raw_id, nlr_map)
            if lookup_id is None:
                skipped_count += 1
                continue
            architecture = sanitize_token(nlr_map[lookup_id])
            protein_id = sanitize_token(lookup_id)
            base_id = f"{species_token}_{protein_id}_{architecture}"
            selected_buffer.append((base_id, sequence))
            base_id_counts[base_id] = base_id_counts.get(base_id, 0) + 1
            selected_count += 1

        running_index: dict[str, int] = {}
        for base_id, sequence in selected_buffer:
            if base_id_counts[base_id] == 1:
                renamed_id = base_id
            else:
                index_value = running_index.get(base_id, 0) + 1
                running_index[base_id] = index_value
                renamed_id = f"{base_id}_{index_value}"

            if renamed_id in used_refseq_ids:
                raise ValueError(
                    f"Duplicated renamed RefSeq ID detected: {renamed_id}. "
                    "Please inspect source files."
                )
            used_refseq_ids.add(renamed_id)
            merged_records.append((renamed_id, sequence))

        total_refseq_selected += selected_count
        report_rows.append(
            {
                "accession": accession,
                "species": species,
                "nbarc_records": str(len(nbarc_records)),
                "nlr_rows_in_tsv": str(len(nlr_map)),
                "selected_nbarc_records": str(selected_count),
                "skipped_nbarc_records": str(skipped_count),
            }
        )

    hrez_architecture_map = load_nlrtracker_map(args.hrez_nlrtracker_tsv)
    hrez_records_raw = read_fasta(args.hrez_nbarc)
    hrez_records: list[tuple[str, str]] = []
    hrez_architecture_added = 0
    hrez_architecture_missing = 0
    for seq_id, sequence in hrez_records_raw:
        renamed_id = rename_hrez_id_with_architecture(seq_id, hrez_architecture_map)
        if renamed_id != seq_id:
            hrez_architecture_added += 1
        else:
            hrez_architecture_missing += 1
        hrez_records.append((renamed_id, sequence))
    refplant_architecture_map = load_nlrtracker_map(args.refplant_nlrtracker_tsv)
    refplant_records_raw = read_fasta(args.refplant_nbarc)
    refplant_records: list[tuple[str, str]] = []
    refplant_architecture_added = 0
    refplant_architecture_missing = 0
    for seq_id, sequence in refplant_records_raw:
        renamed_id = rename_refplant_id_with_architecture(
            seq_id, refplant_architecture_map
        )
        if renamed_id != normalize_refplant_id(seq_id):
            refplant_architecture_added += 1
        else:
            refplant_architecture_missing += 1
        refplant_records.append((renamed_id, sequence))

    merged_records.extend(hrez_records)
    merged_records.extend(refplant_records)

    write_fasta(args.output_fasta, merged_records)
    write_report(args.report_tsv, report_rows)

    print(
        "Step 01 completed: "
        f"RefSeq selected={total_refseq_selected}, "
        f"HREZ={len(hrez_records)} "
        f"(architecture_added={hrez_architecture_added}, "
        f"architecture_missing={hrez_architecture_missing}), "
        f"RefPlantNLR={len(refplant_records)} "
        f"(architecture_added={refplant_architecture_added}, "
        f"architecture_missing={refplant_architecture_missing}), "
        f"total={len(merged_records)}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
