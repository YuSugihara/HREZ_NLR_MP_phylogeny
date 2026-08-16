#!/usr/bin/env python3
"""
Step 02 script:
Deduplicate FASTA records by exact amino acid sequence identity.
The first record for each identical sequence group is kept.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Deduplicate FASTA records by exact amino acid sequence identity. "
            "The first record in each identical-sequence group is retained."
        )
    )
    parser.add_argument(
        "--input-fasta",
        required=True,
        type=Path,
        help="Input FASTA file after length filtering.",
    )
    parser.add_argument(
        "--output-fasta",
        required=True,
        type=Path,
        help="Output FASTA file after deduplication.",
    )
    parser.add_argument(
        "--report-tsv",
        required=True,
        type=Path,
        help="Output TSV report describing deduplication groups.",
    )
    return parser.parse_args()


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


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for seq_id, sequence in records:
            handle.write(f">{seq_id}\n{sequence}\n")


def write_report(path: Path, groups: list[tuple[str, str, list[str]]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "kept_id",
        "sequence_length",
        "group_size",
        "is_duplicate_group",
        "all_ids",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        for kept_id, sequence, all_ids in groups:
            writer.writerow(
                {
                    "kept_id": kept_id,
                    "sequence_length": len(sequence),
                    "group_size": len(all_ids),
                    "is_duplicate_group": "yes" if len(all_ids) > 1 else "no",
                    "all_ids": ";".join(all_ids),
                }
            )


def main() -> int:
    args = parse_args()
    records = read_fasta(args.input_fasta)

    sequence_groups: dict[str, list[str]] = {}
    ordered_sequences: list[str] = []

    for seq_id, sequence in records:
        if sequence not in sequence_groups:
            sequence_groups[sequence] = []
            ordered_sequences.append(sequence)
        sequence_groups[sequence].append(seq_id)

    deduplicated_records: list[tuple[str, str]] = []
    report_groups: list[tuple[str, str, list[str]]] = []
    removed_records = 0

    for sequence in ordered_sequences:
        ids = sequence_groups[sequence]
        kept_id = ids[0]
        deduplicated_records.append((kept_id, sequence))
        report_groups.append((kept_id, sequence, ids))
        removed_records += max(0, len(ids) - 1)

    write_fasta(args.output_fasta, deduplicated_records)
    write_report(args.report_tsv, report_groups)

    print(
        "Step 02 deduplication completed: "
        f"input={len(records)}, kept={len(deduplicated_records)}, removed={removed_records}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
