#!/usr/bin/env python3
"""
Step 07 script:
Generate iTOL tip-point color annotation file for RNL, TNL, and CNL classes.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path


# Match class keywords anywhere in the tip ID.
# This allows composite labels such as BCNL, TNLJ, RNLX, etc.
RNL_PATTERN = re.compile(r"RNL")
TNL_PATTERN = re.compile(r"TNL")
CNL_PATTERN = re.compile(r"CNL")
TIP_PATTERN = re.compile(r"(?<=[(,])([^():;,]+)(?=[:),;])")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Create iTOL tip color annotations from a Newick tree. "
            "Tips are classified into RNL, TNL, or CNL based on tip ID text."
        )
    )
    parser.add_argument(
        "--input-tree",
        required=True,
        type=Path,
        help="Input Newick tree file.",
    )
    parser.add_argument(
        "--output-tip-symbols",
        required=True,
        type=Path,
        help="Output iTOL DATASET_SYMBOL annotation file for tip points.",
    )
    parser.add_argument(
        "--output-report-tsv",
        required=True,
        type=Path,
        help="Output TSV report with tip-to-class assignments.",
    )
    parser.add_argument(
        "--hrez-class",
        default="CNL",
        choices=["RNL", "TNL", "CNL", "NONE"],
        help="Class for tip ID 'HREZ'. Use NONE to leave HREZ unclassified.",
    )
    parser.add_argument(
        "--color-rnl",
        default="#DC373A",
        help="Hex color for RNL.",
    )
    parser.add_argument(
        "--color-tnl",
        default="#84C4EF",
        help="Hex color for TNL.",
    )
    parser.add_argument(
        "--color-cnl",
        default="#FED568",
        help="Hex color for CNL.",
    )
    return parser.parse_args()


def extract_tip_ids_from_newick(path: Path) -> list[str]:
    text = path.read_text().strip()
    if not text:
        raise ValueError(f"Input tree is empty: {path}")
    tips = TIP_PATTERN.findall(text)
    if not tips:
        raise ValueError(f"No tip IDs detected in tree: {path}")
    # Preserve original tree order and remove duplicates.
    seen: set[str] = set()
    ordered_unique: list[str] = []
    for tip in tips:
        if tip not in seen:
            seen.add(tip)
            ordered_unique.append(tip)
    return ordered_unique


def classify_tip(tip_id: str, hrez_class: str) -> str | None:
    if tip_id == "HREZ":
        if hrez_class == "NONE":
            return None
        return hrez_class

    matched_classes: list[str] = []
    if RNL_PATTERN.search(tip_id):
        matched_classes.append("RNL")
    if TNL_PATTERN.search(tip_id):
        matched_classes.append("TNL")
    if CNL_PATTERN.search(tip_id):
        matched_classes.append("CNL")

    # Ambiguous labels that contain multiple class keywords are left unclassified.
    if len(matched_classes) == 1:
        return matched_classes[0]
    return None


def write_tip_symbols(
    path: Path, tip_class_rows: list[tuple[str, str]], color_map: dict[str, str]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("DATASET_SYMBOL\n")
        handle.write("SEPARATOR TAB\n")
        handle.write("DATASET_LABEL\tNLR_tip_points\n")
        handle.write("COLOR\t#000000\n")
        handle.write("MAXIMUM_SIZE\t12\n")
        handle.write("LEGEND_TITLE\tNLR class\n")
        handle.write("LEGEND_SHAPES\t2\t2\t2\n")
        handle.write(
            f"LEGEND_COLORS\t{color_map['RNL']}\t{color_map['TNL']}\t{color_map['CNL']}\n"
        )
        handle.write("LEGEND_LABELS\tRNL\tTNL\tCNL\n")
        handle.write("DATA\n")
        for tip_id, nlr_class in tip_class_rows:
            # DATA columns: ID, SHAPE, SIZE, COLOR, FILL, POSITION, LABEL
            # SHAPE 2 = circle, POSITION 1 = tip-side end of branch.
            handle.write(f"{tip_id}\t2\t4\t{color_map[nlr_class]}\t1\t1\t{nlr_class}\n")


def write_report(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["tip_id", "assigned_class", "colored"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    args = parse_args()
    tip_ids = extract_tip_ids_from_newick(args.input_tree)

    color_map = {
        "RNL": args.color_rnl,
        "TNL": args.color_tnl,
        "CNL": args.color_cnl,
    }

    tip_class_rows: list[tuple[str, str]] = []
    report_rows: list[dict[str, str]] = []
    unclassified_count = 0

    for tip_id in tip_ids:
        nlr_class = classify_tip(tip_id, args.hrez_class)
        if nlr_class is None:
            unclassified_count += 1
            report_rows.append(
                {"tip_id": tip_id, "assigned_class": "NA", "colored": "no"}
            )
            continue
        tip_class_rows.append((tip_id, nlr_class))
        report_rows.append(
            {"tip_id": tip_id, "assigned_class": nlr_class, "colored": "yes"}
        )

    write_tip_symbols(args.output_tip_symbols, tip_class_rows, color_map)
    write_report(args.output_report_tsv, report_rows)

    print(
        "Step 07 iTOL annotation completed: "
        f"tips_total={len(tip_ids)}, colored={len(tip_class_rows)}, unclassified={unclassified_count}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
