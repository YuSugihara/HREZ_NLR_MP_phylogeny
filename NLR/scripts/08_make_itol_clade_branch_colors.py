#!/usr/bin/env python3
"""
Step 08 script:
Create iTOL TREE_COLORS annotations for maximal pure clades defined by tip ID lists.
"""

from __future__ import annotations

import argparse
import csv
import sys
from io import StringIO
from pathlib import Path

from Bio import Phylo
from Bio.Phylo.BaseTree import Clade, Tree


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Generate iTOL TREE_COLORS branch-clade annotations from two tip lists. "
            "List IDs are matched to tree tip IDs exactly."
        )
    )
    parser.add_argument(
        "--input-tree",
        required=True,
        type=Path,
        help="Input Newick tree file.",
    )
    parser.add_argument(
        "--nrch-list",
        required=True,
        type=Path,
        help="Text file with one tip ID per line for NRCH.",
    )
    parser.add_argument(
        "--nrcs-list",
        type=Path,
        help="Text file with one tip ID per line for NRCS.",
    )
    parser.add_argument(
        "--nrcr-list",
        type=Path,
        help="Deprecated alias of --nrcs-list.",
    )
    parser.add_argument(
        "--output-tree-colors",
        required=True,
        type=Path,
        help="Output iTOL TREE_COLORS annotation file.",
    )
    parser.add_argument(
        "--output-report-tsv",
        required=True,
        type=Path,
        help="Output TSV report for matched tips and clades.",
    )
    parser.add_argument(
        "--color-nrch",
        default="#3F7F4C",
        help="Hex color for NRCH clades.",
    )
    parser.add_argument(
        "--color-nrcs",
        default="#5B4E9A",
        help="Hex color for NRCS clades.",
    )
    parser.add_argument(
        "--color-nrcr",
        default="#5B4E9A",
        help="Deprecated alias of --color-nrcs.",
    )
    parser.add_argument(
        "--allow-unmatched",
        action="store_true",
        help="Allow unmatched list IDs and continue (default: stop with error).",
    )

    args = parser.parse_args()
    if args.nrcs_list is None and args.nrcr_list is None:
        parser.error("One of --nrcs-list or --nrcr-list is required.")
    if args.nrcs_list is None:
        args.nrcs_list = args.nrcr_list
    if args.color_nrcs == "#5B4E9A" and args.color_nrcr != "#5B4E9A":
        args.color_nrcs = args.color_nrcr
    return args


def read_tip_list(path: Path) -> set[str]:
    tip_ids: set[str] = set()
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            tip_ids.add(line)
    if not tip_ids:
        raise ValueError(f"No tip IDs found in list: {path}")
    return tip_ids


def load_newick_tree(path: Path) -> Tree:
    text = path.read_text().strip()
    if not text:
        raise ValueError(f"Input tree is empty: {path}")
    return Phylo.read(StringIO(text), "newick")


def get_tree_tip_ids(tree: Tree) -> set[str]:
    tip_ids = {tip.name for tip in tree.get_terminals() if tip.name}
    if not tip_ids:
        raise ValueError("No tip IDs detected in tree")
    return tip_ids


def resolve_tip_ids(
    original_ids: set[str],
    tree_tips: set[str],
) -> tuple[set[str], set[str]]:
    resolved = original_ids & tree_tips
    unresolved = original_ids - tree_tips
    return resolved, unresolved


def build_parent_map(tree: Tree) -> dict[Clade, Clade | None]:
    parent_map: dict[Clade, Clade | None] = {tree.root: None}
    for parent in tree.find_clades(order="preorder"):
        for child in parent.clades:
            parent_map[child] = parent
    return parent_map


def compute_leaf_lists(tree: Tree) -> dict[Clade, list[str]]:
    leaf_lists: dict[Clade, list[str]] = {}

    def walk(node: Clade) -> list[str]:
        if not node.clades:
            if not node.name:
                return []
            leaves = [node.name]
            leaf_lists[node] = leaves
            return leaves

        merged: list[str] = []
        for child in node.clades:
            merged.extend(walk(child))
        leaf_lists[node] = merged
        return merged

    walk(tree.root)
    return leaf_lists


def make_node_key(leaves: list[str]) -> str:
    if len(leaves) == 1:
        return leaves[0]
    return f"{leaves[0]}|{leaves[-1]}"


def find_maximal_pure_clades(
    tree: Tree,
    parent_map: dict[Clade, Clade | None],
    leaf_lists: dict[Clade, list[str]],
    target_tips: set[str],
) -> list[Clade]:
    pure_map: dict[Clade, bool] = {}
    maximal_nodes: list[Clade] = []

    for node in tree.find_clades(order="postorder"):
        leaves = leaf_lists.get(node, [])
        if not leaves:
            pure_map[node] = False
            continue
        pure_map[node] = set(leaves).issubset(target_tips)

    for node in tree.find_clades(order="preorder"):
        if not pure_map.get(node, False):
            continue
        parent = parent_map.get(node)
        if parent is None or not pure_map.get(parent, False):
            maximal_nodes.append(node)

    return maximal_nodes


def write_tree_colors(
    path: Path,
    nrch_nodes: list[Clade],
    nrcs_nodes: list[Clade],
    leaf_lists: dict[Clade, list[str]],
    color_nrch: str,
    color_nrcs: str,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("TREE_COLORS\n")
        handle.write("SEPARATOR TAB\n")
        handle.write("DATA\n")
        for node in nrch_nodes:
            handle.write(
                f"{make_node_key(leaf_lists[node])}\tclade\t{color_nrch}\tnormal\t2\n"
            )
        for node in nrcs_nodes:
            handle.write(
                f"{make_node_key(leaf_lists[node])}\tclade\t{color_nrcs}\tnormal\t2\n"
            )


def write_report(
    path: Path,
    tree_tips: set[str],
    nrch_original_tips: set[str],
    nrcs_original_tips: set[str],
    nrch_resolved_tips: set[str],
    nrcs_resolved_tips: set[str],
    nrch_unresolved: set[str],
    nrcs_unresolved: set[str],
    nrch_nodes: list[Clade],
    nrcs_nodes: list[Clade],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["section", "key", "value"])
        writer.writerow(["tree", "tips_total", str(len(tree_tips))])
        writer.writerow(["nrch", "tips_in_list", str(len(nrch_original_tips))])
        writer.writerow(["nrch", "tips_matched_exact", str(len(nrch_resolved_tips))])
        writer.writerow(["nrch", "tips_unresolved", str(len(nrch_unresolved))])
        writer.writerow(["nrch", "maximal_pure_clades", str(len(nrch_nodes))])
        writer.writerow(["nrcs", "tips_in_list", str(len(nrcs_original_tips))])
        writer.writerow(["nrcs", "tips_matched_exact", str(len(nrcs_resolved_tips))])
        writer.writerow(["nrcs", "tips_unresolved", str(len(nrcs_unresolved))])
        writer.writerow(["nrcs", "maximal_pure_clades", str(len(nrcs_nodes))])


def format_preview(ids: set[str], limit: int = 10) -> str:
    preview = sorted(ids)[:limit]
    if not preview:
        return ""
    if len(ids) <= limit:
        return ", ".join(preview)
    return f"{', '.join(preview)} ... (total={len(ids)})"


def main() -> int:
    args = parse_args()

    tree = load_newick_tree(args.input_tree)
    tree_tips = get_tree_tip_ids(tree)

    nrch_original_tips = read_tip_list(args.nrch_list)
    nrcs_original_tips = read_tip_list(args.nrcs_list)

    nrch_tips, nrch_unresolved = resolve_tip_ids(nrch_original_tips, tree_tips)
    nrcs_tips, nrcs_unresolved = resolve_tip_ids(nrcs_original_tips, tree_tips)

    overlap = nrch_tips & nrcs_tips
    if overlap:
        print(
            "Warning: overlapping IDs were found in NRCH and NRCS lists. "
            "Overlapping tips are kept in both groups.",
            file=sys.stderr,
        )

    parent_map = build_parent_map(tree)
    leaf_lists = compute_leaf_lists(tree)

    nrch_nodes = find_maximal_pure_clades(tree, parent_map, leaf_lists, nrch_tips)
    nrcs_nodes = find_maximal_pure_clades(tree, parent_map, leaf_lists, nrcs_tips)

    write_tree_colors(
        args.output_tree_colors,
        nrch_nodes,
        nrcs_nodes,
        leaf_lists,
        args.color_nrch,
        args.color_nrcs,
    )
    write_report(
        args.output_report_tsv,
        tree_tips,
        nrch_original_tips,
        nrcs_original_tips,
        nrch_tips,
        nrcs_tips,
        nrch_unresolved,
        nrcs_unresolved,
        nrch_nodes,
        nrcs_nodes,
    )

    if (nrch_unresolved or nrcs_unresolved) and not args.allow_unmatched:
        raise ValueError(
            "Unmatched IDs were found. "
            "Please update list IDs to exactly match tree tips, "
            "or rerun with --allow-unmatched. "
            f"NRCH unresolved: {len(nrch_unresolved)} ({format_preview(nrch_unresolved)}); "
            f"NRCS unresolved: {len(nrcs_unresolved)} ({format_preview(nrcs_unresolved)})"
        )

    print(
        "Step 08 iTOL clade branch-color annotation completed: "
        f"nrch_clades={len(nrch_nodes)}, nrcs_clades={len(nrcs_nodes)}, "
        f"nrch_matched_exact={len(nrch_tips)}, nrcs_matched_exact={len(nrcs_tips)}, "
        f"nrch_unresolved={len(nrch_unresolved)}, nrcs_unresolved={len(nrcs_unresolved)}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
