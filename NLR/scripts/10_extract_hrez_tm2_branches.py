#!/usr/bin/env python3
"""Extract HREZ and Tm-2² monophyletic branches and tip annotations from the NB-ARC phylogeny."""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from Bio import Phylo
from Bio.Phylo.BaseTree import Tree


def clean_refplant_name(tip_id: str) -> str:
    base = re.sub(r"_(?:CNLCNL|CNLO|CNL|RNL|TNL|ONL|NL)(?:_\d+)?$", "", tip_id)
    mapping = {
        "Tm2": "Tm-2",
        "Tm2-nv": "Tm-2nv",
        "Tm2^2": "Tm-2\u00b2",
        "HREZ": "HREZ",
    }
    return mapping.get(base, base)


def parse_tip(tip_id: str, target_id: str) -> dict[str, str]:
    m = re.match(r"^([A-Z][a-z]+)_([a-z]+)_((?:XP|NP|YP)_[0-9]+\.[0-9]+)_", tip_id)
    if m:
        genus, species, acc = m.group(1), m.group(2), m.group(3)
        sp_abbrev = f"{genus[0]}.\u00a0{species}"
        return {
            "tip_id": tip_id,
            "category": "refseq",
            "species_abbrev": sp_abbrev,
            "accession": acc,
            "display_label": f"{sp_abbrev} {acc}",
        }
    cat = "target" if tip_id == target_id else "refplant"
    lbl = clean_refplant_name(tip_id)
    return {
        "tip_id": tip_id,
        "category": cat,
        "species_abbrev": "",
        "accession": "",
        "display_label": lbl,
    }


def export_branch(
    full_tree: Tree,
    target_tip: str,
    steps_up: int,
    expected_n: int,
    out_nwk: Path,
    out_tsv: Path,
) -> tuple[float | None, int, list[str]]:
    terms = {t.name: t for t in full_tree.get_terminals()}
    path = full_tree.get_path(terms[target_tip])
    anc = path[-(steps_up + 1)]
    leaves = anc.get_terminals()
    if len(leaves) != expected_n:
        raise ValueError(f"Expected {expected_n} tips for {target_tip}, got {len(leaves)}")

    sub_tree = Tree(root=anc, rooted=True)
    Phylo.write(sub_tree, out_nwk, "newick")

    rows = [parse_tip(t.name, target_tip) for t in leaves]
    with out_tsv.open("w", encoding="utf-8") as f:
        f.write("tip_id\tcategory\tspecies_abbrev\taccession\tdisplay_label\n")
        for r in rows:
            f.write(
                f"{r['tip_id']}\t{r['category']}\t{r['species_abbrev']}\t{r['accession']}\t{r['display_label']}\n"
            )
    return anc.confidence, len(leaves), [r["display_label"] for r in rows if r["category"] != "refseq"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-tree", type=Path, required=True, help="Midpoint-rooted NB-ARC tree")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for branch Newick and TSV outputs")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    full_tree = Phylo.read(args.input_tree, "newick")

    sup_h, n_h, refs_h = export_branch(
        full_tree,
        target_tip="HREZ_CNL",
        steps_up=13,
        expected_n=78,
        out_nwk=args.output_dir / "10_HREZ_branch.nwk",
        out_tsv=args.output_dir / "10_HREZ_branch_annotations.tsv",
    )
    sup_t, n_t, refs_t = export_branch(
        full_tree,
        target_tip="Tm2^2_CNL",
        steps_up=7,
        expected_n=40,
        out_nwk=args.output_dir / "10_Tm2_branch.nwk",
        out_tsv=args.output_dir / "10_Tm2_branch_annotations.tsv",
    )
    print(f"HREZ branch: n={n_h}, root_support={sup_h}, RefPlantNLR={refs_h}")
    print(f"Tm-2² branch: n={n_t}, root_support={sup_t}, RefPlantNLR={refs_t}")


if __name__ == "__main__":
    main()
