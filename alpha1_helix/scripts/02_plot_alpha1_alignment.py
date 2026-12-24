#!/usr/bin/env python3
"""Plot N-terminal alpha1-helix alignment between NbNRC4c and HREZ from a MAFFT L-INS-i FASTA."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from Bio import SeqIO
from Bio.Align import substitution_matrices

COL_IDENT_BG = "#000000"
COL_SIM_BG   = "#888888"
COL_NON_BG   = "#FFFFFF"
COL_TEXT_BLK = "#000000"
COL_TEXT_WHT = "#FFFFFF"
COL_MUT_RED  = "#D90000"


def configure_style() -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.monospace": ["Menlo", "DejaVu Sans Mono", "Courier New", "monospace"],
        "mathtext.default": "regular",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def residue_positions(aln_seq: str) -> list[int | None]:
    pos = 0
    out: list[int | None] = []
    for ch in aln_seq:
        if ch == "-":
            out.append(None)
        else:
            pos += 1
            out.append(pos)
    return out


def is_similar(a: str, b: str, matrix, threshold: float = 0.0) -> bool:
    if a == "-" or b == "-" or a == b:
        return False
    return float(matrix[a, b]) > threshold


def plot_alignment(aln_nrc4: str, aln_hrez: str, out_prefix: Path) -> list[Path]:
    configure_style()
    matrix = substitution_matrices.load("BLOSUM62")
    n_cols = 21

    assert aln_nrc4[:n_cols] == "MADAVVNFLVENLLQLLTDNV", f"Unexpected NbNRC4c prefix: {aln_nrc4[:n_cols]}"
    assert aln_hrez[:n_cols] == "MAEAFLQIMLENLTCFIQGEL", f"Unexpected HREZ prefix: {aln_hrez[:n_cols]}"

    pos_nrc4 = residue_positions(aln_nrc4)
    pos_hrez = residue_positions(aln_hrez)
    col_for_nrc4 = {p: c for c, p in enumerate(pos_nrc4[:n_cols], start=1) if p is not None}
    col_for_hrez = {p: c for c, p in enumerate(pos_hrez[:n_cols], start=1) if p is not None}

    expected_pairs = [
        (9, 9, "L", "M", "M9E"),
        (13, 13, "L", "L", "L13E"),
        (17, 17, "L", "I", "I17E"),
    ]
    mut_cols = []
    for p_nrc, p_hrz, r_nrc, r_hrz, mut_lbl in expected_pairs:
        c_nrc = col_for_nrc4[p_nrc]
        c_hrz = col_for_hrez[p_hrz]
        assert c_nrc == c_hrz
        assert aln_nrc4[c_nrc - 1] == r_nrc
        assert aln_hrez[c_hrz - 1] == r_hrz
        mut_cols.append((c_nrc, f"{r_nrc}{p_nrc}", mut_lbl))

    end_res_nrc4 = max(p for p in pos_nrc4[:n_cols] if p is not None)
    end_res_hrez = max(p for p in pos_hrez[:n_cols] if p is not None)

    s = 1.36
    W, H = 4.35 * s, 1.54 * s
    fig = plt.figure(figsize=(W, H), dpi=600, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], facecolor="white")
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")

    x_grid0 = 0.92 * s
    cell_w = 0.142 * s
    x_grid1 = x_grid0 + n_cols * cell_w

    def col_x0(c: int) -> float:
        return x_grid0 + (c - 1) * cell_w

    def col_cx(c: int) -> float:
        return x_grid0 + (c - 0.5) * cell_w

    y_mada_lbl  = 1.42 * s
    y_mada_line = 1.31 * s
    y_ref_lbl   = 1.15 * s
    cell_h      = 0.22 * s
    y_hrez_bot  = 0.59 * s
    y_nrc4_bot  = y_hrez_bot + cell_h
    y_mut_lbl   = 0.34 * s
    y_key_y     = 0.10 * s

    ax.text(
        0.5 * (x_grid0 + x_grid1),
        y_mada_lbl,
        "MADA motif (NbNRC4)",
        ha="center",
        va="center",
        fontsize=8.2 * s,
        color=COL_TEXT_BLK,
    )
    tick_h = 0.035 * s
    ax.plot(
        [x_grid0, x_grid0, x_grid1, x_grid1],
        [y_mada_line - tick_h, y_mada_line, y_mada_line, y_mada_line - tick_h],
        color=COL_TEXT_BLK,
        lw=0.85 * s,
        solid_capstyle="butt",
        zorder=3,
    )

    y_nrc4_cy = y_nrc4_bot + cell_h / 2.0
    y_hrez_cy = y_hrez_bot + cell_h / 2.0

    ax.text(0.67 * s, y_nrc4_cy, "NbNRC4", ha="right", va="center", fontsize=8.6 * s, fontweight="bold", color=COL_TEXT_BLK)
    ax.text(0.67 * s, y_hrez_cy, "HREZ", ha="right", va="center", fontsize=8.6 * s, fontweight="bold", color=COL_TEXT_BLK)

    ax.text(x_grid0 - 0.06 * s, y_nrc4_cy, "1", ha="right", va="center", fontsize=7.6 * s, color=COL_TEXT_BLK)
    ax.text(x_grid1 + 0.06 * s, y_nrc4_cy, str(end_res_nrc4), ha="left", va="center", fontsize=7.6 * s, color=COL_TEXT_BLK)

    ax.text(x_grid0 - 0.06 * s, y_hrez_cy, "1", ha="right", va="center", fontsize=7.6 * s, color=COL_TEXT_BLK)
    ax.text(x_grid1 + 0.06 * s, y_hrez_cy, str(end_res_hrez), ha="left", va="center", fontsize=7.6 * s, color=COL_TEXT_BLK)

    for c in range(1, n_cols + 1):
        a = aln_nrc4[c - 1]
        b = aln_hrez[c - 1]
        x0 = col_x0(c)
        xc = col_cx(c)
        ident = a == b and a != "-"
        sim = is_similar(a, b, matrix, 0.0)

        if ident:
            bg, fg, fw = COL_IDENT_BG, COL_TEXT_WHT, "bold"
        elif sim:
            bg, fg, fw = COL_SIM_BG, COL_TEXT_WHT, "bold"
        else:
            bg, fg, fw = COL_NON_BG, COL_TEXT_BLK, "normal"

        for yb, ch in ((y_nrc4_bot, a), (y_hrez_bot, b)):
            if bg != COL_NON_BG:
                ax.add_patch(patches.Rectangle((x0, yb), cell_w, cell_h, facecolor=bg, edgecolor="none", zorder=2))
            ax.text(
                xc,
                yb + cell_h / 2.0,
                ch,
                ha="center",
                va="center",
                fontfamily="monospace",
                fontsize=8.8 * s,
                fontweight=fw,
                color=fg,
                zorder=4,
            )

    for c, nrc_lbl, mut_lbl in mut_cols:
        x0 = col_x0(c)
        xc = col_cx(c)
        ax.add_patch(
            patches.Rectangle((x0, y_hrez_bot), cell_w, 2.0 * cell_h, facecolor="none", edgecolor=COL_MUT_RED, lw=1.35 * s, zorder=6)
        )
        ax.text(xc, y_ref_lbl, nrc_lbl, ha="center", va="center", fontsize=7.3 * s, color=COL_TEXT_BLK, zorder=5)
        ax.annotate(
            "",
            xy=(xc, y_mut_lbl + 0.068 * s),
            xytext=(xc, y_hrez_bot - 0.015 * s),
            arrowprops=dict(arrowstyle="-|>,head_length=0.22,head_width=0.14", color=COL_MUT_RED, lw=0.90 * s),
            zorder=6,
        )
        ax.text(xc, y_mut_lbl, mut_lbl, ha="center", va="center", fontsize=7.8 * s, fontweight="bold", color=COL_MUT_RED, zorder=6)

    sw = 0.105 * s
    key_items = [
        (x_grid0, COL_IDENT_BG, "none", 0.0, "Identical"),
        (x_grid0 + 0.78 * s, COL_SIM_BG, "none", 0.0, "Similar (BLOSUM62 > 0)"),
        (x_grid0 + 2.26 * s, "none", COL_MUT_RED, 1.25 * s, "EEE substitution"),
    ]
    for kx, bg_c, edge_c, lw_c, lbl in key_items:
        ax.add_patch(patches.Rectangle((kx, y_key_y - sw / 2.0), sw, sw, facecolor=bg_c, edgecolor=edge_c, lw=lw_c, zorder=5))
        ax.text(kx + sw + 0.055 * s, y_key_y, lbl, ha="left", va="center", fontsize=7.0 * s, color=COL_TEXT_BLK, zorder=5)

    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    written = []
    for suffix in (".pdf", ".svg"):
        out_p = Path(f"{out_prefix}{suffix}")
        fig.savefig(out_p, facecolor="white")
        written.append(out_p)
    plt.close(fig)
    return written


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-alignment", type=Path, required=True, help="MAFFT L-INS-i alignment FASTA (NbNRC4c, HREZ)")
    parser.add_argument("--output-prefix", type=Path, required=True, help="Output path prefix for PDF and SVG files")
    args = parser.parse_args()

    recs = {r.id: str(r.seq) for r in SeqIO.parse(args.input_alignment, "fasta")}
    written = plot_alignment(recs["NbNRC4c"], recs["HREZ"], args.output_prefix)
    print("Wrote:", [str(p) for p in written])


if __name__ == "__main__":
    main()
