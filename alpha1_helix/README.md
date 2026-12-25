# HREZ N-terminal α1-helix analysis

This workflow documents the N-terminal α1-helix sequence alignment between *Nicotiana benthamiana* NRC4 (NbNRC4c) and HREZ used to select the M9E/L13E/I17E substitutions.

## Step 01: Align NbNRC4c and HREZ and plot the N-terminal α1 helix

Full-length amino acid sequences of NbNRC4c (881 aa, RefPlantNLR, GenBank MK692737.1) and HREZ (979 aa) are aligned using MAFFT L-INS-i ([Katoh & Standley, 2013](https://doi.org/10.1093/molbev/mst010)), and residues 1–21 are plotted with identical (black) and BLOSUM62-similar (`> 0`, grey) shading marking M9E, L13E, and I17E.

### Inputs

- [`alpha1_helix/data/inputs/NbNRC4c_HREZ.fasta`](data/inputs/NbNRC4c_HREZ.fasta)

### Commands

```bash
mafft --localpair --maxiterate 1000 --quiet \
  alpha1_helix/data/inputs/NbNRC4c_HREZ.fasta \
  > alpha1_helix/data/results/01_nrc4c_hrez.mafft_linsi.fasta

python3 alpha1_helix/scripts/01_plot_alpha1_alignment.py \
  --input-alignment alpha1_helix/data/results/01_nrc4c_hrez.mafft_linsi.fasta \
  --output-prefix alpha1_helix/data/results/01_HREZ_alpha1_alignment
```

### Outputs

- [`01_nrc4c_hrez.mafft_linsi.fasta`](data/results/01_nrc4c_hrez.mafft_linsi.fasta)
- `01_HREZ_alpha1_alignment.pdf` and `01_HREZ_alpha1_alignment.svg` (generated when running the plotting command)
