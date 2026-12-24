# HREZ N-terminal α1-helix analysis

This workflow documents the MADA motif HMM search and the N-terminal α1-helix sequence alignment between *Nicotiana benthamiana* NRC4 (NbNRC4c) and HREZ.

## Step 01: Search for MADA motifs with HMMER

Full-length amino acid sequences of NbNRC4c (881 aa, RefPlantNLR, GenBank MK692737.1), HREZ (979 aa), and Tm-2² (861 aa) are searched against the MADA hidden Markov model (`elife-49956-supp2-v2.hmm`; [Adachi et al., 2019](https://doi.org/10.7554/eLife.49956)).

### Inputs

- [`alpha1_helix/data/inputs/NbNRC4c_HREZ_Tm2.fasta`](data/inputs/NbNRC4c_HREZ_Tm2.fasta)
- [`alpha1_helix/data/inputs/elife-49956-supp2-v2.hmm`](data/inputs/elife-49956-supp2-v2.hmm)

### Command

```bash
hmmsearch --max \
  --tblout alpha1_helix/data/results/01_mada_hmmsearch.tblout \
  alpha1_helix/data/inputs/elife-49956-supp2-v2.hmm \
  alpha1_helix/data/inputs/NbNRC4c_HREZ_Tm2.fasta \
  > alpha1_helix/data/results/01_mada_hmmsearch.txt
```

### Outputs

- [`01_mada_hmmsearch.tblout`](data/results/01_mada_hmmsearch.tblout) (`NbNRC4c` score = 31.5, `Tm2^2` score = 16.7, `HREZ` score = 0.9)
- [`01_mada_hmmsearch.txt`](data/results/01_mada_hmmsearch.txt)

## Step 02: Align NbNRC4c and HREZ and plot the N-terminal α1 helix

Full-length NbNRC4c and HREZ sequences are aligned using MAFFT L-INS-i ([Katoh & Standley, 2013](https://doi.org/10.1093/molbev/mst010)), and residues 1–21 are plotted with identical (black) and BLOSUM62-similar (`> 0`, grey) shading marking M9E, L13E, and I17E.

### Inputs

- [`alpha1_helix/data/inputs/NbNRC4c_HREZ.fasta`](data/inputs/NbNRC4c_HREZ.fasta)

### Commands

```bash
mafft --localpair --maxiterate 1000 --quiet \
  alpha1_helix/data/inputs/NbNRC4c_HREZ.fasta \
  > alpha1_helix/data/results/02_nrc4c_hrez.mafft_linsi.fasta

python3 alpha1_helix/scripts/02_plot_alpha1_alignment.py \
  --input-alignment alpha1_helix/data/results/02_nrc4c_hrez.mafft_linsi.fasta \
  --output-prefix alpha1_helix/data/results/02_HREZ_alpha1_alignment
```

### Outputs

- [`02_nrc4c_hrez.mafft_linsi.fasta`](data/results/02_nrc4c_hrez.mafft_linsi.fasta)
- `02_HREZ_alpha1_alignment.pdf` and `02_HREZ_alpha1_alignment.svg` (generated when running the plotting command)
