# HREZ NLR and movement protein phylogeny workflows

This repository documents the phylogenetic and sequence analyses of (1) HREZ, Tm-2², and plant NLR proteins, (2) movement proteins (MPs) from representative members of the family *Virgaviridae*, and (3) the N-terminal α1-helix MADA motif and alignment of HREZ. It contains the processed inputs, intermediate files, final trees, annotation files, and commands used for the corresponding analyses.

## Repository contents

- [HREZ and Tm-2² NLR phylogeny (including zoomed-in branches)](NLR/)
- [*Virgaviridae* movement protein phylogeny](MP/)
- [HREZ N-terminal α1-helix MADA HMM search and alignment](alpha1_helix/)
- [Full-length HREZ protein sequence](NLR/data/inputs/hrez/HREZ_full_length_protein.fasta)

## Software used

| Tool | Version |
| --- | ---: |
| [SeqKit](https://github.com/shenwei356/seqkit) | 2.10.0 |
| [FAMSA](https://github.com/refresh-bio/FAMSA) | 2.4.1 |
| [ClipKIT](https://github.com/JLSteenwyk/ClipKIT) | 2.4.1 |
| [VeryFastTree](https://github.com/citiususc/veryfasttree) | 4.0.5 |
| [ETE Toolkit (`ete4`)](https://github.com/etetoolkit/ete) | 4.3.0 |
| [iTOL](https://itol.embl.de/) | 6 |
| [MAFFT](https://mafft.cbrc.jp/alignment/software/) | 7.526 |
| [HMMER](http://hmmer.org/) | 3.4 |
| [PhyKIT](https://github.com/JLSteenwyk/PhyKIT) | 1.11.0 |
| [SeqTK](https://github.com/lh3/seqtk) | 1.5-r133 |
| [IQ-TREE](https://iqtree.github.io/) | 2.3.6 |
| [Python](https://www.python.org/) | 3.13.5 |
| [Biopython](https://biopython.org/) | 1.85 |
| [Matplotlib](https://matplotlib.org/) | 3.10.3 |
| [R](https://www.r-project.org/) | 4.5.3 |
| [`ape`](https://cran.r-project.org/package=ape) | 5.8.1 |
| [`ggplot2`](https://ggplot2.tidyverse.org/) | 4.0.4 |
| [`ggtree`](https://bioconductor.org/packages/ggtree/) | 4.0.5 |
| [`patchwork`](https://patchwork.data-imaginist.com/) | 1.3.2 |
| [`svglite`](https://svglite.r-lib.org/) | 2.2.2 |
