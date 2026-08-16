# *Virgaviridae* movement protein phylogeny

This workflow documents the reconstruction of a nucleotide maximum-likelihood tree of full-length movement proteins (MPs) from 32 representative viruses: 27 members of *Tobamovirus*, three of *Tobravirus*, and two of *Furovirus*.

The selected viruses, taxonomy, NCBI accessions, and sequence lengths are listed in [`MP_phylogeny_dataset_summary.tsv`](data/MP_phylogeny_dataset_summary.tsv). Family and genus assignments follow the [ICTV report for the family *Virgaviridae*](https://ictv.global/report/chapter/virgaviridae/virgaviridae), and the corresponding full-length protein and CDS sequences were obtained using NCBI protein accessions.

## Inputs

- [`mp_full_length_protein.fasta`](data/inputs/mp_full_length_protein.fasta): 32 full-length MP amino acid sequences
- [`mp_full_length_cds.fasta`](data/inputs/mp_full_length_cds.fasta): the corresponding 32 CDS sequences

## Step 01: Align full-length MP proteins

```bash
mafft --maxiterate 1000 --globalpair \
  MP/data/inputs/mp_full_length_protein.fasta \
  | seqtk seq -l0 \
  > MP/data/results/mp_full_length_protein_alignment.fasta
```

Output: [`mp_full_length_protein_alignment.fasta`](data/results/mp_full_length_protein_alignment.fasta), containing 32 sequences and 424 amino acid alignment columns.

## Step 02: Create the codon-aware nucleotide alignment

```bash
phykit thread_dna \
  -p MP/data/results/mp_full_length_protein_alignment.fasta \
  -n MP/data/inputs/mp_full_length_cds.fasta \
  | seqtk seq -l0 \
  > MP/data/results/mp_codon_alignment.fasta
```

Output: [`mp_codon_alignment.fasta`](data/results/mp_codon_alignment.fasta), containing 32 sequences.

## Step 03: Infer the maximum-likelihood tree

```bash
iqtree \
  -s MP/data/results/mp_codon_alignment.fasta \
  -st NT \
  -m MFP \
  -alrt 1000 \
  -nt 10 \
  --prefix MP/data/results/mp_codon_alignment
```

ModelFinder selected GTR+F+R4 according to the Bayesian information criterion. Branch support was assessed with 1,000 replicates of the SH-like approximate likelihood-ratio test.

Outputs:

- [`mp_codon_alignment.treefile`](data/results/mp_codon_alignment.treefile)
- [`mp_codon_alignment.iqtree`](data/results/mp_codon_alignment.iqtree)

The IQ-TREE maximum-likelihood output is unrooted. The commands for all three steps are also recorded in [`run_mp_phylogeny.sh`](scripts/run_mp_phylogeny.sh).
