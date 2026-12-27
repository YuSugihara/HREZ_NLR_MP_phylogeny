# HREZ and Tm-2² NLR phylogeny

This workflow documents the reconstruction of the NB-ARC phylogeny containing HREZ, RefPlantNLR reference proteins ([Kourelis et al., 2021](https://doi.org/10.1371/journal.pbio.3001124)), and NLRtracker-predicted NLRs from 15 RefSeq plant proteomes ([Toghani and Kamoun, 2024](https://doi.org/10.5281/zenodo.13627395)).

The 15 RefSeq plant proteomes, their assembly accessions, and sequence counts are summarized in [`RefSeq_plant_proteome_summary.tsv`](data/RefSeq_plant_proteome_summary.tsv).

## Step 01: Collect, rename, and merge NB-ARC sequences

### Purpose

- Retain RefSeq NLRtracker rows with `Status = NLR`.
- Rename RefSeq records as `<species>_<protein_id>_<domain_architecture>`.
- Treat multiple NB-ARC domains from the same protein as separate records.
- Append NLRtracker simplified domain-architecture labels to HREZ and RefPlantNLR records.
- Merge RefSeq, HREZ, and RefPlantNLR NB-ARC sequences.

### Inputs

- [`NLR/data/inputs/refseq_list.txt`](data/inputs/refseq_list.txt)
- [`NLR/data/inputs/refseq_nlrtracker/`](data/inputs/refseq_nlrtracker/)
- [`HREZ_full_length_protein.fasta`](data/inputs/hrez/HREZ_full_length_protein.fasta)
- [`HREZ_NLRtracker_results.zip`](data/inputs/hrez/HREZ_NLRtracker_results.zip)
- [`nlrtracker_HREZ_NBARC.fasta`](data/inputs/hrez/nlrtracker_HREZ_NBARC.fasta)
- [`nlrtracker_HREZ_NLRtracker.tsv`](data/inputs/hrez/nlrtracker_HREZ_NLRtracker.tsv)
- [`NLR/data/inputs/refplant/`](data/inputs/refplant/)

### Script and command

```bash
python3 NLR/scripts/01_collect_rename_merge_nbarc.py \
  --refseq-list NLR/data/inputs/refseq_list.txt \
  --refseq-root NLR/data/inputs/refseq_nlrtracker \
  --hrez-nbarc NLR/data/inputs/hrez/nlrtracker_HREZ_NBARC.fasta \
  --hrez-nlrtracker-tsv NLR/data/inputs/hrez/nlrtracker_HREZ_NLRtracker.tsv \
  --refplant-nbarc NLR/data/inputs/refplant/nlrtracker_RefPlantNLR_NBARC.fasta \
  --refplant-nlrtracker-tsv NLR/data/inputs/refplant/nlrtracker_RefPlantNLR_NLRtracker.tsv \
  --output-fasta NLR/data/results/01_merged_refseq_hrez_refplant_nbarc.fasta \
  --report-tsv NLR/data/results/01_refseq_nbarc_selection_report.tsv
```

### Outputs

- [`01_merged_refseq_hrez_refplant_nbarc.fasta`](data/results/01_merged_refseq_hrez_refplant_nbarc.fasta): 8,532 NB-ARC records
- [`01_refseq_nbarc_selection_report.tsv`](data/results/01_refseq_nbarc_selection_report.tsv)

## Step 02: Length-filter and deduplicate sequences

### Purpose

Retain 250–400-aa NB-ARC sequences and remove exact amino acid sequence duplicates. The first record in each identical-sequence group is retained and all groups are recorded in a TSV report.

### Commands

```bash
seqkit seq -m 250 -M 400 \
  NLR/data/results/01_merged_refseq_hrez_refplant_nbarc.fasta \
  > NLR/data/results/02_merged_refseq_hrez_refplant_nbarc.len250-400.fasta

python3 NLR/scripts/02_deduplicate_identical_sequences.py \
  --input-fasta NLR/data/results/02_merged_refseq_hrez_refplant_nbarc.len250-400.fasta \
  --output-fasta NLR/data/results/02_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.fasta \
  --report-tsv NLR/data/results/02_merged_refseq_hrez_refplant_nbarc.len250-400.dedup_report.tsv
```

### Outputs

- [`02_merged_refseq_hrez_refplant_nbarc.len250-400.fasta`](data/results/02_merged_refseq_hrez_refplant_nbarc.len250-400.fasta): 7,642 records
- [`02_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.fasta`](data/results/02_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.fasta): 4,657 unique sequences
- [`02_merged_refseq_hrez_refplant_nbarc.len250-400.dedup_report.tsv`](data/results/02_merged_refseq_hrez_refplant_nbarc.len250-400.dedup_report.tsv)

## Step 03: Align NB-ARC sequences

```bash
famsa -t 10 -refine_mode on \
  NLR/data/results/02_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.fasta \
  NLR/data/results/03_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.fasta
```

Output: [`03_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.fasta`](data/results/03_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.fasta).

## Step 04: Trim the alignment

```bash
clipkit \
  NLR/data/results/03_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.fasta \
  -m gappy -g 0.9 \
  -o NLR/data/results/04_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.fasta
```

Output: [`04_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.fasta`](data/results/04_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.fasta), containing 4,657 sequences and 386 alignment columns.

## Step 05: Infer the maximum-likelihood tree

```bash
VeryFastTree -threads 10 \
  NLR/data/results/04_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.fasta \
  > NLR/data/results/05_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.tree
```

Output: [`05_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.tree`](data/results/05_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.tree).

## Step 06: Midpoint-root the tree

```bash
python3 -c "import ete4; p='NLR/data/results/05_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.tree'; t=ete4.Tree(open(p).read().strip()); t.set_outgroup(t.get_midpoint_outgroup()); print(t.write())" \
  > NLR/data/results/06_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.midpoint_rooted.tree
```

Output: [`06_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.midpoint_rooted.tree`](data/results/06_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.midpoint_rooted.tree).

## Step 07: Create RNL, TNL, and CNL iTOL tip annotations

A tip is assigned to a class only when its simplified domain-architecture label contains exactly one of the strings `RNL`, `TNL`, or `CNL`. Thus, extended labels such as `CNLO` are CNL, whereas incomplete labels without the contiguous string `CNL`, such as `CONL`, remain unclassified. Labels containing more than one class string also remain unclassified.

```bash
python3 NLR/scripts/07_make_itol_tip_colors.py \
  --input-tree NLR/data/results/06_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.midpoint_rooted.tree \
  --output-tip-symbols NLR/data/results/07_itol_tip_colors.tip_symbols.txt \
  --output-report-tsv NLR/data/results/07_itol_tip_colors.report.tsv \
  --hrez-class CNL
```

Outputs:

- [`07_itol_tip_colors.tip_symbols.txt`](data/results/07_itol_tip_colors.tip_symbols.txt)
- [`07_itol_tip_colors.report.tsv`](data/results/07_itol_tip_colors.report.tsv)

## Step 08: Create NRC helper and sensor clade annotations

The curated NRCH and NRCS tip lists are anchored by the corresponding RefPlantNLR reference proteins. The script requires exact tip matches and colors only maximal clades whose descendants all belong to the same list.

```bash
python3 NLR/scripts/08_make_itol_clade_branch_colors.py \
  --input-tree NLR/data/results/06_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.midpoint_rooted.tree \
  --nrch-list NLR/data/inputs/clade_labels/NRCH_list.txt \
  --nrcs-list NLR/data/inputs/clade_labels/NRCS_list.txt \
  --output-tree-colors NLR/data/results/08_itol_branch_colors.nrch_nrcs.tree_colors.txt \
  --output-report-tsv NLR/data/results/08_itol_branch_colors.nrch_nrcs.report.tsv
```

Outputs:

- [`08_itol_branch_colors.nrch_nrcs.tree_colors.txt`](data/results/08_itol_branch_colors.nrch_nrcs.tree_colors.txt)
- [`08_itol_branch_colors.nrch_nrcs.report.tsv`](data/results/08_itol_branch_colors.nrch_nrcs.report.tsv)

## Step 09: Visualize in iTOL

Upload the midpoint-rooted tree from Step 06 to [iTOL v6](https://itol.embl.de/), followed by the tip-symbol file from Step 07 and the tree-color file from Step 08.

## Step 10: Extract and plot expanded views of the HREZ and Tm-2² branches

Extract the Solanaceae branches containing HREZ (78 tips, branch support = 0.999) and Tm-2² (40 tips, branch support = 1.0) from the midpoint-rooted tree while preserving the original topology, branch lengths, and branch support values, and plot the expanded views.

```bash
python3 NLR/scripts/10_extract_hrez_tm2_branches.py \
  --input-tree NLR/data/results/06_merged_refseq_hrez_refplant_nbarc.len250-400.dedup.famsa_aln.clip.vft.midpoint_rooted.tree \
  --output-dir NLR/data/results

Rscript NLR/scripts/10_plot_hrez_tm2_branches.R \
  NLR/data/results \
  NLR/data/results/10_HREZ_Tm2_branches
```

Outputs:

- [`10_HREZ_branch.nwk`](data/results/10_HREZ_branch.nwk)
- [`10_HREZ_branch_annotations.tsv`](data/results/10_HREZ_branch_annotations.tsv)
- [`10_Tm2_branch.nwk`](data/results/10_Tm2_branch.nwk)
- [`10_Tm2_branch_annotations.tsv`](data/results/10_Tm2_branch_annotations.tsv)
- `10_HREZ_Tm2_branches.pdf` and `10_HREZ_Tm2_branches.svg` (generated when running the R plotting script)
