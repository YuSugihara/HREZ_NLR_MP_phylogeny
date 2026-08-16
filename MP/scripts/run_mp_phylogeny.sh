#!/usr/bin/env bash
set -euo pipefail

WORKFLOW_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INPUT_DIR="${WORKFLOW_DIR}/data/inputs"
OUTPUT_DIR="${MP_OUTPUT_DIR:-${WORKFLOW_DIR}/work}"

mkdir -p "${OUTPUT_DIR}"

mafft --maxiterate 1000 --globalpair \
  "${INPUT_DIR}/mp_full_length_protein.fasta" \
  | seqtk seq -l0 \
  > "${OUTPUT_DIR}/mp_full_length_protein_alignment.fasta"

phykit thread_dna \
  -p "${OUTPUT_DIR}/mp_full_length_protein_alignment.fasta" \
  -n "${INPUT_DIR}/mp_full_length_cds.fasta" \
  | seqtk seq -l0 \
  > "${OUTPUT_DIR}/mp_codon_alignment.fasta"

iqtree \
  -s "${OUTPUT_DIR}/mp_codon_alignment.fasta" \
  -st NT \
  -m MFP \
  -alrt 1000 \
  -nt 10 \
  --prefix "${OUTPUT_DIR}/mp_codon_alignment"

