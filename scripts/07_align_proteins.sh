#!/bin/bash
# Align the protein set with Clustal Omega (takes <10 seconds)

set -euo pipefail

clustalo -i results/06_all_proteins.fasta -o results/07_aligned_proteins.fasta --outfmt=fasta --force

echo "Protein sequences aligned: $(grep -c '^>' results/07_aligned_proteins.fasta)"  # expect 26