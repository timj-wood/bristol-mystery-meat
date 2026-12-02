#!/bin/bash
# Align the protein set with Clustal Omega (takes <10 seconds), same as in 02_dna_alignment.sh

# Exit pipeline upon error or failure
set -euo pipefail

# clustalo = Clustal Omega package, default parameters are used
clustalo -i results/06_all_proteins.fasta -o results/07_aligned_proteins.fasta --outfmt=fasta --force

# Check it has worked
echo "Protein sequences aligned: $(grep -c '^>' results/07_aligned_proteins.fasta)"  # expect 26