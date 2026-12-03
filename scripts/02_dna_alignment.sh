#!/bin/bash
# Align the 100 tagged DNA sequences with Clustal Omega, one of the longer steps of main.sh pipeline (~40 seconds on Macbook Air M4, 16 GB RAM)

# Exit pipeline upon error or failure
set -euo pipefail

# clustalo = Clustal Omega package, default parameters are used
clustalo -i results/01_all_sequences.fasta -o results/02_aligned_dna.fasta --outfmt=fasta --force

# Check it has worked
echo "Sequences aligned: $(grep -c '^>' results/02_aligned_dna.fasta)"  # expect 100