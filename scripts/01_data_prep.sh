#!/bin/bash

# Exit pipeline upon error or failure
set -euo pipefail

# Set input and output directories
in_dir="data/sequences_by_outlet"
out_dir="results/01_sequences"

# Remove output folder for reruns
rm -rf "$out_dir"

# Make all necessary folders 
mkdir -p ./figures
mkdir -p ./results
mkdir -p "$out_dir"

# need to copy each outlet's FASTA files and prefix the headers with outlet and sequence name
# FOR loop 

# Each loop occurs within an outlet folder, e.g. outlet_01
for outlet in outlet_0{1..8}; do
    # looping over individual FASTAs in the outlet_* folder
    for fasta in "$in_dir"/"$outlet"/*.fasta; do
        # find the start (^) which will be the header (>) and add the sequence + outlet name separated by underscores
        sed "s/^>/>${outlet}_/" "$fasta" > "$out_dir"/"${fasta##*/}" # saved to out directory 
    done
done

# concatenate all files into one, for alignment and R cluster analysis
cat "$out_dir"/*.fasta > results/01_all_sequences.fasta

# Check that it has worked correctly
# Expect 100 output for both outputs

echo "Files copied: $(ls "$out_dir" | wc -l)"
echo "Sequences combined: $(grep -c '^>' results/01_all_sequences.fasta)"