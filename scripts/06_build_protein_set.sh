#!/bin/bash
set -euo pipefail

refs="data/references/references.fasta"
ecoli="data/references/ecoli_rpob.fasta"
queries="results/04_translated.fasta"

# Reference headers: ">WP_033609627.1 DNA-directed ... [Lactiplantibacillus paraplantarum]"
# becomes ">Lactiplantibacillus_paraplantarum_WP_033609627.1"
sed -E 's/^>([^ ]+) .*\[(.*)\]$/>\2_\1/; /^>/ s/ /_/g' "$refs" > results/06_references_clean.fasta

# Outgroup header
sed '1s/.*/>Escherichia_coli_RpoB_outgroup/' "$ecoli" > results/06_outgroup.fasta

# Combine the 5 queries + 20 references + 1 outgroup = 26
cat "$queries" results/06_references_clean.fasta results/06_outgroup.fasta > results/06_all_proteins.fasta

# Checks
echo "References: $(grep -c '^>' results/06_references_clean.fasta)"   # expect 20
echo "Total sequences: $(grep -c '^>' results/06_all_proteins.fasta)"  # expect 26
grep '^>' results/06_all_proteins.fasta