#!/bin/bash
set -euo pipefail

refs="data/references/references.fasta"
ecoli="data/references/outgroup.fasta"
queries="results/04_translated.fasta"

# Reference headers: ">WP_033609627.1 DNA-directed ... [Lactiplantibacillus paraplantarum]"
# becomes ">Lactiplantibacillus_paraplantarum_WP_033609627.1"
#
# MULTISPECIES records only carry a genus in the brackets, e.g.
# ">WP_003641246.1 MULTISPECIES: DNA-directed ... [Lactiplantibacillus]", so the second sed gives the
# three MULTISPECIES top hits the majority species of their Identical Protein Group
# (README section 3.3; tables in results/05_blast/*_ipg.csv). It does nothing if they are absent.
sed -E 's/^>([^ ]+) .*\[(.*)\]$/>\2_\1/; /^>/ s/ /_/g' "$refs" \
  | sed -e 's/^>Lactiplantibacillus_WP_003641246\.1$/>Lactiplantibacillus_plantarum_WP_003641246.1/' \
        -e 's/^>Micrococcus_WP_180535984\.1$/>Micrococcus_luteus_WP_180535984.1/' \
        -e 's/^>Brachybacterium_WP_096163301\.1$/>Brachybacterium_alimentarium_WP_096163301.1/' \
  > results/06_references_clean.fasta

# Outgroup header
sed '1s/.*/>Escherichia_coli_RpoB_outgroup/' "$ecoli" > results/06_outgroup.fasta

# Combine the 5 queries + 20 references + 1 outgroup = 26
cat "$queries" results/06_references_clean.fasta results/06_outgroup.fasta > results/06_all_proteins.fasta

# Checks
echo "References: $(grep -c '^>' results/06_references_clean.fasta)"   # expect 20
echo "Total sequences: $(grep -c '^>' results/06_all_proteins.fasta)"  # expect 26