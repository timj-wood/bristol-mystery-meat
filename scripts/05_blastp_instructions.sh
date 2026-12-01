#!/bin/bash
#
# 05_blastp_instructions.sh - this script essentially acts as the "gate" for the manual BLASTP step (README section 3.3)
#
# Step 5 is carried out manually on the NCBI website, so this script only checks that its inputs exist and its outputs are in place before the pipeline carries on to step 6.
# Exit codes:
#   0 = references and outgroup present, the pipeline can continue
#   1 = step 4 output missing (run steps 1-4 first)
#   2 = step 5 not done yet (instructions printed)
# If this is not run through main.sh, be sure to run through the repository root: bash scripts/05_blastp_instructions.sh

# Paths
queries="results/04_translated.fasta"
refs="data/references/references.fasta"
outgroup="data/references/outgroup.fasta"
blast_dir="results/05_blast"

# Make the BLAST folder to save CSVs, if user wishes to restart
mkdir -p "$blast_dir"

# Check what the input from step 4 is first
if [ ! -f "$queries" ]; then
  echo "$queries not found - run steps 1 to 4 first"; exit 1
fi

# Count sequences by counting FASTA header lines (lines starting with '>')
n_queries=$(grep -c '^>' "$queries")
echo "Proteins for BLASTP: $n_queries"  # expect 5

# If references are not present, print instructions and stop the pipeline (main.sh)
# Exit code 2 because otherwise the main.sh script would interpret the absence of references as an erorr
if [ ! -f "$refs" ] || [ ! -f "$outgroup" ]; then
  echo "Steps 1-4 complete. Step 5 is manual (see README section 3.3):"
  echo "  - BLASTP each sequence in $queries (refseq_select_prot)"
  echo "  - Save the Descriptions and Hit Table for each query to $blast_dir/"
  echo "  - Save 4 references per query to $refs"
  echo "     - For MULTISPECIES top hits, consult the accession's Identical Protein Groups (IPG) page"
  echo "     - Identify the most common taxonomic group, use the top accession"
  echo "  - Save the outgroup to $outgroup"
  echo "  - Then run: bash scripts/main.sh 6"
  exit 2
fi

# Once done, check the counts - requires 4 references per query and 1 outgroup, BLASTP tables are optional 
n_refs=$(grep -c '^>' "$refs")
n_outgroup=$(grep -c '^>' "$outgroup")
n_tables=$(ls "$blast_dir"/*.csv 2>/dev/null | wc -l | tr -d ' ')

echo "Queries: $n_queries  References: $n_refs  Outgroup: $n_outgroup  BLAST tables: $n_tables"  # expect 5, 20, 1, 10

exit 0  # step 5 complete, OK to continue to step 6