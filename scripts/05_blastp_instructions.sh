#!/bin/bash
#
# 05_blastp_check.sh - this script essentially acts as the "gate" for the manual BLASTP step (README section 3.3)
#
# Step 5 is carried out manually on the NCBI website, so this script only checks that its inputs exist and its outputs are in place before the pipeline carries on to step 6.
# Exit code 0 = references and outgroup present, 2 = not yet (instructions printed).
# If this is not run through main.sh, be sure to run through the repository root: bash scripts/05_blastp_check.sh

queries="results/04_translated.fasta"
refs="data/references/references.fasta"
outgroup="data/references/outgroup.fasta"
blast_dir="results/05_blast"

mkdir -p "$blast_dir"

if [ ! -f "$queries" ]; then
  echo "$queries not found - run steps 1 to 4 first"; exit 1
fi
n_queries=$(grep -c '^>' "$queries")
echo "Proteins for BLASTP: $n_queries"  # expect 5

# Not done yet: say what to do and stop the pipeline cleanly
if [ ! -f "$refs" ] || [ ! -f "$outgroup" ]; then
  echo "Steps 1-4 complete. Step 5 is manual (see README section 3.3):"
  echo "  - BLASTP each sequence in $queries (refseq_select_prot)"
  echo "  - Save the Descriptions and Hit Table for each query to $blast_dir/"
  echo "  - Save 4 references per query to $refs"
  echo "     - For MULTISPECIES top hits, consult the accession's Identical Protein Groups (IPG) page"
  echo "     - Identify the most common taxonomic group, use the top accession"
  echo "  - Save the outgroup to $outgroup"
  echo "  - Then run: bash scripts/run.sh 6"
  exit 2
fi

# Done: check the counts - 4 references per query, 1 outgroup, 2 BLAST tables per query
n_refs=$(grep -c '^>' "$refs")
n_outgroup=$(grep -c '^>' "$outgroup")
n_tables=$(ls "$blast_dir"/*.csv 2>/dev/null | wc -l | tr -d ' ')

echo "Queries: $n_queries  References: $n_refs  Outgroup: $n_outgroup  BLAST tables: $n_tables"  # expect 5, 20, 1, 10
