#!/bin/bash

#  This script runs the numbered scripts in scripts/ in order

#   1. copy FASTA files and tag headers with the outlet (bash)
#   2. align the 100 DNA sequences with Clustal Omega (bash)
#   3. distances, PCoA, k-means, silhouette, representatives (R)
#   4. ORF prediction and translation (Python)
#   5. MANUAL: BLASTP, choose references and outgroup (README section 3.3), the script 05_blastp_check.sh checks the results are in place via bash etc.
#   6. combine queries, references and outgroup (bash)
#   7. align the proteins with Clustal Omega (bash)
#   8. NJ and ML trees, bootstraps, rooted tree plot (R)
#   9. final table: species per cluster and number of outlets (R)
#
#   Be sure to run from the top folder of the repository, with the conda env active (conda activate mystery-meat):
#
#   bash scripts/run.sh    >  runs from step 1. Stops at step 5 for the manual BLASTP step, unless the reference
#                             files are already in data/references/ (they are committed, so a fresh clone runs all 9 steps)
#
#   bash scripts/run.sh 6  >  starts from step 6, e.g. after redoing BLASTP
#   bash scripts/run.sh 8  >  reruns only the phylogeny


# Exit pipeline upon error or failure
set -euo pipefail

cat <<'EOF'
============================================================================================================================================
 
 _____ ______   _______   ________  _________        _____ ______       ___    ___ ________  _________  _______   ________      ___    ___
|\   _ \  _   \|\  ___ \ |\   __  \|\___   ___\     |\   _ \  _   \    |\  \  /  /|\   ____\|\___   ___\\  ___ \ |\   __  \    |\  \  /  /|
\ \  \\\__\ \  \ \   __/|\ \  \|\  \|___ \  \_|     \ \  \\\__\ \  \   \ \  \/  / | \  \___|\|___ \  \_\ \   __/|\ \  \|\  \   \ \  \/  / /
 \ \  \\|__| \  \ \  \_|/_\ \   __  \   \ \  \       \ \  \\|__| \  \   \ \    / / \ \_____  \   \ \  \ \ \  \_|/_\ \   _  _\   \ \    / /
  \ \  \    \ \  \ \  \_|\ \ \  \ \  \   \ \  \       \ \  \    \ \  \   \/   / /   \|____|\  \   \ \  \ \ \  \_|\ \ \  \\  \|   \/   / /
   \ \__\    \ \__\ \_______\ \__\ \__\   \ \__\       \ \__\    \ \__\__/   / /      ____\_\  \   \ \__\ \ \_______\ \__\\ _\ __/   / /
    \|__|     \|__|\|_______|\|__|\|__|    \|__|        \|__|     \|__|\____/ /      |\_________\   \|__|  \|_______|\|__|\|__|\____/ /
                                                                      \|____|/       \|_________|                             \|____|/
 
============================================================================================================================================
EOF

sleep 1

# Step to start from: first argument, or 1 if none given
start=${1:-1}
if [ "$start" -lt 1 ] || [ "$start" -gt 9 ]; then
  echo "Usage: bash scripts/run.sh [step 1-9]"; exit 1
fi

# Start fresh: step 1 copies files into this folder, so clear out any stale ones.
# Every other output is overwritten by the step that makes it.
if [ "$start" -eq 1 ]; then
  rm -rf results/01_sequences
fi

# Make sure the output folders exist (03_cluster_analysis.r saves plots to figures/,
# the manual BLASTP step saves tables to results/05_blast/)
mkdir -p results figures results/05_blast


# Step 01 Data prep
if [ "$start" -le 1 ]; then
  echo "[1] Copying FASTA files and tagging headers with outlet..."
  bash scripts/01_data_prep.sh
  echo
fi


# Step 02 DNA alignment
if [ "$start" -le 2 ]; then
  echo "[2] Aligning DNA sequences with Clustal Omega..."
  echo "Computing..."
  bash scripts/02_dna_alignment.sh
  echo
fi


# Step 03 Clustering in R
if [ "$start" -le 3 ]; then
  echo "[3] Distances, PCoA, k-means and silhouette analysis in R..."
  Rscript scripts/03_cluster_analysis.r
  echo
fi


# Step 04 ORF prediction in Python
if [ "$start" -le 4 ]; then
  echo "[4] Predicting ORFs and translating representatives in Python..."
  python scripts/04_orf_predict.py
  echo
fi


# Step 05 Manual BLASTP step - 05_blastp_check.sh checks that the references and outgroup are in place (exit 2 = not yet; it prints what to do and the pipeline stops cleanly)
echo "[5] Checking the manual BLASTP step (references and outgroup)..."
bash scripts/05_blastp_instructions.sh && status=0 || status=$?
if [ "$status" -eq 2 ]; then exit 0; fi # manual step still to do, instructions will be printed
if [ "$status" -ne 0 ]; then exit "$status"; fi
echo


# Step 06 Build the protein set
if [ "$start" -le 6 ]; then
  echo "[6] Combining queries, references and outgroup..."
  bash scripts/06_build_protein_set.sh
  echo
fi


# Step 07 Protein alignment
if [ "$start" -le 7 ]; then
  echo "[7] Aligning proteins with Clustal Omega..."
  bash scripts/07_align_proteins.sh
  echo
fi


# Step 08 Phylogeny in R (the 100 bootstraps take ~1 min)
if [ "$start" -le 8 ]; then
  echo "[8] Building NJ and ML trees in R..."
  Rscript scripts/08_phylogeny.r
  echo
fi


# Step 09 Final table
if [ "$start" -le 9 ]; then
  echo "[9] Final table: species per cluster and number of outlets..."
  Rscript scripts/09_summary.r
  echo
fi


# Check it has worked, print final figure locations, tell user pipeline is complete, and give run time for the pipeline

echo "Aligned proteins: $(grep -c '^>' results/07_aligned_proteins.fasta)" # expect 26
echo "Tree file: results/08_rpoB_ML_tree.nwk"
echo "Tree figure: figures/08_phylogeny.png"
echo "Final table: results/09_final_table.csv"
echo "Pipeline complete."
echo "Time elapsed: $((SECONDS / 60)) min $((SECONDS % 60)) sec"

cat <<'EOF'
===========================================================================
 ________  ________  ___       ___      ___ _______   ________
|\   ____\|\   __  \|\  \     |\  \    /  /|\  ___ \ |\   ___ \
\ \  \___|\ \  \|\  \ \  \    \ \  \  /  / | \   __/|\ \  \_|\ \
 \ \_____  \ \  \\\  \ \  \    \ \  \/  / / \ \  \_|/_\ \  \ \\ \
  \|____|\  \ \  \\\  \ \  \____\ \    / /   \ \  \_|\ \ \  \_\\ \
    ____\_\  \ \_______\ \_______\ \__/ /     \ \_______\ \_______\
   |\_________\|_______|\|_______|\|__|/       \|_______|\|_______|
   \|_________|
 
===========================================================================
EOF