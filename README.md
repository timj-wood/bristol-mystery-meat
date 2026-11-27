# Bristol Bacteria Mystery Meat 

**Assignment for the MSc Bioinformatics programme at the University of Bristol**

This is an analysis of a food poisoning outbreak in Bristol. Bacteria were isolated from eight fictional food outlets, where one unannotated protein coding sequence was isolated from each isolate (100 DNA sequences). The repository contains the code, sequence data, and all intermediate results required to group the sequences, identify the protein, identidy the bacterial strain in each group, and produce a phylogenetic tree. 

>[!NOTE]
All scripts have been designed to run from the repository root, so please operate from there.

## OS & Hardware compatibility

- MacOS (26.5.1), verified on Macbook Air (M2), 16gb RAM
  - Time elapsed: 2 min 12 sec
- Linux Mint (22.3), verified on Lenovo Thinkpad T14 i5 1135G7, 16 gb RAM
  - Time elapsed: VERIFY
- Windows, untested

## Prerequisites

Clone into the repo:

```bash
git clone https://github.com/timj-wood/bristol-mystery-meat.git
cd bristol-mystery-meat
```

>[!Important]
Ensure all scripts are executable 

```bash
chmod 755 scripts/*
```

Produce and activate the conda environment:

```bash
conda env create -f environment.yml
conda activate mystery-meat
```

Ensure R packages are installed: 

```R
install.packages(c("cluster", "ggplot2", "remotes")) 
remotes::install_github("evo-palaeo/treesurgeon") # requires GitHub login
```

## Running it

The entire pipeline is executable via `main.sh`. For example: 

Example script run:

```
bash scripts/main.sh

==================================================================================================
 
    ___    _   _____    ____  _______ _________    ____  ________  ________    _____   ________
   /   |  / | / /   |  / /\ \/ / ___//  _/ ___/   / __ \/  _/ __ \/ ____/ /   /  _/ | / / ____/
  / /| | /  |/ / /| | / /  \  /\__ \ / / \__ \   / /_/ // // /_/ / __/ / /    / //  |/ / __/   
 / ___ |/ /|  / ___ |/ /___/ /___/ // / ___/ /  / ____// // ____/ /___/ /____/ // /|  / /___   
/_/  |_/_/ |_/_/  |_/_____/_//____/___//____/  /_/   /___/_/   /_____/_____/___/_/ |_/_____/   
                                                                                                
==================================================================================================
[1] Copying FASTA files and tagging headers with outlet...
Files copied:      100
Sequences combined: 100

[2] Aligning DNA sequences with Clustal Omega...
Loading...

...

[9] Final table: species per cluster and number of outlets...

Aligned proteins: 26
Tree file: results/08_rpoB_ML_tree.nwk
Tree figure: figures/08_phylogeny.png
Final table: results/09_final_table.csv

Pipeline complete.
Time elapsed: 2 min 19 sec
=====================================================

   __________  __  _______  __    __________________
  / ____/ __ \/  |/  / __ \/ /   / ____/_  __/ ____/
 / /   / / / / /|_/ / /_/ / /   / __/   / / / __/   
/ /___/ /_/ / /  / / ____/ /___/ /___  / / / /___   
\____/\____/_/  /_/_/   /_____/_____/ /_/ /_____/   

=====================================================
```

If you wish to start at a certain step, it can be specified. For example:

```bash
bash scripts/main.sh 8 # starts from phylogeny step (step 8)
```

Scripts can also be individually through terminal or a code environment (e.g., VScode / RStudio). 

For bash scripts:

```bash
bash scripts/01_data_prep.sh 

Files copied:      100
Sequences combined: 100
```

For Python / R scripts:

```bash
Python scripts/04_orf_predict.py

Rscript scripts/03_cluster_analysis.r
```



