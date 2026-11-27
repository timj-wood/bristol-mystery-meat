# Bristol Bacteria Meat Mystery

**MSc Bioinformatics, BIOLM0052 – University of Bristol**

Analysis of a simulated food-poisoning outbreak. Bacteria were isolated from meat at eight ***fictional*** food outlets, and one unannotated protein-coding region was sequenced from each isolate (100 DNA sequences). This repository holds the code and every intermediate result needed to group the sequences, identify the protein, identify the bacteria in each group, and build a phylogeny. The scripts run in numbered order from the repository root ([section 3](#3-running-the-analysis)).

## 1. Repository structure

```
├── environment.yml                # conda environment: Python, Biopython, Clustal Omega
├── data/
│   ├── sequences_by_outlet/       # the 100 FASTA files provided, one folder per outlet
│   └── references/                # 20 reference RpoB proteins and the E. coli outgroup
├── scripts/
│   ├── 01_data_prep.sh            # copy FASTA files, add outlet names to headers
│   ├── 02_align_dna.sh            # Clustal Omega alignment of the 100 DNA sequences
│   ├── 03_cluster_analysis.r      # distances, PCoA, k-means, silhouette, representatives
│   ├── 04_orf_predict.py          # ORF prediction and translation
│   ├── 05_blastp_instructions.sh  # instructions for the manual BLASTP step
│   ├── 06_build_protein_set.sh    # combine queries, references and outgroup
│   ├── 07_align_proteins.sh       # Clustal Omega alignment of the 26 proteins
│   ├── 08_phylogeny.r             # NJ, ML (WAG vs LG by AIC), bootstraps, rooted tree
│   ├── 09_summary.r               # summary table: species, clusters and outlets
│   └── main.sh                    # runs the whole pipeline end to end
├── results/                       # output of every step, prefixed with the step number
│   └── 05_blast/                  # BLASTP Descriptions and Hit Table downloads (Nov 2026)
└── figures/                       # PCoA and silhouette plots (03_), phylogeny (08_)
```

## 2. Software used

| Software | Version used | Used for |
|---|---|---|
| bash | macOS defaults | scripts 01, 02, 05, 06, 07, `main.sh` |
| Clustal Omega | 1.2.4 | scripts 02 and 07 (in conda environment) |
| R | 4.4.1 | scripts 03, 08 and 09 |
| Treesurgeon (R) | 0.1.0 | distances, trees, `root()`, `clade_support()` |
| Cluster (R) | 2.1.8.2 | silhouette widths, medoids |
| ggplot2 (R) | 4.0.2 | PCoA plots |
| Python (conda env `mystery-meat`) | 3.12.16 | script 04 |
| Biopython (Py) | 1.88 | FASTA parsing, translation |
| NCBI BLASTP (web) | refseq_select_prot (Nov 2026) | manual step (script 05) |

Tested on:

- macOS 26.5.1, MacBook Air (M2, 16 GB RAM): 2 min 12 sec
- Linux Mint 22.3, Lenovo ThinkPad T14 (i5-1135G7, 16 GB RAM)
- Windows: untested

## 3. Running the analysis

>[!IMPORTANT]
> Scripts are designed to be run from the repository root, so please do so

### 3.1 Setup

In terminal:

```bash
git clone https://github.com/timj-wood/bristol-mystery-meat.git
cd bristol-mystery-meat
```

The conda environment provides Python, Biopython and Clustal Omega:

```bash
conda env create -f environment.yml
conda activate mystery-meat
```

In the R console or RStudio:

```r
install.packages(c("cluster", "ggplot2", "remotes"))
remotes::install_github("evo-palaeo/treesurgeon") # also installs ape, phangorn, phytools; requires GitHub login
```

>[!NOTE]
> Ensure that the scripts in the clone are executable:

```bash
chmod 755 scripts/*  
```

### 3.2 Running the pipeline

All steps run from the repository root through `scripts/main.sh`, which calls the numbered scripts in order:

```bash
bash scripts/main.sh     # all steps
bash scripts/main.sh 6   # start from step 6 (after redoing the BLASTP step)
bash scripts/main.sh 8   # rerun only the phylogeny and summary
```

| Script | Step | Description |
|---|---|---|
| `01_data_prep.sh` | Data prep | Copies the 100 FASTA files into one folder, tags each header with its outlet and combines them into one file |
| `02_align_dna.sh` | DNA alignment | Clustal Omega alignment of the 100 DNA sequences |
| `03_cluster_analysis.r` | Clustering | JC69 distances, PCoA, k-means and silhouette analysis; picks one medoid per cluster as its representative |
| `04_orf_predict.py` | ORF prediction | Finds the longest ORF in each representative and translates it (Biopython) |
| `05_blastp_instructions.sh` | BLASTP (manual) | Prints instructions for the web BLASTP search and reference selection; committed results are used if present |
| `06_build_protein_set.sh` | Protein set | Cleans the reference headers and joins queries, references and outgroup into one file of 26 proteins |
| `07_align_proteins.sh` | Protein alignment | Clustal Omega alignment of the 26 proteins |
| `08_phylogeny.r` | Tree building | NJ starting tree, ML with WAG vs LG chosen by AIC, 100 bootstraps, rooted on *E. coli* and plotted |
| `09_summary.r` | Summary | Final table of species per cluster and the outlets each is found in |
 
The BLASTP results and reference files are committed, so a fresh clone runs every step without the manual BLASTP step.


The BLASTP results and reference files are committed, so a fresh clone runs every step without the manual BLASTP step.

The final lines of a full run should read:

```
Aligned proteins: 26
Tree file: results/08_rpoB_ML_tree.nwk
Tree figure: figures/08_phylogeny.png
Final table: results/09_final_table.csv
=====================================================

   __________  __  _______  __    __________________
  / ____/ __ \/  |/  / __ \/ /   / ____/_  __/ ____/
 / /   / / / / /|_/ / /_/ / /   / __/   / / / __/   
/ /___/ /_/ / /  / / ____/ /___/ /___  / / / /___   
\____/\____/_/  /_/_/   /_____/_____/ /_/ /_____/   

=====================================================
Time elapsed: X min X sec

```

Scripts can also be run individually:

```bash
bash scripts/01_data_prep.sh
python scripts/04_orf_predict.py
Rscript scripts/03_cluster_analysis.r
```

### 3.3 Manual BLASTP 