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

## 2. Software & Hardware used

### 2.1 Software overview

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
| NCBI BLASTP (web) | refseq_select_prot (Nov 2026) | manual step ([Section 3.3](#33-manual-step-blastp-and-reference-selection)) |

### 2.2 Tested on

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

### 3.3 Manual step: BLASTP and reference selection
 
If you do not wish to carry out BLASTP yourself, skip to [section 4](#4-viewing-results). The reference files are committed, so a fresh clone runs every step without this section. To do the BLASTP step yourself, remove the committed references and rerun the pipeline, which stops at step 5 and prints what to do next:
 
```bash
rm data/references/references.fasta data/references/outgroup.fasta
bash scripts/main.sh
```
 
Then carry out steps 1–4 below. To restore the committed references at any point:
 
```bash
git checkout -- data/references/
```
 
#### Step 1: Run BLASTP
 
Submit each of the five sequences in `results/04_translated.fasta` to [NCBI BLASTP](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastp) against *RefSeq Select proteins (refseq_select_prot)*, with *Exclude: uncultured/environmental sample sequences* ticked. All other parameters were left at their defaults (max 100 targets, expect threshold 0.05, word size 5, BLOSUM62, gap costs 11/1, conditional compositional adjustment, no low-complexity filter). Searches were run in November 2026; the results at that time are kept in `results/05_blast/` for reference.
 
<p float="left">
  <img src="figures/05_blastp_suite.png" width="80%"/>
</p>

***Fig 1.** BLASTP submission page: query pasted from `results/04_translated.fasta`, database set to RefSeq Select proteins, and Exclude: uncultured/environmental sample sequences ticked.*
 
#### Step 2: Resolve `MULTISPECIES` top hits
 
If the top hit for a query is a `MULTISPECIES` record (The case for seq022, seq069, and seq065 in November 2026), click its accession number, then *Identical Proteins*, and look at the *Top Organisms* panel on the right. In each case one organism held most of the records, and that was taken as the species. The results are in [section 5.6](#56-blastp-against-refseq-select).
 
<p float="left">
  <img src="figures/05_blastp_identical.png" width="80%"/>
</p>

***Fig 2.** Identical Protein Groups page for WP_180535984.1, the top hit for outlet_01_seq069. The Top Organisms panel on the right gives the species breakdown used in section 5.6.*
 
#### Step 3: Choose and download references
 
Choose four reference sequences per query and one outgroup for the whole dataset. The framework applied to every query is in [section 5.7](#57-choosing-reference-sequences) and the outgroup justification is in [section 5.8](#58-outgroup-selection). The accessions used were:
 
```
# outlet_01_seq022 (Lactiplantibacillus)
WP_033609627.1, WP_318766831.1, WP_081919915.1, WP_061776005.1
 
# outlet_02_seq077 (Staphylococcus)
YP_499096.2, WP_000918683.1, WP_095089756.1, WP_086043516.1
 
# outlet_01_seq069 (Micrococcus)
WP_184169854.1, WP_248124470.1, WP_413543980.1, WP_481737786.1
 
# outlet_02_seq065 (Brachybacterium)
WP_193116781.1, WP_096798595.1, WP_058235310.1, WP_065247378.1
 
# outlet_06_seq047 (Bifidobacterium)
WP_013582405.1, WP_214375740.1, WP_033524361.1, WP_479691714.1
 
# outgroup (E. coli K-12 MG1655 RpoB)
NP_418414.1
```
 
To fetch all 20 references in one go, paste the accessions (comma-separated, without the comment lines) into the [NCBI Protein](https://www.ncbi.nlm.nih.gov/protein/) search box, then *Send to* → *File* → Format *FASTA* → *Create File*. Save the result as `data/references/references.fasta` with the NCBI headers unchanged. Fetch `NP_418414.1` the same way and save it as `data/references/outgroup.fasta`, and script 06 will change its header to `>Escherichia_coli_RpoB_outgroup`.
 
<p float="left">
  <img src="figures/05_reference_search.png" width="80%"/>
</p>

***Fig 3.** NCBI Protein results for the 20 reference accessions, with the Send to → File → FASTA menu open.*
 
#### Step 4: Resume the pipeline
 
```bash
bash scripts/main.sh 6
```

## 4. Viewing results

The files below are key outputs within the analysis, which are mentioned in [section 5](#5-reflection-on-methods). Everything else in `results/` is intermediate to the analysis.

```
results/
├── 02_aligned_dna.fasta         # Clustal Omega alignment of the 100 DNA sequences (3,897 columns)
├── 03_cluster_by_outlet.csv     # cluster × outlet counts (k = 5)
├── 03_cluster_summary.csv       # one row per cluster: size, representative, outlets present
├── 03_representatives.fasta     # the five medoid sequences, one per cluster
├── 04_translated.fasta          # the five predicted RpoB proteins submitted to BLASTP
├── 05_blast/                    # BLASTP Descriptions and Hit Table for each query (November 2026)
├── 06_aligned_proteins.fasta    # Clustal Omega alignment of the 26 proteins
└── 08_rpoB_ML_tree.nwk          # rooted ML tree, bootstrap proportions as node labels
figures/
├── 03_pcoa_1v2_outlet.png       # PCoA axes 1 and 2, coloured by outlet
├── 03_pcoa_3v4_outlet.png       # PCoA axes 3 and 4, coloured by outlet
├── 03_silhouette.png            # mean silhouette width for k = 2 to 10
├── 03_pcoa_cluster.png          # PCoA axes 1 and 2, coloured by k-means cluster
├── 08_phylogeny.png             # rooted ML tree with bootstrap percentages
└── 09_final_table.csv           # summarises identified species to their corresponding clusters + outlets
```

## 5. Reflection on the methods used