# Bristol Bacteria Meat Mystery

***This work was undertaken as part of an assignment from the University of Bristol's MSc Bioinformatics programme (BIOLM0052)***

Analysis of a simulated food-poisoning outbreak. Bacteria were isolated from meat at eight ***fictional*** food outlets, and one unannotated protein-coding region was sequenced from each isolate (100 DNA sequences). This repository holds the code and every intermediate result needed to group the sequences, identify the protein, identify the bacteria in each group, and build a phylogenetic tree.

## 1. Repository structure

```
├── environment.yml                # Conda environment: Python, Biopython, Clustal Omega
├── data/
│   ├── sequences_by_outlet/       # The 100 FASTA files provided, one folder per outlet
│   └── references/                # 20 reference RpoB proteins and the E. coli outgroup
├── docs/
│   ├── methods_reflection.md      # Reflection on the tools, approaches and key decisions
│   └── academic_integrity.md      # AI use statement and prompts
├── scripts/
│   ├── 00_install_r_packages.r    # Install the R packages (run once)
│   ├── 02_dna_alignment.sh        # Clustal Omega alignment of the 100 DNA sequences
│   ├── 03_cluster_analysis.r      # Distances, PCoA, k-means, silhouette, representatives
│   ├── 04_orf_predict.py          # ORF prediction and translation
│   ├── 05_blastp_instructions.sh  # Instructions for the manual BLASTP step
│   ├── 06_build_protein_set.sh    # Combine queries, references and outgroup
│   ├── 07_align_proteins.sh       # Clustal Omega alignment of the 26 proteins
│   ├── 08_phylogeny.r             # NJ, ML (WAG/LG ± Γ compared by AIC), bootstraps, rooted tree
│   ├── 09_summary.r               # Summary table: species, clusters and outlets
│   └── main.sh                    # Runs the whole pipeline end to end
├── results/                       # Output of every step, prefixed with the step number
│   └── 05_blast/                  # BLASTP Descriptions and Hit Table downloads (Nov 2026)
└── figures/                       # # PCoA and silhouette plots (03_), BLASTP screenshots (05_), phylogeny (08_)
```

## 2. Software & hardware used

### 2.1 Software overview

| Software | Version used | Used for |
|---|---|---|
| bash | macOS & Linux defaults | scripts 01, 02, 05, 06, 07, `main.sh` |
| Clustal Omega | 1.2.4 | scripts 02 and 07 (conda env) |
| R | 4.4.1 | scripts 03, 08 and 09 |
| ape (R) | 5.8.1 | DNA distances, translation check, NJ tree, rooting, tree plotting |
| phangorn (R) | 2.12.1 | protein distances, ML trees, model comparison, bootstraps |
| Treesurgeon (R) | 0.1.0 | loads ape and phangorn; `clade_support()` |
| Cluster (R) | 2.1.8.2 | silhouette widths, medoids |
| ggplot2 (R) | 4.0.2 | PCoA plots |
| Python | 3.12.16 | script 04 (conda env) |
| Biopython (Python) | 1.88 | FASTA parsing, translation (conda env) |
| NCBI BLASTP (web) | refseq_select_prot (Nov 2026) | manual step ([Section 3.3](#33-manual-step-blastp-and-reference-selection)) |

### 2.2 OS and hardware compatibility

- macOS 26.5.1, MacBook Air (M4, 16 GB RAM)
  - Time elapsed: 2 min 55 sec
- Linux Mint 22.3, Lenovo ThinkPad T14 (i5-1135G7, 16 GB RAM)
  - Time elapsed: 5 min 6 sec
- Windows: untested

### 2.3 Parameters used

| Tool or function | Parameters |
|---|---|
| bash `sed` | outlet name prefixed to each FASTA header |
| Clustal Omega (DNA and protein alignments) | defaults; `--outfmt=fasta --force` |
| `dist.dna()` | `model = "JC69"`, `pairwise.deletion = TRUE` |
| `cmdscale()` | `k = 10`, `eig = TRUE` |
| `kmeans()` | `centers` 2 to 10 tested, 5 chosen; `nstart = 25`; `set.seed(123)` |
| `silhouette()` | Euclidean distances on the ten PCoA axes |
| `hclust()`, `cutree()` | `method = "average"`, `k = 5` |
| `medoids()` | Euclidean distances on the ten PCoA axes |
| `trans()` | `code = 1`, each member read in its medoid's frame |
| Biopython `translate()` | six frames; `table = 11`; longest stop-free stretch; first codon ATG, GTG or TTG read as Met |
| NCBI BLASTP (web) | database `refseq_select`; uncultured/environmental sequences excluded; max target sequences 100; expect threshold 0.05; word size 5; BLOSUM62; gap costs 11/1; conditional compositional adjustment; no low-complexity filter; November 2026 |
| `dist.ml()`, `nj()` | `model = "LG"`, starting tree |
| `pml()`, `optim.pml()` | WAG, LG, WAG+Γ, LG+Γ compared by AIC; `k = 4` and `optGamma = TRUE` for +Γ; `rearrangement = "NNI"` |
| `bootstrap.pml()` | `bs = 100`, `optNni = TRUE`, `mc.cores = 2`; `RNGkind("L'Ecuyer-CMRG")`, `set.seed(1)` |
| `root()` | `outgroup = "Escherichia_coli_RpoB_outgroup"`, `resolve.root = TRUE` |

## 3. Running the analysis

### 3.1 Setup

In terminal:

```bash
git clone https://github.com/timj-wood/bristol-mystery-meat.git
cd bristol-mystery-meat
```

>[!IMPORTANT]
> Ensure that the scripts in the clone are executable:
>```bash
>chmod 755 scripts/*
>```

The conda environment provides Python, Biopython and Clustal Omega:

```bash
conda env create -f environment.yml
conda activate mystery-meat
```

Install the R packages (safe to rerun):

```bash
Rscript scripts/00_install_r_packages.r
```

> [!NOTE]
> **Linux (Debian/Ubuntu/Mint) users:** R packages are compiled from source, which needs compilers and libuv. Install these first:
> ```bash
> sudo apt install r-base-dev libuv1-dev
> ```
> The first run builds around 80 packages, so it takes a while.

### 3.2 Running the pipeline

All steps run from the repository root through `scripts/main.sh`, which calls the numbered scripts in order:

```bash
bash scripts/main.sh
```

If you wish to start the pipeline from a certain step, this can be specified: 

```bash
bash scripts/main.sh 6   # start from step 6 (after redoing the BLASTP step)
bash scripts/main.sh 8   # rerun only the phylogeny and summary
```

| Step | Script | Description |
|---|---|---|
| 1 | `01_data_prep.sh` | Copies the 100 FASTA files into one folder, tags each header with its outlet and combines them into one file |
| 2 | `02_dna_alignment.sh`| Clustal Omega alignment of the 100 DNA sequences |
| 3 | `03_cluster_analysis.r` | JC69 distances, PCoA, k-means and silhouette analysis; picks one medoid per cluster as its representative; cross-checks the clusters and the representatives |
| 4 | `04_orf_predict.py` | Finds the longest ORF in each representative and translates it (Biopython) |
| 5 | `05_blastp_instructions.sh` | Prints instructions for the web BLASTP search and reference selection; committed results are used if present |
| 6 | `06_build_protein_set.sh` | Cleans the reference headers and joins queries, references and outgroup into one file of 26 proteins |
| 7 | `07_align_proteins.sh` | Clustal Omega alignment of the 26 proteins |
| 8 | `08_phylogeny.r` | NJ starting tree; WAG and LG, each with and without +Γ, compared by AIC; ML tree under LG+Γ with 100 bootstraps (two cores), rooted on *E. coli* and plotted |
| 9 | `09_summary.r` | Final table of species per cluster and the outlets each is found in; outlet sampling table |
 

>[!TIP]
>The BLASTP results and reference files are committed, so a fresh clone runs every step without the [manual BLASTP step](#33-manual-step-blastp-and-reference-selection). 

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
Time elapsed: 2 min 55 sec
```

Scripts can also be run individually:

```bash
bash scripts/01_data_prep.sh
python scripts/04_orf_predict.py
Rscript scripts/03_cluster_analysis.r
```

### 3.3 Manual step: BLASTP and reference selection
 
All reference files used are committed, so a fresh clone runs every step without this section. If you want to skip this manual step, run `main.sh` normally and head to [section 4](#4-viewing-results). To do the BLASTP step yourself, remove the committed references and rerun the pipeline, which stops at step 5 and prints what to do next:
 
```bash
rm data/references/references.fasta data/references/outgroup.fasta
bash scripts/main.sh
```
 
Then carry out steps 1–5 below. To restore the committed references at any point:
 
```bash
git checkout -- data/references/
```
 
#### Step 1: Run BLASTP
 
Submit the five sequences in `results/04_translated.fasta` to [NCBI BLASTP](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastp) against *RefSeq Select proteins (refseq_select_prot)*, with *Exclude: uncultured/environmental sample sequences* ticked. All other parameters were left at their defaults (max 100 targets, expect threshold 0.05, word size 5, BLOSUM62, gap costs 11/1, conditional compositional adjustment, no low-complexity filter). Searches were run in November 2026; the results at that time are kept in `results/05_blast/` for reference.
 
  <p align="center">
    <img src="figures/05_blastp_suite.png" width="80%"/>
  </p>

***Fig 1.** BLASTP submission page: query pasted from `results/04_translated.fasta`, database set to RefSeq Select proteins, and Exclude: uncultured/environmental sample sequences ticked.*
 
#### Step 2: Identify suitable references

Once BLASTP has finished, choose **four references** per query. Switch between queries with the drop-down next to *Results for*. Using the *Scientific Name*, *Per. Ident* and *Accession* columns of the Descriptions table, pick:

1. the top hit, even if it is a `MULTISPECIES` record,
2. the next closest species match in the same genus (the highest-identity named, single-species record), and
3. the closest species match from each of the first two other genera that have one.

A `MULTISPECIES` top hit has no species name of its own, so name it using [step 3](#step-3-resolve-multispecies-top-hits). The one exception to this framework was seq047 ([methods reflection](docs/methods_reflection.md#reference-and-outgroup-selection)).

  <p align="center">
    <img src="figures/05_blastp_queries.png" width="80%"/>
  </p>

***Fig 2.** BLASTP results for outlet_02_seq077. The* Results for *drop-down switches between the five queries; the Descriptions table gives the species, percent identity and accession for each hit. Here* S. aureus *NCTC 8325 (YP_499096.2) is the top hit and* S. argenteus *(WP_000918683.1) the next closest species match in the same genus.*

#### Step 3: Resolve `MULTISPECIES` top hits
 
If the top hit for a query is a `MULTISPECIES` record (the case for seq022, seq069, and seq065 in November 2026), click its accession number, then *Identical Proteins*, and look at the *Top Organisms* panel on the right. In each case one organism held most of the records. That species was used both to identify the query ([methods reflection](docs/methods_reflection.md#identifying-the-protein-and-corresponding-species)) and to label the `MULTISPECIES` reference on the tree, where it is marked with an asterisk (Fig 3 of the methods reflection).
 
  <p align="center">
    <img src="figures/05_blastp_identical.png" width="80%"/>
  </p>

***Fig 3.** Identical Protein Groups page for WP_180535984.1, the top hit for outlet_01_seq069. The Top Organisms panel on the right gives the species breakdown explained in the [methods reflection](docs/methods_reflection.md#identifying-the-protein-and-corresponding-species).*
 
#### Step 4: Choose and download references
 
Download the 20 references chosen in Step 2 and the outgroup. The framework applied to every query and the outgroup justification are in the [methods reflection](docs/methods_reflection.md#reference-and-outgroup-selection). The accessions used were:
 
```
# Reference sequence accessions (20)
WP_033609627.1, WP_003641246.1, WP_081919915.1, WP_061776005.1, YP_499096.2, WP_000918683.1, WP_095089756.1, WP_086043516.1, WP_184169854.1, WP_180535984.1, WP_413543980.1, WP_481737786.1, WP_193116781.1, WP_096163301.1, WP_058235310.1, WP_065247378.1, WP_013582405.1, WP_214375740.1, WP_033524361.1, WP_479691714.1
 
# Outgroup sequence (E. coli) accession
NP_418414.1
```
 
To fetch all 20 references in one go, paste the accessions (comma-separated, without the comment lines) into the [NCBI Protein](https://www.ncbi.nlm.nih.gov/protein/) search box, then *Send to* > *File* > Format *FASTA* > *Create File*. Save the result as `data/references/references.fasta` with the NCBI headers unchanged. Fetch `NP_418414.1` the same way and save it as `data/references/outgroup.fasta`, and script 06 will change its header to `>Escherichia_coli_RpoB_outgroup`.
 
  <p align="center">
    <img src="figures/05_reference_search.png" width="80%"/>
  </p>

***Fig 4.** NCBI Protein results for the 20 reference accessions, with the Send to > File > FASTA menu open.*
 
#### Step 5: Resume the pipeline
 
```bash
bash scripts/main.sh 6
```

## 4. Viewing results

The files below are key outputs within the analysis, which are mentioned in the [methods reflection](docs/methods_reflection.md). Everything else in `results/` is intermediate to the analysis.

```
results/
├── 02_aligned_dna.fasta         # Clustal Omega alignment of the 100 DNA sequences (3,897 columns)
├── 03_cluster_by_outlet.csv     # Cluster x outlet counts (k = 5)
├── 03_cluster_summary.csv       # One row per cluster: representative, size, length, shorter members, max distance, amino-acid differences
├── 03_representatives.fasta     # The five medoid sequences, one per cluster
├── 04_translated.fasta          # The five predicted RpoB proteins submitted to BLASTP
├── 05_blast/                    # BLASTP Descriptions and Hit Table for each query (November 2026)
├── 07_aligned_proteins.fasta    # Clustal Omega alignment of the 26 proteins
├── 08_model_comparison.csv      # AIC for WAG, LG, WAG+Γ and LG+Γ
├── 08_rpoB_ML_tree.nwk          # Rooted ML tree, bootstrap proportions as node labels
├── 09_final_table.csv           # Summarises identified species to their corresponding clusters + outlets
└── 09_outlet_sampling.csv       # Outlet sampling table
figures/
├── 03_pcoa_1v2_outlet.png       # PCoA axes 1 and 2, coloured by outlet
├── 03_pcoa_3v4_outlet.png       # PCoA axes 3 and 4, coloured by outlet
├── 03_silhouette.png            # Mean silhouette width for k = 2 to 10
├── 03_pcoa_cluster.png          # PCoA axes 1 and 2, coloured by k-means cluster
├── 03_pcoa_3v4_cluster.png      # PCoA axes 3 and 4, coloured by k-means cluster
└── 08_phylogeny.png             # Rooted ML tree with bootstrap percentages
```
Figures 1 and 2 of the report are the axes 1–2 and axes 3–4 panels above, combined, and manually cropped with A/B labels added. Figure 3 is `08_phylogeny.png` and Figure A1 is `03_silhouette.png` with its title cropped.

## 5. Reflection on the methods used

The full reflection, with figures and references, is in [`docs/methods_reflection.md`](docs/methods_reflection.md). In summary:

- **Local run:** the pipeline takes 3–5 minutes on a laptop, so a HPC login is not required to reproduce it.
- **Alignment first:** the sequences differ in length and `dist.dna()` compares by position.
- **JC69 rather than raw distances:** the most distant pair differs at 48% of sites, so multiple substitutions must be corrected for.
- **k-means on ten PCoA axes:** axes 3 and 4 split the largest group, so two axes were not enough.
- **k = 5:** highest mean silhouette width (0.81), confirmed by hierarchical clustering of the JC69 distances.
- **Medoid as representative:** checked to be full length and to encode the same protein as its whole cluster.
- **Longest stop-free stretch rather than an ATG search:** all five genes start with GTG or TTG.
- **BLASTP against RefSeq Select:** proteins change more slowly than DNA, and the database is less redundant.
- **MULTISPECIES top hits:** named from the majority species of their Identical Protein Group.
- **References and outgroup:** top hit, next closest species in the genus and two other genera per query; *E. coli* lies outside both ingroup phyla.
- **Protein tree under LG+Γ:** third codon positions are saturated across phyla, and LG+Γ had the lowest AIC of the four models.

## 6. AI Use 

AI was used during the course of this assignment, adhering to the University of Bristol's generative AI category 3. All prompts used can be found in [`docs/academic_integrity.md`](docs/academic_integrity.md).