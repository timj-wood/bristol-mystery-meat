# Bristol Bacteria Meat Mystery

***This work was undertaken as part of an assignment from the University of Bristol's MSc Bioinformatics programme (BIOLM0052)***

Analysis of a simulated food-poisoning outbreak. Bacteria were isolated from meat at eight ***fictional*** food outlets, and one unannotated protein-coding region was sequenced from each isolate (100 DNA sequences). This repository holds the code and every intermediate result needed to group the sequences, identify the protein, identify the bacteria in each group, and build a phylogenetic tree.

## Table of Contents
- [1. Repository structure](#1-repository-structure)
- [2. Software and hardware used](#2-software--hardware-used)
  - [2.1 Software overview](#21-software-overview)
  - [2.2 OS and hardware compatibility](#22-os-and-hardware-compatibility)
  - [2.3 Parameters used](#23-parameters-used)
- [3. Running the analysis](#3-running-the-analysis)
  - [3.1 Setup](#31-setup)
  - [3.2 Running the pipeline](#32-running-the-pipeline)
  - [3.3 Manual step: BLASTP and reference selection](#33-manual-step-blastp-and-reference-selection)
    - [Step 1: Run BLASTP](#step-1-run-blastp)
    - [Step 2: Identifying suitable references](#step-2-identify-suitable-references)
    - [Step 3: Resolving MULTISPECIES top hit](#step-3-resolve-multispecies-top-hits)
    - [Step 4: Choosing and downloading references](#step-4-choose-and-download-references)
    - [Step 5: Resuming pipeline](#step-5-resume-the-pipeline)
- [4. Viewing results](#4-viewing-results)
- [5. Reflection on methods used](#5-reflection-on-the-methods-used)
  - [5.1 Running everything locally](#51-running-everything-locally)
  - [5.2 Sequence clustering](#52-sequence-clustering)
  - [5.3 Identifying the protein and corresponding species](#53-identifying-the-protein-and-corresponding-species)
  - [5.4 Reference and outgroup selection](#54-reference-and-outgroup-selection)
  - [5.5 Building the phylogenetic tree](#55-building-the-phylogenetic-tree)
- [References](#references)
- [AI Use](#ai-use)

---

## 1. Repository structure

```
├── environment.yml                # Conda environment: Python, Biopython, Clustal Omega
├── data/
│   ├── sequences_by_outlet/       # The 100 FASTA files provided, one folder per outlet
│   └── references/                # 20 reference RpoB proteins and the E. coli outgroup
├── scripts/
│   ├── 01_data_prep.sh            # Copy FASTA files, add outlet names to headers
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
└── figures/                       # PCoA and silhouette plots (03_), phylogeny (08_)
```

## 2. Software & hardware used

### 2.1 Software overview

| Software | Version used | Used for |
|---|---|---|
| bash | macOS & Linux defaults | scripts 01, 02, 05, 06, 07, `main.sh` |
| Clustal Omega | 1.2.4 | scripts 02 and 07 (conda env) |
| R | 4.4.1 | scripts 03, 08 and 09 |
| Treesurgeon (R) | 0.1.0 | distances, trees, `root()`, `clade_support()` |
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
2. the named species in the same genus with the highest identity, and
3. the best named hit from each of the first two other genera that have a named-species hit.

A `MULTISPECIES` top hit has no species name of its own, so name it using [step 3](#step-3-resolve-multispecies-top-hits). The one exception to this framework was seq047 ([section 5.4](#54-reference-and-outgroup-selection)).

  <p align="center">
    <img src="figures/05_blastp_queries.png" width="80%"/>
  </p>

***Fig 2.** BLASTP results for outlet_02_seq077. The* Results for *drop-down switches between the five queries; the Descriptions table gives the species, percent identity and accession for each hit. Here* S. aureus *NCTC 8325 (YP_499096.2) is the top hit and* S. argenteus *(WP_000918683.1) the next named species in the same genus.*

#### Step 3: Resolve `MULTISPECIES` top hits
 
If the top hit for a query is a `MULTISPECIES` record (the case for seq022, seq069, and seq065 in November 2026), click its accession number, then *Identical Proteins*, and look at the *Top Organisms* panel on the right. In each case one organism held most of the records. That species was used both to identify the query ([section 5.3](#53-identifying-the-protein-and-corresponding-species)) and to label the `MULTISPECIES` reference on the tree, where it is marked with an asterisk (Fig 7).
 
  <p align="center">
    <img src="figures/05_blastp_identical.png" width="80%"/>
  </p>

***Fig 3.** Identical Protein Groups page for WP_180535984.1, the top hit for outlet_01_seq069. The Top Organisms panel on the right gives the species breakdown explained in [section 5.3](#53-identifying-the-protein-and-corresponding-species).*
 
#### Step 4: Choose and download references
 
Download the 20 references chosen in Step 2 and the outgroup. The framework applied to every query and the outgroup justification are in [section 5.4](#54-reference-and-outgroup-selection). The accessions used were:
 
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

The files below are key outputs within the analysis, which are mentioned in [section 5](#5-reflection-on-the-methods-used). Everything else in `results/` is intermediate to the analysis.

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

## 5. Reflection on the methods used

### 5.1 Running everything locally 

Earlier versions of this pipeline ran the alignments on the University of Bristol's [BluePebble HPC cluster](http://www.bristol.ac.uk/acrc/). However, run locally, the full pipeline takes ~3-5 minutes on a laptop. Running it locally means that anyone reproducing the work does not need an HPC login or a second software environment, and avoids the effort of queue and file upload, making this pipeline more autonomous.

### 5.2 Sequence clustering

DNA sequences, from the outlet samples, were aligned with Clustal Omega on default settings ([Sievers _et al._, 2011](https://doi.org/10.1038/msb.2011.75)). This step was required because `dist.dna()` compares sequences by position, and the reads all vary in length. The JC69 model was used, as opposed to raw p-distances, because the most distant pair differed at 48% of sites ([Jukes and Cantor, 1969](https://doi.org/10.1016/B978-1-4832-3211-9.50009-7)). This means that multiple substitutions at a single site must be considered; JC69 corrected 0.48 to ~0.77, so raw distances compress the deeper splits. Pairwise deletion was also carried out to keep the sites shared between a pair, because 7-20% of each aligned row consisted of gaps. 

The distances were then converted to coordinates by PCoA, with the first 10 axes kept: axes 1-4 explained ~95% of the variance in the data. Axes 1 and 2 showed three distinct groupings, with one found only in outlets 01 and 02. Axes 3 and 4, however, split the largest group into three, so k-means was run on all ten axes rather than the first 2. 

  <p align="left"> 
    <img src="figures/03_pcoa_1v2_outlet.png" width="49%" /> <img src="figures/03_pcoa_3v4_outlet.png" width="49%" /> 
  </p>

***Fig 5.** PCoA of the 100 sequences coloured by outlet. Left: axes 1 and 2. Right: axes 3 and 4.*

  <p align="left">
    <img src="figures/03_pcoa_cluster.png" width="49%"/> <img src="figures/03_pcoa_3v4_cluster.png" width="49%"/>
  </p>

***Fig 6.** PCoA coloured by k-means cluster (k = 5). Left: axes 1 and 2, where clusters 3, 4 and 5 overlap. Right: axes 3 and 4, where they separate.*

The k value was chosen via mean silhouette width ([Rousseeuw, 1987](https://doi.org/10.1016/0377-0427\(87\)90125-7)), where k = 5 produced the largest mean (0.81, next highest was k = 3 at 0.71). `nstart = 25` and `set.seed(123)` were added to make the result reproducible. Silhouette widths use Euclidean distances on the PCoA axes, rather than the JC69 matrix, but since ~95% of variance in the data is accounted for in axes 1-4, the two should be in close agreement. This was supported by results from later in the pipeline, with each cluster representing a different genus, thus supporting the decision of k = 5.

As a cross-check that does not depend on PCoA or k-means, the JC69 distance matrix was also clustered hierarchically with average linkage (`hclust(method = "average")`). Cut at five groups (`cutree(k = 5)`), it assigned all 100 sequences to exactly the same five clusters as k-means (22, 17, 22, 22 and 17). The groups are also well separated on the uncorrected distances: the largest within-cluster distance was 0.089, against a smallest between-cluster distance of 0.227.
 
One representative per cluster was used in the next stage using the medoid, the sequence with the smallest total Euclidean distance on the ten PCoA axes to the other members of its cluster. Two further checks were run on the representatives. First, each sequence's ungapped length was compared with the longest in its cluster. 23 of the 100 sequences are shorter than that (3, 3, 7, 7 and 3 in clusters 1 to 5), but none of the medoids is, so all five are full-length sequences (3,489–3,615 bp); the script stops if a medoid is ever truncated. Second, every member of each cluster was translated in its medoid's reading frame and compared with the medoid's protein. There were no amino-acid differences in any of the five clusters, so all within-cluster nucleotide differences are synonymous and each medoid's protein stands for its whole cluster.


|Cluster|n|Representative|Species|Outlets|
|---|---|---|---|---|
|1|22|outlet_01_seq022|*Lactiplantibacillus plantarum*|all eight|
|2|17|outlet_02_seq077|*Staphylococcus aureus*|01 and 02 only|
|3|22|outlet_01_seq069|*Micrococcus luteus*|all except 07|
|4|22|outlet_02_seq065|*Brachybacterium alimentarium*|all eight|
|5|17|outlet_06_seq047|*Bifidobacterium longum*|all except 01 and 03|

### 5.3 Identifying the protein and corresponding species

The University of Bristol's MSc Bioinformatics biopython practical, "Python for Bioinformaticians", provided ORF code that only searched for ATG starts. When applied to this dataset, the code cut off the start of every protein because all 5 genes start with GTG or TTG (as in `03_representatives.fasta`). `04_orf_predict.py` instead takes the longest stop codon-free stretch, on either strand, and translates it with the bacterial code (`sub.translate(table=11)`). Each covers the full sequence (100% coverage), and the second longest stretch, for all sequences, was much shorter (89-526 aa) than the longest (1,162-1,204 aa).

Subsequently, BLASTP was used rather than BLASTN because protein sequences, on an evolutionary time-scale, change much slower. All five sequences produced hits of RpoB, which is the $\beta$ subunit of RNA polymerase, and a single copy "housekeeping" gene widely used for bacterial identification ([Bivand *et al.*, 2024](https://doi.org/10.1128/jcm.00266-24)). The database searched on BLASTP was `refseq_select`, because it contains proteins from NCBI's reference and representative genomes, usually one per species, so the hit list is less redundant. The default BLASTP parameters were used, apart from excluding uncultured/environmental sequences, because every top hit produced: e-value = 0.0, 100% query cover, and at least 99.49% identity. 

The samples seq077 and seq047 matched ***Staphylococcus aureus*** and ***Bifidobacterium longum*** directly (100%). However, the other three produced top hits that were `MULTISPECIES` - one protein that is shared between several species. Thus, the corresponding species were taken from the **Top Organisms** panel in the NCBI **Identical Protein Groups** (IPG) search. This came back with ***Lactiplantibacillus plantarum*** (488 of 492 hits), ***Micrococcus luteus*** (110 of 112), and ***Brachybacterium alimentarium*** (47 of 49). RefSeq is constantly expanding ([O'Leary *et al.*, 2016](https://doi.org/10.1093/nar/gkv1189)), so results will drift as it grows. Thus, the search date, query description and hit table CSVs, and IPG tables (`results/05_blast/`) are all included in the repository.

### 5.4 Reference and outgroup selection

Four references were chosen per query: the top hit, the closest named species in the same genus, and the best named hit from each of the first two other genera with a named-species hit, to illustrate that the query falls inside its genus. Where the top hit was a `MULTISPECIES` record (seq022, seq069 and seq065), it was kept, because it is the closest sequence to the query in the database, and labelled on the tree with its majority IPG species ([5.3](#53-identifying-the-protein-and-corresponding-species)), marked with an asterisk. The one exception was seq047, where the only other genus in the hit list was *Gardnerella* so a third *Bifidobacterium* (*B. pseudocatenulatum*) was used instead. *Gardnerella* branches amongst *Bifidobacterium* species ([Zhang *et al.*, 2016](https://doi.org/10.3389/fmicb.2016.00978)), so this decision likely had no substantial effect on the results.

*E. coli* K-12 MG1655 RpoB (NP_418414.1) was selected as the appropriate outgroup. All five species identified fell into *Bacillota* or *Actinomycetota*, which both belong to the Terrabacteria clade ([Battistuzzi and Hedges, 2009](https://doi.org/10.1093/molbev/msn247)). *E. coli* belongs to the Gracilicutes clade, and the root of the bacterial tree lies between these two clades ([Coleman *et al.*, 2021](https://doi.org/10.1126/science.abe0511)), so *E. coli* can be confidently used as an outgroup, as it lies outside the ingroup. Because the RpoB protein is present in all bacteria, it still aligns along its full length. The cost is a long outgroup branch, which can cause long-branch attraction ([Bergsten, 2005](https://doi.org/10.1111/j.1096-0031.2005.00059.x)), but there is no sign of it here because the root falls between the two ingroup phyla, and both have 100% bootstrap support.

### 5.5 Building the phylogenetic tree

The phylogenetic tree was constructed using protein data rather than DNA data because it spans across three phyla, where third codon positions are saturated and GC content varies widely (38-66%). The 26 proteins were aligned with Clustal Omega ([5.2](#52-sequence-clustering)). The `phangorn` package ([Schliep, 2011](https://doi.org/10.1093/bioinformatics/btq706)) produced a neighbour-joining tree - used as a starting tree for a maximum-likelihood search.

Four substitution models were compared using the Akaike Information Criterion (AIC) ([Akaike, 1974](https://doi.org/10.1109/TAC.1974.1100705)): WAG ([Whelan and Goldman, 2001](https://doi.org/10.1093/oxfordjournals.molbev.a003851)) and LG ([Le and Gascuel, 2008](https://doi.org/10.1093/molbev/msn067)), each with and without gamma rate variation across sites (+Γ, four categories; [Yang, 1994](https://doi.org/10.1007/BF00160154)). Without +Γ, WAG fitted slightly better than LG (36,977 against 37,029), but adding +Γ improved both by over 1,400 units, and LG+Γ had the lowest AIC overall (35,392 against 35,566 for WAG+Γ; `results/08_model_comparison.csv`). LG+Γ was therefore used for the final tree, with 100 bootstraps. The bootstraps run on two cores and are repeatable, so rerunning the pipeline gives the same support values.

  <p align="center"> 
    <img src="figures/08_phylogeny.png" width="80%"/> 
  </p>

***Fig 7.** Rooted ML tree (LG+Γ) of the five cluster representatives (red), 20 references and the outgroup, with bootstrap percentages from 100 replicates. Asterisks mark `MULTISPECIES` references, labelled with their majority IPG species. Four nodes fall under 90%: the grouping of* Levilactobacillus *and* Secundilactobacillus *(66%),* Gardnerella kenyensis *with* B. pseudocatenulatum *(85%),* Dermabacter *with* Brachybacterium *(89%), and the cluster 1 representative with* L. plantarum\* *(88%). The first three do not affect any query; the last concerns only which of two near-identical* Lactiplantibacillus *sequences cluster 1 sits closest to, inside a genus clade with 100% support.*

## References

Akaike, H. (1974) 'A new look at the statistical model identification', *IEEE Transactions on Automatic Control*, 19(6), pp. 716–723. Available at: https://doi.org/10.1109/TAC.1974.1100705.
 
Battistuzzi, F.U. and Hedges, S.B. (2009) 'A major clade of prokaryotes with ancient adaptations to life on land', *Molecular Biology and Evolution*, 26(2), pp. 335–343. Available at: https://doi.org/10.1093/molbev/msn247.
 
Bergsten, J. (2005) 'A review of long-branch attraction', *Cladistics*, 21(2), pp. 163–193. Available at: https://doi.org/10.1111/j.1096-0031.2005.00059.x.
 
Bivand, J.M. *et al.* (2024) 'Broad-range amplification and sequencing of the *rpoB* gene: a novel assay for bacterial identification in clinical microbiology', *Journal of Clinical Microbiology*, 62(7), e00266-24. Available at: https://doi.org/10.1128/jcm.00266-24.
 
Coleman, G.A. *et al.* (2021) 'A rooted phylogeny resolves early bacterial evolution', *Science*, 372(6542), eabe0511. Available at: https://doi.org/10.1126/science.abe0511.
 
Jukes, T.H. and Cantor, C.R. (1969) 'Evolution of protein molecules', in Munro, H.N. (ed.) *Mammalian Protein Metabolism*. New York: Academic Press, pp. 21–132. Available at: https://doi.org/10.1016/B978-1-4832-3211-9.50009-7.
 
Le, S.Q. and Gascuel, O. (2008) 'An improved general amino acid replacement matrix', *Molecular Biology and Evolution*, 25(7), pp. 1307–1320. Available at: https://doi.org/10.1093/molbev/msn067.
 
O'Leary, N.A. *et al.* (2016) 'Reference sequence (RefSeq) database at NCBI: current status, taxonomic expansion, and functional annotation', *Nucleic Acids Research*, 44(D1), pp. D733–D745. Available at: https://doi.org/10.1093/nar/gkv1189.
 
Rousseeuw, P.J. (1987) 'Silhouettes: a graphical aid to the interpretation and validation of cluster analysis', *Journal of Computational and Applied Mathematics*, 20, pp. 53–65. Available at: https://doi.org/10.1016/0377-0427(87)90125-7.
 
Schliep, K.P. (2011) 'phangorn: phylogenetic analysis in R', *Bioinformatics*, 27(4), pp. 592–593. Available at: https://doi.org/10.1093/bioinformatics/btq706.
 
Sievers, F. *et al.* (2011) 'Fast, scalable generation of high-quality protein multiple sequence alignments using Clustal Omega', *Molecular Systems Biology*, 7, 539. Available at: https://doi.org/10.1038/msb.2011.75.
 
Whelan, S. and Goldman, N. (2001) 'A general empirical model of protein evolution derived from multiple protein families using a maximum-likelihood approach', *Molecular Biology and Evolution*, 18(5), pp. 691–699. Available at: https://doi.org/10.1093/oxfordjournals.molbev.a003851.
 
Yang, Z. (1994) 'Maximum likelihood phylogenetic estimation from DNA sequences with variable rates over sites: approximate methods', *Journal of Molecular Evolution*, 39(3), pp. 306–314. Available at: https://doi.org/10.1007/BF00160154.
 
Zhang, G. *et al.* (2016) 'Phylogenomic analyses and comparative studies on genomes of the Bifidobacteriales: identification of molecular signatures specific for the order Bifidobacteriales and its different subclades', *Frontiers in Microbiology*, 7, 978. Available at: https://doi.org/10.3389/fmicb.2016.00978.

## AI Use 

AI was used during the course of this assignment, adhering to the University of Bristol's generative AI category 3. All prompts used can be found in `academic_integrity.md`.