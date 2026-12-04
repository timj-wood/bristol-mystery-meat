# Reflection on the methods used

This document accompanies the [README](../README.md), which explains how to run the pipeline.

## Running everything locally 

Earlier versions of this pipeline ran the alignments on the University of Bristol's [BluePebble HPC cluster](http://www.bristol.ac.uk/acrc/). However, run locally, the full pipeline takes ~3-5 minutes on a laptop. Running it locally means that anyone reproducing the work does not need an HPC login or a second software environment, and avoids the effort of queueing and file upload, making this pipeline more autonomous.

## Sequence clustering

DNA sequences from the outlet samples were aligned with Clustal Omega on default settings ([Sievers *et al.*, 2011](https://doi.org/10.1038/msb.2011.75)). Clustal Omega was chosen because one tool then handles both the DNA and the protein alignment, and it is pinned in the conda environment; MAFFT or MUSCLE would have been equally valid methods. Alignment between clusters is only approximate at this level of divergence, but the clustering requires between-cluster distances to be large, which they are.

This step was required because `dist.dna()` compares sequences by position, and the reads all vary in length. The JC69 model was used, as opposed to raw p-distances, because the most distant pair differed at 48% of sites ([Jukes and Cantor, 1969](https://doi.org/10.1016/B978-1-4832-3211-9.50009-7)). This means that multiple substitutions at a single site must be considered; JC69 corrected 0.48 to ~0.77, so raw distances compress the deeper splits. JC69 is the simplest correction for this and assumes equal base frequencies, which does not hold across these groups. A more complex model, such as K80 or TN93, would not be expected to change the clustering, because the groups are separated by a wide margin even on uncorrected distances (see below). Pairwise deletion was also carried out to keep the sites shared between a pair, because 7-20% of each aligned row consisted of gaps. 

The distances were then converted to coordinates by PCoA, with the first ten axes kept: axes 1-4 explained ~95% of the variance in the data. Axes 1 and 2 showed three distinct groupings, with one found only in outlets 01 and 02. Axes 3 and 4, however, split the largest group into three, so k-means was run on all ten axes rather than the first two. 

  <p align="left"> 
    <img src="../figures/03_pcoa_1v2_outlet.png" width="49%" /> <img src="../figures/03_pcoa_3v4_outlet.png" width="49%" /> 
  </p>

*Fig 1. PCoA of the 100 sequences coloured by outlet. Left: axes 1 and 2. Right: axes 3 and 4.*

  <p align="left">
    <img src="../figures/03_pcoa_1v2_cluster.png" width="49%"/> <img src="../figures/03_pcoa_3v4_cluster.png" width="49%"/>
  </p>

*Fig 2. PCoA coloured by k-means cluster (k = 5). Left: axes 1 and 2, where clusters 3, 4, and 5 overlap. Right: axes 3 and 4, where they separate.*

The k value was chosen via mean silhouette width ([Rousseeuw, 1987](https://doi.org/10.1016/0377-0427\(87\)90125-7)), where k = 5 produced the largest mean (0.81; the next highest was k = 3 at 0.71). `nstart = 25` and `set.seed(123)` were added to make the result reproducible. Silhouette widths use Euclidean distances on the PCoA axes, rather than the JC69 matrix, but since ~95% of variance in the data is accounted for in axes 1-4, the two should be in close agreement. This was supported by results from later in the pipeline, with each cluster representing a different genus, thus supporting the decision of k = 5.

As a cross-check that does not depend on PCoA or k-means, the JC69 distance matrix was also clustered hierarchically with average linkage (`hclust(method = "average")`). Cut at five groups (`cutree(k = 5)`), it assigned all 100 sequences to exactly the same five clusters as k-means (22, 17, 22, 22, and 17). The groups are also well separated on the uncorrected distances: the largest within-cluster distance was 0.089, against a smallest between-cluster distance of 0.227.
 
One representative per cluster was taken forward to the next stage: the medoid, the sequence with the smallest total Euclidean distance on the ten PCoA axes to the other members of its cluster. Two further checks were run on the representatives. First, each sequence's ungapped length was compared with the longest in its cluster. Of the 100 sequences, 23 are shorter than that (3, 3, 7, 7, and 3 in clusters 1 to 5), but none of the medoids is, so all five are full-length sequences (3,489-3,615 bp); the script stops if a medoid is ever truncated. Second, every member of each cluster was translated in its medoid's reading frame and compared with the medoid's protein. There were no amino acid differences in any of the five clusters, so all within-cluster nucleotide differences are synonymous and each medoid's protein stands for its whole cluster.


***Table 1.** The species assigned to the medoid representative for each of the five clusters, along with the number of samples in each cluster (n) and the outlets in which each cluster was found.*
|Cluster|n|Representative|Species|Outlets|
|---|---|---|---|---|
|1|22|outlet_01_seq022|*Lactiplantibacillus plantarum*|all eight|
|2|17|outlet_02_seq077|*Staphylococcus aureus*|01 and 02 only|
|3|22|outlet_01_seq069|*Micrococcus luteus*|all except 07|
|4|22|outlet_02_seq065|*Brachybacterium alimentarium*|all eight|
|5|17|outlet_06_seq047|*Bifidobacterium longum*|all except 01 and 03|

## Identifying the protein and corresponding species

The University of Bristol's MSc Bioinformatics Biopython practical, "Python for Bioinformaticians", provided ORF code that only searched for ATG starts. When applied to this dataset, the code cut off the start of every protein because all five genes start with GTG or TTG (as in `03_representatives.fasta`). `04_orf_predict.py` instead takes the longest stop codon-free stretch, on either strand, and translates it with the bacterial code (`sub.translate(table=11)`). Each covers the full sequence (100% coverage), and the second longest stretch, for all sequences, was much shorter (89-526 aa) than the longest (1,162-1,204 aa).

Subsequently, BLASTP was used rather than BLASTN because protein sequences, on an evolutionary timescale, change much more slowly. All five sequences produced hits to RpoB, which is the $\beta$ subunit of RNA polymerase, encoded by *rpoB*, a single-copy "housekeeping" gene widely used for bacterial identification ([Bivand *et al.*, 2024](https://doi.org/10.1128/jcm.00266-24)). The database searched on BLASTP was `refseq_select_prot`, because it contains proteins from NCBI's reference and representative genomes, usually one per species, so the hit list is less redundant. The default BLASTP parameters were used, apart from excluding uncultured/environmental sequences, because every top hit produced an E-value of 0.0, 100% query cover, and at least 99.49% identity. 

The samples seq077 and seq047 matched ***Staphylococcus aureus*** and ***Bifidobacterium longum*** directly (100%). However, the other three produced top hits that were `MULTISPECIES` - one protein that is shared between several species. Thus, the corresponding species were taken from the **Top Organisms** panel in the NCBI **Identical Protein Groups** (IPG) search. This came back with ***Lactiplantibacillus plantarum*** (488 of 492 records), ***Micrococcus luteus*** (110 of 112), and ***Brachybacterium alimentarium*** (47 of 49). RefSeq is constantly expanding ([O'Leary *et al.*, 2016](https://doi.org/10.1093/nar/gkv1189)), so results will drift as it grows. Thus, the search date, query description and hit table CSVs, and IPG tables (`results/05_blast/`) are all included in the repository.

## Reference and outgroup selection

Four references were chosen per query. This included the top hit, the next closest species match in its genus (a named, single-species record), and the closest species match from each of the first two other genera that had one. This set shows whether the query falls inside its genus. Where the top hit was a `MULTISPECIES` record (seq022, seq069, and seq065), it was kept, as the closest sequence to the query in the database. It is labelled on the tree with its majority IPG species ([above](#identifying-the-protein-and-corresponding-species)) and marked with an asterisk. Lower-ranked `MULTISPECIES` records were skipped so that every other reference carried a single species name. Only top hits were resolved through their IPG, so for seq022 (WP_003644088.1, 99.92%) and seq047 (WP_003828436.1, 98.82%) a species closer than those on the tree cannot be excluded. The one exception to this framework was seq047, where the only other genus in the hit list was *Gardnerella*, so a third *Bifidobacterium* was added instead. *Bi. pseudocatenulatum* (92.65%) was selected manually as a more divergent congener than *Bi. colobi* (98.32%); no rule picks it out, as 17 other named species rank between the two. *Gardnerella* branches amongst *Bifidobacterium* species ([Zhang *et al.*, 2016](https://doi.org/10.3389/fmicb.2016.00978)), and the results here are consistent with that because 32 *Bifidobacterium* hits ranked below the best *Gardnerella* hit, and *G. kenyensis* grouped with *Bi. pseudocatenulatum* inside *Bifidobacterium* on the tree (85% bootstrap; Fig 3). This substitution therefore likely had no substantial effect on the results.

*Escherichia coli* K-12 MG1655 RpoB (NP_418414.1) was selected as the appropriate outgroup. All five species identified fell into Bacillota or Actinomycetota, which both belong to the Terrabacteria clade ([Battistuzzi and Hedges, 2009](https://doi.org/10.1093/molbev/msn247)). *E. coli* belongs to the Gracilicutes clade, and the root of the bacterial tree lies between these two clades ([Coleman *et al.*, 2021](https://doi.org/10.1126/science.abe0511)), so *E. coli* can be confidently used as an outgroup, as it lies outside the ingroup. Because the RpoB protein is present in all bacteria, it still aligns along its full length. The cost is a long outgroup branch, which can cause long-branch attraction ([Bergsten, 2005](https://doi.org/10.1111/j.1096-0031.2005.00059.x)), but there is no sign of it here because the root falls between the two ingroup phyla, and both have 100% bootstrap support.

## Building the phylogenetic tree

The phylogenetic tree was constructed using protein data rather than DNA data because it spans three phyla (two in the ingroup, plus the outgroup), where third codon positions are saturated and GC content varies widely. The 26 proteins were aligned with Clustal Omega ([Sequence clustering](#sequence-clustering)). The `phangorn` package ([Schliep, 2011](https://doi.org/10.1093/bioinformatics/btq706)) produced a neighbour-joining tree - used as a starting tree for a maximum-likelihood search. `phangorn` was used rather than a standalone program such as IQ-TREE so that the whole phylogeny stays in one seeded R script with no extra software to install; with only 26 proteins, speed was not a concern. The limitation to this was a narrower search space, for example only two substitution matrices were compared and rearrangements were limited to NNI, whereas `modelTest()` or IQ-TREE's ModelFinder would have tested more models.

Four substitution models were compared using the Akaike information criterion (AIC; [Akaike, 1974](https://doi.org/10.1109/TAC.1974.1100705)): WAG ([Whelan and Goldman, 2001](https://doi.org/10.1093/oxfordjournals.molbev.a003851)) and LG ([Le and Gascuel, 2008](https://doi.org/10.1093/molbev/msn067)), each with and without gamma rate variation across sites (+Γ, four categories; [Yang, 1994](https://doi.org/10.1007/BF00160154)). Without +Γ, WAG fitted slightly better than LG (36,977 against 37,029), but adding +Γ improved both by over 1,400 units, and LG+Γ had the lowest AIC overall (35,392 against 35,566 for WAG+Γ; `results/08_model_comparison.csv`). LG+Γ was therefore used for the final tree, with 100 bootstraps. The bootstraps run on two cores and are repeatable, so rerunning the pipeline gives the same support values.

  <p align="center"> 
    <img src="../figures/08_phylogeny.png" width="80%"/> 
  </p>

*Fig 3. Rooted ML tree (LG+Γ) of the five cluster representatives (red), 20 references, and the outgroup, with bootstrap percentages from 100 replicates. Asterisks mark `MULTISPECIES` references, labelled with their majority IPG species. Four nodes fall under 90%: the grouping of Levilactobacillus and Secundilactobacillus (66%), Gardnerella kenyensis with Bi. pseudocatenulatum (85%), Dermabacter with Brachybacterium (89%), and the cluster 1 representative with L. plantarum\* (88%). The first three do not affect any query; the last concerns only which of two near-identical Lactiplantibacillus sequences cluster 1 sits closest to, inside a genus clade with 100% support.*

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