# Final table: each cluster named by its BLASTP species (step 5), with the outlets it was found in.
# Run from the top folder of the repository: Rscript scripts/09_summary.r

options(width = 120)

counts <- read.csv("results/03_cluster_by_outlet.csv", row.names = 1)  # clusters x outlets

# Species per cluster, from the BLASTP top hit of its representative (README section 5.6)
species <- c("Lactiplantibacillus plantarum",   # Cluster 1 - outlet_01_seq022
             "Staphylococcus aureus",           # Cluster 2 - outlet_02_seq077
             "Micrococcus luteus",              # Cluster 3 - outlet_01_seq069
             "Brachybacterium alimentarium",    # Cluster 4 - outlet_02_seq065
             "Bifidobacterium longum")          # Cluster 5 - outlet_06_seq047

present <- counts > 0

final_table <- data.frame(
  Cluster   = rownames(counts),
  Species   = species,
  Size      = rowSums(counts),
  N_outlets = rowSums(present),
  Outlets   = apply(present, 1, function(x) paste(colnames(counts)[x], collapse = " "))
)


write.csv(final_table, "results/09_final_table.csv", row.names = FALSE)