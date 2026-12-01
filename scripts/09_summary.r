# Final table: each cluster named by its BLASTP species (step 5), with the outlets it was found in.
# Run through the pipeline script: bash scripts/main.sh 9
# OR from the top folder of the repository: Rscript scripts/09_summary.r

options(width = 120)

counts <- read.csv("results/03_cluster_by_outlet.csv", row.names = 1)  # clusters x outlets

# Species per cluster, from the BLASTP top hit of its representative (README section 3.3)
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

# Sampling depth per outlet. "Not found" depends on how many isolates were sequenced: if a taxon made up a fraction p of an outlet's isolates, 
# the chance of missing it in n isolates is (1 - p)^n. Solving (1 - p)^n = 0.05 gives the largest share a taxon could
# have and still be missed 5% of the time (isolates treated as independent draws).

isolates <- colSums(counts)
s_aureus <- as.numeric(counts[which(species == "Staphylococcus aureus"), ])

outlet_sampling <- data.frame(
  Outlet                       = colnames(counts),
  Isolates                     = isolates,
  S_aureus_isolates            = s_aureus,
  S_aureus_percent             = round(100 * s_aureus / isolates),
  Largest_share_missed_percent = round(100 * (1 - 0.05^(1 / isolates)))
)
print(outlet_sampling, row.names = FALSE)

write.csv(outlet_sampling, "results/09_outlet_sampling.csv", row.names = FALSE)