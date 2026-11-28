suppressPackageStartupMessages(library(treesurgeon))

# Prevents null device save, as in 03_cluster_analysis.r
if (!interactive()) pdf(NULL)

# ======================
# 1. Load the alignment
# ======================

# Protein data, so read as amino acids (the practical used DNA)
# Run from the top folder of the repository: Rscript scripts/08_phylogeny.r
protein_alignment <- read.FASTA("results/07_aligned_proteins.fasta", type = "AA")

# Drop the RefSeq accession from the reference names so the tree labels are
# readable, e.g. "Staphylococcus_argenteus_WP_000918683.1" -> "Staphylococcus_argenteus".
# Query and outgroup names have no accession and are left unchanged.
names(protein_alignment) <- sub("_(WP|YP|NP)_[0-9.]+$", "", names(protein_alignment))
names(protein_alignment) <- sub("_subsp\\..*$", "", names(protein_alignment))


pdat <- phyDat(protein_alignment, type = "AA")

cat("Proteins:", length(pdat), "\n")
cat("Alignment columns:", sum(attr(pdat, "weight")), "\n")


# =====================
# 2. Neighbour joining
# =====================

# dist.dna() only works on DNA, so must use a protein distance (LG model)
prot_dist <- dist.ml(pdat, model = "LG")
nj_tree <- nj(prot_dist)

plot(nj_tree, cex = 0.6, no.margin = TRUE, type = "unrooted", lab4ut = "axial")


# ============================
# 3. Rooting with an outgroup
# ============================

OG <- "Escherichia_coli_RpoB_outgroup"
rooted_NJtree <- root(nj_tree, outgroup = OG, resolve.root = TRUE)

plot(rooted_NJtree, cex = 0.6, no.margin = TRUE)


# ================================================
# 4. Maximum likelihood under four protein models
# ================================================
# Protein substitution models instead of JC/HKY: WAG and LG, each with and without
# gamma-distributed rate variation across sites (+G, 4 rate classes).
# All four are fitted, because adding +G can change which matrix fits best.
fits <- list()
for (m in c("WAG", "LG")) {
  fit <- pml(nj_tree, data = pdat, model = m)
  fits[[m]] <- optim.pml(fit, rearrangement = "NNI", model = m,
                         control = pml.control(trace = 0))

  fit <- pml(nj_tree, data = pdat, model = m, k = 4)
  fits[[paste0(m, "+G")]] <- optim.pml(fit, rearrangement = "NNI", model = m, optGamma = TRUE,
                                        control = pml.control(trace = 0))
}


# ============================
# 5. Model selection with AIC
# ============================

# Lowest AIC is preferred; +G costs one extra parameter (the gamma shape)
aic <- sort(sapply(fits, AIC))
print(round(aic, 1))

write.csv(data.frame(Model = names(aic), AIC = round(aic, 1)),
          "results/08_model_comparison.csv", row.names = FALSE)

best_label <- names(aic)[1]
best_fit <- fits[[best_label]]

cat("Model used for the bootstrap:", best_label, "\n")
cat("Producing phylogenetic tree...")

# ========================================
# 6. Bootstrap support (preferred model)
# ========================================
rooted_MLtree <- root(best_fit$tree, outgroup = OG, resolve.root = TRUE)

# The replicates run in parallel, and set.seed() alone does not make parallel runs repeatable.
# The L'Ecuyer-CMRG generator with a fixed number of cores gives the same supports on every run.
RNGkind("L'Ecuyer-CMRG")
set.seed(1)
bs_ML <- bootstrap.pml(
  best_fit, bs = 100,
  multicore = TRUE, mc.cores = 2, optNni = TRUE,
  control = pml.control(trace = 0)
)

rooted_MLtree <- clade_support(trees = bs_ML, con = rooted_MLtree, digits = 2)

# Save the rooted ML tree with bootstrap proportions as node labels
write.tree(rooted_MLtree, "results/08_rpoB_ML_tree.nwk")

# ================
# 7. Final figure
# ================

support <- round(as.numeric(rooted_MLtree$node.label) * 100)
root <- Ntip(rooted_MLtree) + 1
ingroup <- getMRCA(rooted_MLtree,
                   rooted_MLtree$tip.label[!grepl("outgroup", rooted_MLtree$tip.label)])
support[c(root, ingroup) - Ntip(rooted_MLtree)] <- NA
support[is.na(support)] <- ""

is_query <- grepl("outlet", rooted_MLtree$tip.label)

# Tip labels for the figure only (the Newick file above keeps the plain names):
#  - representatives are labelled with their cluster number, from step 3
#  - an asterisk marks MULTISPECIES RefSeq records named from their Identical Protein Group (step 6)
cluster_summary <- read.csv("results/03_cluster_summary.csv")
tip_labels <- rooted_MLtree$tip.label
tip_labels[match(cluster_summary$Representative, tip_labels)] <-
  paste0("Cluster_", cluster_summary$Cluster, "_(", cluster_summary$Representative, ")")

ipg_named <- c("Lactiplantibacillus_plantarum", "Micrococcus_luteus", "Brachybacterium_alimentarium")
tip_labels[tip_labels %in% ipg_named] <- paste0(tip_labels[tip_labels %in% ipg_named], "*")

rooted_MLtree$tip.label <- sub("RpoB_outgroup", "(outgroup)", tip_labels)

tree_plot <- function() {
  plot(rooted_MLtree, cex = 0.7, no.margin = TRUE, label.offset = 0.01,
       tip.color = ifelse(is_query, "red", "black"),
       font = ifelse(is_query, 2, 3))
  nodelabels(support, frame = "none", cex = 0.55, adj = c(1.2, -0.5))
  add.scale.bar()
}
tree_plot() # produces on screen plot in RStudio

png("figures/08_phylogeny.png", width = 2400, height = 2200, res = 300)
tree_plot()
invisible(dev.off())