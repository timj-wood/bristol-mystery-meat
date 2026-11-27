suppressPackageStartupMessages(library(treesurgeon))

# Prevents null device save, as in 03_cluster_analysis.r
if (!interactive()) pdf(NULL)

# ======================
# 1. Load the alignment
# ======================

# Protein data, so read as amino acids (the practical used DNA)
# Run from the top folder of the repository: Rscript scripts/07_phylogeny.r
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


# ======================
# 4. Maximum likelihood
# ======================
# Protein substitution models instead of JC/HKY: compare WAG and LG
fit <- pml(nj_tree, data = pdat, model = "WAG")
fitWAG <- optim.pml(fit, rearrangement = "NNI", model = "WAG",  control = pml.control(trace = 0))

fit <- pml(nj_tree, data = pdat, model = "LG")
fitLG <- optim.pml(fit, rearrangement = "NNI", model = "LG",  control = pml.control(trace = 0))

cat("Log-likelihood  WAG:", round(logLik(fitWAG), 2), " LG:", round(logLik(fitLG), 2), "\n")


# ============================
# 5. Model selection with AIC
# ============================

# WAG and LG have the same number of parameters, so AIC and log-likelihood rank them the same way
AIC(fitWAG)
AIC(fitLG)
AIC(fitWAG) - AIC(fitLG)   # positive means LG is preferred

# Pick the model with the lower AIC
best_fit <- if (AIC(fitWAG) <= AIC(fitLG)) fitWAG else fitLG
best_model <- best_fit$model
cat("Model with the lower AIC:", best_model, "\n")

# ============================================
# 6. Accounting for rate heterogeneity (+G)
# ============================================

# Allow sites to evolve at different rates (gamma, 4 classes). One extra parameter,
# tested with AIC - this is similar to JC69 -> HKY in the phylogenetics practical
fit  <- pml(nj_tree, data = pdat, model = best_model, k = 4)
fitG <- optim.pml(fit, rearrangement = "NNI", model = best_model, optGamma = TRUE)

cat("AIC", best_model, ":", round(AIC(best_fit), 1), "\n")
cat("AIC", paste0(best_model, "+G(4)"), ":", round(AIC(fitG), 1), "\n")
cat("AIC difference:", round(AIC(best_fit) - AIC(fitG), 1), "(positive means +G is preferred)\n")

# Keep +G only if it lowers the AIC
if (AIC(fitG) < AIC(best_fit)) best_fit <- fitG
best_label <- paste0(best_model, if (best_fit$k > 1) "+G(4)" else "")
cat("Model used for the bootstrap:", best_label, "\n")
cat("Producing phylogenetic tree...")

# ========================================
# 7. Bootstrap support (preferred model)
# ========================================
rooted_MLtree <- root(best_fit$tree, outgroup = OG, resolve.root = TRUE)

set.seed(1)
bs_ML <- bootstrap.pml(
  best_fit, bs = 100,
  multicore = TRUE, optNni = TRUE,
  control = pml.control(trace = 0)
)

rooted_MLtree <- clade_support(trees = bs_ML, con = rooted_MLtree, digits = 2)

# Save the rooted ML tree with bootstrap proportions as node labels
write.tree(rooted_MLtree, "results/08_rpoB_ML_tree.nwk")

# ================
# 8. Final figure
# ================

support <- round(as.numeric(rooted_MLtree$node.label) * 100)
root <- Ntip(rooted_MLtree) + 1
ingroup <- getMRCA(rooted_MLtree,
                   rooted_MLtree$tip.label[!grepl("outgroup", rooted_MLtree$tip.label)])
support[c(root, ingroup) - Ntip(rooted_MLtree)] <- NA
support[is.na(support)] <- ""

is_query <- grepl("outlet", rooted_MLtree$tip.label)

rooted_MLtree$tip.label <- sub("RpoB_outgroup", "(outgroup)", rooted_MLtree$tip.label)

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