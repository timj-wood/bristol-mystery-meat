suppressWarnings(suppressPackageStartupMessages({
  library(treesurgeon)
  library(cluster)
  library(ggplot2)
}))

# Colour-blind-safe colours
cb_colours <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#999999", "#000000")

options(width = 120)

# When this script is run in terminal, using Rscript, a null device pdf is saved, this file is irrelevant
# Prevents null file:
if (!interactive()) pdf(NULL)

# ==================
# 1. Load the data
# ==================

# Run from the top folder of the repository: Rscript scripts/03_cluster_analysis.r
alignment <- read.FASTA("results/02_aligned_dna.fasta")
outlets <- sub("_seq.*", "", labels(alignment))

cat("Sequences:", length(alignment), "\n")

cat("Alignment columns:", unique(lengths(alignment)), "\n")

image(alignment, show.labels = TRUE, cex = 0.4,
      col = c(hcl.colors(n = 4, palette = "zissou"), "grey", "white"))


# ======================
# 2. Pairwise distances
# ======================
raw_distances <- dist.dna(alignment, model = "raw", pairwise.deletion = TRUE)
# pairwise.deletion = TRUE means that each pair is compared at all sites where neither has a gap

raw_mat <- as.matrix(raw_distances)


cat("Most different pair:",
    rownames(which(raw_mat == max(raw_mat), arr.ind = TRUE)),
    " raw distance:",
    round(max(raw_mat), 3), "\n")

# JC69 distances between all 100 sequences
jc_dist <- dist.dna(alignment, model = "JC69", pairwise.deletion = TRUE)


# ==============
# 3. PCoA setup
# ==============
pcoa_result <- cmdscale(jc_dist, k = 10, eig = TRUE)
pcoa_df <- as.data.frame(pcoa_result$points)
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))

eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])

cat("Variance per PCoA axis (%):", round(variance[1:4], 1), "\n")
cat("Cumulative over axes 1-4 (%):", round(sum(variance[1:4]), 1), "\n")


# ===========================
# 4. PCoA coloured by outlet
# ===========================
# No plot titles: the figure captions in the report and README describe each panel
p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = sub("outlet_", "", outlets))) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    colour = "Outlet"
  ) +
  scale_colour_manual(values = cb_colours) +
  theme_classic(base_size = 18)

p2 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, colour = sub("outlet_", "", outlets))) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    colour = "Outlet"
  ) +
  scale_colour_manual(values = cb_colours) +
  theme_classic(base_size = 18)

p1
p2
ggsave("figures/03_pcoa_1v2_outlet.png", p1, width = 7, height = 6, dpi = 300)
ggsave("figures/03_pcoa_3v4_outlet.png", p2, width = 7, height = 6, dpi = 300)



# ======================
# 5. k-means clustering
# ======================
pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]

set.seed(123)
km <- kmeans(pcoa_coords, centers = 3, nstart = 25)
pcoa_df$Cluster3 <- factor(km$cluster)

cat("k = 3 cluster sizes:", table(pcoa_df$Cluster3), "\n")


# =======================================
# 6. Choosing k with silhouette analysis
# =======================================
pcoa_dist <- dist(pcoa_coords)   # Euclidean distances in PCoA space

k_values <- 2:10
mean_silhouette <- numeric(length(k_values))

for (i in seq_along(k_values)) {
  set.seed(123)
  km_test <- kmeans(pcoa_coords, centers = k_values[i], nstart = 25)
  sil <- silhouette(km_test$cluster, pcoa_dist)
  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

silhouette_plot <- function() {
  plot(
    k_values, mean_silhouette,
    type = "b", pch = 19,
    xlab = "Number of clusters (k)", ylab = "Mean silhouette width",
    main = "Choosing the number of clusters"
  )
}
silhouette_plot()   # on screen (RStudio)

png("figures/03_silhouette.png", width = 1800, height = 1600, res = 300)
silhouette_plot()
invisible(dev.off())

optimal_k <- k_values[which.max(mean_silhouette)]

cat("Mean silhouette width for k = 2 to 10:", round(mean_silhouette, 3), "\n")
cat("Optimal k:", optimal_k, "\n")


# ================================
# 7. k-means with optimal k value
# ================================
set.seed(123)
km_optimal <- kmeans(pcoa_coords, centers = optimal_k, nstart = 25)
pcoa_df$Clusters <- factor(km_optimal$cluster)

# Two panels are needed to see every cluster: clusters 1 and 2 separate on axes 1 and 2,
# clusters 3, 4 and 5 separate on axes 3 and 4
p3 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    colour = "Cluster"
  ) +
  scale_colour_manual(values = rev(cb_colours)) +
  theme_classic(base_size = 18)

p4 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    colour = "Cluster"
  ) +
  scale_colour_manual(values = rev(cb_colours)) +
  theme_classic(base_size = 18)

p3
p4
ggsave("figures/03_pcoa_1v2_cluster.png", p3, width = 7, height = 6, dpi = 300)
ggsave("figures/03_pcoa_3v4_cluster.png", p4, width = 7, height = 6, dpi = 300)


# ==================================================
# 8. Comparing clusters with the outlet information
# ==================================================
cluster_by_outlet <- table(Cluster = pcoa_df$Clusters, Outlet = outlets)
print(cluster_by_outlet)

write.csv(as.data.frame.matrix(cluster_by_outlet), "results/03_cluster_by_outlet.csv")

ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = outlets, shape = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "Outlet (colour) vs k-means cluster (shape)"
  ) +
  theme_classic()


# ================================================================
# 9. Selecting representative sequences for each clustering group
# ================================================================

med <- medoids(pcoa_coords, km_optimal$cluster)
reps <- labels(alignment)[med]
print(data.frame(Cluster = km_optimal$cluster[med], Representative = reps))

seq_length <- sapply(as.character(alignment), function(x) sum(x != "-"))

cat("Representative lengths (bp):", seq_length[reps], " (all sequences:", min(seq_length), "-", max(seq_length), ")\n")

# Write representative sequences to a single FASTA file
write.FASTA(del.gaps(alignment[reps]), "results/03_representatives.fasta")


# ==========================================================
# 10. Checking the clusters and their representatives
# ==========================================================
clusters <- km_optimal$cluster
same_cluster <- outer(clusters, clusters, "==")

# (a) Does a different method, run on the JC69 distances themselves, find the same groups?
#     k-means and the silhouette widths both use Euclidean distances in PCoA space,
#     so average-linkage hierarchical clustering is an independent check
hc <- cutree(hclust(jc_dist, method = "average"), k = optimal_k)
print(table(kmeans = clusters, hclust = hc))

# (b) How far apart are sequences within a cluster compared with between clusters? (raw p-distance)
cat("Largest within-cluster distance:", round(max(raw_mat[same_cluster]), 3), "\n")
cat("Smallest between-cluster distance:", round(min(raw_mat[!same_cluster]), 3), "\n")

# (c) A representative must be full length, otherwise the ORF predicted in step 4 would be partial
full_length <- tapply(seq_length, clusters, max)[as.character(clusters)]
truncated <- seq_length < full_length
cat("Sequences shorter than the longest in their cluster:", sum(truncated), "of", length(truncated), "\n")
stopifnot("A representative is truncated - choose the medoid among full-length sequences" = !truncated[med])

# (d) Do the other members of a cluster encode the same protein as its representative?
#     Every member is translated in the reading frame of its representative (the representative's
#     alignment columns); codons containing a gap become X and are ignored. ape's trans() only offers
#     genetic codes 1-6, and code 1 translates internal codons identically to the bacterial code (11)
aln_mat <- as.character(as.matrix(alignment))
aa_differences <- sapply(med, function(m) {
  members <- which(clusters == clusters[m])
  rep_columns <- which(aln_mat[m, ] != "-")
  proteins <- as.character(trans(as.DNAbin(aln_mat[members, rep_columns]), code = 1))
  rep_protein <- proteins[labels(alignment)[m], ]
  sum(apply(proteins, 1, function(p) sum(p != rep_protein & p != "X")))
})

cluster_summary <- data.frame(
  Cluster           = clusters[med],
  Representative    = reps,
  Size              = as.vector(table(clusters)[as.character(clusters[med])]),
  Rep_length_bp     = seq_length[reps],
  Truncated_members = as.vector(tapply(truncated, clusters, sum)[as.character(clusters[med])]),
  Max_within_dist   = sapply(med, function(m) {
    members <- clusters == clusters[m]
    round(max(raw_mat[members, members]), 3)
  }),
  AA_diffs_from_rep = aa_differences
)
print(cluster_summary, row.names = FALSE)

write.csv(cluster_summary, "results/03_cluster_summary.csv", row.names = FALSE)