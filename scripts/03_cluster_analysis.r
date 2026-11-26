suppressWarnings(suppressPackageStartupMessages({
  library(treesurgeon)
  library(cluster)
  library(ggplot2)
}))

options(width = 120)

# When this script is run in terminal, using Rscript, a null device pdf is saved, this file is irrelevant
# Prevents null file: 
if (!interactive()) pdf(NULL)

# ==================
# 1. Load the data
# ==================

# Run from the top folder of the repository: Rscript scripts/03_cluster_sequences.R
alignment <- read.FASTA("results/02_aligned_dna.fasta")
outlets <- sub("_seq.*", "", labels(alignment))

cat("Sequences:", length(alignment))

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
p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = outlets)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA: Axes 1 and 2",
    colour = "Outlet"
  ) +
  theme_classic()

p2 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, colour = outlets)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    title = "PCoA: Axes 3 and 4"
  ) +
  theme_classic()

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

p3 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "K-means clustering of sequences",
    colour = "Cluster"
  ) +
  theme_classic()
p3
ggsave("figures/03_pcoa_cluster.png", p3, width = 7, height = 6, dpi = 300)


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