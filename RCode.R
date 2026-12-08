# load required packages
# ape: DNA sequence import, pairwise evolutionary distance matrices, and PCoA helpers
# cluster: silhouette width calculation to evaluate cluster cohesion/separation
# ggplot2: publication-style scatter plots for PCoA visualisation
library(ape)
library(ggplot2)
library(cluster)

setwd("C:/Users/lotti/OneDrive/Desktop/Bristol/Introduction to Bioinformatics/MysteryMeatReport/working_directory0.5")


# read the pre-aligned FASTA file
combined_alignment <- read.dna("aligned1_sequences.fasta", format = "fasta")

# extract outlet metadata from headers
seq_names <- labels(combined_alignment)
outlets <- sapply(strsplit(seq_names, "_"), function(x) paste(x[1], x[2], sep = "_"))
metadata <- data.frame(SequenceID = seq_names, Outlet = as.factor(outlets))

# calculate pairwise distances (JC69) and perform PCoA
jc_dist <- dist.dna(combined_alignment, model = "JC69")
pcoa_result <- cmdscale(jc_dist, k = 10, eig = TRUE)

pcoa_df <- as.data.frame(pcoa_result$points)
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))
pcoa_df$Outlet <- metadata$Outlet
variance <- 100 * pcoa_result$eig / sum(pcoa_result$eig[pcoa_result$eig > 0])

# plot PCoA coloured by food outlet
p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
       y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
       title = "PCoA coloured by Food Outlet", colour = "Food Outlet") +
  theme_classic()

print(p1)

# silhouette analysis to determine optimal k for k-means clustering
pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]
pcoa_dist_matrix <- dist(pcoa_coords)
k_values <- 2:8
mean_silhouette <- numeric(length(k_values))

set.seed(123)
for (i in seq_along(k_values)) {
  km_test <- kmeans(pcoa_coords, centers = k_values[i], nstart = 25)
  sil <- silhouette(km_test$cluster, pcoa_dist_matrix)
  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

plot(k_values, mean_silhouette, type = "b", pch = 19,
     xlab = "Number of clusters (k)", ylab = "Mean silhouette width",
     main = "Silhouette Analysis for Optimal k")

optimal_k <- k_values[which.max(mean_silhouette)]
cat("Optimal number of clusters (k):", optimal_k, "\n")

mean_silhouette[k_values == 5]
print(outlet_cluster_table)

# run k-means and produce second PCoA plot coloured by inferred group
km_optimal <- kmeans(pcoa_coords, centers = optimal_k, nstart = 25)
pcoa_df$Cluster <- factor(km_optimal$cluster)

p2 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Cluster)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
       y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
       title = paste0("PCoA coloured by Inferred Sequence Group (k = ", optimal_k, ")"),
       colour = "Inferred Group") +
  theme_classic()

print(p2)

# compare distribution with food outlet information
outlet_cluster_table <- table(pcoa_df$Outlet, pcoa_df$Cluster)
print(outlet_cluster_table[, "5"])
cluster5_outlets <- rownames(outlet_cluster_table)[outlet_cluster_table[, "5"] > 0]
cat("Outlets associated with Cluster 5:", paste(cluster5_outlets, collapse = ", "), "\n")



# extract PCoA coordinates and cluster assignments
pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]
clusters <- km_optimal$cluster
seq_names <- rownames(pcoa_df)

# loop through each cluster to find the closest sequence to the centroid
representatives <- data.frame(Cluster = integer(), SequenceID = character(), Distance = numeric(), stringsAsFactors = FALSE)

for (cl in unique(clusters)) {
  # subset points belonging to the current cluster
  cluster_points <- pcoa_coords[clusters == cl, ]
  cluster_names <- seq_names[clusters == cl]
  
  # compute the centroid (mean coordinates) for this cluster
  centroid <- colMeans(cluster_points)
  
  # calculate Euclidean distance from each point in the cluster to the centroid
  distances <- sqrt(rowSums((as.matrix(cluster_points) - matrix(centroid, nrow = nrow(cluster_points), ncol = ncol(cluster_points), byrow = TRUE))^2))
  
  # find the sequence with the minimum distance to the centroid
  min_idx <- which.min(distances)
  
  # store the result
  representatives <- rbind(representatives, data.frame(
    Cluster = cl,
    SequenceID = cluster_names[min_idx],
    Distance = distances[min_idx]
  ))
}

print("Representative sequences for each cluster:")
print(representatives)
