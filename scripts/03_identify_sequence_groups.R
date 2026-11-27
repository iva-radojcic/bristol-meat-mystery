# load packages
library(ape)
library(ggplot2)
library(cluster)
library(RColorBrewer)
library(patchwork)

# colour palettes
group_colours <- brewer.pal(5, "Dark2")
outlet_colours <- brewer.pal(8, "Set2")

# read in aligned sequences 
aligned_sequences <- read.dna("data/all_sequences_aligned.fasta", format = "fasta")

# get sequence IDs from FASTA headers
sequence_ids <- rownames(aligned_sequences)

# get outlet name from sequence IDs (everything before "_seq")
outlet <- sub("_seq.*", "", sequence_ids)

# make a table of IDs and outlets 
sequence_info <- data.frame(sequence_id = sequence_ids, outlet = outlet)

# calculate JC69 distances - default: columns with gaps removed (2,888 of 3,927 sites kept)
jc_dist <- dist.dna(aligned_sequences, model = "JC69")

# calculate JC69 distances with pairwise deletion to see if keeping gap positions changes the distances
jc_dist_pairwise <- dist.dna(aligned_sequences, model = "JC69", pairwise.deletion = TRUE)

# compare the two distance matrices
cor(jc_dist, jc_dist_pairwise)

# both versions are almost the same (correlation 0.999), so I'm using jc_dist (gaps removed) for the rest of the analysis

# see range of JC69 distances between sequences
range(jc_dist)

# perform PCoA, keeping the first ten axes
pcoa_result <- cmdscale(jc_dist, k = 10, eig = TRUE)

# extract PCoA coordinates
pcoa_df <- as.data.frame(pcoa_result$points)

# name the first ten coordinate axes
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))

# add sequence IDs and outlets to the PCoA table
pcoa_df$sequence_id <- rownames(pcoa_df)
pcoa_df$outlet <- sequence_info$outlet[match(pcoa_df$sequence_id, sequence_info$sequence_id)]

# calculate percentages from positive eigenvalues (how much of the spread between the sequences that axis captures)
eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])

# variation explained by the 10 axes used for clustering
sum(variance[1:10])

# plot PCoA1 against PCoA2, coloured by outlet
p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA: Axes 1 and 2",
    colour = "Outlet"
  ) +
  theme_classic() +
  scale_colour_manual(values = outlet_colours)

# plot PCoA3 against PCoA4, coloured by outlet
p2 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, colour = outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    title = "PCoA: Axes 3 and 4",
    colour = "Outlet"
  ) +
  theme_classic() +
  scale_colour_manual(values = outlet_colours)

# make the output folders
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/groups", recursive = TRUE, showWarnings = FALSE)

# combine outlet plots into one figure and save (fig 1)
fig_outlet <- p1 + p2 + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a")
fig_outlet
ggsave("results/figures/pcoa_by_outlet.png", fig_outlet, width = 10, height = 4.5, dpi = 300)

# extract all 10 PCoA axes for clustering
pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]

# calculate Euclidean distances in the PCoA space
pcoa_dist <- dist(pcoa_coords)

# test different numbers of clusters
set.seed(711)
k_values <- 2:10
mean_silhouette <- numeric(length(k_values))

for (i in seq_along(k_values)) {
  km_test <- kmeans(pcoa_coords, centers = k_values[i], nstart = 25)
  sil <- silhouette(km_test$cluster, pcoa_dist)
  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

# mean silhouette width for each k
data.frame(k = k_values, mean_silhouette = round(mean_silhouette, 3))

# plot the results
plot(
  k_values,
  mean_silhouette,
  type = "b",
  pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "Mean silhouette width",
  main = "Choosing the Number of Clusters"
)

# select the number of clusters with the highest mean silhouette width
optimal_k <- k_values[which.max(mean_silhouette)]

# rerun k-means using the optimal number of clusters
set.seed(711)
km_optimal <- kmeans(pcoa_coords, centers = optimal_k, nstart = 25)

# store cluster assignments
pcoa_df$Clusters <- factor(km_optimal$cluster)

# check silhouette widths for the final clusters
sil_optimal <- silhouette(km_optimal$cluster, pcoa_dist)
summary(sil_optimal)
sum(sil_optimal[, "sil_width"] < 0)

# count sequences from each outlet in each cluster (with totals)
outlet_cluster_table <- addmargins(table(pcoa_df$outlet, pcoa_df$Clusters))
outlet_cluster_table

# save the table as a CSV (table 1)
write.csv(as.data.frame.matrix(outlet_cluster_table), "results/groups/outlet_group_table.csv")

# plot PCoA1 against PCoA2, coloured by cluster
p3 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA: Axes 1 and 2",
    colour = "Group"
  ) +
  theme_classic() +
  scale_colour_manual(values = group_colours)

# plot PCoA3 against PCoA4, coloured by cluster
p4 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    title = "PCoA: Axes 3 and 4",
    colour = "Group"
  ) +
  theme_classic() +
  scale_colour_manual(values = group_colours)

# combine group plots into one figure and save (fig 2)
fig_group <- p3 + p4 + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a")
fig_group
ggsave("results/figures/pcoa_by_group.png", fig_group, width = 10, height = 4.5, dpi = 300)

# selecting representative sequences from each group
# turn JC69 distances into matrix
jc_matrix <- as.matrix(jc_dist)

# make an empty table for the representatives (row =  group)
representatives <- data.frame(group = levels(pcoa_df$Clusters), sequence_id = NA,
                              length = NA, max_length_in_group = NA)

# find the mediod of each group (sequence with the smallest total distance to the rest of its group)
for (i in 1:nrow(representatives)) {
  group_ids <- pcoa_df$sequence_id[pcoa_df$Clusters == representatives$group[i]]
  group_dists <- jc_matrix[group_ids, group_ids, drop = FALSE]
  representatives$sequence_id[i] <- names(which.min(rowSums(group_dists)))
}

# count sequence lengths without gaps
sequence_length <- rowSums(as.character(aligned_sequences) != "-")

# compare each representative's length with the longest sequence in its group - good representative should also be close to full length 
representatives$length <- sequence_length[representatives$sequence_id]
representatives$max_length_in_group <- tapply(sequence_length[pcoa_df$sequence_id], pcoa_df$Clusters, max)

representatives

# save representative sequences for step 4 (python)
# extract the aligned DNA of each representative sequence from the full alignment 
representative_sequences <- aligned_sequences[representatives$sequence_id, ]

# rename sequences as ID_groupN 
rownames(representative_sequences) <- paste0(representatives$sequence_id, "_group", representatives$group)

# save representative sequences as a FASTA file 
# NOTE: sequences still have gaps -> need to remove in python 
write.FASTA(representative_sequences, file = "results/groups/representative_sequences.fasta")
