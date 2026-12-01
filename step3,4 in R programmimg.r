```{r}
#package that we have to use
if (!require(remotes)) {
  install.packages("remotes")
}
remotes::install_github("evo-palaeo/treesurgeon")
library(treesurgeon)
```
```{r}
#read file
meat_outlet <- read.FASTA("C:/Users/ASUS/Desktop/meat outlet/aligned_sequence.aln-fasta")
```

```{r}
# check overall
meat_outlet
```
```{r}
#visualise the alignment 
image(meat_outlet,
    show.labels = TRUE,
    show.nucs = FALSE,
    cex = 0.3,
    col = c(hcl.colors(n = 4, palette = "zissou"), "grey", "white")
)
```

```{r}
#calculate pairwise
raw_distances <- dist.dna(
  meat_outlet,
  model = "raw"
)
as.matrix(raw_distances)
```
```{r}
#summary distance 
summary(as.vector(raw_distances))
hist(raw_distances, breaks = 50, main = "Pairwise raw distances")
```
#perform PCoA
```{r}
#package that we need
if (!require(ggplot2)) {
  install.packages("ggplot2")
}

library(ggplot2)
```
```{r}
#calculate JC69 distance
jc_dist <- ape::dist.dna(
  meat_outlet,
  model = "JC69"
)
```

```{r}
pcoa_result <- cmdscale(
  jc_dist,
  k = 10,
  eig = TRUE
)
```


```{r}
#visualize PCoA
library(ggplot2)

library(ggplot2)

pcoa_df <- as.data.frame(pcoa_result$points)
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))

# Fix 1: create the outlet column from the sequence names
pcoa_df$outlet <- substr(rownames(pcoa_df), 8, 16)

eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])

# Fix 2: add colour = outlet inside aes()
p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = " The PCoA results, colouring points by food outlet",
    colour = "Outlet"
  ) +
  theme_classic()
p1
```
#k-mean
```{r}
if (!require(cluster)) {
  install.packages("cluster")
}
library(cluster)
```

```{r}
# Extract all 10 PCoA axes for clustering
pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]
# Calculate Euclidean distances in the PCoA space
pcoa_dist <- dist(pcoa_coords)

# Test different numbers of clusters
k_values <- 2:10
mean_silhouette <- numeric(length(k_values))

for (i in seq_along(k_values)) {

  km_test <- kmeans(
    pcoa_coords,
    centers = k_values[i],
    nstart = 25
  )

  sil <- silhouette(km_test$cluster, pcoa_dist)

  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

# Plot the results
plot(
  k_values,
  mean_silhouette,
  type = "b",
  pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "Mean silhouette width",
  main = "Choosing the Number of Clusters"
)
```
```{r}
# Select the number of clusters with the highest mean silhouette width
optimal_k <- k_values[which.max(mean_silhouette)]

# Rerun k-means using the optimal number of clusters
set.seed(123)

km_optimal <- kmeans(
  pcoa_coords,
  centers = optimal_k,
  nstart = 25
)

# Store cluster assignments
pcoa_df$Clusters <- factor(km_optimal$cluster)
```

```{r}
library(ggplot2)
#Points colured by kmeans cluster
ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "K-means Clustering of meat outlet Sequences",
    colour = "Cluster"
  ) +
  theme_classic()
```
```{r}
# Added to answer the last part of question 2
# Cross-tabulation: how many sequences of each cluster are in each outlet
cluster_by_outlet <- table(Outlet = pcoa_df$outlet, Cluster = pcoa_df$Clusters)
cluster_by_outlet

# Number of sequences per cluster
table(pcoa_df$Clusters)

# Bar chart showing the distribution of clusters in each outlet
ggplot(pcoa_df, aes(x = outlet, fill = Clusters)) +
  geom_bar() +
  labs(x = "Food outlet", y = "Number of sequences",
       title = "Sequence groups found at each outlet", fill = "Cluster") +
  theme_classic()
```
#3. Select representative sequence
```{r}
dm <- as.matrix(jc_dist)          # JC69 distance matrix used for the PCoA

# 1) Find the medoid of each cluster + look at the 3 closest to the centre
candidates <- list()
for (g in levels(pcoa_df$Clusters)) {
  members <- rownames(pcoa_df)[pcoa_df$Clusters == g]
  sub_dm  <- dm[members, members, drop = FALSE]
  mean_d  <- sort(rowMeans(sub_dm))          # the lower, the closer to the cluster centre
  candidates[[g]] <- names(mean_d)[1:min(3, length(mean_d))]
}
candidates

# 2) Check quality from the original (unaligned) sequences
library(ape)
orig <- read.dna("C:/Users/ASUS/Desktop/meat outlet/all_sequences.fasta", format = "fasta")
quality <- data.frame(
  name   = names(orig),
  length = sapply(orig, length),
  n_amb  = sapply(orig, function(s) sum(!(as.character(s) %in% c("a", "c", "g", "t"))))
)
quality[quality$name %in% unlist(candidates), ]

# 3) Cluster tightness: maximum within-cluster distance
for (g in levels(pcoa_df$Clusters)) {
  members <- rownames(pcoa_df)[pcoa_df$Clusters == g]
  cat("Cluster", g, "n =", length(members),
      " max within-group distance =",
      round(max(dm[members, members]), 3), "\n")
}

# 4) Choose representatives (start with the first of each cluster, then adjust based on the quality check)
representatives <- sapply(candidates, function(x) x[1])
representatives

# 5) Save the original sequences of the representatives for the ORF step (Python)
write.dna(orig[representatives], "representatives.fasta",
          format = "fasta", nbcol = -1, colsep = "")
```


```{r}

# ============================================================
# Step4 SELECT REPRESENTATIVE SEQUENCES

library(ape)

# 1. Prepare JC69 distance matrix
dm <- as.matrix(jc_dist)

# Check that sequence names match
stopifnot(all(rownames(pcoa_df) %in% rownames(dm)))
stopifnot(all(rownames(pcoa_df) %in% colnames(dm)))

# 2. Find the three closest candidates to the medoid
candidates <- list()

for (g in levels(pcoa_df$Clusters)) {

  members <- rownames(pcoa_df)[pcoa_df$Clusters == g]

  sub_dm <- dm[members, members, drop = FALSE]

  mean_d <- sort(rowMeans(sub_dm, na.rm = TRUE))

  candidates[[g]] <- names(mean_d)[
    1:min(3, length(mean_d))
  ]
}

cat("\nMedoid candidates per cluster:\n")
print(candidates)


# 3. Load original unaligned DNA sequences
orig <- read.dna(
  "C:/Users/ASUS/Desktop/meat outlet/all_sequences.fasta",
  format = "fasta"
)

# Check sequence names
stopifnot(all(unlist(candidates) %in% names(orig)))


# 4. Assess sequence quality
quality <- data.frame(
  name = names(orig),

  length = sapply(orig, length),

  n_amb = sapply(orig, function(s) {
    x <- toupper(as.character(s))
    sum(!(x %in% c("A", "C", "G", "T")))
  })
)

# Display quality of candidate sequences
cat("\nCandidate sequence quality:\n")

print(
  quality[quality$name %in% unlist(candidates), ]
)


# 5. Calculate maximum within-cluster distance
cat("\nWithin-cluster distance:\n")

for (g in levels(pcoa_df$Clusters)) {

  members <- rownames(pcoa_df)[pcoa_df$Clusters == g]

  max_dist <- max(
    dm[members, members],
    na.rm = TRUE
  )

  cat(
    "Cluster", g,
    "| n =", length(members),
    "| Maximum distance =", round(max_dist, 3),
    "\n"
  )
}


# 6. Select representative sequences
# Select the medoid (lowest mean distance) of each cluster

representatives <- sapply(
  candidates,
  function(x) x[1]
)

cat("\nSelected representative sequences:\n")
print(representatives)


# 7. Export original representative DNA sequences
write.dna(
  orig[representatives],
  file = "representatives.fasta",
  format = "fasta",
  nbcol = -1,
  colsep = ""
)

cat("\nRepresentative sequences exported successfully!\n")

```