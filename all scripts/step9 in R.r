```{r}
# Load packages for sequence distance, tree inference, and plotting
library(ape)
library(phangorn)
library(phytools)
```



```{r}
aln_file <- "C:/Users/ASUS/Desktop/meat outlet/Maft_align.aln-fasta"

# Read the aligned amino acid FASTA file (already returns an AAbin object)
aln_fa <- read.FASTA(aln_file, type = "AA")
```
```{r}
length(aln_fa)
names(aln_fa)
```
# 1. Check whether all 21 sequences have the same length
table(lengths(aln_fa))

# 2. Convert AAbin to an alignment matrix and compute evolutionary distances
aln_mat <- as.matrix(aln_fa)
prot_dist <- dist.aa(aln_mat)
nj_tree <- nj(prot_dist)

# 3. Inspect all tip labels to set outgroup_label
nj_tree$tip.label

```{r}
# Root the NJ tree using the selected outgroup
outgroup_label <- "WP_526808798.1 DNA-directed RNA polymerase subunit beta [Escherichia coli]"
og_idx <- which(nj_tree$tip.label == outgroup_label)
nj_rooted <- root(nj_tree, outgroup = og_idx, resolve.root = TRUE)

plot(nj_rooted, cex = 0.75, no.margin = TRUE,
     main = "Rooted NJ Tree (Amino Acid Distances)")

# Read/prepare amino acid phyDat object for Maximum Likelihood estimation
pdat_prot <- read.phyDat(aln_file, format = "fasta", type = "AA")

# Fit initial likelihood and optimise tree topology/branch lengths under LG model
fit_init <- pml(nj_rooted, data = pdat_prot, model = "LG")
fit_ml <- optim.pml(fit_init, rearrangement = "NNI", optNni = TRUE)

# Root the optimised ML tree with the outgroup
ml_rooted <- root(fit_ml$tree, outgroup = outgroup_label, resolve.root = TRUE)

# Assess branch support using bootstrap resampling
set.seed(123)
bs_reps <- bootstrap.pml(fit_ml, bs = 100, multicore = FALSE, optNni = TRUE,
                         control = pml.control(trace = 0))
ml_rooted <- plotBS(ml_rooted, bs_reps, p = 0, type = "none", digits = 2)

# Plot final rooted ML tree with tip labels and bootstrap support values
par(mar = c(2, 2, 3, 12))
plot(ml_rooted, cex = 0.75, no.margin = FALSE,
     main = "Rooted ML Tree (LG Model, rpoB)")
nodelabels(text = ml_rooted$node.label, col = "darkred", cex = 0.65, frame = "none")
```
```{r}

tree_plot <- ml_rooted

# Clean sequence labels
tree_plot$tip.label <- gsub(
  " strand=.*$",
  "",
  tree_plot$tip.label
)

# Remove underscores before outlet number
tree_plot$tip.label <- gsub(
  "_(outlet)_([0-9]+)",
  "_\\1\\2",
  tree_plot$tip.label
)

# Extract accession ID
acc_id <- sub("^(\\S+).*", "\\1", tree_plot$tip.label)

# Extract species name from square brackets
sp_name <- sub("^.*\\[(.*)\\].*$", "\\1", tree_plot$tip.label)

# Format final labels
tree_plot$tip.label <- ifelse(
  grepl("\\[.*\\]", tree_plot$tip.label),
  paste0(sp_name, " (", acc_id, ")"),
  acc_id
)

# Helper to draw tree
draw_clean_tree <- function(right_mar = 24, x_expand = 1.6, label_cex = 0.78) {
  par(mar = c(1.5, 1.5, 1.5, right_mar))
  
  max_x <- max(node.depth.edgelength(tree_plot))
  
  plot(
    tree_plot,
    cex = label_cex,
    font = 3,
    no.margin = FALSE,
    label.offset = max_x * 0.02,
    x.lim = c(0, max_x * x_expand)
  )
  
  # Add bootstrap values
  bs_vals <- suppressWarnings(as.numeric(tree_plot$node.label))
  show_bs <- !is.na(bs_vals) & bs_vals >= 0.70
  
  if (any(show_bs)) {
    nodelabels(
      text = round(bs_vals[show_bs], 2),
      node = which(show_bs) + Ntip(tree_plot),
      col = "grey30",
      cex = label_cex * 0.8,
      frame = "none",
      adj = c(1.15, -0.35)
    )
  }
}

# 1. Show tree in RStudio Plots pane
draw_clean_tree(right_mar = 22, x_expand = 1.5, label_cex = 0.75)

# 2. Save full PNG file
png("C:/Users/ASUS/Desktop/meat outlet/ml_tree_clean.png",
  width = 2000,
  height = 1200,
  res = 150
)

draw_clean_tree(right_mar = 28, x_expand = 1.7, label_cex = 0.8)

dev.off()

```