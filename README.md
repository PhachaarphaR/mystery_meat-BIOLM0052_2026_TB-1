# mystery_meat-BIOLM0052_2026_TB-1
All of this code is for mystery meat exercise in BIOLM0052_2026_TB-1

## 1. stucture of this Repository

```
.
├── README.md       
├── all script                   
|    ├── 01
|    ├── 02
|    └── 03
├──  another file that have been done in this pipeline  


```

## 2. Software Dependencies

| Program | version |
|---|---|
| R | 4.6.1 |
| Python   | 3.14.6|
Alignment for step2:https://www.ebi.ac.uk/jdispatcher/msa/clustalo (Clustal omega)
Alignment for step8:https://www.ebi.ac.uk/jdispatcher/msa/mafft/summary?jobId=mafft-I20261201-135610-0112-69679843-p1m (MAFT MSA)
** output format in parameter use:pearson/Fasta
            

## 3. all of code
#step1 in bash (do the tag header)
```bash
cd "/drives/c/Users/ASUS/Desktop/meat outlet"
ls
mkdir -p scripts
cat > scripts/01_prepare_data.sh << 'EOF'
#!/bin/bash
mkdir -p work
for file in outlet_*/*.fasta
do
  outlet=$(dirname "$file")
  name=$(basename "$file" .fasta)
  sed "s/>.*/&_$outlet/" "$file" > "work/${name}_${outlet}.fasta"
done
cat work/*.fasta > all_sequences.fasta
grep -c ">" all_sequences.fasta
EOF
```
#step2. align DNA in clustal omega


#Step3,4. Calculate distance,PCoA,K-means group and find representative in each group
```
#package that we have to use
if (!require(remotes)) {
  install.packages("remotes")
}
remotes::install_github("evo-palaeo/treesurgeon")
library(treesurgeon)

#read file
meat_outlet <- read.FASTA("C:/Users/ASUS/Desktop/meat outlet/aligned_sequence.aln-fasta")

# check overall
meat_outlet

#visualise the alignment 
image(meat_outlet,
    show.labels = TRUE,
    show.nucs = FALSE,
    cex = 0.3,
    col = c(hcl.colors(n = 4, palette = "zissou"), "grey", "white")
)

#calculate pairwise
raw_distances <- dist.dna(
  meat_outlet,
  model = "raw"
)
as.matrix(raw_distances)

#summary distance 
summary(as.vector(raw_distances))
hist(raw_distances, breaks = 50, main = "Pairwise raw distances")

#perform PCoA

#package that we need
if (!require(ggplot2)) {
  install.packages("ggplot2")
}

library(ggplot2)

#calculate JC69 distance
jc_dist <- ape::dist.dna(
  meat_outlet,
  model = "JC69"
)

pcoa_result <- cmdscale(
  jc_dist,
  k = 10,
  eig = TRUE
)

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

#k-mean

if (!require(cluster)) {
  install.packages("cluster")
}
library(cluster)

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

#3. Select representative sequence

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

#step5. find ORF and protein
```
from collections import defaultdict
from Bio.SeqRecord import SeqRecord
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio import SeqIO

# Input FASTA file
input_file = r"C:\Users\ASUS\Desktop\meat outlet\representatives.fasta"

# Read FASTA sequences
sequences = list(SeqIO.parse(input_file, "fasta"))

# Check number of sequences
print("Number of sequences:", len(sequences))

# Display sequence information
for record in sequences:
    print("ID:", record.id)
    print("Length:", len(record.seq))
    print("Sequence:", record.seq[:60])
    print()
# check the sequence and its reverse complement

input_file = r"C:\Users\ASUS\Desktop\meat outlet\representatives.fasta"

sequences = list(SeqIO.parse(input_file, "fasta"))

for record in sequences:
    dna = record.seq
    reverse_dna = dna.reverse_complement()

    print("Sequence:", record.id)
    print("Forward strand:", dna[:60])
    print("Reverse complement:", reverse_dna[:60])
    print()

# predicting ORFs in the sequences

input_file = r"C:\Users\ASUS\Desktop\meat outlet\representatives.fasta"

sequences = list(SeqIO.parse(input_file, "fasta"))

# Bacterial genetic code (table 11)
table = CodonTable.unambiguous_dna_by_id[11]

start_codons = table.start_codons
stop_codons = table.stop_codons

orf_candidates = []

for record in sequences:

    dna = record.seq.upper()

    # Check both strands
    strands = {
        "+": dna,
        "-": dna.reverse_complement()
    }

    for strand_name, strand_seq in strands.items():

        # Check three reading frames
        for frame in range(3):

            for start in range(frame, len(strand_seq) - 2, 3):

                codon = str(strand_seq[start:start+3])

                if codon not in start_codons:
                    continue

                # Find the first in-frame stop codon
                for end in range(start + 3, len(strand_seq) - 2, 3):

                    stop = str(strand_seq[end:end+3])

                    if stop in stop_codons:

                        dna_orf = strand_seq[start:end+3]

                        protein = dna_orf.translate(
                            table=11,
                            cds=True
                        )

                        orf_candidates.append({
                            "sequence_id": record.id,
                            "strand": strand_name,
                            "frame": frame + 1,
                            "start": start,
                            "end": end + 3,
                            "length": len(dna_orf),
                            "protein": str(protein),
                            "dna": str(dna_orf)
                        })

                        break

# Display ORF candidates
for i, orf in enumerate(orf_candidates):

    print("\nORF:", i + 1)
    print("Sequence:", orf["sequence_id"])
    print("Strand:", orf["strand"])
    print("Frame:", orf["frame"])
    print("DNA length:", orf["length"])
    print("Protein:", orf["protein"])

print("\nTotal ORFs found:", len(orf_candidates))

# Save ORF candidates to a FASTA file

output_records = []

for i, orf in enumerate(orf_candidates):

    record = SeqRecord(
        Seq(orf["protein"]),
        id=f"{orf['sequence_id']}_ORF{i+1}",
        description=(
            f"strand={orf['strand']} "
            f"frame={orf['frame']} "
            f"length={orf['length']}"
        )
    )

    output_records.append(record)

output_file = r"C:\Users\ASUS\Desktop\meat outlet\orf_candidates.fasta"

SeqIO.write(
    output_records,
    output_file,
    "fasta"
)

print("Saved to:", output_file)
# select ORF from the candidates


# Group ORF candidates by representative
grouped_orfs = defaultdict(list)

for orf in orf_candidates:
    grouped_orfs[orf["sequence_id"]].append(orf)

# Select the longest ORF for each representative
selected_orfs = []

for sequence_id, orfs in grouped_orfs.items():

    best_orf = max(orfs, key=lambda x: x["length"])

    selected_orfs.append(best_orf)

    print("\nRepresentative:", sequence_id)
    print("Selected ORF length:", best_orf["length"])
    print("Strand:", best_orf["strand"])
    print("Frame:", best_orf["frame"])
    print("Protein:", best_orf["protein"])

print("\nTotal selected ORFs:", len(selected_orfs))

# Save selected ORFs to a FASTA file


selected_records = []

for orf in selected_orfs:

    record = SeqRecord(
        Seq(orf["protein"]),
        id=orf["sequence_id"],
        description=(
            f"strand={orf['strand']} "
            f"frame={orf['frame']} "
            f"length={orf['length']}"
        )
    )

    selected_records.append(record)

output_file = r"C:\Users\ASUS\Desktop\meat outlet\selected_orfs.fasta"

SeqIO.write(selected_records, output_file, "fasta")

print("Number of selected ORFs:", len(selected_records))
print("Saved to:", output_file)
```
#step6,7.BLASTP and get references

#step8.Align protein 

#step9. phylogenetic tree in R programming

```{r}
# Load packages for sequence distance, tree inference, and plotting
library(ape)
library(phangorn)
library(phytools)

aln_file <- "C:/Users/ASUS/Desktop/meat outlet/Maft_align.aln-fasta"

# Read the aligned amino acid FASTA file (already returns an AAbin object)
aln_fa <- read.FASTA(aln_file, type = "AA")

length(aln_fa)
names(aln_fa)

# 1. Check whether all 21 sequences have the same length
table(lengths(aln_fa))

# 2. Convert AAbin to an alignment matrix and compute evolutionary distances
aln_mat <- as.matrix(aln_fa)
prot_dist <- dist.aa(aln_mat)
nj_tree <- nj(prot_dist)

# 3. Inspect all tip labels to set outgroup_label
nj_tree$tip.label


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


## 4. Parameters Used

The main parameters used in this project are summarised below.

| Parameter | Value | Where it was used / Reason |
|---|---|---|
| Random seed | 123 | Used in K-means clustering and bootstrap analysis to make the results reproducible. |
| Number of PCoA dimensions | 10 | The first 10 PCoA axes were used as input for K-means clustering to retain information from the distance matrix. |
| Number of clusters (k) | 2–10 (tested) | Different numbers of clusters were tested, and the optimal k was selected based on the highest mean silhouette width. |
| Number of initialisations | 25 | Used in K-means to reduce the effect of random initial cluster assignments. |
| Distance model | JC69 | Used to calculate evolutionary distances between DNA sequences for PCoA and representative sequence selection. |
| Distance model for initial comparison | Raw distance | Used to calculate the proportion of nucleotide differences between aligned DNA sequences. |
| Genetic code | Bacterial and archaeal code (Table 11) | Used for ORF prediction and protein translation. |
| ORF selection | Longest ORF per representative sequence | The longest predicted ORF was selected as the most likely protein-coding region for each representative sequence. |
| Protein substitution model | LG | Used for Maximum Likelihood phylogenetic tree construction. |
| Bootstrap replicates | 100 | Used to assess the support for branches in the Maximum Likelihood tree. |
| Outgroup | *Escherichia coli* | Used to root the phylogenetic tree. |

No train/test split was used because the project focused on sequence analysis, clustering and phylogenetic reconstruction rather than predictive model training.

## 5. Manual Steps

The analysis was carried out using a combination of Bash, R, Python and online bioinformatics tools. The following steps describe the workflow in the order they were performed.

1. **Sequence preparation:** A Bash script was used to add outlet information to each FASTA sequence header. The sequences from all eight outlets were then combined into a single FASTA file for further analysis.

2. **DNA sequence alignment:** The combined DNA FASTA file was uploaded to [Clustal Omega](https://www.ebi.ac.uk/jdispatcher/msa/clustalo) for multiple sequence alignment. The aligned sequences were downloaded in FASTA format and used as input for the R analysis.

3. **Pairwise distance calculation and PCoA:** The aligned DNA sequences were analysed in RStudio. Pairwise distances were calculated using both the raw and JC69 models. The JC69 distance matrix was then used to perform Principal Coordinates Analysis (PCoA), retaining ten dimensions. The results were visualised to examine the distribution of sequences from different food outlets.

4. **K-means clustering and representative sequence selection:** K-means clustering was performed using the ten PCoA axes. Different numbers of clusters (k = 2–10) were tested, and the mean silhouette width was used to determine the optimal number of clusters. After clustering, representative sequence candidates were identified based on their mean pairwise distances within each cluster. The three closest candidates were examined, and their original sequence lengths and numbers of ambiguous nucleotides were checked. The medoid of each cluster was then selected, and the corresponding original DNA sequences were exported in FASTA format.

5. **ORF prediction and protein translation:** A Python script using Biopython was used to identify open reading frames (ORFs) in the representative DNA sequences. Both forward and reverse-complement strands were examined across all three reading frames using the bacterial genetic code (Table 11). The ORF candidates were translated into protein sequences, and the longest ORF from each representative sequence was selected and saved in FASTA format.

6. **Protein identification using BLASTP:** The selected protein sequences were submitted to BLASTP to search for similar proteins in the reference database. The search results were examined to identify potential matches and their functional annotations.

7. **Reference sequence selection:** Reference sequences were selected from the BLASTP results for each representative protein. The selection was based on percentage identity, query coverage and E-value, while also considering taxonomic diversity and the quality of functional annotations. These sequences were used for the subsequent phylogenetic analysis.

8. **Protein sequence alignment:** The selected representative proteins and reference sequences were uploaded to [MAFFT](https://www.ebi.ac.uk/jdispatcher/msa/mafft/summary?jobId=mafft-I20261201-135610-0112-69679843-p1m) for multiple sequence alignment. The aligned protein sequences were downloaded in FASTA format and used as input for phylogenetic analysis in R.

9. **Phylogenetic tree construction:** The aligned protein sequences were analysed in R using the `ape` and `phangorn` packages. A neighbour-joining (NJ) tree was first constructed based on amino acid distances and rooted using *Escherichia coli* as the outgroup. Maximum likelihood (ML) analysis was then performed using the LG substitution model with nearest-neighbour interchange (NNI) optimisation. Bootstrap analysis with 100 replicates was conducted to assess branch support. Finally, the rooted ML tree was plotted with sequence labels and bootstrap values and saved as a PNG file.

## 6. Main Results

The analysis grouped the bacterial DNA sequences collected from eight meat outlets in Bristol city centre into five clusters using K-means clustering. The number of clusters was selected based on the mean silhouette width. The PCoA plot was used to visualise the genetic differences between sequences and their distribution according to food outlet.

The distribution of clusters showed that most clusters contained sequences from all eight outlets. However, Cluster 5 was only represented by sequences from Outlets 1 and 2. This suggests that some bacterial sequence groups were more widely distributed across the sampled outlets, while others were only detected in a smaller number of locations.

One representative sequence was selected from each cluster using the medoid approach, which identifies the sequence with the lowest average distance to other members of the same cluster. Five representative sequences were therefore obtained for further analysis.

ORF prediction was performed on both DNA strands and across all six reading frames using the bacterial genetic code (Table 11). A total of 959 ORF candidates were identified. The longest ORF from each representative sequence was selected for protein identification. The selected ORFs were located on the forward strand in reading frame 1, with lengths ranging from approximately 3,550 to 3,615 nucleotides.

BLASTP analysis identified the protein as RpoB, the β subunit of DNA-directed RNA polymerase. This protein is involved in bacterial transcription and was used to investigate the evolutionary relationships between the representative sequences and reference organisms.

Finally, a phylogenetic tree was constructed using both Neighbour-Joining (NJ) and Maximum Likelihood (ML) methods. The ML tree was estimated using the LG substitution model, with 100 bootstrap replicates to assess branch support. *Escherichia coli* was used as the outgroup to root the tree.

The phylogenetic analysis included reference organisms from several bacterial groups, including *Lactiplantibacillus*, *Brachybacterium*, *Micrococcus*, *Bifidobacterium* and *Listeria*. The tree provided a way to compare the representative sequences with known bacterial taxa and investigate their possible evolutionary relationships.

## 7. Reflection: Reasons for Choosing the Tools and Analytical Methods

### 7.1 Why These Tools Were Chosen

Python and R were used because they provide different advantages for biological sequence analysis.

Python was used for ORF prediction and protein translation. The Biopython library made it possible to read FASTA files, examine DNA sequences, generate reverse complements and translate coding regions using the bacterial genetic code. This was more flexible than manually identifying ORFs, particularly when searching both strands and all six reading frames.

R was used for distance calculation, PCoA, clustering and phylogenetic analysis. Packages such as `ape`, `phangorn`, `phytools` and `ggplot2` provided the functions needed for sequence analysis and visualisation. R was also useful for comparing clusters and displaying the distribution of sequences across different food outlets.

Clustal Omega and MAFFT were selected for multiple sequence alignment. Clustal Omega was used for the initial DNA alignment, while MAFFT was used for protein alignment before phylogenetic reconstruction. Using online alignment tools also avoided the need to develop a separate alignment algorithm.

### 7.2 Why These Analytical Methods Were Chosen

Pairwise genetic distances were calculated to measure sequence differences. Raw distance was initially used to examine the overall variation between sequences, while the JC69 model was used for PCoA. JC69 accounts for nucleotide substitutions by assuming equal substitution rates between different nucleotide types. Although this model is relatively simple, it provided a consistent distance measure for the subsequent analysis.

PCoA was chosen to convert the distance matrix into a smaller number of dimensions, making it easier to visualise genetic relationships between sequences. The first 10 PCoA axes were then used for K-means clustering.

K-means was selected because it is a straightforward method for grouping sequences based on their positions in PCoA space. To choose the number of clusters, different values of k were tested from 2 to 10. The mean silhouette width was used to compare the clustering results, with the highest value used to determine the optimal number of clusters.

The medoid approach was used to select representative sequences because it identifies an actual sequence from each cluster rather than calculating an artificial average sequence. This was important because the selected sequences needed to be used in the subsequent ORF prediction and protein analysis.

For ORF prediction, both DNA strands and all six reading frames were examined using the bacterial genetic code (Table 11). The longest ORF was selected for each representative sequence to identify a likely protein-coding region for further investigation. BLASTP was then used to compare the predicted protein sequences against known protein sequences.

For phylogenetic analysis, both NJ and ML methods were used. NJ provided an initial tree based on evolutionary distances, while ML was used for the final tree because it estimates the tree that best explains the observed sequence data under a specified substitution model. The LG model was selected for amino acid sequence analysis, and bootstrap resampling was performed to assess the reliability of the inferred branches.

### 7.3 Important Methodological Decisions

One important decision was to use aligned DNA sequences for distance calculation and clustering, as alignment allows corresponding nucleotide positions to be compared between sequences.

The number of clusters was not chosen arbitrarily. Instead, K-means was tested using values of k from 2 to 10, and the mean silhouette width was used to identify the most suitable grouping.

When selecting representative sequences, the medoid candidates were ranked according to their mean distance from other sequences in the same cluster. The original, unaligned sequences were then checked for their length and ambiguous nucleotide content. This helped avoid selecting sequences with poor quality when a suitable alternative was available.

For ORF prediction, the search included both the forward strand and reverse complement. This was necessary because protein-coding genes can occur on either DNA strand. The longest ORF for each representative sequence was selected to reduce the number of candidate proteins taken forward to BLASTP analysis.

Reference protein sequences were selected using percentage identity, query coverage, E-value and taxonomic information. This helped ensure that the references were not selected based on sequence similarity alone.

### 7.4 Limitations and Possible Improvements

There are several limitations to this analysis.

First, the clustering results depend on the quality of the DNA sequence alignment and the distance model used. JC69 is a relatively simple substitution model and assumes equal substitution rates between nucleotide types. More complex models could be tested to determine whether they produce different distance estimates or clustering patterns.

Second, K-means assumes that clusters can be represented by their centroids in the selected PCoA space. The results may therefore be affected by the choice of dimensions and the number of clusters. Other clustering methods, such as hierarchical clustering, could be compared with K-means to assess whether the same sequence groups are recovered.

Third, selecting the longest ORF does not guarantee that it is the correct biological coding region. Some long ORFs may occur by chance, and other coding regions may be shorter. Additional checks using conserved protein domains, gene annotation and more detailed BLASTP comparisons could improve confidence in the identification.

Another limitation is that the phylogenetic analysis was based on a single protein, RpoB. Although this protein is useful for studying bacterial relationships, a tree based on one gene may not fully represent the evolutionary history of the whole organism. Some closely related bacterial species may also be difficult to distinguish using this protein alone.

If more time were available, I would compare the results using different distance models and clustering methods. I would also include additional conserved genes or use a multi-gene phylogenetic approach to improve the reliability of bacterial identification. Finally, more reference sequences from closely related bacterial species could be included to provide better taxonomic resolution.
### 8.List of Prompts

The following are examples of prompts used during the assignment.

**1. Project planning**

- "Help me plan this bioinformatics assignment. How many days should I spend on it, how many hours should I work each day, and what should I do each day?"
- "What topics should I read more about to understand the methods used in this assignment? Can you also suggest some relevant research papers?"

**2. Coding support**

- "I got this error when running my R/Python code. Can you explain what it means, why it happened and how I can fix it?"
- "Can you explain this code line by line? I want to understand what each function does and why it is needed in my analysis."
- "Can you explain how this R/Python function works and what its output means?"

**3. English writing**

- "Can you check the spelling and grammar of this paragraph? Please keep my original meaning and writing style."
- "Is there a better English word or expression for this sentence? I want it to sound natural but still be suitable for a scientific report."

**4. GitHub organisation**

- "How should I organise my GitHub repository for this bioinformatics project? I have Bash, R and Python scripts, FASTA files, figures and tables."
- "Can you help me organise the README so that someone reading my GitHub repository can understand what I did and follow the steps of my analysis?"
