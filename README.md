# mystery_meat-BIOLM0052_2026_TB-1
All of this code is for mystery meat exercise in BIOLM0052_2026_TB-1

## 1. โครงสร้าง Repository

```
.
├── README.md
├── data/
│   ├── raw/                
│   └── processed/         
├── all script                   
│   ├── 01_clean_data.py
│   ├── 02_analysis.py
│   └── 03_visualize.py
└── outputs/
    ├── figures/
    └── tables/
```

## 2. Software Dependencies

| Program | version |
|---|---|
| R | 4.6.1 |
| Python   | 3.14.6|
Alignment for step2:https://www.ebi.ac.uk/jdispatcher/msa/clustalo (Clustal omega)
Alignment for step8:https://www.ebi.ac.uk/jdispatcher/msa/mafft/summary?jobId=mafft-I20261201-135610-0112-69679843-p1m (MAFT MSA)
** output format in parameter use:pearson/Fasta
            

ระบบปฏิบัติการที่ทดสอบ: (เช่น Windows 11, macOS 14, Ubuntu 22.04)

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

```
#step5. find ORF and protein
```
```
#step6,7.BLASTP and get references

#step8.Align protein 

#step9. phylogenetic tree in R programming
```
```

ผลลัพธ์จะอยู่ที่ `outputs/` เวลารันทั้งหมดโดยประมาณ: X นาที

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
