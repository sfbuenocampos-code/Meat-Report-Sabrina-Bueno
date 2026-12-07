if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("DECIPHER")

# =========================================

library(Biostrings)
library(DECIPHER)
library(ape)

# List 100 FASTA files inside AllSequences
fasta_files <- list.files(
  path = ".",
  pattern = "\\.(fa|fasta|fna)$",
  full.names = TRUE
)

# Read all files and assign clean names from the file name
seqs_list <- lapply(fasta_files, readDNAStringSet)
seqs_dna <- do.call(c, seqs_list)

file_stems <- tools::file_path_sans_ext(basename(fasta_files))
# If every file has one sequence:
names(seqs_dna) <- make.unique(file_stems)

# If every file has multiple sequences, usa: names(seqs_DNA) <- make.unique(names(seqs_dna)))

# Extract the outlet name (ej. "outlet_01_seq013" -> "outlet_01)
outlet_raw <- sub("_[^_]+$", "", file_stems)
outlet <- factor(outlet_raw)

# Align sequences with DECIPHER
aligned_seqs <- AlignSeqs(seqs_dna, verbose = TRUE)

# Save the alignment in a FASTA archive
writeXStringSet(aligned_seqs, filepath = "AllSequences_aligned_decipher.fasta")

# Convert to DNAbin format of ape
aln_dnabin <- as.DNAbin(aligned_seqs)

# Verify it is actually a DNA matrix, same length sequences
as.matrix(aln_dnabin)
(aln_dnabin)


# =========================================
# 2. Calculate pairwise distances between sequences
# Calculate JC69 distances
JCdist <- ape::dist.dna(
  aln_dnabin,
  model = "JC69"
)

# Convert distances into a matrix
JC_matrix <- as.matrix(JCdist)

# Inspect the first five sequences
JC_matrix[1:5, 1:5]

# =========================================
# 2. Perform principal coordinates analysis (PCoA) to explore the structure of the dataset.
pcoa_result <- cmdscale(
  JCdist,
  k = 10,
  eig = TRUE
)

library(ggplot2)

# Extract PCoA coordinates
pcoa_df <- as.data.frame(pcoa_result$points)

# Name the first ten coordinate axes
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))

# Calculate percentages from positive eigenvalues
eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])

# Plot PCoA1 against PCoA2
p1 <- ggplot(pcoa_df, aes(x= PCoA1, y= PCoA2)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"), 
    y = paste0("PCoA1 (", round(variance[2], 1), "%)"),
    title = "PCoA: Axes 1 and 2"
  ) +
  theme_classic()

# Plot PCoA3 against PCoA4
p2 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    title = "PCoA: Axes 3 and 4"
  ) +
  theme_classic()

p1

