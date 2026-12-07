# PHYLOGENETIC ANALYSIS
# 7.1 Prepare the RStudio environment
# Load the required packages

library(ape)
library(phangorn)

# Verify software and package versions

print(R.version.string)
print(packageVersion("ape"))
print(packageVersion("phangorn"))

# 7.2 Load and inspect the protein alignment
# Import the protein alignment

protein_alignment <- read.phyDat(
  "MSA_analysis/aligned_proteins.fasta",
  format = "fasta",
  type = "AA"
)

print(protein_alignment)

# 7.3 Validate the alignment dimensions
number_sequences <- length(protein_alignment)
alignment_length <- sum(attr(protein_alignment, "weight"))
number_patterns <- attr(protein_alignment, "nr")

print(number_sequences)
print(alignment_length)
print(number_patterns)

# Inspect sequence identifiers
sequence_ids <- names(protein_alignment)
print(sequence_ids)
print(length(unique(sequence_ids)))

# 7.4 Clean sequence identifiers
names(protein_alignment) <- sub(" .*", "", sequence_ids)
sequence_ids <- names(protein_alignment)
print(sequence_ids)
print(length(unique(sequence_ids)))

# 7.5 Verify the outgroup
outgroup <- "OUTGROUP_Escherichia_coli_NP_418414.1"
print(outgroup %in% sequence_ids)

# 7.6 Calculate the pairwise evolutionary distances
# 7.6.1 Calculate the evolutionary distnace matrix
protein_distances <- dist.ml(
  protein_alignment,
  model = "LG"
)

print(protein_distances)

# 7.6.2 Validate the distance matrix
distance_matrix <- as.matrix(protein_distances)
print(dim(distance_matrix))
print(length(protein_distances))
print(isSymmetric(distance_matrix))
print(all(is.finite(protein_distances)))
print(all(protein_distances >= 0))
print(all(diag(distance_matrix) == 0))

# 7.6.3 Inspect evolutionary distances
summary(protein_distances)
minimum_distance <- min(protein_distances)
maximum_distance <- max(protein_distances)
mean_distance <- mean(protein_distances)
zero_distances <- sum(protein_distances == 0)
print(minimum_distance)
print(maximum_distance)
print(mean_distance)
print(zero_distances)

# 7.6.4 Export the distance matrix
write.csv(
  distance_matrix, 
  "Phylogenetic_analysis/evolutionary_distance_matrix.csv",
  row.names = TRUE
)

print("Evolutionary distance matrix saved.")


# 7.7 Estimate a Neighbour Joining tree
# Construct Neighbour Joining tree
nj_tree <- nj(protein_distances)
print(nj_tree)

# 7.7.1 Validate Neighbour Joining tree
# Results indicate 6 negative branch lengths
print(Ntip(nj_tree))
print(Nnode(nj_tree))
print(setequal(nj_tree$tip.label, sequence_ids))
print(outgroup %in% nj_tree$tip.label)
print(is.rooted(nj_tree))
print(all(is.finite(nj_tree$edge.length)))
print(sum(nj_tree$edge.length < 0))

# 7.7.2 Inspect negative branch lenghts
# The 6 negative sequences ended up being small so they will not affect our tree
negative_branches <- nj_tree$edge.length[nj_tree$edge.length < 0]
print(negative_branches)
print(min(nj_tree$edge.length))
summary(nj_tree$edge.length)

# 7.7.3 Visualise Neughbour Joining Tree
tip_colours <- rep("black", Ntip(nj_tree))
tip_colours[grepl("^outlet_", nj_tree$tip.label)] <- "blue"
tip_colours[nj_tree$tip.label == outgroup] <- "red"
plot(
  nj_tree,
  type = "phylogram",
  cex = 0.7,
  font = 1,
  tip.color = tip_colours,
  label.offset = 0.005,
  y.lim = c(-2, 27),
  main = "Neighbour Joining tree of RpoB proteins"
)
add.scale.bar(x = 0, y = -1, length = 0.1)

# 7.7.4 Export the Neighbour Joining tree as a PDF
pdf(
  "Phylogenetic_analysis/nj_tree.pdf",
  width = 12,
  height = 10
)

plot(
  nj_tree, 
  type = "phylogram",
  cex = 0.7, 
  font = 1 ,
  tip.color = tip_colours, 
  label.offset = 0.005, 
  y.lim = c(-2, 27),
  main = "Neighbour Joining tree of RpoB proteins"
)

add.scale.bar(x = 0, y = -1, length = 0.1)

dev.off()

print("Neighbour Joining tree PDF saved.")

# Verify exported files
print(file.exists("Phylogenetic_analysis/nj_tree.nwk"))
print(file.exists("Phylogenetic_analysis/nj_tree.pdf"))

# 7.5 Estimate Maximum Likelihood
ml_start_tree <- nj_tree
ml_start_tree$edge.length[ml_start_tree$edge.length <=0] <- 0.000001

# Validate starting tree
print(ml_start_tree)
print(sum(ml_start_tree$edge.length <0))
print(all(ml_start_tree$edge.length >0))
print(min(ml_start_tree$edge.length))
print(identical(ml_start_tree$edge, nj_tree$edge))
print(sum(nj_tree$edge.length < 0))

# 7.5.1 Create initial likelihood model
initial_fit <- pml(
  ml_start_tree, 
  data = protein_alignment,
  model = "LG"
)

print(initial_fit)
print(logLik(initial_fit))

# Optimise the tree using the LG model
set.seed(12345)
fit_LG <- optim.pml(
  initial_fit,
  model = "LG",
  optNni = TRUE
)

print(fit_LG)
print(logLik(fit_LG))

# Optimise the tree using the WAG model
initial_fit_WAG <- pml(
  ml_start_tree,
  data = protein_alignment,
  model = "WAG"
)

set.seed(12345)

fit_WAG <- optim.pml(
  initial_fit_WAG,
  model = "WAG",
  optNni = TRUE
)

print(fit_WAG)
print(logLik(fit_WAG))

# Optimise the tree using the JTT model
initial_fit_JTT <- pml(
  ml_start_tree,
  data = protein_alignment,
  model = "JTT"
)

set.seed(12345)

fit_JTT <- optim.pml(
  initial_fit_JTT,
  model = "JTT",
  optNni = TRUE
)

print(fit_JTT)
print(logLik(fit_JTT))

# Compare evolutionary models using AIC
# 7.6.1 Compare evolutionary models is using OIC
# Compare AIC values
aic_LG <- AIC(fit_LG)
aic_WAG <- AIC(fit_WAG)
aic_JTT <- AIC(fit_JTT)
print(aic_LG)
print(aic_WAG)
print(aic_JTT)

# 7.6.2 Create a model comparision table
model_comparison <- data.frame(
  Model = c("LG", "WAG", "JTT"),
  Log_likelihood = c(
    as.numeric(logLik(fit_LG)),
    as.numeric(logLik(fit_WAG)),
    as.numeric(logLik(fit_JTT))
  ),
  AIC = c(aic_LG, aic_WAG, aic_JTT)
)

print(model_comparison)
)

print(model_comparison)

# 7.3 Calcualte delta AIC
model_comparision$Delta_AIC <- model_comparison$AIC -
  min(model_comparison$AIC)

print(model_comparison)

# 7.6.3 Calculate delta AIC

model_comparison$Delta_AIC <- model_comparison$AIC -
  min(model_comparison$AIC)

print(model_comparison)

# 7.6.4 Select most suitable model
best_model <- model_comparison$Model[
  which.min(model_comparison$AIC)
]

print(best_model)

# 7.6.5 Export model comparision results
write.csv(
  model_comparision,
  "Phylogenetic_analysis/model_comparision.csv",
  row.names = FALSE
)

print("Model comparision results saved.")

print(file.exists(
  "Phylogenetic_analysis/model_comparision.csv"
))

# 7.7 Root selected tree using the outgroup
# 7.7.1 Extract selected Maximum Likelihood tree
ml_tree <- fit_WAG$tree
print(ml_tree)
print(Ntip(ml_tree))
print(Nnode(ml_tree))
print(is.rooted(ml_tree))
print(outgroup %in% ml_tree$tip.label)
print(setequal(ml_tree$tip.label, sequence_ids))

outgroup <- "OUTGROUP_Escherichia_coli_NP_418414.1"

# 7.7.2 Root tree using the outgroup
rooted_ml_tree <- root(
  ml_tree,
  outgroup = outgroup,
  resolve.root = TRUE
)

print(rooted_ml_tree)
print(is.rooted(rooted_ml_tree))
print(Ntip(rooted_ml_tree))
print(Nnode(rooted_ml_tree))

# 7.7.3 Validate rooted tree
# Verify sequence identifiers
print(setequal(rooted_ml_tree$tip.label, sequence_ids))

# Verify presence of the outgroup
print(outgroup %in% rooted_ml_tree$tip.label)

# Verify branch lengths
print(all(is.finite(rooted_ml_tree$edge.length)))
print(sum(rooted_ml_tree$edge.length < 0))
print(sum(rooted_ml_tree$edge.length == 0))

# Verify that the unrooted topology is preserved
print(all.equal(
  unroot(rooted_ml_tree),
  ml_tree,
  use.edge.length = FALSE
))

# Verify evolutionary distances are preserved
print(all.equal(
  cophenetic(ml_tree),
  cophenetic(rooted_ml_tree)
))

# 7.7.4 Visualise rooted tree
# Assign colours to sequence labels
ml_tip_colours <- rep("black", Ntip(rooted_ml_tree))

ml_tip_colours[
  grepl("^outlet_", rooted_ml_tree$tip.label)
] <- "blue"

ml_tip_colours[
  rooted_ml_tree$tip.label == outgroup
] <- "red"

# Plot the rooted Maximum Likelihood tree
plot(
  rooted_ml_tree,
  type = "phylogram",
  cex = 0.7,
  font = 1,
  tip.color = ml_tip_colours,
  label.offset = 0.005,
  y.lim = c(-2, 27),
  main = "Rooted Maximum Likelihood tree of RpoB proteins (WAG)"
)

# Add an evolutionary distance scale
add.scale.bar(x = 0, y = -1, length = 0.1)

# 7.7.5 Export rooted tree
# Export rooted tree in Newick format
write.tree(
  rooted_ml_tree,
  file = "Phylogenetic_analysis/rooted_ml_tree.nwk"
)
print("Rooted Maximum Likelihood tree saved.")

# Export the rooted tree as a PDF
pdf(
  "Phylogenetic_analysis/rooted_ml_tree.pdf",
  width = 12,
  height = 10
)

plot(
  rooted_ml_tree,
  type = "phylogram",
  cex = 0.7,
  font = 1,
  tip.color = ml_tip_colours,
  label.offset = 0.005,
  y.lim = c(-2, 27),
  main = "Rooted Maximum Likelihood tree of RpoB proteins (WAG)"
)

add.scale.bar(x = 0, y = -1, length = 0.1)
dev.off()
print("Rooted Maximum Likelihood tree PDF saved.")

print(file.exists(
  "Phylogenetic_analysis/rooted_ml_tree.nwk"
))

# 7.8 Assess phylogenetic support using bootstrapping
# Prepare the bootstrap analysis & verify required objects
print(exists("fit_WAG"))
print(exists("protein_alignment"))
print(exists("ml_tree"))
print(exists("rooted_ml_tree"))
print(exists("outgroup"))

# Define number of bootstrap replicates
bootstrap_replicates <- 1000

print(bootstrap_replicates)

# 7.8.2 Generate bootstrap replicate trees
# Set random seed for reproducibility
set.seed(12345)
bootstrap_trees <- bootstrap.pml(
  fit_WAG,
  bs = bootstrap_replicates,
  optNni = TRUE,
  control = pml.control(trace = 0)
)

print("Bootstrap analysis completed.")
print(length(bootstrap_trees))
print(class(bootstrap_trees))

# Save bootstrap replicate trees
saveRDS(
  bootstrap_trees,
  file = "Phylogenetic_analysis/bootstrap_trees.rds"
)
print(file.exists(
  "Phylogenetic_analysis/bootstrap_trees.rds"
))

# 7.8.3 Validate the bootstrap replicate trees
# Verify the number of replicate trees
print(length(bootstrap_trees) == bootstrap_replicates)

# Verify the number of terminal nodes
bootstrap_tip_counts <- sapply(bootstrap_trees, Ntip)
print(unique(bootstrap_tip_counts))
print(all(bootstrap_tip_counts == number_sequences))

# Verify sequence identifiers
bootstrap_labels_valid <- sapply(
  bootstrap_trees,
  function(tree) {
    setequal(tree$tip.label, sequence_ids)
  }
)
print(all(bootstrap_labels_valid))

# Verify outgroup presence
bootstrap_outgroup_valid <- sapply(
  bootstrap_trees,
  function(tree) {
    outgroup %in% tree$tip.label
  }
)
print(all(bootstrap_outgroup_valid))

# Verify branch lengths
bootstrap_branches_valid <- sapply(
  bootstrap_trees,
  function(tree) {
    all(is.finite(tree$edge.length)) &&
      all(tree$edge.length >= 0)
  }
)
print(all(bootstrap_branches_valid))

# Validate the saved bootstrap object
saved_bootstrap_trees <- readRDS(
  "Phylogenetic_analysis/bootstrap_trees.rds"
)
print(identical(bootstrap_trees, saved_bootstrap_trees))

# Compare original and saved bootstrap trees
bootstrap_comparison <- sapply(
  seq_along(bootstrap_trees),
  function(i) {
    isTRUE(all.equal(
      bootstrap_trees[[i]],
      saved_bootstrap_trees[[i]]
    ))
  }
)
print(sum(bootstrap_comparison))
print(all(bootstrap_comparison))

# Compare original and saved bootstrap trees
bootstrap_comparison <- sapply(
  seq_along(bootstrap_trees),
  function(i) {
    isTRUE(all.equal(
      bootstrap_trees[[i]],
      saved_bootstrap_trees[[i]]
    ))
  }
)
print(sum(bootstrap_comparison))
print(all(bootstrap_comparison))

# 7.8.4 Calculate branch support values
# Calculate bootstrap support for the ML tree

ml_bootstrap_tree <- plotBS(
  ml_tree,
  bootstrap_trees,
  type = "none",
  method = "FBP",
  p = 0
)
print(ml_bootstrap_tree)
# Display bootstrap support values
print(ml_bootstrap_tree$node.label)

# 7.8.5 Summarise bootstrap support
# Convert bootstrap proportions to percentages
bootstrap_support <- as.numeric(
  ml_bootstrap_tree$node.label
) * 100
print(bootstrap_support)

# Count available and missing support values
print(length(bootstrap_support))
print(sum(!is.na(bootstrap_support)))
print(sum(is.na(bootstrap_support)))

# Summarise bootstrap support
summary(bootstrap_support)

# Calculate mean bootstrap support
print(mean(bootstrap_support, na.rm = TRUE))

# Count nodes with different support levels
print(sum(bootstrap_support == 100, na.rm = TRUE))
print(sum(bootstrap_support >= 95, na.rm = TRUE))
print(sum(bootstrap_support >= 70, na.rm = TRUE))
print(sum(bootstrap_support < 70, na.rm = TRUE))

# Investigate missing bootstrap support values
internal_nodes <- Ntip(ml_bootstrap_tree) +
  seq_len(Nnode(ml_bootstrap_tree))

missing_support_nodes <- internal_nodes[
  is.na(bootstrap_support)
]
print(missing_support_nodes)

# Identify branches associated with missing support
missing_support_edges <- match(
  missing_support_nodes,
  ml_bootstrap_tree$edge[, 2]
)
print(missing_support_edges)

# Examine the corresponding branch lengths
missing_support_lengths <- ml_bootstrap_tree$edge.length[
  missing_support_edges
]
print(missing_support_lengths)

# Summarise missing bootstrap support
missing_support_summary <- data.frame(
  Node = missing_support_nodes,
  Edge = missing_support_edges,
  Branch_length = missing_support_lengths
)
print(missing_support_summary)

# 7.8.6 Export bootstrap results
# Create a bootstrap support table
bootstrap_support_table <- data.frame(
  Node = internal_nodes,
  Bootstrap_support = bootstrap_support
)
print(bootstrap_support_table)
print(dim(bootstrap_support_table))

# Export bootstrap support values
write.csv(
  bootstrap_support_table,
  "Phylogenetic_analysis/bootstrap_support.csv",
  row.names = FALSE
)

# Export missing bootstrap support summary
write.csv(
  missing_support_summary,
  "Phylogenetic_analysis/missing_bootstrap_support.csv",
  row.names = FALSE
)
# Save the ML tree with bootstrap support
saveRDS(
  ml_bootstrap_tree,
  file = "Phylogenetic_analysis/ml_bootstrap_tree.rds"
)

# Verify exported files
print(file.exists(
  "Phylogenetic_analysis/bootstrap_support.csv"
))
print(file.exists(
  "Phylogenetic_analysis/missing_bootstrap_support.csv"
))
print(file.exists(
  "Phylogenetic_analysis/ml_bootstrap_tree.rds"
))

# 7.9 Visualise and annotate the final tree
# Root the Maximum Likelihood tree with bootstrap support
# Check the required objects
print(exists("ml_bootstrap_tree"))
print(exists("outgroup"))
print(is.rooted(ml_bootstrap_tree))
print(outgroup %in% ml_bootstrap_tree$tip.label)

# Root the ML tree with bootstrap support
rooted_bootstrap_tree <- root(
  ml_bootstrap_tree,
  outgroup = outgroup,
  resolve.root = TRUE,
  edgelabel = TRUE
)
print(rooted_bootstrap_tree)

# Examine rooted tree
print(is.rooted(rooted_bootstrap_tree))
print(Ntip(rooted_bootstrap_tree))
print(Nnode(rooted_bootstrap_tree))
print(rooted_bootstrap_tree$node.label)

# 7.9.2 Validate the rooted tree and bootstrap support values
# Validate tree structure
print(is.rooted(rooted_bootstrap_tree))
print(Ntip(rooted_bootstrap_tree))
print(Nnode(rooted_bootstrap_tree))
print(setequal(
  rooted_bootstrap_tree$tip.label,
  sequence_ids
))
print(outgroup %in% rooted_bootstrap_tree$tip.label)
print(all(is.finite(
  rooted_bootstrap_tree$edge.length
)))
print(sum(rooted_bootstrap_tree$edge.length < 0))
print(sum(rooted_bootstrap_tree$edge.length == 0))

# Identify the base node of the unrooted tree
original_base_node <- setdiff(
  ml_bootstrap_tree$edge[, 1],
  ml_bootstrap_tree$edge[, 2]
)
print(original_base_node)

# Examine the support value of the original base node
original_base_support <- ml_bootstrap_tree$node.label[
  original_base_node - Ntip(ml_bootstrap_tree)
]

# Extract original bootstrap support values
original_support <- ml_bootstrap_tree$node.label[
  -(original_base_node - Ntip(ml_bootstrap_tree))
]
original_support <- as.numeric(original_support)
original_support <- original_support[
  !is.na(original_support)
]
print(original_support)
print(length(original_support))

# Extract rooted bootstrap support values
rooted_support <- rooted_bootstrap_tree$node.label
rooted_support <- rooted_support[
  !is.na(rooted_support) &
    rooted_support != "Root" &
    rooted_support != ""
]
rooted_support <- as.numeric(rooted_support)

print(rooted_support)
print(length(rooted_support))

# Compare bootstrap support values before and after rooting
print(all.equal(
  sort(original_support),
  sort(rooted_support)
))

# 7.9.3 Calculate bootstrap support for the rooted tree
rooted_support_check <- prop.clades(
  rooted_bootstrap_tree,
  bootstrap_trees,
  rooted = FALSE
)
# Convert bootstrap counts to proportions
rooted_support_check <- rooted_support_check /
  bootstrap_replicates
print(rooted_support_check)

# Extract numeric support labels from the rooted tree
rooted_labels <- rooted_bootstrap_tree$node.label
rooted_labels[rooted_labels == "Root"] <- NA
rooted_labels[rooted_labels == ""] <- NA
rooted_labels <- as.numeric(rooted_labels)

# Identify nodes with available bootstrap support
valid_support <- !is.na(rooted_labels)

# Compare support values for corresponding bipartitions
print(all.equal(
  rooted_labels[valid_support],
  rooted_support_check[valid_support]
))

# Recalculate bootstrap support using the original method
rooted_bootstrap_check <- plotBS(
  rooted_bootstrap_tree,
  bootstrap_trees,
  type = "none",
  method = "FBP",
  p = 0,
  tol = 1e-06
)
print(rooted_bootstrap_check$node.label)

# Compare bootstrap support using the same method
print(all.equal(
  rooted_labels[valid_support],
  as.numeric(
    rooted_bootstrap_check$node.label[valid_support]
  )
))

# 7.9.4 Prepare informative tip labels and colours
# Create a copy of the rooted tree for visualisation
final_tree <- rooted_bootstrap_tree
print(final_tree)

# Assign colours to the different sequence categories
final_tip_colours <- rep(
  "black",
  Ntip(final_tree)
)

final_tip_colours[
  grepl("^outlet_", final_tree$tip.label)
] <- "blue"

final_tip_colours[
  final_tree$tip.label == outgroup
] <- "red"

print(final_tip_colours)
table(final_tip_colours)

# Examine the current tip labels
print(final_tree$tip.label)

# 7.9.5 Create display labels
# Create display labels
display_labels <- final_tree$tip.label

# Identify reference and outgroup sequences
non_representative <- !grepl(
  "^outlet_",
  display_labels
)

# Separate organism names and accession numbers
display_labels[non_representative] <- sub(
  "_((WP|NP)_[0-9]+\\.[0-9]+)$",
  " (\\1)",
  display_labels[non_representative]
)

# Replace underscores in organism names only
display_labels[non_representative] <- sub(
  " \\(",
  "___(",
  display_labels[non_representative]
)
for (i in which(non_representative)) {
  label_parts <- strsplit(
    display_labels[i], "___", fixed = TRUE
  )[[1]]
  display_labels[i] <- paste(
    gsub("_", " ", label_parts[1]),
    label_parts[2]
  )
}

print(display_labels)

# 7.9.6 Validate display labels
print(length(display_labels))
print(length(unique(display_labels)))
print(all(
  display_labels[!non_representative] ==
    final_tree$tip.label[!non_representative]
))

# 7.9.7 Visualise the final phylogenetic tree
# Prepare the tree for visualisation
plot_tree <- final_tree
plot_tree$tip.label <- display_labels
print(plot_tree$tip.label)

# Plot the rooted Maximum Likelihood tree
plot(
  plot_tree,
  type = "phylogram",
  cex = 0.7,
  font = 1,
  tip.color = final_tip_colours,
  label.offset = 0.005,
  y.lim = c(-2, 27),
  main = "Rooted Maximum Likelihood tree of RpoB proteins (WAG)"
)

# Calculate the maximum tree depth
tree_depth <- max(
  node.depth.edgelength(plot_tree)
)
print(tree_depth)

# Plot the rooted Maximum Likelihood tree
plot(
  plot_tree,
  type = "phylogram",
  cex = 0.6,
  font = 1,
  tip.color = final_tip_colours,
  label.offset = 0.008,
  underscore = TRUE,
  x.lim = c(0, tree_depth * 3),
  y.lim = c(-2, 27),
  main = "Rooted Maximum Likelihood tree of RpoB proteins (WAG)",
  cex.main = 0.9
)

# Add bootstrap support values to the tree
nodelabels(
  text = support_labels,
  node = support_nodes,
  frame = "none",
  cex = 0.55,
  col = "darkgreen",
  adj = c(1.1, -0.3)
)

# 7.9.8 Export and validate the final phylogenetic tree
# Export the final phylogenetic tree as PDF
pdf(
  "Phylogenetic_analysis/final_phylogenetic_tree.pdf",
  width = 12,
  height = 10
)

# Plot the rooted Maximum Likelihood tree
plot(
  plot_tree,
  type = "phylogram",
  cex = 0.6,
  font = 1,
  tip.color = final_tip_colours,
  label.offset = 0.008,
  underscore = TRUE,
  x.lim = c(0, tree_depth * 3),
  y.lim = c(-2, 27),
  main = "Rooted Maximum Likelihood tree of RpoB proteins (WAG)",
  cex.main = 0.9
)

# Add bootstrap support values
nodelabels(
  text = support_labels,
  node = support_nodes,
  frame = "none",
  cex = 0.55,
  col = "darkgreen",
  adj = c(1.1, -0.3)
)

# Add the legend
legend(
  "topright",
  legend = c(
    "Representative sequences",
    "Reference sequences",
    "Outgroup",
    "Bootstrap support (%)"
  ),
  text.col = c(
    "blue",
    "black",
    "red",
    "darkgreen"
  ),
  bty = "n",
  cex = 0.7
)

# Add the evolutionary scale bar
add.scale.bar(
  x = 0,
  y = -1,
  length = 0.1,
  cex = 0.7,
  lwd = 1.5
)

# Close the PDF graphics device
dev.off()

