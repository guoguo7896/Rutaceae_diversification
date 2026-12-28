library(ape)
library(phytools)
library(dplyr)
library(BAMMtools)

tree <- read.tree("path/rutaceae_time.tre")
env_data <- read.csv("path/Rutaceae_bio_soil_all.csv")

# Select the 23 environmental variables described in the manuscript.
env_vars <- c(
  paste0("bio", 1:19),
  "alt_data", "AI_data", "som", "pet"
)

# Calculate species-level mean environmental values.
sp_var <- env_data %>%
  group_by(species_name) %>%
  summarise(
    across(all_of(env_vars), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  as.data.frame()

rownames(sp_var) <- sp_var$species_name
sp_var$species_name <- NULL

# Retain species with finite values for every selected variable.
sp_var <- sp_var[
  apply(sp_var, 1, function(x) all(is.finite(x))),
  ,
  drop = FALSE
]

# Match the environmental data to the phylogeny.
tree_clean <- keep.tip(
  tree,
  intersect(tree$tip.label, rownames(sp_var))
)
sp_var <- sp_var[tree_clean$tip.label, , drop = FALSE]

# Use a correlation-based phylogenetic PCA for variables with different units.
niche_pca <- phyl.pca(
  tree_clean,
  sp_var,
  method = "BM",
  mode = "corr"
)

# Export named PC1 scores and the matching tree.
PC1 <- niche_pca$S[, "PC1", drop = FALSE]

write.table(
  PC1,
  "path/niche_pc1.txt",
  quote = FALSE,
  sep = "\t",
  row.names = TRUE,
  col.names = FALSE
)

write.tree(
  tree_clean,
  file = "path/niche_tree.tre"
)

# Generate priors for the BAMM trait analysis.
setBAMMpriors(
  tree_clean,
  traits = "path/niche_pc1.txt",
  outfile = "path/myPriors.txt"
)