library(phytools)
library(dplyr)
library(ape)
library(pbapply)
library(geiger)
library(RColorBrewer)

tree <- read.tree("path/rutaceae_time.tre")
all_bio <- read.csv("path/Rutaceae_bio_all.csv", stringsAsFactors = FALSE)
if (!"species_name" %in% names(all_bio)) {
  if (!"species" %in% names(all_bio)) stop("Missing species_name column.")
  all_bio$species_name <- all_bio$species
}
normalize_species <- function(x) gsub("[[:space:]]+", "_", trimws(as.character(x)))
all_bio$species_name <- normalize_species(all_bio$species_name)
tree$tip.label <- normalize_species(tree$tip.label)
if (anyNA(tree$tip.label) || any(!nzchar(tree$tip.label)) || anyDuplicated(tree$tip.label))
  stop("Tree tip names must be nonempty and unique.")
valid_names <- !is.na(all_bio$species_name) & nzchar(all_bio$species_name)
if (any(!valid_names)) warning("Rows without species names were removed.")
all_bio <- all_bio[valid_names, , drop = FALSE]
all_bio <- all_bio %>% mutate(across(where(is.numeric), ~replace(.x, !is.finite(.x), NA_real_)))

# Check whether species names contain "-"
tree$tip.label[grepl("-", tree$tip.label)]
all_bio[grepl("-", all_bio$species_name), "species_name"]


summary_stats <- all_bio %>%
  group_by(species_name) %>%
  summarise(

    across(
      where(is.numeric),
      list(
        mean = ~mean(.x, na.rm = TRUE),
        median = ~median(.x, na.rm = TRUE),
        sd = ~sd(.x, na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    ),

    .groups = "drop"
  )

if (!"AI_data_mean" %in% names(summary_stats)) stop("Missing numeric AI_data column.")
# Source AI_data values are scaled by 10000.
summary_stats$AI_mean <- summary_stats$AI_data_mean / 10000
summary_stats <- as.data.frame(summary_stats)
rownames(summary_stats) <- summary_stats$species_name
summary_stats$species_name <- NULL
# Check species matching between the tree and the data frame
tree_species <- tree$tip.label
data_species <- rownames(summary_stats)

length(tree_species)

length(data_species)

length(intersect(tree_species, data_species))

#Check unmatched species
#Species present in the tree but absent from the data:
setdiff(tree_species, data_species)

#Species present in the data but absent from the tree:
setdiff(data_species, tree_species)

# Retain shared species
common_species <- intersect(tree$tip.label, rownames(summary_stats))
if (length(common_species) < 3L) stop("Fewer than three matched species.")
# Prune the tree
tree2 <- drop.tip(tree, setdiff(tree$tip.label, common_species))
# Subset the data
data2 <- summary_stats[rownames(summary_stats) %in% common_species, ]
data2 <- data2[tree2$tip.label, , drop = FALSE]
name.check(tree2,data2)

# =========================
# Step 1: Phylogenetic signal
# =========================
vars <- c("bio1_mean","bio11_mean","pet_mean",
          "bio12_mean","AI_mean",
          "bio2_mean","bio4_mean","bio15_mean")

# Use identical finite observations for signals, reconstruction and plotting.
prepare_trait <- function(var_name, tree, data) {
  if (!var_name %in% names(data) || !is.numeric(data[[var_name]]))
    stop(paste("Missing or nonnumeric trait:", var_name))
  x <- setNames(data[[var_name]], rownames(data))
  retained <- tree$tip.label[is.finite(x[tree$tip.label])]
  if (length(retained) < 3L) stop(paste("Fewer than three finite values:", var_name))
  current_tree <- keep.tip(tree, retained)
  x <- x[current_tree$tip.label]
  if (!is.rooted(current_tree) || is.null(current_tree$edge.length) ||
      any(!is.finite(current_tree$edge.length)) || any(current_tree$edge.length <= 0))
    stop(paste("A rooted tree with positive finite branch lengths is required:", var_name))
  if (length(unique(x)) < 2L) stop(paste("Constant trait:", var_name))
  stopifnot(identical(names(x), current_tree$tip.label), all(is.finite(x)))
  list(tree = current_tree, x = x)
}
trait_inputs <- setNames(lapply(vars, prepare_trait, tree = tree2, data = data2), vars)
# Node IDs refer to these per-trait trees; pruning can also change the root clade.
trait_trees <- lapply(trait_inputs, function(z) z$tree)
saveRDS(trait_trees, "ancestral_reconstruction_trees.rds")

calculate_signals <- function(var_name) {
  tree2 <- trait_inputs[[var_name]]$tree
  trait_vector <- trait_inputs[[var_name]]$x

  # Blomberg's K
  sig_K <- phylosig(tree2, trait_vector,
                    method = "K",
                    test = TRUE)
  
  # Pagel's lambda
  sig_L <- phylosig(tree2, trait_vector,
                    method = "lambda",
                    test = TRUE)
  
  return(data.frame(
    Variable = var_name,
    K_value = sig_K$K,
    K_p_value = sig_K$P,
    Lambda_value = sig_L$lambda,
    Lambda_p_value = sig_L$P
  ))
}

# Run the analyses and combine the results
results_list <- pblapply(vars, function(v) calculate_signals(v))
final_results <- do.call(rbind, results_list) # Alternatively, use dplyr::bind_rows(results_list)

# Write results to a file
write.csv(final_results, "phylogenetic_signal_results.csv", row.names = FALSE)

# =========================
#  Step 2: Reconstruct ancestral states using REML
# =========================
anc_results <- list()

pb <- txtProgressBar(min = 0, max = length(vars), style = 3)

for(i in seq_along(vars)){
  
  v <- vars[i]
  
  current_tree <- trait_inputs[[v]]$tree
  x <- trait_inputs[[v]]$x

  #  Ancestral state reconstruction using ACE
  fit <- ace(x,
             current_tree,
             type = "continuous",
             method = "REML",
             model = "BM",
             CI = TRUE)
  
  # Save internal node states
  anc_results[[v]] <- fit
  
  setTxtProgressBar(pb, i)
}

close(pb)
saveRDS(anc_results, "anc_states_full_results.rds")

#  Combine ancestral state estimates into a table
summary_table_reml <- lapply(vars, function(v){

  res <- anc_results[[v]]

  data.frame(
    Variable = v,
    N_tips = Ntip(trait_trees[[v]]),
    Node_ID = names(res$ace),
    Estimate = as.numeric(res$ace),
    CI_Lower = res$CI95[,1],
    CI_Upper = res$CI95[,2]
  )

}) |> bind_rows()
# Save as CSV
write.csv(
  summary_table_reml,
  "ancestral_states_summary_REML.csv",
  row.names = FALSE
)

#Summarize results for the root only
# Determine root IDs separately for each pruned tree.

table2 <- lapply(vars, function(v){
  
  fit <- anc_results[[v]]
  root <- Ntip(trait_trees[[v]]) + 1L
  
  data.frame(
    Variable = v,
    N_tips = Ntip(trait_trees[[v]]),
    REML = sprintf(
      "%.2f [%.2f, %.2f]",
      fit$ace[as.character(root)],
      fit$CI95[as.character(root),1],
      fit$CI95[as.character(root),2]
    )
  )
  
}) |> bind_rows()

write.csv(table2,
          "result_REML.csv",
          row.names = FALSE)
		  
# =========================
# Step 3: Reconstruct ancestral states using PIC
# =========================
anc_results_pic <- list()

pb_pic <- txtProgressBar(min = 0, max = length(vars), style = 3)

for(i in seq_along(vars)){
  
  v <- vars[i]
  
  current_tree <- trait_inputs[[v]]$tree
  x <- trait_inputs[[v]]$x

  # 2. Calculate estimates using fastAnc (an implementation of the PIC algorithm)
  # CI = TRUE returns estimates and 95% confidence intervals
  fit_pic <- fastAnc(current_tree, x, CI = TRUE)
  
  # 3. Save the entire result object
  anc_results_pic[[v]] <- fit_pic
  
  setTxtProgressBar(pb_pic, i)
}
close(pb_pic)
saveRDS(anc_results_pic, "PIC_anc_states_full_results.rds")

# PIC results for all nodes

summary_table_pic <- lapply(vars, function(v){
  
  res <- anc_results_pic[[v]]
  
  data.frame(
    Variable = v,
    N_tips = Ntip(trait_trees[[v]]),
    Node_ID = names(res$ace),
    Estimate = as.numeric(res$ace),
    CI_Lower = res$CI95[,1],
    CI_Upper = res$CI95[,2]
  )
  
}) |> bind_rows()

# Save
write.csv(
  summary_table_pic,
  "ancestral_states_summary_PIC.csv",
  row.names = FALSE
)

# PIC (fastAnc) results for the root

table2_pic <- lapply(vars, function(v){
  
  fit <- anc_results_pic[[v]]
  root <- Ntip(trait_trees[[v]]) + 1L
  
  data.frame(
    Variable = v,
    N_tips = Ntip(trait_trees[[v]]),
    PIC = sprintf(
      "%.2f [%.2f, %.2f]",
      fit$ace[as.character(root)],
      fit$CI95[as.character(root), 1],
      fit$CI95[as.character(root), 2]
    )
  )
  
}) |> bind_rows()

write.csv(
  table2_pic,
  "result_PIC.csv",
  row.names = FALSE
)

# =========================
# Step 4: Plotting
# =========================

# Display aridity index values > 0.65 as humid
# ==========================================
# 1. Define a custom palette function for variable names ending in _mean
# ==========================================
get_custom_palette <- function(var_name, data_vec) {
  if (var_name == "AI_mean") {
    # --- Special handling for AI_mean: use 0.65 as the threshold ---
    min_val <- min(data_vec, na.rm = TRUE)
    max_val <- max(data_vec, na.rm = TRUE)
    threshold <- 0.65
    
    # Handle extreme cases: all values are arid or all values are humid
    if (max_val <= threshold) return(colorRampPalette(c("#8c510a", "#f6e8c3"))(100))
    if (min_val >= threshold) return(colorRampPalette(c("#c7eae5", "#01665e"))(100))
    
    # Calculate the proportion
    prop <- (threshold - min_val) / (max_val - min_val)
    n_dry <- max(1L, min(99L, round(prop * 100)))
    n_wet <- 100 - n_dry
    
    cols_dry <- colorRampPalette(c("#8c510a", "#f6e8c3"))(n_dry) # Arid conditions: brown colors
    cols_wet <- colorRampPalette(c("#c7eae5", "#01665e"))(n_wet) # Humid conditions: cyan-blue colors
    return(c(cols_dry, cols_wet))
    
  } else if (var_name %in% c("bio1_mean", "bio11_mean")) {
    return(rev(brewer.pal(11, "RdYlBu"))) # Temperature: cool blue -> warm red
    
  } else if (var_name == "bio12_mean") {
    return(brewer.pal(9, "YlGnBu"))        # Precipitation: yellow-green-blue
    
  } else if (var_name == "pet_mean") {
    return(brewer.pal(9, "YlOrRd"))        # Evapotranspiration: yellow-orange-red
    
  } else if (var_name %in% c("bio2_mean", "bio4_mean")) {
    return(brewer.pal(9, "YlOrBr"))        # Variability/seasonality: yellow-brown
    
  } else if (var_name == "bio15_mean") {
    return(brewer.pal(9, "PuBuGn"))        # Precipitation seasonality: purple-blue-green
    
  } else {
    return(rev(brewer.pal(11, "Spectral"))) # Default palette
  }
}

# ==========================================
# 2. Prepare a large canvas
# ==========================================
pdf("ASR_Environmental_Grid_Final.pdf", width = 45, height = 65)

# Layout with 2 rows and 4 columns
# mar order: bottom, left, top, right. Reserve 25 pixels at the top for large titles and 20 pixels on the right for species names
par(mfrow = c(2, 4), mar = c(10, 5, 25, 22)) 

# ==========================================
# 3. Plot in a loop
# ==========================================
for(v in vars){
  
  current_tree <- trait_inputs[[v]]$tree
  x <- trait_inputs[[v]]$x

  # --- Create the ASR object ---
  obj <- contMap(current_tree, x, plot = FALSE, res = 200)
  
  # --- Apply custom colors ---
  raw_palette <- get_custom_palette(v, x)
  # Expand to 100 levels for smooth color transitions
  smooth_colors <- colorRampPalette(raw_palette)(100)
  obj <- setMap(obj, colors = smooth_colors)
  
  # --- Calculate layout parameters ---
  tree_depth <- max(nodeHeights(current_tree))
  leg_length <- tree_depth * 0.4  # Set the color bar length to 40% of tree height
  
  # --- Plot the phylogenetic tree ---
  plot(obj, 
       type = "phylogram", 
       outline = FALSE,       
       fsize = c(0.45, 0),    # Set the species label size to 0.45
       ftype = "reg", 
       lwd = 2.0,             # Branch line width
       legend = FALSE,        # Draw the color bar manually using add.color.bar
       mar = par("mar"))
  
  # --- Add the color bar ---
  # x = 0 starts on the left; use a positive y value to shift upward according to tree height and avoid obscuring the bottom
  add.color.bar(leg = leg_length, 
                cols = obj$cols, 
                title = "", 
                lims = obj$lims, 
                digits = 2, 
                prompt = FALSE, 
                lwd = 20,
                x = 0.5,
                y = 1.5,
                fsize = 3.5)
  
  # --- Highlight the 0.65 threshold for AI_mean ---
  if(v == "AI_mean"){
    min_val <- obj$lims[1]
    max_val <- obj$lims[2]
    threshold <- 0.65
    
    if(threshold > min_val && threshold < max_val){
      # Calculate the coordinate on the color bar
      mark_x <- 0.5 + ((threshold - min_val) / (max_val - min_val)) * leg_length
      # Draw a vertical line
      segments(x0 = mark_x, y0 = 0.5, x1 = mark_x, y1 = 2.5, col = "black", lwd = 7)
      # Add text explaining the conditions on either side of 0.65
      text(x = mark_x, y = 4.0, labels = "Arid < 0.65 < Humid", cex = 3, font = 2, adj = 0.5)
    }
  }
  
  # --- Variable title ---
  # Replace underscores in variable names with spaces for a cleaner appearance
  display_title <- gsub("_mean", "", v)
  mtext(toupper(display_title), side = 3, line = 6, cex = 8, font = 2)
  
  message(paste("Finished variable:", v))
}

dev.off()
