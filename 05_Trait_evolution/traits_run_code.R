library(phytools)
library(geiger)
library(dplyr)
library(igraph)
tree <- read.tree("path/rutaceae_time.tre")
data <- read.csv("path/species_traits.csv", row.names=1, stringsAsFactors = TRUE)


# Match species between the tree and the data (tree tips must be present in the data)
species_in_both <- intersect(tree$tip.label, rownames(data))
sub_tree <- drop.tip(tree, setdiff(tree$tip.label, species_in_both))
sub_data <- data[sub_tree$tip.label, , drop = FALSE]  # Arrange rows in tree tip order

# Remove rows containing NA values
data_clean <- na.omit(sub_data[, c("Thorn", "Life_form", "Fruit", "Leaves")])

# Synchronize the tree and data again after removing rows
tree_clean <- drop.tip(sub_tree, setdiff(sub_tree$tip.label, rownames(data_clean)))
data_clean <- data_clean[tree_clean$tip.label, ]

# Convert the data to a matrix
X_factor <- data_clean[, c("Thorn", "Life_form", "Fruit", "Leaves")] %>%
  lapply(function(x) factor(as.character(x), levels = c("0", "1"))) %>%
  as.data.frame()

# Restore the original row names (species names) from data_clean
rownames(X_factor) <- rownames(data_clean)

# Plot
pdf("trait_plot.pdf", width = 12, height = 72)  # Use a wider canvas

# Draw the main plot
object <- plotTree.datamatrix(
  tree_clean,
  X_factor,
  fsize = 0.5,
  yexp = 1,
  header = FALSE,
  xexp = 1.45,
  palettes = c("YlOrRd", "PuBuGn", "Greens", "Purples")
)

# Get the number of traits
n_traits <- ncol(X_factor)

tree_height <- max(nodeHeights(tree_clean))
x_legend <- tree_height * 1.3 
y_start <- Ntip(tree_clean) + 20 
y_gap <- 10 

label_map <- list(
  Thorn = c("No thorn", "Thorny"),
  Life_form = c("Herb", "Woody"),
  Fruit = c("Dry fruit", "Fleshy fruit"),
  Leaves = c("Simple leaf", "Compound leaf")
)

# Loop to add legends ---------------------------------------------
for (i in seq_len(n_traits)) {
  trait_name <- names(object$colors)[i]
  cols <- object$colors[[i]]
  levels <- names(cols)
  colors <- unname(cols)

  # Replace labels
  if (!is.null(label_map[[trait_name]])) {
    levels <- label_map[[trait_name]]
  }

  # Set the vertical position of each legend
  y_pos <- y_start - (i - 1) * y_gap

  legend(
    x = x_legend,
    y = y_pos,
    legend = levels,
    title = trait_name,
    fill = colors,
    cex = 0.9,
    bty = "n",
    y.intersp = 1.2  # Increase line spacing for clarity
  )
}

dev.off()




# **Process thorn**
thorn <- data[!is.na(data$Thorn), ]
chk_thorn <- name.check(tree, thorn)

tree.pruned <- drop.tip(tree, chk_thorn$tree_not_data)
thorn.pruned <- thorn[!(rownames(thorn) %in% chk_thorn$data_not_tree),,drop=FALSE]

toes_thorn <- setNames(as.factor(thorn.pruned[,"Thorn"]), rownames(thorn.pruned))

name.check(tree.pruned,thorn.pruned)
fitER_thorn <- fitMk(tree.pruned,toes_thorn,model="ER")
fitARD_thorn <- fitMk(tree.pruned,toes_thorn,model="ARD")

aic<-c(AIC(fitER_thorn),AIC(fitARD_thorn))
data.frame(model=c("ER","ARD"),
   logL=c(logLik(fitER_thorn),logLik(fitARD_thorn)),
   AIC=aic,delta.AIC=aic-min(aic))

tree.pruned <- ladderize(tree.pruned, right = FALSE)
thorn_simmap <- make.simmap(tree.pruned, toes_thorn, model = "ARD", nsim = 1000)
saveRDS(thorn_simmap,"thorn_simmap.rds")

pdf("thorn_simmap_fan_plot.pdf", width = 12, height = 12)  # A square canvas is recommended for a fan plot

plotSimmap(
  thorn_simmap[[1]],
  colors = cols,
  ftype = "i",
  fsize = 0.25,
  lwd = 2,
  type = "fan",
  offset = 0.4)

legend(
  "topright",  # Alternatively, use "bottomleft" / "topleft" as appropriate
  legend = levels(toes_thorn),
  pch = 22,
  pt.cex = 1.5,
  pt.bg = cols,
  bty = "n",
  cex = 0.8
)

dev.off()
#Count transitions between states in each simulation (summarize 100 stochastic maps to obtain transition counts, time spent in each state, etc.)
obj<-summary(thorn_simmap,plot=FALSE)
pdf("thorn_summary_simmap_fan_plot2.pdf", width = 12, height = 12)
plot(obj,
     type = "fan",   # The default angle is 0; change the angle to rotate the plot
     colors = cols,
     ftype = "i",
     fsize = 0.25,
     lwd = 1,
     offset = 0.8,
     cex = c(0.3, 0.1))
legend("topleft",
     legend = levels(toes_thorn),
     pch = 22,
     pt.cex = 1.5,
     pt.bg = cols,
     bty = "n",
     cex = 0.8)

dev.off()
###Plot the counts of transitions between states
simmap_summary <- describe.simmap(thorn_simmap)

mean_01 <- mean(simmap_summary$count[, "0,1"])
mean_10 <- mean(simmap_summary$count[, "1,0"])

# Scale edge widths
edge_weights <- c(mean_01, mean_10)
scaled_weights <- edge_weights / max(edge_weights) * 10

# Create the edge data
edges <- data.frame(
  from = c("0", "1"),
  to   = c("1", "0"),
  weight = edge_weights,
  width = scaled_weights
)

# Create the graph object
g <- graph_from_data_frame(edges, directed = TRUE)

# Save as a PNG image
#png("state_transitions_label_fix.png", width = 3000, height = 2250, res = 300)
pdf("thorn_state_transitions_graph.pdf", width = 10, height = 7.5) 
plot(g,
     edge.width = edges$width,
     edge.label = round(edges$weight, 1),
     edge.color = "darkblue",
     edge.curved = 0.3,
     edge.arrow.size = 2.5,
     edge.label.cex = 1.5,
     edge.label.dist = 6,           # Key: position labels farther from the edges
     vertex.size = 30,
     vertex.label.cex = 2,
     layout = layout_in_circle)

dev.off()


# **Process life_form**
life_form <- data[!is.na(data$Life_form), ]
life_form <- data[!is.na(data$Life_form), , drop = FALSE]
tree_life_form <- keep.tip(tree,intersect(tree$tip.label, rownames(life_form)))
life_form_pruned <- life_form[tree_life_form$tip.label,, drop = FALSE]
toes_life_form <- setNames(as.factor(life_form_pruned[,"Life_form"]), rownames(life_form_pruned))
name.check(tree_life_form, life_form_pruned)
fitER_life_form <- fitMk(tree_life_form, toes_life_form, model="ER")
fitARD_life_form <- fitMk(tree_life_form, toes_life_form, model="ARD")

aic<-c(AIC(fitER_life_form),AIC(fitARD_life_form))
data.frame(model=c("ER","ARD"),
   logL=c(logLik(fitER_life_form),logLik(fitARD_life_form)),
   AIC=aic,delta.AIC=aic-min(aic))

tree_life_form<- ladderize(tree_life_form, right = FALSE)
life_form_simmap <- make.simmap(tree_life_form, toes_life_form, model = "ARD", nsim = 1000)
saveRDS(life_form_simmap,"life_form_simmap.rds")
#########Plot one stochastic character mapping (SCM) simulation of trait evolution
pdf("life_form_simmap_fan_plot.pdf", width = 12, height = 12)  # A square canvas is recommended for a fan plot
plotSimmap(
  life_form_simmap[[1]],
  colors = cols,
  ftype = "i",
  fsize = 0.25,
  lwd = 2,
  type = "fan",
  offset = 0.4)

legend(
  "topright",  # Alternatively, use "bottomleft" / "topleft" as appropriate
  legend = levels(toes_life_form),
  pch = 22,
  pt.cex = 1.5,
  pt.bg = cols,
  bty = "n",
  cex = 0.8
)

dev.off()
#Count transitions between states in each simulation (summarize 100 stochastic maps to obtain transition counts, time spent in each state, etc.)
obj<-summary(life_form_simmap,plot=FALSE)
pdf("life_form_summary_simmap_fan_plot.pdf", width = 12, height = 12)
plot(obj,
     type = "fan",
     colors = cols,
     ftype = "i",
     fsize = 0.25,
     lwd = 1,
     offset = 0.8,
     cex = c(0.3, 0.1))
legend("topleft",
     legend = levels(toes_life_form),
     pch = 22,
     pt.cex = 1.5,
     pt.bg = cols,
     bty = "n",
     cex = 0.8)

# Close the PDF device
dev.off()
###############################################Plot the counts of transitions between states
simmap_summary <- describe.simmap(life_form_simmap)

mean_01 <- mean(simmap_summary$count[, "0,1"])
mean_10 <- mean(simmap_summary$count[, "1,0"])

# Scale edge widths
edge_weights <- c(mean_01, mean_10)
scaled_weights <- edge_weights / max(edge_weights) * 10

# Create the edge data
edges <- data.frame(
  from = c("0", "1"),
  to   = c("1", "0"),
  weight = edge_weights,
  width = scaled_weights
)

# Create the graph object
g <- graph_from_data_frame(edges, directed = TRUE)

# Save as a PNG image
#png("state_transitions_label_fix.png", width = 3000, height = 2250, res = 300)
pdf("life_form_state_transitions_graph.pdf", width = 10, height = 7.5) 
plot(g,
     edge.width = edges$width,
     edge.label = round(edges$weight, 1),
     edge.color = "darkblue",
     edge.curved = 0.3,
     edge.arrow.size = 2.5,
     edge.label.cex = 1.5,
     edge.label.dist = 6,           # Key: position labels farther from the edges
     vertex.size = 30,
     vertex.label.cex = 2,
     layout = layout_in_circle)

dev.off()

# **Process fruits**
fruits <- data[!is.na(data$Fruit), ]
chk_fruits <- name.check(tree, fruits)
tree_fruits <- drop.tip(tree, chk_fruits$tree_not_data)
fruits_pruned <- fruits[!(rownames(fruits) %in% chk_fruits$data_not_tree), , drop=FALSE]
toes_fruits <- setNames(as.factor(fruits_pruned[,"Fruit"]), rownames(fruits_pruned))
name.check(tree_fruits, fruits_pruned)
fitER_fruits <- fitMk(tree_fruits, toes_fruits, model="ER")
fitARD_fruits <- fitMk(tree_fruits, toes_fruits, model="ARD")


aic<-c(AIC(fitER_fruits),AIC(fitARD_fruits))
data.frame(model=c("ER","ARD"),
   logL=c(logLik(fitER_fruits),logLik(fitARD_fruits)),
   AIC=aic,delta.AIC=aic-min(aic))

tree_fruits<- ladderize(tree_fruits, right = FALSE)
fruits_simmap <- make.simmap(tree_fruits, toes_fruits, model = "ER", nsim = 1000)
saveRDS(fruits_simmap,"fruits_simmap.rds")
#########Plot one stochastic character mapping (SCM) simulation of trait evolution
pdf("fruits_simmap_fan_plot.pdf", width = 12, height = 12)  # A square canvas is recommended for a fan plot
plotSimmap(
  fruits_simmap[[1]],
  colors = cols,
  ftype = "i",
  fsize = 0.25,
  lwd = 2,
  type = "fan",
  offset = 0.4)

legend(
  "topright",  # Alternatively, use "bottomleft" / "topleft" as appropriate
  legend = levels(toes_fruits),
  pch = 22,
  pt.cex = 1.5,
  pt.bg = cols,
  bty = "n",
  cex = 0.8
)

dev.off()
#Count transitions between states in each simulation (summarize 1000 stochastic maps to obtain transition counts, time spent in each state, etc.)
obj<-summary(fruits_simmap,plot=FALSE)
pdf("fruits_summary_simmap_fan_plot.pdf", width = 12, height = 12)
plot(obj,
     type = "fan",
     colors = cols,
     ftype = "i",
     fsize = 0.25,
     lwd = 1,
     offset = 0.8,
     cex = c(0.3, 0.1))
legend("topleft",
     legend = levels(toes_fruits),
     pch = 22,
     pt.cex = 1.5,
     pt.bg = cols,
     bty = "n",
     cex = 0.8)

dev.off()
###############################################Plot the counts of transitions between states
simmap_summary <- describe.simmap(fruits_simmap)

mean_01 <- mean(simmap_summary$count[, "0,1"])
mean_10 <- mean(simmap_summary$count[, "1,0"])

# Scale edge widths
edge_weights <- c(mean_01, mean_10)
scaled_weights <- edge_weights / max(edge_weights) * 10

# Create the edge data
edges <- data.frame(
  from = c("0", "1"),
  to   = c("1", "0"),
  weight = edge_weights,
  width = scaled_weights
)

# Create the graph object
g <- graph_from_data_frame(edges, directed = TRUE)

# Save as a PNG image
#png("state_transitions_label_fix.png", width = 3000, height = 2250, res = 300)
pdf("fruits_state_transitions_graph.pdf", width = 10, height = 7.5) 
plot(g,
     edge.width = edges$width,
     edge.label = round(edges$weight, 1),
     edge.color = "darkblue",
     edge.curved = 0.3,
     edge.arrow.size = 2.5,
     edge.label.cex = 1.5,
     edge.label.dist = 6,           # Key: position labels farther from the edges
     vertex.size = 30,
     vertex.label.cex = 2,
     layout = layout_in_circle)

dev.off()

# Fruit sensitivity reconstruction under ARD (manually selected: delta AIC < 2).
tree_fruits<- ladderize(tree_fruits, right = FALSE)
fruits_ARD_simmap <- make.simmap(tree_fruits, toes_fruits, model = "ARD", nsim = 1000)
saveRDS(fruits_ARD_simmap,"fruits_ARD_simmap.rds")
#########Plot one stochastic character mapping (SCM) simulation of trait evolution
pdf("fruits_ARD_simmap_fan_plot.pdf", width = 12, height = 12)  # A square canvas is recommended for a fan plot
plotSimmap(
  fruits_ARD_simmap[[1]],
  colors = cols,
  ftype = "i",
  fsize = 0.25,
  lwd = 2,
  type = "fan",
  offset = 0.4)

legend(
  "topright",  # Alternatively, use "bottomleft" / "topleft" as appropriate
  legend = levels(toes_fruits),
  pch = 22,
  pt.cex = 1.5,
  pt.bg = cols,
  bty = "n",
  cex = 0.8
)

dev.off()
#Count transitions between states in each simulation (summarize 1000 stochastic maps to obtain transition counts, time spent in each state, etc.)
obj<-summary(fruits_ARD_simmap,plot=FALSE)
pdf("fruits_ARD_summary_simmap_fan_plot.pdf", width = 12, height = 12)
plot(obj,
     type = "fan",
     colors = cols,
     ftype = "i",
     fsize = 0.25,
     lwd = 1,
     offset = 0.8,
     cex = c(0.3, 0.1))
legend("topleft",
     legend = levels(toes_fruits),
     pch = 22,
     pt.cex = 1.5,
     pt.bg = cols,
     bty = "n",
     cex = 0.8)

dev.off()
###############################################Plot the counts of transitions between states
simmap_summary <- describe.simmap(fruits_ARD_simmap)

mean_01 <- mean(simmap_summary$count[, "0,1"])
mean_10 <- mean(simmap_summary$count[, "1,0"])

# Scale edge widths
edge_weights <- c(mean_01, mean_10)
scaled_weights <- edge_weights / max(edge_weights) * 10

# Create the edge data
edges <- data.frame(
  from = c("0", "1"),
  to   = c("1", "0"),
  weight = edge_weights,
  width = scaled_weights
)

# Create the graph object
g <- graph_from_data_frame(edges, directed = TRUE)

# Save as a PNG image
#png("state_transitions_label_fix.png", width = 3000, height = 2250, res = 300)
pdf("fruits_ARD_state_transitions_graph.pdf", width = 10, height = 7.5) 
plot(g,
     edge.width = edges$width,
     edge.label = round(edges$weight, 1),
     edge.color = "darkblue",
     edge.curved = 0.3,
     edge.arrow.size = 2.5,
     edge.label.cex = 1.5,
     edge.label.dist = 6,           # Key: position labels farther from the edges
     vertex.size = 30,
     vertex.label.cex = 2,
     layout = layout_in_circle)

dev.off()


# **Process leaves**
leaves <- data[!is.na(data$Leaves), ]
chk_leaves <- name.check(tree, leaves)
tree_leaves <- drop.tip(tree, chk_leaves$tree_not_data)
leaves_pruned <- leaves[!(rownames(leaves) %in% chk_leaves$data_not_tree), , drop=FALSE]
toes_leaves <- setNames(as.factor(leaves_pruned[,"Leaves"]), rownames(leaves_pruned))
name.check(tree_leaves, leaves_pruned)
fitER_leaves <- fitMk(tree_leaves, toes_leaves, model="ER")
fitARD_leaves <- fitMk(tree_leaves, toes_leaves, model="ARD")

aic<-c(AIC(fitER_leaves),AIC(fitARD_leaves))
data.frame(model=c("ER","ARD"),
   logL=c(logLik(fitER_leaves),logLik(fitARD_leaves)),
   AIC=aic,delta.AIC=aic-min(aic))

tree_leaves<- ladderize(tree_leaves, right = FALSE)
leaves_simmap <- make.simmap(tree_leaves, toes_leaves, model = "ARD", nsim = 1000)
saveRDS(leaves_simmap,"leaves_simmap.rds")
#########Plot one stochastic character mapping (SCM) simulation of trait evolution
pdf("leaves_simmap_fan_plot.pdf", width = 12, height = 12)  # A square canvas is recommended for a fan plot
plotSimmap(
  leaves_simmap[[1]],
  colors = cols,
  ftype = "i",
  fsize = 0.25,
  lwd = 2,
  type = "fan",
  offset = 0.4)

legend(
  "topright",  # Alternatively, use "bottomleft" / "topleft" as appropriate
  legend = levels(toes_leaves),
  pch = 22,
  pt.cex = 1.5,
  pt.bg = cols,
  bty = "n",
  cex = 0.8
)

dev.off()
#Count transitions between states in each simulation (summarize 100 stochastic maps to obtain transition counts, time spent in each state, etc.)
obj<-summary(leaves_simmap,plot=FALSE)
pdf("leaves_simmap_simmap_fan_plot.pdf", width = 12, height = 12)
plot(obj,
     type = "fan",
     colors = cols,
     ftype = "i",
     fsize = 0.25,
     lwd = 1,
     offset = 0.8,
     cex = c(0.3, 0.1))
legend("topleft",
     legend = levels(toes_leaves),
     pch = 22,
     pt.cex = 1.5,
     pt.bg = cols,
     bty = "n",
     cex = 0.8)

dev.off()
###############################################Plot the counts of transitions between states
simmap_summary <- describe.simmap(leaves_simmap)

mean_01 <- mean(simmap_summary$count[, "0,1"])
mean_10 <- mean(simmap_summary$count[, "1,0"])

# Scale edge widths
edge_weights <- c(mean_01, mean_10)
scaled_weights <- edge_weights / max(edge_weights) * 10

# Create the edge data
edges <- data.frame(
  from = c("0", "1"),
  to   = c("1", "0"),
  weight = edge_weights,
  width = scaled_weights
)

# Create the graph object
g <- graph_from_data_frame(edges, directed = TRUE)

# Save as a PNG image
#png("state_transitions_label_fix.png", width = 3000, height = 2250, res = 300)
pdf("leaves_state_transitions_graph.pdf", width = 10, height = 7.5) 
plot(g,
     edge.width = edges$width,
     edge.label = round(edges$weight, 1),
     edge.color = "darkblue",
     edge.curved = 0.3,
     edge.arrow.size = 2.5,
     edge.label.cex = 1.5,
     edge.label.dist = 6,           # Key: position labels farther from the edges
     vertex.size = 30,
     vertex.label.cex = 2,
     layout = layout_in_circle)

dev.off()
