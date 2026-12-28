library(phytools)
library(geiger)
library(dplyr)
tree <- read.tree("path/rutaceae_time.tre")
data <- read.csv("path/species_traits.csv", row.names=1, stringsAsFactors = TRUE)

# Match species between the phylogeny and trait data.
species_in_both <- intersect(tree$tip.label, rownames(data))
sub_tree <- drop.tip(tree, setdiff(tree$tip.label, species_in_both))
sub_data <- data[sub_tree$tip.label, , drop = FALSE]

# Retain complete cases for the combined trait plot.
data_clean <- na.omit(sub_data[, c("Geo","Kop")])

# Synchronize the pruned tree and trait data.
tree_clean <- drop.tip(sub_tree, setdiff(sub_tree$tip.label, rownames(data_clean)))
data_clean <- data_clean[tree_clean$tip.label, ]

# Encode both traits as binary factors.
X_factor <- data_clean[, c("Geo","Kop")] %>%
  lapply(function(x) factor(as.character(x), levels = c("0", "1"))) %>%
  as.data.frame()

rownames(X_factor) <- rownames(data_clean)


# Fit transition models and reconstruct ancestral states for Geo.
Geo <- data[!is.na(data$Geo), ]
chk_Geo <- name.check(tree, Geo)

tree.pruned <- drop.tip(tree, chk_Geo$tree_not_data)
Geo.pruned <- Geo[!(rownames(Geo) %in% chk_Geo$data_not_tree),,drop=FALSE]

toes_Geo <- setNames(as.factor(Geo.pruned[,"Geo"]), rownames(Geo.pruned))
name.check(tree.pruned,Geo.pruned)

fitER_Geo <- fitMk(tree.pruned,toes_Geo,model="ER")
fitARD_Geo <- fitMk(tree.pruned,toes_Geo,model="ARD")

aic<-c(AIC(fitER_Geo),AIC(fitARD_Geo))
data.frame(model=c("ER","ARD"),
   logL=c(logLik(fitER_Geo),logLik(fitARD_Geo)),
   AIC=aic,delta.AIC=aic-min(aic))

tree.pruned <- ladderize(tree.pruned, right = FALSE)
Geo_simmap <- make.simmap(tree.pruned, toes_Geo, model = "ARD", nsim = 1000, pi = c(0, 1))
saveRDS(Geo_simmap,"Geo_simmap.rds")

geo_cols <- c("1" = "#D55E00", "0" = "#56B4E9")
pdf("Geo_simmap_fan_plot.pdf", width = 12, height = 12)

plotSimmap(
  Geo_simmap[[1]],
  colors = geo_cols,
  ftype = "i",
  fsize = 0.25,
  lwd = 2,
  type = "fan",
  offset = 0.4)
current_levels <- levels(toes_Geo)
legend(
  "topright",
  legend = levels(toes_Geo),
  pch = 22,
  pt.cex = 1.5,
  pt.bg = geo_cols[current_levels],
  bty = "n",
  cex = 0.8
)

dev.off()
# Summarize ancestral states and transitions across 1,000 stochastic maps.
obj<-summary(Geo_simmap,plot=FALSE)

pdf("Geo_summary_simmap_fan_plot2.pdf", width = 12, height = 12)
plot(obj,
     type = "fan",
     colors = geo_cols,
     ftype = "i",
     fsize = 0.25,
     lwd = 1,
     offset = 0.8,
     cex = c(0.3, 0.1))

current_levels <- levels(toes_Geo)
legend("topleft",
     legend = levels(toes_Geo),
     pch = 22,
     pt.cex = 1.5,
     pt.bg = geo_cols[current_levels],
     bty = "n",
     cex = 0.8)

dev.off()
# Plot mean transition counts between the two states.
library(igraph)
simmap_summary <- describe.simmap(Geo_simmap)

mean_01 <- mean(simmap_summary$count[, "0,1"])
mean_10 <- mean(simmap_summary$count[, "1,0"])

edge_weights <- c(mean_01, mean_10)
scaled_weights <- edge_weights / max(edge_weights) * 10

edges <- data.frame(
  from = c("0", "1"),
  to   = c("1", "0"),
  weight = edge_weights,
  width = scaled_weights
)

g <- graph_from_data_frame(edges, directed = TRUE)

pdf("Geo_state_transitions_graph.pdf", width = 10, height = 7.5)
plot(g,
     edge.width = edges$width,
     edge.label = round(edges$weight, 1),
     edge.color = "darkblue",
     edge.curved = 0.3,
     edge.arrow.size = 2.5,
     edge.label.cex = 1.5,
     edge.label.dist = 6,
     vertex.size = 30,
     vertex.label.cex = 2,
     layout = layout_in_circle)

dev.off()

# Geo ER reconstruction (manually selected model; tropical root).
tree.pruned <- ladderize(tree.pruned, right = FALSE)
Geo_ER_simmap <- make.simmap(tree.pruned, toes_Geo, model = "ER", nsim = 1000, pi = c(0, 1))
saveRDS(Geo_ER_simmap,"Geo_ER_simmap.rds")

geo_cols <- c("1" = "#D55E00", "0" = "#56B4E9")
pdf("Geo_ER_simmap_fan_plot.pdf", width = 12, height = 12)

plotSimmap(
  Geo_ER_simmap[[1]],
  colors = geo_cols,
  ftype = "i",
  fsize = 0.25,
  lwd = 2,
  type = "fan",
  offset = 0.4)
current_levels <- levels(toes_Geo)
legend(
  "topright",
  legend = levels(toes_Geo),
  pch = 22,
  pt.cex = 1.5,
  pt.bg = geo_cols[current_levels],
  bty = "n",
  cex = 0.8
)

dev.off()
# Summarize ancestral states and transitions across 1,000 stochastic maps.
obj<-summary(Geo_ER_simmap,plot=FALSE)

pdf("Geo_ER_summary_simmap_fan_plot2.pdf", width = 12, height = 12)
plot(obj,
     type = "fan",
     colors = geo_cols,
     ftype = "i",
     fsize = 0.25,
     lwd = 1,
     offset = 0.8,
     cex = c(0.3, 0.1))

current_levels <- levels(toes_Geo)
legend("topleft",
     legend = levels(toes_Geo),
     pch = 22,
     pt.cex = 1.5,
     pt.bg = geo_cols[current_levels],
     bty = "n",
     cex = 0.8)

dev.off()
# Plot mean transition counts between the two states.
library(igraph)
simmap_summary <- describe.simmap(Geo_ER_simmap)

mean_01 <- mean(simmap_summary$count[, "0,1"])
mean_10 <- mean(simmap_summary$count[, "1,0"])

edge_weights <- c(mean_01, mean_10)
scaled_weights <- edge_weights / max(edge_weights) * 10

edges <- data.frame(
  from = c("0", "1"),
  to   = c("1", "0"),
  weight = edge_weights,
  width = scaled_weights
)

g <- graph_from_data_frame(edges, directed = TRUE)

pdf("Geo_ER_state_transitions_graph.pdf", width = 10, height = 7.5)
plot(g,
     edge.width = edges$width,
     edge.label = round(edges$weight, 1),
     edge.color = "darkblue",
     edge.curved = 0.3,
     edge.arrow.size = 2.5,
     edge.label.cex = 1.5,
     edge.label.dist = 6,
     vertex.size = 30,
     vertex.label.cex = 2,
     layout = layout_in_circle)

dev.off()


# Fit transition models and reconstruct ancestral states for Kop.
Kop <- data[!is.na(data$Kop), ]
chk_Kop <- name.check(tree, Kop)
tree_Kop <- drop.tip(tree, chk_Kop$tree_not_data)
Kop_pruned <- Kop[!(rownames(Kop) %in% chk_Kop$data_not_tree), , drop=FALSE]
toes_Kop <- setNames(as.factor(Kop_pruned[,"Kop"]), rownames(Kop_pruned))
name.check(tree_Kop, Kop_pruned)
fitER_Kop <- fitMk(tree_Kop, toes_Kop, model="ER")
fitARD_Kop <- fitMk(tree_Kop, toes_Kop, model="ARD")

aic<-c(AIC(fitER_Kop),AIC(fitARD_Kop))
data.frame(model=c("ER","ARD"),
   logL=c(logLik(fitER_Kop),logLik(fitARD_Kop)),
   AIC=aic,delta.AIC=aic-min(aic))

tree_Kop<- ladderize(tree_Kop, right = FALSE)
Kop_simmap <- make.simmap(tree_Kop, toes_Kop, model = "ARD", nsim = 1000, pi = c(0, 1))
saveRDS(Kop_simmap,"Kop_simmap.rds")
# Plot one stochastic character map.
kop_cols <- c("1" = "#D55E00", "0" = "#56B4E9")
pdf("Kop_simmap_fan_plot.pdf", width = 12, height = 12)
plotSimmap(
  Kop_simmap[[1]],
  colors = kop_cols,
  ftype = "i",
  fsize = 0.25,
  lwd = 2,
  type = "fan",
  offset = 0.4)
current_levels <- levels(toes_Kop)
legend(
  "topright",
  legend = levels(toes_Kop),
  pch = 22,
  pt.cex = 1.5,
  pt.bg = kop_cols[current_levels],
  bty = "n",
  cex = 0.8
)

dev.off()

# Summarize ancestral states and transitions across 1,000 stochastic maps.
obj<-summary(Kop_simmap,plot=FALSE)
pdf("Kop_summary_simmap_fan_plot.pdf", width = 12, height = 12)
plot(obj,
     type = "fan",
     colors = kop_cols,
     ftype = "i",
     fsize = 0.25,
     lwd = 1,
     offset = 0.8,
     cex = c(0.3, 0.1))

current_levels <- levels(toes_Kop)
legend("topleft",
     legend = levels(toes_Kop),
     pch = 22,
     pt.cex = 1.5,
     pt.bg = kop_cols[current_levels],
     bty = "n",
     cex = 0.8)

dev.off()

# Plot mean transition counts between the two states.
simmap_summary <- describe.simmap(Kop_simmap)
library(igraph)

mean_01 <- mean(simmap_summary$count[, "0,1"])
mean_10 <- mean(simmap_summary$count[, "1,0"])

edge_weights <- c(mean_01, mean_10)
scaled_weights <- edge_weights / max(edge_weights) * 10

edges <- data.frame(
  from = c("0", "1"),
  to   = c("1", "0"),
  weight = edge_weights,
  width = scaled_weights
)

g <- graph_from_data_frame(edges, directed = TRUE)

pdf("Kop_state_transitions_graph.pdf", width = 10, height = 7.5)
plot(g,
     edge.width = edges$width,
     edge.label = round(edges$weight, 1),
     edge.color = "darkblue",
     edge.curved = 0.3,
     edge.arrow.size = 2.5,
     edge.label.cex = 1.5,
     edge.label.dist = 6,
     vertex.size = 30,
     vertex.label.cex = 2,
     layout = layout_in_circle)

dev.off()

# Kop ER sensitivity reconstruction (tropical root).
tree_Kop<- ladderize(tree_Kop, right = FALSE)
Kop_ER_simmap <- make.simmap(tree_Kop, toes_Kop, model = "ER", nsim = 1000, pi = c(0, 1))
saveRDS(Kop_ER_simmap,"Kop_ER_simmap.rds")
# Plot one stochastic character map.
kop_cols <- c("1" = "#D55E00", "0" = "#56B4E9")
pdf("Kop_ER_simmap_fan_plot.pdf", width = 12, height = 12)
plotSimmap(
  Kop_ER_simmap[[1]],
  colors = kop_cols,
  ftype = "i",
  fsize = 0.25,
  lwd = 2,
  type = "fan",
  offset = 0.4)
current_levels <- levels(toes_Kop)
legend(
  "topright",
  legend = levels(toes_Kop),
  pch = 22,
  pt.cex = 1.5,
  pt.bg = kop_cols[current_levels],
  bty = "n",
  cex = 0.8
)

dev.off()

# Summarize ancestral states and transitions across 1,000 stochastic maps.
obj<-summary(Kop_ER_simmap,plot=FALSE)
pdf("Kop_ER_summary_simmap_fan_plot.pdf", width = 12, height = 12)
plot(obj,
     type = "fan",
     colors = kop_cols,
     ftype = "i",
     fsize = 0.25,
     lwd = 1,
     offset = 0.8,
     cex = c(0.3, 0.1))

current_levels <- levels(toes_Kop)
legend("topleft",
     legend = levels(toes_Kop),
     pch = 22,
     pt.cex = 1.5,
     pt.bg = kop_cols[current_levels],
     bty = "n",
     cex = 0.8)

dev.off()

# Plot mean transition counts between the two states.
simmap_summary <- describe.simmap(Kop_ER_simmap)
library(igraph)

mean_01 <- mean(simmap_summary$count[, "0,1"])
mean_10 <- mean(simmap_summary$count[, "1,0"])

edge_weights <- c(mean_01, mean_10)
scaled_weights <- edge_weights / max(edge_weights) * 10

edges <- data.frame(
  from = c("0", "1"),
  to   = c("1", "0"),
  weight = edge_weights,
  width = scaled_weights
)

g <- graph_from_data_frame(edges, directed = TRUE)

pdf("Kop_ER_state_transitions_graph.pdf", width = 10, height = 7.5)
plot(g,
     edge.width = edges$width,
     edge.label = round(edges$weight, 1),
     edge.color = "darkblue",
     edge.curved = 0.3,
     edge.arrow.size = 2.5,
     edge.label.cex = 1.5,
     edge.label.dist = 6,
     vertex.size = 30,
     vertex.label.cex = 2,
     layout = layout_in_circle)

dev.off()
