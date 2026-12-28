library(sf)
library(bioregion)
library(dplyr)
d <- read.csv("path/arcgis/joint_output.csv")
df <- d %>% filter(!is.na(SPECIES) & SPECIES != "")
df_selected <- df %>% select(TARGET_FID, SPECIES)
df_summary <- df_selected %>%
  group_by(TARGET_FID, SPECIES) %>%
  summarise(Abundance = n(), .groups = "drop")
write.csv(df_summary,"Rutaceae_Abundance.csv")
df_summary <- as.data.frame(df_summary)
geometry <- st_read("path/arcgis/2.shp")
mat <- net_to_mat(df_summary, weight = TRUE, squared = FALSE, symmetrical = FALSE, missing_value = 0)
mat_filtered <- mat[, colSums(mat > 0) > 2]
mat_clean <- mat_filtered[rowSums(mat_filtered) > 0, ]
mat_clean <- mat_clean[, colSums(mat_clean) > 0]

dissim <- dissimilarity(mat_clean, metric ="all")
###Selecting the optimal number of clusters
tree <- hclu_hierarclust(dissim,
                          optimal_tree_method = "best",
                          n_clust = 8:15)
a <- bioregionalization_metrics(tree,
                                dissimilarity = dissim,
                                species_col = "Node2",
                                site_col = "Node1",
                                eval_metric = "anosim")
find_optimal_n(a, criterion = 'increasing_step', plot = FALSE)
nhclu_kmeans <- nhclu_kmeans(dissim, n_clust = 14, index = "Simpson")
clustered_data <- nhclu_kmeans$clusters
merged_data <- merge(geometry, clustered_data, by.x = "TARGET_FID", by.y = "ID")
map <- map_bioregions(nhclu_kmeans,merged_data, write_clusters = TRUE, plot = FALSE)

library(ggplot2)

cluster_col <- "K_14"
if (!cluster_col %in% names(merged_data)) {
  stop("The K_14 column was not found. Run names(clustered_data) to check the clustering column name.")
}

cluster_id <- as.character(merged_data[[cluster_col]])
if (anyNA(cluster_id) || !setequal(unique(cluster_id), as.character(1:14))) {
  stop("Check that all cluster IDs from 1 to 14 are present after merging.")
}

plot_data <- st_transform(merged_data, 4326)
plot_data$Cluster <- factor(cluster_id, levels = as.character(1:14))

land <- rnaturalearth::ne_download(
  scale = 110, type = "land", category = "physical", returnclass = "sf"
)

p <- ggplot() +
  geom_sf(data = land, fill = "#F4F4F4", colour = NA) +
  geom_vline(
    xintercept = seq(-180, 180, 60),
    colour = "#D6D6D6", linewidth = 0.20
  ) +
  geom_hline(
    yintercept = seq(-60, 60, 30),
    colour = "#D6D6D6", linewidth = 0.20
  ) +
  geom_sf(
    data = land, fill = NA,
    colour = "#C5C5C5", linewidth = 0.18
  ) +
  geom_sf(data = plot_data, aes(fill = Cluster), colour = NA) +
  scale_fill_manual(
    name = "Cluster",
    values = setNames(hcl.colors(14, "Dark 3"), 1:14)
  ) +
  scale_x_continuous(
  breaks = seq(-180, 180, by = 60),
  labels = function(x) {
    direction <- ifelse(x < 0, "W", ifelse(x > 0, "E", ""))
    direction[x %in% c(-180, 180)] <- ""
    paste0(abs(x), "\u00B0", direction)
  }
)  +
  scale_y_continuous(breaks = seq(-60, 60, 30)) +
  coord_sf(
  crs = st_crs(4326),
  default_crs = st_crs(4326),
  xlim = c(-180, 180),
  ylim = c(-60, 90),
  expand = FALSE,
  label_axes = list(bottom = "E")
) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE, title.position = "top")) +
  theme_minimal(base_family = "Arial", base_size = 12) +
  theme(
    text = element_text(colour = "black"),
    axis.title = element_blank(),
    axis.text.x = element_text(colour = "black", size = 12),
    axis.text.y = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(colour = "black", size = 12),
    legend.text = element_text(colour = "black", size = 12),
    legend.key.width = grid::unit(7, "mm"),
    plot.margin = margin(4, 6, 4, 6, unit = "mm")
  )

p <- p + theme(
  panel.border = element_rect(
    colour = "#D6D6D6", fill = NA, linewidth = 0.25
  ),
  axis.text.x = element_text(
    family = "Arial", colour = "black", size = 12,
    margin = margin(t = 2)
  ),
  legend.box.spacing = grid::unit(1, "mm"),
  legend.margin = margin(0, 0, 0, 0),
  legend.box.margin = margin(0, 0, 0, 0),
  legend.key.height = grid::unit(5, "mm"),
  plot.margin = margin(2, 3, 2, 3, unit = "mm")
)

ggsave(
  "bioregion_k14.pdf", plot = p,
  device = grDevices::cairo_pdf,
  width = 210, height = 120, units = "mm", bg = "white"
)
