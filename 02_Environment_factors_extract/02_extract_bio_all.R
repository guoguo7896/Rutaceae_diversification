############################################################
# Rutaceae occurrence points -> climate + soil variables
# Steps:
#   1. Extract climate data (CHELSA bio1-19, CRU TS, altitude, AI, Koeppen)
#   2. Extract soil data (HWSD2: SOM)
#   3. Merge climate and soil into one big table
# Coordinate columns are named combined_lon / combined_lat
# throughout, matching All_Rutaceae_Native.csv (no renaming).
############################################################
rm(list=ls())

library(raster)
library(rio)
library(readxl)
library(dplyr)
library(RANN)
library(data.table)


############################################################
# STEP 1. Extract climate data
# Read the native-range occurrence points and extract, at each
# point: altitude, aridity index (AI), Koeppen tropics, the 19
# CHELSA bioclim variables (rescaled; temperature variables
# converted to degrees C) and 10 CRU TS variables. Results are
# combined into one data frame (all_data) and saved.
############################################################
site <- read.csv("path/All_Rutaceae_Native.csv", header=TRUE)
coordinates(site) <- c("combined_lon", "combined_lat")


# 1.1 Extract environmental data
alt <- raster("path/alt.asc")
KoeppenTropics <- raster("path/KoeppenTropics.asc")
AI <- raster("path/AI.asc")

alt_data <- extract(alt, site)
KoeppenTropics_data <- extract(KoeppenTropics, site)
AI_data <- extract(AI, site)

# 1.2 Extract CHELSA data
bio_data <- list()
temp_bio_vars <- c(1, 5, 6, 8, 9, 10, 11)  # temperature variables that need conversion

for (i in 1:19) {
  file_path <- paste0("path/bio", i, ".asc")
  bio_raster <- raster(file_path)

  if (i %in% temp_bio_vars) {
    bio_raster <- bio_raster * 0.1 - 273.15  # temperature correction (to degrees C)
  } else {
    bio_raster <- bio_raster * 0.1  # correction for the other variables
  }

  bio_data[[paste0("bio", i)]] <- extract(bio_raster, site)
}

# 1.3 Extract CRU TS variables (10 variables)
cru_vars <- c("pet")
cru_data <- list()

for (var in cru_vars) {
  # CRU ASC files are assumed to be in the same directory
  file_path <- paste0("path/", var, "_CRU_TS.asc")

  # Skip with a warning if the file does not exist
  if (!file.exists(file_path)) {
    warning(paste("CRU file not found:", file_path))
    next
  }

  # Read the raster and extract values at the points
  cru_raster <- raster(file_path)
  cru_data[[var]] <- extract(cru_raster, site)
}

# 1.4 Convert to a data frame and combine all climate variables
site <- as.data.frame(site)

all_data <- cbind(
  site,
  alt_data,
  AI_data,
  KoeppenTropics_data,
  bio_data,
  cru_data
)

# Save the climate table
write.csv(all_data,file="path/Rutaceae_bio_all.csv", row.names = FALSE)


############################################################
# STEP 2. Extract soil data (HWSD2)
# Convert the HWSD2 raster to a table of SMU IDs with coordinates,
# keep the dominant soil component per SMU (max SHARE, SEQUENCE 1),
# compute soil organic matter (SOM).
# Each occurrence point then receives the SOM values of its
# nearest HWSD2 pixel (nearest-neighbour search).
############################################################

# 2.1 HWSD2 raster -> table of (lon, lat, SMU ID)
bil_data <- raster("path/HWSD2.bil")
coords <- coordinates(bil_data)
values <- values(bil_data)
bil_df <- data.frame(lon = coords[, 1],
                     lat = coords[, 2],
                     value = values) %>%
          filter(!is.na(value))
summary(bil_df)
export(bil_df, "path/HWSD2_SMU_ID.csv")

# 2.2 Dominant soil component per SMU, split by layer (D1-D7)
data <- import("HWSD2_LAYERS_mdb.xlsx")  # xlsx exported from the .mdb file with Windows Access
result <- data %>%
  group_by(HWSD2_SMU_ID) %>%
  filter(SHARE == max(SHARE, na.rm = TRUE) & SEQUENCE == 1)
export(result, "HWSD2_LAYERS_Max.xlsx")
result_D1 <- result[result$LAYER == "D1", ]
result_D2 <- result[result$LAYER == "D2", ]
result_D3 <- result[result$LAYER == "D3", ]
result_D4 <- result[result$LAYER == "D4", ]
result_D5 <- result[result$LAYER == "D5", ]
result_D6 <- result[result$LAYER == "D6", ]
result_D7 <- result[result$LAYER == "D7", ]
sheets <- list(
  "LAYERS_Max_All" = result,
  "D1" = result_D1,
  "D2" = result_D2,
  "D3" = result_D3,
  "D4" = result_D4,
  "D5" = result_D5,
  "D6" = result_D6,
  "D7" = result_D7
)
export(sheets, "HWSD2_LAYERS.xlsx")

# 2.3 Build the SOM lookup per SMU (sheet 2 = layer D1)
site_data <- read.csv("path/All_Rutaceae_Native.csv")
SMU_ID <- fread("path/HWSD2_SMU_ID.csv")

# Convert soil organic carbon to soil organic matter.
df_layers <- import("path/HWSD2_LAYERS.xlsx", sheet = 2) %>%
  dplyr::select(HWSD2_SMU_ID, ORG_CARBON) %>%
  mutate(SOM = ORG_CARBON * 1.724) %>%
  dplyr::select(HWSD2_SMU_ID, SOM)

# Match SOM values to soil raster coordinates.
df_env <- SMU_ID %>%
  rename(HWSD2_SMU_ID = value) %>%
  left_join(df_layers, by = "HWSD2_SMU_ID") %>%
  filter(SOM > 0)

# 2.4 Assign SOM from the nearest retained soil pixel.
dat_coords <- as.matrix(df_env[, c("lon", "lat")])
site_coords <- as.matrix(
  site_data[, c("combined_lon", "combined_lat")]
)

nearest <- nn2(
  data = dat_coords,
  query = site_coords,
  k = 1
)
nearest_indices <- nearest$nn.idx[, 1]

if (!"som" %in% colnames(site_data)) {
  site_data$som <- NA_real_
}

is_missing_som <- is.na(site_data$som)

site_data$som[is_missing_som] <-
  df_env$SOM[nearest_indices[is_missing_som]] * 10

# Save the occurrence-level SOM table.
export(site_data, "path/distrbution_soil.csv")


############################################################
# STEP 3. Merge climate and soil into one big table
# Harmonize species names (spaces -> "_", hyphens removed) in both
# tables, make sure the coordinates are numeric, then left-join the
# som onto the climate table by
# species_name + combined_lon + combined_lat.
############################################################

all_bio <- all_data   # climate table from STEP 1

all_bio$species_name <- gsub("-", "", gsub(" ", "_", all_bio$species_name))
site_data$species_name <- gsub("-", "", gsub(" ", "_", site_data$species_name))
all_bio_dt <- as.data.table(all_bio)
site_data_dt <- as.data.table(site_data)

all_bio_dt[, combined_lon := as.numeric(combined_lon)]
all_bio_dt[, combined_lat := as.numeric(combined_lat)]
site_data_dt[, combined_lon := as.numeric(combined_lon)]
site_data_dt[, combined_lat := as.numeric(combined_lat)]

merged_bio_soil <- merge(
  all_bio_dt,
  site_data_dt[, .(species_name, combined_lon, combined_lat, som)],
  by = c("species_name", "combined_lon", "combined_lat"),
  all.x = TRUE
)

# Sanity checks: no rows gained/lost, and how many points lack soil data
if (nrow(merged_bio_soil) != nrow(all_bio_dt)) {
  warning("Row count changed after merging: check duplicated species/coordinate keys.")
}
message("Points without SOM after merge: ", sum(is.na(merged_bio_soil$som)))

fwrite(merged_bio_soil, "Rutaceae_bio_soil_all.csv", row.names = FALSE)