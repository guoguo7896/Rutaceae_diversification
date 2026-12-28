############################################################
# Rutaceae occurrence data pipeline
# Steps:
#   1. Download GBIF data
#   2. Download iDigBio data
#   3. Merge data
#   4. Species name matching
#   5. Clean data
#   6. Remove introduced-range records
############################################################

# Load packages
library(rgbif)
library(purrr)
library(gatoRs)
library(dplyr)
library(readr)
library(ridigbio)
library(CoordinateCleaner)
library(magrittr)
library(rWCVP)
library(tidyverse)
library(sf)
library(ggplot2)
library(maps)

setwd("path/")
############################################################
# STEP 1. Download GBIF data
# Match the POWO species list to the GBIF backbone to get
# taxon keys, then submit a download request.
# Once GBIF finishes processing, download the zip from the
# GBIF website and unzip it to get gbif_data.csv.
############################################################

# GBIF account credentials
user <- "xxx"
pwd <- "xxx"
email <- "xxx"

# Read the species checklist (first column = species names)
file_url <- read.csv("path/Rutaceae_powo_species_withsubfamily.csv", header=TRUE, sep=";")

# Match names to the GBIF backbone and extract taxon keys.
# Only exact matches to accepted names in Plantae are kept;
# all matches are saved to all_matches.tsv for manual inspection.
gbif_taxon_keys <- file_url[,1] %>%  # the first column is species names
  taxize::get_gbifid_(method="backbone") %>%  # match names to the GBIF backbone to get taxonkeys
  imap(~ .x %>% mutate(original_sciname = .y)) %>%  # add original name back into data.frame
  bind_rows() %T>% # combine all data.frames into one
  readr::write_tsv(path = "all_matches.tsv") %>% # save as side effect
  filter(matchtype == "EXACT" & status == "ACCEPTED") %>% # get only accepted and matched names
  filter(kingdom == "Plantae") %>% # remove anything that might have matched to a non-plant
  pull(usagekey) # get the gbif taxonkeys

# Submit the download request
occ_download( pred_in("taxonKey", gbif_taxon_keys),
  format = "SIMPLE_CSV",
  user=user,pwd=pwd,email=email
  )
# After the download is ready, get the data from the GBIF website


############################################################
# STEP 2. Download iDigBio data
# Query iDigBio species by species (records with coordinates
# only). A failed species does not stop the loop.
############################################################

# Clean the species list (trim spaces, drop NA/empty, deduplicate)
species_names <- unique(trimws(as.character(file_url[[1]])))
species_names <- species_names[
  !is.na(species_names) & nzchar(species_names)
]

all_results <- list()
failed_species <- character()

for (sp in species_names) {
  message("Downloading: ", sp)

  results <- tryCatch(
    idig_search_records(
      rq = list(
        scientificname = sp,
        geopoint = list(type = "exists")   # only records with coordinates
      )
    ),
    error = function(e) {
      message("Failed: ", sp, " — ", conditionMessage(e))
      NULL
    }
  )

  if (is.null(results)) {
    failed_species <- c(failed_species, sp)
    next
  }

  if (nrow(results) > 0) {
    all_results[[sp]] <- results
  }
}

# Combine results and save; stop if nothing was retrieved
combined_results <- bind_rows(all_results)

if (nrow(combined_results) == 0) {
  stop("No iDigBio records were retrieved.")
}

write.csv(
  combined_results,
  "./idigbio/idigbio_data.csv",
  row.names = FALSE
)


############################################################
# STEP 3. Merge data
# Read the three sources (NSII/CVH, GBIF, iDigBio), keep only
# species name and coordinates, harmonize column names to
# species / Latitude / Longitude, then bind them together.
# Records with missing species names or invalid coordinates
# (non-numeric, or outside -180~180 / -90~90) are removed.
############################################################
setwd("path/")

# Merge NSII, CVH, GBIF and iDigBio distribution data
nsc <- read.csv(
  "nsiicvh_clean.csv",
  stringsAsFactors = FALSE
) %>%
  select(
    species = Species,
    Latitude,
    Longitude
  )

gbf <- read.delim(
  "../gbif_specieslist/0013367-240906103802322.csv",
  header = TRUE,
  row.names = NULL
) %>%
  select(
    species,
    Latitude = decimalLatitude,
    Longitude = decimalLongitude
  )

idi <- read.csv(
  "../idigbio/idigbio_data.csv",
  header = TRUE,
  row.names = NULL
) %>%
  select(
    species = scientificname,
    Latitude = geopoint.lat,
    Longitude = geopoint.lon
  )
standardize_types <- function(x) {
  x %>%
    mutate(
      species = trimws(as.character(species)),
      Longitude = suppressWarnings(
        as.numeric(as.character(Longitude))
      ),
      Latitude = suppressWarnings(
        as.numeric(as.character(Latitude))
      )
    )
}

gbf <- standardize_types(gbf)
idi <- standardize_types(idi)
nsc <- standardize_types(nsc)

combined_data <- bind_rows(gbf, idi, nsc) %>%
  mutate(
    Longitude = suppressWarnings(
      as.numeric(as.character(Longitude))
    ),
    Latitude = suppressWarnings(
      as.numeric(as.character(Latitude))
    )
  ) %>%
  filter(
    !is.na(species),
    nzchar(trimws(species)),
    is.finite(Longitude),
    is.finite(Latitude),
    between(Longitude, -180, 180),
    between(Latitude, -90, 90)
  )


############################################################
# STEP 4. Species name matching
# Names differ between databases (authors, synonyms,
# spelling variants), so match every name to WCVP and
# replace it with the WCVP accepted species name.
# Unmatched names (and non-species ranks) are dropped.
############################################################

# wcvp_match_names needs a data.frame; the column name = name_col
unique_species <- combined_data %>%
  distinct(species) %>%
  rename(scientificname = species)

species_matches <- wcvp_match_names(
  unique_species,
  name_col = "scientificname",
  fuzzy = TRUE,
  progress_bar = FALSE
)


# Summarize match types and save unmatched names
table(species_matches$match_type)
unmatched <- species_matches %>% filter(match_type == "No match")
write.csv(unmatched, "species_unmatched.csv", row.names = FALSE)

# Build a lookup table: original name -> WCVP accepted name
name_map <- species_matches %>%
  filter(match_type != "No match") %>%
  # if the match is a synonym, use its accepted-name ID;
  # if it is already accepted, use its own ID
  mutate(acc_id = coalesce(wcvp_accepted_id, wcvp_id)) %>%
  left_join(
    rWCVPdata::wcvp_names %>%
      select(plant_name_id, accepted_name = taxon_name, accepted_rank = taxon_rank),
    by = c("acc_id" = "plant_name_id")
  ) %>%
  filter(accepted_rank == "Species") %>%      # keep species rank only
  distinct(scientificname, accepted_name)

name_map %>% count(scientificname) %>% filter(n > 1)

# Replace the species column with accepted names; drop unmatched records
combined_data <- combined_data %>%
  inner_join(name_map, by = c("species" = "scientificname")) %>%
  mutate(species = accepted_name) %>%
  select(-accepted_name)


############################################################
# STEP 5. Clean data
# Use CoordinateCleaner to remove suspicious coordinates
# (herbarium/institution locations, country or region
# centroids, equal lon/lat, zeros, points in the sea),
# then remove duplicate coordinates within each species.
############################################################

distribution_all_clean <- clean_coordinates(
  x = as.data.frame(combined_data),
  lon = "Longitude",
  lat = "Latitude",
  species = "species",
  tests = c(
    "institutions", "centroids", "equal", "zeros", "seas"
  ),
  centroids_rad = 1000,      # centroid radius, in metres
  centroids_detail = "both",
  inst_rad = 100,            # institution radius, in metres
  zeros_rad = 0,
  value = "clean"            # return the cleaned data directly
)

# Keep one record per species per coordinate pair
distribution_duplicate_removal <- distribution_all_clean %>%
  distinct(
    species,
    Longitude,
    Latitude,
    .keep_all = TRUE
  )

write.csv(
  distribution_duplicate_removal,
  "4database_all.csv",
  row.names = FALSE
)


############################################################
# STEP 6. Remove introduced-range records
# For each species, take its WCVP native range, add a ~1 km
# (0.009 degree) buffer, and keep only points inside it.
# This removes records from cultivation or introduced ranges.
# Species without native range information are logged in
# missing_native_ranges.txt.
############################################################
setwd("path/")

# Read the cleaned data and list species that actually have records
all_data <- read_csv("path/4database_all.csv")
# Extract unique species names
species_names <- unique(all_data$species)

# Turn off s2 so st_buffer distance is in degrees and to avoid
# "Loop is not valid" errors with some polygons
sf_use_s2(FALSE)

all_list <- list()
write("", file = "./missing_native_ranges.txt")

for (sp in species_names) {
  # Records of the current species as an sf point object
  sp_data <- all_data %>% filter(species == sp)
  sp_sf <- st_as_sf(sp_data, coords = c("Longitude", "Latitude"), crs = 4326)

  # Get the WCVP native range (NULL if unavailable)
  native_range <- tryCatch(
    wcvp_distribution(sp, taxon_rank = "species", native = TRUE,
                      introduced = FALSE, extinct = FALSE,
                      location_doubtful = FALSE),
    error = function(e) NULL
  )

  # No native range information: log the species and skip
  if (is.null(native_range) || nrow(native_range) == 0) {
    message("No native range: ", sp)
    write(paste("No native range:", sp), "./missing_native_ranges.txt", append = TRUE)
    next
  }

  # Fix geometry, merge polygons, add the buffer, and test which
  # points fall inside; a geometry error skips only this species
  keep <- tryCatch({
    buffered <- native_range %>% st_make_valid() %>% st_union() %>% st_buffer(0.009)
    st_intersects(sp_sf, buffered, sparse = FALSE)[, 1]
  }, error = function(e) {
    message("Geometry error: ", sp, " - ", conditionMessage(e))
    NULL
  })
  if (is.null(keep) || !any(keep)) next

  # Extract coordinates of retained points and save per-species file
  sp_filtered <- sp_sf[keep, ]
  coords <- st_coordinates(sp_filtered)
  out <- data.frame(
    species_name = sp_filtered$species,
    combined_lon = coords[, "X"],
    combined_lat = coords[, "Y"]
  )

  write.csv(out, paste0("./", gsub(" ", "_", sp), "_native.csv"), row.names = FALSE)
  all_list[[sp]] <- out
}

# Combine all species into one final table
write.csv(bind_rows(all_list), "./1table/All_Rutaceae_Native.csv", row.names = FALSE)
message("done, missing data saved in missing_native_ranges.txt")