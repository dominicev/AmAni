# set working directory to project root (0-CuratingPlantData/)
library(rstudioapi)
if (exists(".amani_wd")) {
  setwd(.amani_wd)
} else {
  project_root <- dirname(dirname(rstudioapi::getActiveDocumentContext()$path))
  setwd(project_root)
}

#load dependencies
library(data.table)
library(sf)
library(lwgeom)
library(stringr)
library(dplyr)
library(purrr)
library(WorldFlora)
library(digest)
library(tidyterra)
library(ggplot2)
library(elevatr)
library(terra)
library(rnaturalearth)

# GBIF download of 1 January 2027, https://doi.org/10.15468/dl.z43vpq
# (replaces 0017480-250310093411724; see data/CITATION.txt)
zip_file <- file.path("data", "0030582-261214114630708.zip")
if (!file.exists(zip_file)) stop("GBIF plant download not found: ", zip_file)

# GBIF simple-CSV downloads are tab-delimited and unquoted despite the .csv
# name; ~10k records have a field starting with an unmatched '"', so turn off
# quote handling to stop fread from merging fields/lines.
specimen_columns <- c(
  "institutionCode", "collectionCode", "catalogNumber",
  "recordNumber", "recordedBy", "identifiedBy", "dateIdentified", "typeStatus",
  "individualCount", "locality", "depth", "establishmentMeans"
)
data <- fread(
  zip_file,
  sep = "\t",
  quote = "",
  select = c(
    "scientificName",
    "decimalLatitude",
    "decimalLongitude",
    "coordinateUncertaintyInMeters",
    "coordinatePrecision",
    "elevation",
    "elevationAccuracy",
    "countryCode",
    "stateProvince",
    "eventDate",
    "year",
    "occurrenceStatus",
    "basisOfRecord",
    "issue",
    # Specimen details, only used to recognise identical records
    specimen_columns,
    # Only used to recognise copies published in a second dataset
    "datasetKey"
  ),
  # As text, so that blanks stay blank and leading zeros count
  colClasses = list(character = c("catalogNumber", "recordNumber", "eventDate"))
)

message("--- Stage 0: Curating Plant Data ---")
message("Raw GBIF records loaded: ", format(nrow(data), big.mark = ","))

# --- Data quality filters (consistent with 00_cleanGBIF.R for animals) ---

# Keep presence records only. Whitelist rather than blacklist: GBIF renamed the
# vocabulary in late 2026 (PRESENT -> DETECTED, ABSENT / NOT_DETECTED for
# absences), so keep both presence values plus blank/NA.
if ("occurrenceStatus" %in% names(data)) {
  n_before <- nrow(data)
  data <- data[is.na(occurrenceStatus) |
                 toupper(occurrenceStatus) %in% c("PRESENT", "DETECTED", "")]
  message("Presence records only: ", format(nrow(data), big.mark = ","),
          " (", n_before - nrow(data), " absence / non-detection records removed)")
}

# Remove living specimens (botanical gardens, arboreta, germplasm/seed banks).
# Coordinates are often where the plant is kept rather than where it grew wild,
# and the two cases can't be told apart reliably from the GBIF fields alone.
if ("basisOfRecord" %in% names(data)) {
  n_before <- nrow(data)
  data <- data[is.na(basisOfRecord) | basisOfRecord != "LIVING_SPECIMEN"]
  message("LIVING_SPECIMEN records removed: ", n_before - nrow(data),
          " | Remaining: ", format(nrow(data), big.mark = ","))
}

# Remove implausible collection years
if ("year" %in% names(data)) {
  n_before <- nrow(data)
  current_year <- as.integer(format(Sys.Date(), "%Y"))
  data <- data[is.na(year) | (year >= 1800 & year <= current_year)]
  message("Year filter (>= 1800, <= ", current_year, "): ",
          format(nrow(data), big.mark = ","),
          " (", n_before - nrow(data), " removed)")
}

# Remove records with coordinate uncertainty > 10 km (NAs kept)
if ("coordinateUncertaintyInMeters" %in% names(data)) {
  n_before <- nrow(data)
  data <- data[is.na(coordinateUncertaintyInMeters) | coordinateUncertaintyInMeters <= 10000]
  message("Coordinate uncertainty filter (<= 10 km, NAs kept): ",
          format(nrow(data), big.mark = ","),
          " (", n_before - nrow(data), " removed)")
}

# Remove records with missing coordinates
n_before <- nrow(data)
data <- data[!is.na(decimalLatitude) & !is.na(decimalLongitude)]
message("NA coordinates removed: ", n_before - nrow(data),
        " | Remaining: ", format(nrow(data), big.mark = ","))

# Remove records flagged with high-impact GBIF coordinate issues
if ("issue" %in% names(data)) {
  n_before <- nrow(data)
  bad_issues <- c("ZERO_COORDINATE", "COORDINATE_INVALID",
                  "COUNTRY_COORDINATE_MISMATCH", "COORDINATE_OUT_OF_RANGE")
  has_bad <- grepl(paste(bad_issues, collapse = "|"), data$issue)
  data <- data[!has_bad]
  data[, issue := NULL]
  rm(has_bad)
  message("Bad GBIF issue flags removed: ", n_before - nrow(data),
          " | Remaining: ", format(nrow(data), big.mark = ","))
}

# Remove records within 1 km of a country or province/state centroid
# (same as 00_cleanGBIF.R filter 5b). These are georeferenced only to the
# political unit, often have a blank coordinateUncertaintyInMeters (so the
# uncertainty filter keeps them), and stack many species into one grid cell.
n_before <- nrow(data)
passes <- CoordinateCleaner::cc_cen(
  as.data.frame(data[, .(scientificName, decimalLongitude, decimalLatitude)]),
  lon = "decimalLongitude", lat = "decimalLatitude", species = "scientificName",
  buffer = 1000, geod = TRUE, test = "both", value = "flagged", verbose = FALSE
)
data <- data[passes]
rm(passes)
message("Country/province centroid records removed: ", n_before - nrow(data),
        " | Remaining: ", format(nrow(data), big.mark = ","))

# Remove records at the country and state midpoints that herbaria really use.
# Independent of the centroid filter above, which knows only its own reference
# centroids and misses these (list and explanation in plantRegionMidpoints.R).
remove_plant_midpoints <- TRUE
midpoint_buffer_m <- 1000
if (remove_plant_midpoints) {
  source("scripts/utils/plantRegionMidpoints.R")
  n_before <- nrow(data)
  data <- data[!at_plant_midpoint(decimalLongitude, decimalLatitude, midpoint_buffer_m)]
  message("Known country/state midpoint records removed: ",
          format(n_before - nrow(data), big.mark = ","),
          " | Remaining: ", format(nrow(data), big.mark = ","))
}

# Pre-pass: drop records identical in every column about the specimen (blanks
# match blanks), as in 00_cleanGBIF.R filter 11. Records that differ in anything (date,
# catalogue number, ...) are separate specimens and are kept. Until 2026-12-26 one
# record was kept per name x coordinate.
# `record_key` numbers the distinct combinations of everything except the name, so
# the specimen columns can be dropped here and the check repeated after name
# cleaning and WFO correction (below), which catches copies of one record filed
# under author/variety/synonym variants of a name. The dataset is not compared.
n_before <- nrow(data)
data[, record_key := .GRP, by = setdiff(names(data), c("scientificName", "datasetKey"))]
# For the second-dataset check after name standardisation (as in 00_cleanGBIF.R
# filter 12): `catalogue_key` numbers each coordinate x catalogue number (NA when
# the number is blank) and `dataset_id` each dataset. Numbers instead of text to
# save memory.
data[, dataset_id := .GRP, by = datasetKey]
data[!is.na(catalogNumber) & trimws(catalogNumber) != "",
     catalogue_key := .GRP, by = .(decimalLatitude, decimalLongitude, catalogNumber)]
# For the duplicate-sheet check after name standardisation: `collection_key`
# numbers each collection event, i.e. coordinates x day x collecting number.
#   * Numbers are compared as letters and digits only ("1234-A" = "1234 a") and
#     must contain a digit ("s.n." and blanks are not numbers).
#   * With a full date the collector is not compared, because herbaria write it
#     differently: of the matches where it differs, 97% share a name and < 2%
#     look unrelated (checked 2026-12-27).
#   * Without a full date (blank, year or month only, or a range) a match could
#     be chance, so the collector must agree too, ignoring case, accents and
#     punctuation.
# Records without a usable number (or undated and without collector) get NA and
# are never treated as duplicate sheets.
data[, `:=`(coll_day = fcoalesce(as.character(eventDate), ""),
            coll_number = toupper(gsub("[^A-Za-z0-9]", "", fcoalesce(recordNumber, ""))),
            coll_name = "")]
data[, full_date := grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}(T[^/]*)?$", coll_day)]
data[full_date == TRUE, coll_day := substr(coll_day, 1, 10)]  # drop the time of day
data[full_date == FALSE,
     coll_name := gsub("[^a-z0-9]", "", tolower(stringi::stri_trans_general(
       fcoalesce(as.character(recordedBy), ""), "Latin-ASCII")))]
data[grepl("[0-9]", coll_number) & (full_date | coll_name != ""),
     collection_key := .GRP,
     by = .(decimalLatitude, decimalLongitude, coll_day, coll_number, coll_name)]
data[, c(specimen_columns, "datasetKey", "coll_day", "coll_number", "coll_name",
         "full_date") := NULL]
data <- unique(data, by = c("scientificName", "record_key"))
message("Identical records removed (raw names): ",
        format(n_before - nrow(data), big.mark = ","),
        " | Remaining: ", format(nrow(data), big.mark = ","))
#head(data)
saveRDS(data, "output/filtered_gbif_data2.rds")

#########filter occurences to only those in the Amazon basin

# Download amazon shapefile if not already present
dest_dir <- "data/amazon_shapefile"
shp_path <- file.path(dest_dir, "amazon_sensulatissimo_gmm_v1.shp")

if (!file.exists(shp_path)) {
  base_url <- "https://github.com/gamamo/AmazonBasinLimits/raw/main/"
  files <- c("amazon_sensulatissimo_gmm_v1.shp",
             "amazon_sensulatissimo_gmm_v1.shx",
             "amazon_sensulatissimo_gmm_v1.dbf",
             "amazon_sensulatissimo_gmm_v1.prj")
  if (!dir.exists(dest_dir)) dir.create(dest_dir)
  for (file in files) {
    download.file(paste0(base_url, file), destfile = file.path(dest_dir, file), mode = "wb")
  }
  message("Amazon shapefile downloaded.")
} else {
  message("Amazon shapefile already present, skipping download.")
}

amazon_shape <- st_read(shp_path, quiet = TRUE)
amazon_shape <- st_make_valid(amazon_shape)
amazon_shape <- st_simplify(amazon_shape, dTolerance = 0.01)



# 2. Download elevation data matching the shapefile's extent
# z = 5 or 6 provides a good balance between resolution and download speed for large areas like the Amazon
elevation_raster <- get_elev_raster(amazon_shape, z = 5, src = "aws")

# 3. Convert to a terra SpatRaster object for easier manipulation
el_terra <- rast(elevation_raster)

# 4. Crop and mask the elevation data precisely to the shapefile boundary
el_masked <- crop(el_terra, amazon_shape)
el_masked <- mask(el_masked, vect(amazon_shape))

# 5. Get the min and max elevation values (ignoring NA values outside the boundary)
elev_values <- values(el_masked, na.rm = TRUE)
min_elev <- min(elev_values)
max_elev <- max(elev_values)

# Print results
cat("Minimum Elevation:", round(min_elev, 2), "meters\n")
cat("Maximum Elevation:", round(max_elev, 2), "meters\n")

ggplot() +
  # Plot the topographic raster layer
  geom_spatraster(data = el_masked) +
  # Use a terrain color palette
  scale_fill_terrain_c(name = "Elevation (m)", na.value = "transparent", guide_colorbar(theme = 
                      theme(axis.text.x = element_text(angle = 90, hjust = 1)))) +
  # Overlay the shapefile border
  geom_sf(data = amazon_shape, fill = NA, color = "black", linewidth = 0.5) +
  # Add titles and labels
  labs(
    title = "Topographical Map of the Amazon Basin",
    subtitle = paste0("Elevational Range: ", min_elev, "m to ", max_elev, "m"),
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

rm(el_masked, el_terra, elevation_raster)

# Convert GBIF data to sf object
# remove = FALSE keeps the coordinate columns, needed for duplicate removal
# after name standardisation
data_sf <- st_as_sf(data, coords = c("decimalLongitude", "decimalLatitude"),
                    crs = 4326, remove = FALSE)

# [Speedup C] Crop to Amazon bounding box first (fast bbox test),
# then filter against the actual polygon (on the smaller set)
data_cropped <- st_crop(data_sf, st_bbox(amazon_shape))
data_filtered <- st_filter(data_cropped, amazon_shape)
rm(data_cropped)
message("Records after Amazon spatial filter: ", format(nrow(data_filtered), big.mark = ","))

saveRDS(data_filtered, "output/amazon_filtered_data2.rds")

#########Generate endemism model##########

# [Speedup B] Build grid in EPSG:3857, then transform just the grid
# polygons (~20k) back to 4326 for the spatial join — avoids reprojecting
# millions of individual points.
# EPSG:3857 (Web Mercator) is used consistently across all pipeline stages
# for the species grid. See stages_0_1_issues.txt #4 for rationale.

grid_size_m <- 22360  # 22.36 km ≈ 500 km² cells

amazon_3857 <- st_transform(amazon_shape, 3857)
grid <- st_make_grid(amazon_3857, cellsize = grid_size_m, what = "polygons")
grid_sf <- st_sf(grid_id = 1:length(grid), geometry = grid, crs = 3857)

# Transform grid to 4326 for joining with occurrence data (which stays in 4326)
grid_sf_4326 <- st_transform(grid_sf, 4326)

# Spatial join: assign grid_id to each occurrence
message("Spatial join: assigning grid cells to occurrences...")
occ_grid <- st_join(data_filtered, grid_sf_4326, left = FALSE)

# [Speedup A] Drop geometry and switch to data.table for all aggregation
# and name cleaning — geometry is only needed for final output.
occ_dt <- as.data.table(st_drop_geometry(occ_grid))
occ_dt <- occ_dt[, .(grid_id, scientificName, decimalLatitude, decimalLongitude,
                     record_key, catalogue_key, dataset_id, collection_key)]
rm(occ_grid, data_filtered, data_sf, grid_sf_4326)
gc()

message("Records assigned to grid cells: ", format(nrow(occ_dt), big.mark = ","),
        " | Grid cells with data: ", format(uniqueN(occ_dt$grid_id), big.mark = ","),
        " | Unique raw names: ", format(uniqueN(occ_dt$scientificName), big.mark = ","))

# Name cleaning — computed once per unique raw name, then joined back to the
# records. Squish whitespace first so double spaces don't yield empty epithets.
name_map <- data.table(scientificName = unique(occ_dt$scientificName))
name_map[, c("genus", "epithet") := tstrsplit(gsub("\\s+", " ", trimws(scientificName)),
                                              " ", fixed = TRUE, keep = 1:2)]

# Filter invalid epithets (abbreviations like sp./cf., capitalised author
# names of genus-level records, and hybrid/other symbols)
name_map[grepl(".", epithet, fixed = TRUE) |
           grepl("^[A-Z]", epithet) |
           grepl("^[^a-zA-Z]", epithet),
         epithet := NA_character_]
name_map[, cleaned_name := fifelse(!is.na(epithet), paste(genus, epithet), NA_character_)]

occ_dt[name_map, on = "scientificName", cleaned_name := i.cleaned_name]
occ_dt <- occ_dt[!is.na(cleaned_name)]
occ_dt[, scientificName := cleaned_name]
occ_dt[, cleaned_name := NULL]
rm(name_map)

message("After name cleaning: ",
        format(nrow(occ_dt), big.mark = ","), " records | ",
        format(uniqueN(occ_dt$scientificName), big.mark = ","), " species | ",
        format(uniqueN(occ_dt$grid_id), big.mark = ","), " grid cells")

# [Speedup D] Cache WFO matching — only re-run if the species list changed
species_vec <- unique(occ_dt$scientificName)
wfo_cache_path <- "output/wfo_data.rds"
species_hash_path <- "output/wfo_species_hash.rds"

run_wfo <- TRUE
if (file.exists(wfo_cache_path) && file.exists(species_hash_path)) {
  current_hash <- digest::digest(sort(species_vec), algo = "xxhash64")
  cached_hash  <- readRDS(species_hash_path)
  if (identical(current_hash, cached_hash)) {
    message("WFO cache hit — species list unchanged, loading cached matches.")
    wfo_best <- readRDS(wfo_cache_path)
    run_wfo <- FALSE
  } else {
    message("WFO cache miss — species list changed, re-matching.")
  }
}

if (run_wfo) {
  wfo_matches <- WFO.match(species_vec,
                           WFO.file = "data/_DwC_backbone_R/classification.csv")

  # Keep one best match per input name, preferring Accepted over Synonym
  wfo_best <- wfo_matches %>%
    filter(!is.na(scientificName)) %>%
    mutate(
      status_rank = case_when(
        taxonomicStatus == "Accepted" ~ 1L,
        taxonomicStatus == "Synonym"  ~ 2L,
        TRUE                          ~ 3L
      )
    ) %>%
    group_by(spec.name.ORIG) %>%
    arrange(status_rank) %>%
    slice(1) %>%
    ungroup() %>%
    select(-status_rank)

  saveRDS(wfo_best, wfo_cache_path)
  saveRDS(digest::digest(sort(species_vec), algo = "xxhash64"), species_hash_path)
}

n_matched   <- sum(!is.na(wfo_best$scientificName))
n_accepted  <- sum(wfo_best$taxonomicStatus == "Accepted", na.rm = TRUE)
n_synonym   <- sum(wfo_best$taxonomicStatus == "Synonym", na.rm = TRUE)
message("WFO matching: ", format(n_matched, big.mark = ","), " names matched (",
        n_accepted, " accepted, ", n_synonym, " synonyms, ",
        n_matched - n_accepted - n_synonym, " other)")

# Apply corrected names
wfo_lookup <- setDT(wfo_best[, c("spec.name.ORIG", "scientificName")])
setnames(wfo_lookup, c("spec.name.ORIG", "scientificName"), c("old_name", "corrected_name"))
occ_dt[wfo_lookup, on = .(scientificName = old_name), corrected_name := i.corrected_name]
occ_dt[!is.na(corrected_name) & corrected_name != "", scientificName := corrected_name]
occ_dt[, corrected_name := NULL]

# Remove identical records again now that names are standardised, so copies that
# differed only by author, infraspecific rank or synonym are not counted twice.
# `count` below is therefore a number of specimens; it feeds the f1/f2
# singleton/doubleton terms in computeCompleteness.R. grid_id is part of the
# check because a record on a cell border can fall in two cells.
n_before <- nrow(occ_dt)
occ_dt <- unique(occ_dt, by = c("scientificName", "record_key", "grid_id"))
occ_dt[, record_key := NULL]
message("Identical records removed (standardised names): ",
        format(n_before - nrow(occ_dt), big.mark = ","),
        " | Remaining: ", format(nrow(occ_dt), big.mark = ","))

# Remove copies of a specimen published in a second dataset (as in
# 00_cleanGBIF.R filter 12): same species, coordinates and catalogue number,
# different dataset. The dataset holding most records of that number is kept, so
# repeats within one dataset stay. Records with no catalogue number are kept.
# Duplicate herbarium sheets are not caught here, because each herbarium gives its
# sheet its own catalogue number; the next filter handles them.
n_before <- nrow(occ_dt)
specimen_key <- c("scientificName", "grid_id", "catalogue_key")
per_dataset  <- occ_dt[!is.na(catalogue_key), .(n_records = .N), by = c(specimen_key, "dataset_id")]
setorder(per_dataset, -n_records, dataset_id)
second_copy  <- per_dataset[duplicated(per_dataset, by = specimen_key)]
occ_dt <- occ_dt[!second_copy, on = c(specimen_key, "dataset_id")]
occ_dt[, c("catalogue_key", "dataset_id") := NULL]
rm(per_dataset, second_copy)
message("Copies of a catalogue number in a second dataset removed: ",
        format(n_before - nrow(occ_dt), big.mark = ","),
        " | Remaining: ", format(nrow(occ_dt), big.mark = ","))

# Count duplicate herbarium sheets as one collection (plants only; no animal
# equivalent). Botanists press several sheets of one plant under one collecting
# number and send them to different herbaria, so they are not separate
# observations. One record is kept per species x cell x collection event (see
# collection_key above).
n_before <- nrow(occ_dt)
extra_sheet <- !is.na(occ_dt$collection_key) &
  duplicated(occ_dt, by = c("scientificName", "grid_id", "collection_key"))
occ_dt <- occ_dt[!extra_sheet]
occ_dt[, collection_key := NULL]
rm(extra_sheet)
message("Duplicate herbarium sheets removed: ",
        format(n_before - nrow(occ_dt), big.mark = ","),
        " | Remaining: ", format(nrow(occ_dt), big.mark = ","))

# --- Urban point filter ---
# Remove records whose own coordinates fall inside, or within
# urban_buffer_m of, a Natural Earth urban polygon (cultivated plants,
# botanical gardens, specimens georeferenced to a town). Applied to points
# rather than whole grid cells so that forest next to a city is kept, e.g.
# Reserva Ducke, whose cell is 16% covered by Manaus. Runs here because
# coordinates are dropped at the per-cell aggregation below, and after WFO
# matching so the cached name matches stay valid.
urban_buffer_m <- 1000
urban_cache_path <- "output/urban_areas_amazon_3857.rds"

if (file.exists(urban_cache_path)) {
  message("Loading cached urban area polygons...")
  urban_areas <- readRDS(urban_cache_path)
} else {
  message("Downloading Natural Earth urban areas layer...")
  urban_areas <- st_make_valid(ne_download(
    scale = 10, type = "urban_areas",
    category = "cultural", returnclass = "sf"
  ))
  # Pad the crop so towns just outside the boundary still count
  study_bbox <- st_bbox(st_buffer(st_as_sfc(st_bbox(amazon_3857)), grid_size_m))
  study_bbox <- st_bbox(st_transform(st_as_sfc(study_bbox), 4326))
  urban_areas <- st_transform(st_crop(urban_areas, study_bbox), 3857)
  saveRDS(urban_areas, urban_cache_path)
  message("Urban polygons cached to ", urban_cache_path)
}

# Test each distinct coordinate once; in 4326 the distance is true metres
# (Web Mercator metres are stretched away from the equator).
urban_ll <- st_make_valid(st_transform(st_geometry(urban_areas), 4326))
pts <- unique(occ_dt[, .(decimalLatitude, decimalLongitude)])
pts_sf <- st_as_sf(pts, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)
pts[, near_urban := lengths(st_is_within_distance(pts_sf, urban_ll,
                                                  dist = urban_buffer_m)) > 0]

n_before <- nrow(occ_dt)
cells_before <- uniqueN(occ_dt$grid_id)
occ_dt[pts, on = .(decimalLatitude, decimalLongitude), near_urban := i.near_urban]
occ_dt <- occ_dt[near_urban == FALSE]
occ_dt[, near_urban := NULL]
message("Urban point filter (inside or within ", urban_buffer_m, " m): ",
        format(n_before - nrow(occ_dt), big.mark = ","), " records removed | ",
        "Remaining: ", format(nrow(occ_dt), big.mark = ","), " | ",
        cells_before - uniqueN(occ_dt$grid_id), " grid cells left with no records")
rm(pts, pts_sf, urban_ll, urban_areas)

#(a) Compute Species Occurrences per Grid
species_dt <- occ_dt[, .(count = .N), by = .(grid_id, scientificName)]
rm(occ_dt)

message("After WFO correction + duplicate removal: ",
        format(nrow(species_dt), big.mark = ","), " rows | ",
        format(uniqueN(species_dt$scientificName), big.mark = ","), " species | ",
        format(uniqueN(species_dt$grid_id), big.mark = ","), " grid cells")

# Rejoin grid polygon geometry (in 3857) for the final sf output
grid_ids_with_data <- unique(species_dt$grid_id)
grid_geom <- grid_sf[grid_sf$grid_id %in% grid_ids_with_data, ]

species_counts_final <- merge(grid_geom, species_dt, by = "grid_id", all.x = FALSE)
species_counts_final <- st_as_sf(species_counts_final)

saveRDS(species_counts_final, "output/species_counts3.rds")



# --- QA visualization ---#(b) Calculate Weighted Endemism
# data.table for speed; geometry not needed
range_sizes <- species_dt[, .(range_size = uniqueN(grid_id)), by = scientificName]
species_dt_e <- merge(species_dt, range_sizes, by = "scientificName")
species_dt_e[, endemism_weight := 1 / range_size]
weighted_endemism <- species_dt_e[, .(weighted_endemism = sum(endemism_weight)), by = grid_id]

saveRDS(as.data.frame(weighted_endemism), "output/species_endemism2.rds")
message("Weighted endemism: ", nrow(weighted_endemism), " grid cells, ",
        "range ", round(min(weighted_endemism$weighted_endemism), 2),
        " - ", round(max(weighted_endemism$weighted_endemism), 2))

#(c) Calculate Raw Endemism (count of single-cell species per grid cell)
endemics_dt <- range_sizes[range_size == 1]
endemic_records <- species_dt[scientificName %in% endemics_dt$scientificName]
raw_endemism <- endemic_records[, .(raw_endemism = uniqueN(scientificName)), by = grid_id]

saveRDS(as.data.frame(raw_endemism), "output/raw_species_endemism2.rds")
message("Raw endemism: ", nrow(raw_endemism), " grid cells with endemics, ",
        nrow(endemics_dt), " single-cell species")
message("--- Stage 0 complete ---")
# Outlier detection and plotting for weighted + raw endemism.
# Uses the same threshold as Stage 1 (Q95 + 3*IQR).
# Kept here for reference if quick QA of Stage 0 outputs is needed.
#
# grid_sf <- st_join(grid_sf, species_endemism, by = "grid_id")
# q95  <- quantile(grid_sf$weighted_endemism, 0.95, na.rm = TRUE)
# iqr  <- IQR(grid_sf$weighted_endemism, na.rm = TRUE)
# upper_cutoff <- q95 + 3 * iqr
# grid_sf <- grid_sf |>
#   dplyr::mutate(weight_endemism_filt = dplyr::if_else(
#     weighted_endemism > upper_cutoff, NA_real_, as.numeric(weighted_endemism)))
# ggplot() +
#   geom_sf(data = grid_sf, aes(fill = weight_endemism_filt), color = "black") +
#   scale_fill_viridis_c(option = "plasma", na.value = "white") +
#   theme_minimal() +
#   labs(title = "Weighted Endemism (QA check)", fill = "Endemism")
