# plantSideCache.R
#
# Caches for the parts of the animal model (Stage 2) that depend only on the
# plant data type (fill_plants = TRUE / FALSE) and never on the animal dataset.
#
# Used ONLY by count-only runs (run_animal_model(countOnly = TRUE), i.e. the
# simulation study in AmAni.testParamsSim.R), where the same plant-side work was
# being redone for every sample dataset x parameter setting:
#   - reading the plant occurrence table (202 MB on disk when filled),
#   - extracting the grid from it                    (01_GBIFAnalysis.R),
#   - the Amazon-wide plant range-size distribution  (02_animalAnalysis.R),
#   - intersecting the grid with the Amazon boundary (ModelAnimal.R).
# Normal (full) runs are untouched: they still read the plant table directly.
#
# Each cache is kept in memory for the session (in the hidden environment
# .amani_plant_cache_store) and on disk in 1-FilteringPlantData/output/, next to
# the plant data it is derived from. A cache is reused only if its `stamp`
# (size and modification time of the source files, plus a format version)
# still matches; otherwise it is rebuilt. Delete the *_cache.rds files, or call
# with rebuild = TRUE, to force a rebuild.

# Bump when the contents of a cache change, so older files are rebuilt.
plant_cache_version <- "2026-12-17.1"

#' Plant data files for a plant-data type
#'
#' Same files run_animal_model() reads for the given fill_plants value.
#'
#' @param fill_plants Logical. TRUE = range-interpolated (filled) plant data.
#' @param dataDir Character. 1-FilteringPlantData/output.
#' @return List with `plant` (occurrence table) and `endemism` (grid + endemism) paths.
plant_data_files <- function(fill_plants, dataDir) {
  if (isTRUE(fill_plants)) {
    list(plant    = file.path(dataDir, "species_c4_filt_interpolated.rds"),
         endemism = file.path(dataDir, "INTERP_allEndemism_FullyFiltered.rds"))
  } else {
    list(plant    = file.path(dataDir, "species_counts4_filtered.rds"),
         endemism = file.path(dataDir, "FINAL_allEndemism_FullyFiltered.rds"))
  }
}

#' Fingerprint of one or more files (name, size, modification time)
#'
#' @param paths Character vector of file paths.
#' @return Character vector, one fingerprint per file.
plant_cache_file_stamp <- function(paths) {
  info <- file.info(paths)
  paste(basename(paths), info$size, format(info$mtime, "%Y-%m-%d %H:%M:%S", tz = "UTC"))
}

#' Session-wide store for the plant-side caches
#'
#' @return The environment .amani_plant_cache_store (created on first use).
plant_cache_store <- function() {
  if (!exists(".amani_plant_cache_store", envir = .GlobalEnv, inherits = FALSE)) {
    assign(".amani_plant_cache_store", new.env(parent = emptyenv()), envir = .GlobalEnv)
  }
  get(".amani_plant_cache_store", envir = .GlobalEnv, inherits = FALSE)
}

#' Fetch a cache from memory, then disk, building it only if neither is valid
#'
#' @param key Character. Name of the cache in the session store.
#' @param stamp Fingerprint the cache must carry to be reused.
#' @param cache_file Character. Path of the on-disk copy.
#' @param build Function with no arguments returning the cache contents (a list).
#' @param rebuild Logical. TRUE = ignore existing copies and rebuild.
#' @param verbose Logical. Print status messages.
#' @return The cache (a list), with `stamp`, `built` and `cache_source` added.
plant_cache_fetch <- function(key, stamp, cache_file, build, rebuild = FALSE, verbose = TRUE) {
  store <- plant_cache_store()

  # 1. In memory (no cost)
  if (!rebuild && exists(key, envir = store, inherits = FALSE)) {
    cached <- get(key, envir = store, inherits = FALSE)
    if (identical(cached$stamp, stamp)) {
      if (verbose) message("  Plant cache '", key, "': reusing in-memory copy.")
      cached$cache_source <- "memory"
      return(cached)
    }
    if (verbose) message("  Plant cache '", key, "': in-memory copy is stale.")
  }

  # 2. On disk
  if (!rebuild && file.exists(cache_file)) {
    cached <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    if (!is.null(cached) && identical(cached$stamp, stamp)) {
      if (verbose) message("  Plant cache '", key, "': loaded from ", cache_file)
      assign(key, cached, envir = store)
      cached$cache_source <- "disk"
      return(cached)
    }
    if (verbose) message("  Plant cache '", key, "': file on disk is stale or unreadable; rebuilding.")
  }

  # 3. Build, then save (via a temporary file so an interrupted write cannot
  #    leave a truncated cache behind)
  if (verbose) message("  Plant cache '", key, "': building (once per plant-data type)...")
  t_start <- Sys.time()
  cached <- build()
  cached$stamp <- stamp
  cached$built <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  tmp_file <- paste0(cache_file, ".tmp")
  saved <- tryCatch({
    saveRDS(cached, tmp_file)
    file.rename(tmp_file, cache_file)
  }, error = function(e) FALSE)
  if (!isTRUE(saved)) {
    warning("Plant cache '", key, "' could not be written to ", cache_file,
            "; it is kept in memory for this session only.", call. = FALSE)
  }
  assign(key, cached, envir = store)
  if (verbose) {
    message("  Plant cache '", key, "': built in ",
            round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1), " s.")
  }
  cached$cache_source <- "built"
  cached
}

#' Plant-side inputs of the animal model that do not depend on the animal data
#'
#' Built with the same calls the pipeline uses, so the cached objects are the
#' ones the scripts would otherwise compute:
#'   grid_sf            - one row per grid cell (grid_id, geometry), as in
#'                        01_GBIFAnalysis.R.
#'   plant_distribution - Amazon-wide plant range-size distribution
#'                        (num_grid_cells, n), as in 02_animalAnalysis.R; this is
#'                        the distribution simulateScaledSpeciesRichness() rescales.
#'   species_cells      - distinct plant species x grid cell pairs (data.table).
#'                        02_animalAnalysis.R counts, per plant species, the cells
#'                        it occupies among the animal cells; counting distinct
#'                        cells in this table gives the same result as in the
#'                        full table.
#'
#' @param fill_plants Logical. Plant-data type (filled vs. raw empirical).
#' @param dataDir Character. 1-FilteringPlantData/output (source data and cache location).
#' @param rebuild Logical. TRUE = rebuild even if a valid cache exists.
#' @param verbose Logical. Print status messages.
#' @return List: fill_plants, plant_file, grid_sf, plant_distribution,
#'   species_cells, n_plant_rows, n_plant_species, stamp, built, cache_source.
get_plant_side_cache <- function(fill_plants, dataDir, rebuild = FALSE, verbose = TRUE) {
  fill_plants <- isTRUE(fill_plants)
  plant_file  <- plant_data_files(fill_plants, dataDir)$plant
  if (!file.exists(plant_file)) stop("Plant data file not found: ", plant_file)

  key        <- if (fill_plants) "plant_side_filled" else "plant_side_unfilled"
  cache_file <- file.path(dataDir, paste0(key, "_cache.rds"))
  stamp      <- c(version = plant_cache_version, plant = plant_cache_file_stamp(plant_file))

  build <- function() {
    # sf must be loaded before the plant table is handled: its dplyr methods
    # (group_by, slice, ...) are registered on load, and run_animal_model() calls
    # this before the model scripts attach the packages.
    for (pkg in c("sf", "dplyr", "data.table")) loadNamespace(pkg)
    if (verbose) message("    Reading ", plant_file)
    occ_sf <- readRDS(plant_file)

    # Grid: first row of every grid cell (01_GBIFAnalysis.R)
    grid_sf <- dplyr::select(
      dplyr::ungroup(dplyr::slice(dplyr::group_by(occ_sf, grid_id), 1)),
      grid_id, geometry
    )

    # Plant table as 02_animalAnalysis.R prepares it
    species_counts <- occ_sf
    data.table::setDF(species_counts)
    species_counts <- sf::st_as_sf(species_counts, sf_column_name = "geometry", crs = 3857)
    plant_tbl <- sf::st_drop_geometry(species_counts)
    rm(occ_sf, species_counts)

    # Amazon-wide range sizes: cells per species, then species per range size
    plant_grid_counts <- dplyr::count(
      dplyr::distinct(plant_tbl, scientificName, grid_id),
      scientificName, name = "num_grid_cells"
    )
    plant_distribution <- dplyr::count(plant_grid_counts, num_grid_cells)

    # Distinct species x cell pairs, in order of first appearance
    species_cells <- unique(
      data.table::as.data.table(plant_tbl)[, c("scientificName", "grid_id"), with = FALSE]
    )

    list(fill_plants        = fill_plants,
         plant_file         = plant_file,
         grid_sf            = grid_sf,
         plant_distribution = plant_distribution,
         species_cells      = species_cells,
         n_plant_rows       = nrow(plant_tbl),
         n_plant_species    = nrow(plant_grid_counts))
  }

  cached <- plant_cache_fetch(key, stamp, cache_file, build, rebuild = rebuild, verbose = verbose)
  if (verbose) {
    message("  Plant-side cache (fill_plants = ", fill_plants, "): ", nrow(cached$grid_sf),
            " grid cells, ", cached$n_plant_species, " plant species, ",
            nrow(cached$species_cells), " species x cell pairs.")
  }
  cached
}

#' Amazon boundary and the grid clipped to it
#'
#' The intersection of the grid with the Amazon boundary is the same for every
#' run of a plant-data type. Count-only runs do not use the clipped grid at all,
#' but ModelAnimal.R exposes it globally, so it is cached rather than skipped.
#'
#' @param grid_sf sf. The grid ModelAnimal.R clips (the endemism grid).
#' @param fill_plants Logical. Plant-data type (selects the endemism file used
#'   for the stamp).
#' @param dataDir Character. 1-FilteringPlantData/output (cache location).
#' @param shapefile Character. Path to the Amazon boundary .shp.
#' @param rebuild Logical. TRUE = rebuild even if a valid cache exists.
#' @param verbose Logical. Print status messages.
#' @return List: amazon_shp (boundary in the grid CRS), grid_sf_clipped, stamp,
#'   built, cache_source.
get_amazon_clip_cache <- function(grid_sf, fill_plants, dataDir, shapefile,
                                  rebuild = FALSE, verbose = TRUE) {
  fill_plants   <- isTRUE(fill_plants)
  endemism_file <- plant_data_files(fill_plants, dataDir)$endemism
  key        <- if (fill_plants) "amazon_clip_filled" else "amazon_clip_unfilled"
  cache_file <- file.path(dataDir, paste0(key, "_cache.rds"))
  # The grid passed in must also be the one the cache was built from
  stamp <- list(version  = plant_cache_version,
                files    = plant_cache_file_stamp(c(endemism_file, shapefile)),
                grid_ids = grid_sf$grid_id,
                columns  = names(grid_sf))

  build <- function() {
    amazon_shp <- sf::st_transform(sf::st_read(shapefile, quiet = TRUE), sf::st_crs(grid_sf))
    grid_sf_clipped <- sf::st_intersection(grid_sf, amazon_shp)
    list(amazon_shp = amazon_shp, grid_sf_clipped = grid_sf_clipped)
  }

  plant_cache_fetch(key, stamp, cache_file, build, rebuild = rebuild, verbose = verbose)
}
