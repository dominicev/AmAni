# gt_helpers.R — shared setup for 6-GroundTruthTesting
#
# gt_project_root()     project root (folder holding AmAni.manager.R), found from
#                       the running script (Rscript --file= or RStudio) or getwd()
# gt_source_manager()   sources AmAni.manager.R from any working directory, in
#                       RStudio or headless (the manager reads its own location
#                       from rstudioapi; that lookup is pointed at the manager
#                       for the duration of the source() call, then restored)
# gt_bird_runs()        the run table: one row per bird group x dataset

gt_project_root <- function() {
  starts <- character()
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) starts <- c(starts, dirname(normalizePath(f[1])))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) starts <- c(starts, dirname(normalizePath(p)))
  }
  starts <- c(starts, getwd())
  for (d in starts) {
    repeat {
      if (file.exists(file.path(d, "AmAni.manager.R"))) return(normalizePath(d, winslash = "/"))
      up <- dirname(d)
      if (identical(up, d)) break
      d <- up
    }
  }
  stop("Could not find the AmAni project root (no AmAni.manager.R above ",
       paste(unique(starts), collapse = ", "), ").")
}

gt_source_manager <- function(root = gt_project_root()) {
  manager <- file.path(root, "AmAni.manager.R")
  ns   <- asNamespace("rstudioapi")
  fns  <- c("getSourceEditorContext", "getActiveDocumentContext")
  orig <- lapply(fns, function(f) get(f, envir = ns))
  fake <- function(...) list(path = manager, id = "", contents = "", selection = list())
  for (f in fns) { unlockBinding(f, ns); assign(f, fake, envir = ns); lockBinding(f, ns) }
  on.exit(for (i in seq_along(fns)) {
    unlockBinding(fns[i], ns); assign(fns[i], orig[[i]], envir = ns); lockBinding(fns[i], ns)
  }, add = TRUE)
  setwd(root)
  source(manager, local = globalenv())
  invisible(root)
}

# One row per run. data_file is relative to 2-ModellingAnimals/ (as for
# run_animal_model()). truth_file: the range-map subset (GBIF backbone names)
# that defines the true Amazon gamma of the group.
gt_bird_runs <- function() {
  groups <- data.frame(
    group     = c("antbirds", "finches", "tyrannidae"),
    taxon     = c("Thamnophilidae", "Fringillidae", "Tyrannidae (+ Myiobius, Onychorhynchus, Terenotriccus)"),
    gbif_file = c("data/antbirds/0000507-250424135625364_cleaned_taxaFixed.csv",
                  "data/finches/0011407-250402121839773_cleaned_taxaFixed.csv",
                  "data/tyrannidae/0063441-260226173443078_cleaned_taxaFixed.csv"),
    stringsAsFactors = FALSE
  )
  groups$range_file <- sprintf("data/allBirds_fromRanges/birdRange_standin_points_%s_gbifNames.csv", groups$group)
  runs <- rbind(
    data.frame(group = groups$group, taxon = groups$taxon, dataset = "ranges",
               data_file = groups$range_file, stringsAsFactors = FALSE),
    data.frame(group = groups$group, taxon = groups$taxon, dataset = "gbif",
               data_file = groups$gbif_file, stringsAsFactors = FALSE)
  )
  runs$organism   <- paste0("gt_", runs$group, "_", runs$dataset)
  runs$truth_file <- groups$range_file[match(runs$group, groups$group)]
  runs[order(runs$group, runs$dataset), ]
}

# ── Gamma report parser (used by 02 and 05) ─────────────────────────────────────
# surrogate_estimate is the plant-surrogate gamma BEFORE the observed-richness
# floor (NA if the floor triggered and the report lacks the unfloored value);
# surrogate_reported is the value after the floor; total_estimate adds the
# sampling extension (equals the surrogate when the extension is off).
gt_num_after <- function(lines, pattern) {
  l <- grep(pattern, lines, value = TRUE)
  if (!length(l)) return(NA_real_)
  suppressWarnings(as.numeric(sub("^[^:]*:\\s*([-+0-9.eE]+).*$", "\\1", l[1])))
}
gt_read_gamma_report <- function(am_dir) {
  empty <- data.frame(report = NA_character_, surrogate_reported = NA_real_,
                      surrogate_estimate = NA_real_, floor_triggered = NA,
                      total_estimate = NA_real_, total_lower = NA_real_,
                      total_upper = NA_real_, extension_used = NA,
                      shape_fit = NA_character_, stringsAsFactors = FALSE)
  f <- list.files(am_dir, pattern = "^gamma_richnessfromSPRICH.*\\.txt$", full.names = TRUE)
  if (!length(f)) return(empty)
  f <- f[which.max(file.info(f)$mtime)]
  x <- readLines(f, warn = FALSE)
  reported <- gt_num_after(x, "^Best estimate from plant surrogate model:")
  prefloor <- gt_num_after(x, "^Surrogate estimate before observed-richness floor:")
  if (is.na(prefloor)) prefloor <- gt_num_after(x, "^Unfloored surrogate estimate:")
  floored  <- any(grepl("^Richness floor triggered \\(surrogate\\):\\s*YES", x))
  dm <- grep("^delta_meanlog:", x, value = TRUE)
  data.frame(
    report             = basename(f),
    surrogate_reported = reported,
    surrogate_estimate = if (!is.na(prefloor)) prefloor else if (floored) NA_real_ else reported,
    floor_triggered    = floored,
    total_estimate     = gt_num_after(x, "^Best estimate from total model"),
    total_lower        = gt_num_after(x, "^Lower bound:"),
    total_upper        = gt_num_after(x, "^Upper bound:"),
    extension_used     = any(grepl("calculated from:.*extension", x)),
    shape_fit          = if (length(dm)) sub(".*\\(([^)]*)\\).*", "\\1", dm[1]) else NA_character_,
    stringsAsFactors   = FALSE
  )
}

# ── Occurrence helpers (used by 03) ─────────────────────────────────────────────
# Stage 1 grid (the cells run_animal_model joins records to), EPSG:3857
gt_stage1_grid <- function(root = gt_project_root()) {
  s1 <- readRDS(file.path(root, "1-FilteringPlantData", "output", "FINAL_allEndemism_FullyFiltered.rds"))
  s1[!duplicated(s1$grid_id), "grid_id"]
}
# Occurrence CSV -> records inside the Stage 1 grid, with grid_id. Applies the
# same basic filter as 01_GBIFAnalysis.R (PRESENT/DETECTED, coordinates, species).
gt_records_in_grid <- function(file, grid_sf) {
  d <- data.table::fread(file, select = c("species", "decimalLatitude", "decimalLongitude", "occurrenceStatus"))
  d[, decimalLatitude := suppressWarnings(as.numeric(decimalLatitude))]
  d[, decimalLongitude := suppressWarnings(as.numeric(decimalLongitude))]
  d <- d[occurrenceStatus %in% c("PRESENT", "DETECTED") & !is.na(decimalLatitude) &
           !is.na(decimalLongitude) & !is.na(species) & species != ""]
  xy <- unique(d[, .(decimalLatitude, decimalLongitude)])
  p  <- sf::st_transform(sf::st_as_sf(xy, coords = c("decimalLongitude", "decimalLatitude"),
                                      crs = 4326, remove = FALSE), sf::st_crs(grid_sf))
  hit <- sf::st_intersects(p, grid_sf)
  xy[, grid_id := grid_sf$grid_id[vapply(hit, function(i) if (length(i)) i[1] else NA_integer_, integer(1))]]
  d <- merge(d, xy, by = c("decimalLatitude", "decimalLongitude"))
  d[!is.na(grid_id)]
}
