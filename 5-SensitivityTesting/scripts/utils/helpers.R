###for calculating raw endemism
rename_grid_id <- function(df) {
  if ("grid_id.x" %in% colnames(df)) {
    df <- dplyr::rename(df, grid_id = grid_id.x)
  }
  df
}



#the below function seems to be faster than the two above
#

#' Occurrence table (species x grid cell) of a set of sampled species
#'
#' Two cases, told apart by the columns of `sampled_df`:
#' \itemize{
#'   \item No `source_species` column (species drawn WITHOUT replacement, e.g.
#'     biased_species_sample()): the rows of the sampled species are returned,
#'     as before.
#'   \item A `source_species` column (species drawn WITH replacement and given
#'     unique IDs by make_unique_species_ids(), e.g. species_richness_sample()):
#'     every draw becomes its own species. It gets a full copy of the range
#'     (grid cells) of its source species under its own ID, so a truth can hold
#'     more species than the source pool. The source name is kept in
#'     `source_species`.
#' }
#'
#' @param animal_grid data.table of the source truth, one row per species x
#'   grid cell (columns species, grid_id, ...). Must already be a data.table;
#'   if not, convert it outside this function using setDT(animal_grid).
#' @param sampled_df data.frame with one row per sampled species (column
#'   `species`; optionally `source_species`).
#' @param scenario_name Optional scenario label added as column `scenario`.
#' @param verbose Logical. Print the size of the rebuilt community. Default TRUE.
#' @return data.table, one row per species x grid cell.
rebuild_community <- function(animal_grid, sampled_df, scenario_name = NULL, verbose = TRUE) {
  
  if (!"source_species" %in% names(sampled_df)) {
    sp <- unique(sampled_df$species)
    # %chin% is a fast version of %in% for character vectors
    # unique(..., by = ...) is highly optimized in data.table
    out <- unique(animal_grid[species %chin% sp], by = c("species", "grid_id"))
  } else {
    # One row per draw: the ID of the new species and the species it copies
    species_map <- data.table::data.table(
      source_species = as.character(sampled_df$source_species),
      species_id     = as.character(sampled_df$species)
    )
    if (anyDuplicated(species_map$species_id)) {
      stop("rebuild_community: `species` must be unique when `source_species` is present.")
    }
    # Ranges of the source species (one row per source species x grid cell)
    source_ranges <- unique(animal_grid[species %chin% unique(species_map$source_species)],
                            by = c("species", "grid_id"))
    # Join: one copy of the source range per draw. allow.cartesian because a
    # source species drawn k times contributes k copies of each of its rows.
    out <- source_ranges[species_map, on = c(species = "source_species"),
                         allow.cartesian = TRUE, nomatch = NULL]
    # After the join `species` still holds the source name: keep it as
    # source_species and give every name column the unique ID of the draw.
    data.table::set(out, j = "source_species", value = out$species)
    for (name_col in intersect(c("species", "scientificName", "Morphotype"), names(out))) {
      data.table::set(out, j = name_col, value = out$species_id)
    }
    data.table::set(out, j = "species_id", value = NULL)
    if (anyDuplicated(out, by = c("species", "grid_id"))) {
      stop("rebuild_community: duplicated species x grid_id rows after copying ranges.")
    }
  }

  if (!is.null(scenario_name)) {
    # Modify by reference (zero memory copy)
    out[, scenario := scenario_name]
  }
  
  if (verbose) {
    message("rebuild_community", if (!is.null(scenario_name)) paste0(" ('", scenario_name, "')"),
            ": ", data.table::uniqueN(out$species), " species, ", nrow(out),
            " species x cell rows",
            if ("source_species" %in% names(out)) {
              paste0(" (copied from ", data.table::uniqueN(out$source_species), " source species)")
            })
  }
  
  return(out)
}

#' Give every draw of a with-replacement species sample its own species ID
#'
#' species_richness_sample() draws species with replacement so that a truth can
#' be richer than the source pool; a source species can then be drawn several
#' times. Each draw is a separate organism of the simulated truth: the first
#' draw of a source species keeps its name, draw k > 1 is named
#' "<source name><copy_sep><k>" (e.g. "SimSpp0000504_copy2"). The source name is
#' kept in `source_species`, which rebuild_community() uses to give every copy
#' the range of its source species.
#'
#' @param sampled_df data.frame with a `species` column, one row per draw.
#' @param copy_sep Character placed between source name and copy number.
#'   Default "_copy".
#' @param verbose Logical. Default TRUE.
#' @return `sampled_df` with `species` made unique and the columns
#'   `source_species` (original name) and `copy_id` (1, 2, ... per source) added.
make_unique_species_ids <- function(sampled_df, copy_sep = "_copy", verbose = TRUE) {
  source_species <- as.character(sampled_df$species)
  # Copy number of each draw within its source species, in row order
  copy_id    <- data.table::rowid(source_species)
  species_id <- ifelse(copy_id == 1L, source_species,
                       paste0(source_species, copy_sep, copy_id))
  if (anyDuplicated(species_id)) {
    stop("make_unique_species_ids: IDs are not unique; a source name already ends in '",
         copy_sep, "<number>'. Choose another copy_sep.")
  }
  sampled_df$source_species <- source_species
  sampled_df$copy_id        <- copy_id
  sampled_df$species        <- species_id
  if (verbose) {
    message("make_unique_species_ids: ", length(species_id), " species from ",
            length(unique(source_species)), " source species (",
            sum(copy_id > 1L), " are copies; most-drawn source species drawn ",
            max(copy_id), " times)")
  }
  sampled_df
}

rebuild_community2 <- function(animal_grid, sampled_df, scenario_name = NULL) {
  
  # Note: animal_grid must already be a data.table object! 
  # If not, convert it outside this function using setDT(animal_grid)
  
  sp <- unique(sampled_df$species)
  ids <- unique(sampled_df$grid_id)
  # %chin% is a fast version of %in% for character vectors
  # unique(..., by = ...) is highly optimized in data.table
  out <- unique(animal_grid[species %chin% sp], by = c("species", "grid_id"))
  out2 <- unique(out[grid_id %in% ids], by = c("species", "grid_id"))
  
  if (!is.null(scenario_name)) {
    # Modify by reference (zero memory copy)
    out2[, scenario := scenario_name]
  }
  
  return(out2)
}



# =============================================================================
# Truth datasets on disk: geometry stored once per grid cell
# -----------------------------------------------------------------------------
# A truth dataset has one row per species x grid cell, and every row used to
# carry the polygon of its cell. Saved that way, the largest richness truth
# (1,000,000 species, ~10.7 million rows) takes about 8 GB once loaded, because
# every row gets its own copy of the polygon. The truths are now saved WITHOUT
# the geometry column, and the polygons of the grid cells are saved once per
# truth set (cellGeometry.<type>_<timestamp>.rds). load_truth_dataset() puts
# the geometry column back, with all rows of a cell sharing one polygon in
# memory. Truth files written before this change still hold their geometry and
# are loaded unchanged.
# =============================================================================

#' Path of the per-cell geometry file of a truth set
#'
#' @param truth_dir Folder holding the truth datasets.
#' @param dataset_type "Endemism" or "Richness".
#' @param truth_stamp Timestamp of the truth set (YYYYMMDD_HHMMSS).
#' @return Character path, <truth_dir>/cellGeometry.<dataset_type>_<truth_stamp>.rds.
truth_cell_geometry_file <- function(truth_dir, dataset_type, truth_stamp) {
  file.path(truth_dir, paste0("cellGeometry.", dataset_type, "_", truth_stamp, ".rds"))
}

#' Save the polygon of every grid cell once for a truth set
#'
#' @param occ_data Table with `grid_id` and `geometry` covering every grid cell
#'   the truths of this set can occupy (the baseline truth they are built from).
#' @param dataset_type "Endemism" or "Richness".
#' @param timestamp Timestamp of the truth set (YYYYMMDD_HHMMSS).
#' @param output_folder Folder of the truth datasets.
#' @param verbose Logical. Default TRUE.
#' @return Path of the file written, invisibly.
write_truth_cell_geometry <- function(occ_data, dataset_type, timestamp, output_folder,
                                      verbose = TRUE) {
  # First row of every grid cell: its ID and its polygon
  first_of_cell <- !duplicated(occ_data$grid_id)
  cell_geometry <- data.table::data.table(grid_id  = occ_data$grid_id[first_of_cell],
                                          geometry = occ_data$geometry[first_of_cell])
  outfile <- truth_cell_geometry_file(output_folder, dataset_type, timestamp)
  saveRDS(cell_geometry, outfile)
  if (verbose) {
    message("write_truth_cell_geometry: ", basename(outfile), " (", nrow(cell_geometry), " grid cells)")
  }
  invisible(outfile)
}

#' Save a truth dataset without its per-row geometry
#'
#' The object is saved under the name `df`, as before, so every reader of the
#' truth files finds it under the same name.
#'
#' @param comm data.table, one row per species x grid cell.
#' @param outfile Path of the .RData file to write.
#' @param verbose Logical. Default TRUE.
#' @return `outfile`, invisibly.
save_truth_dataset <- function(comm, outfile, verbose = TRUE) {
  df <- data.table::as.data.table(comm)[, setdiff(names(comm), "geometry"), with = FALSE]
  save(df, file = outfile)
  if (verbose) {
    message("save_truth_dataset: ", basename(outfile), " (", nrow(df), " rows, ",
            data.table::uniqueN(df$species), " species; geometry stored per cell, not per row)")
  }
  invisible(outfile)
}

#' Put the geometry column back on a truth dataset
#'
#' Every row gets the polygon of its grid cell. The rows of a cell share one
#' polygon in memory (the list column holds pointers), so this costs 8 bytes per
#' row instead of a full polygon per row.
#'
#' @param occ_data data.table with a `grid_id` column and no `geometry` column.
#' @param cell_geometry Table with `grid_id` and `geometry` (an sfc column), one
#'   row per grid cell, as written by write_truth_cell_geometry().
#' @return `occ_data` with the `geometry` column (class sfc, CRS of the lookup).
attach_cell_geometry <- function(occ_data, cell_geometry) {
  cell_idx <- match(occ_data$grid_id, cell_geometry$grid_id)
  if (anyNA(cell_idx)) {
    stop("attach_cell_geometry: ", length(unique(occ_data$grid_id[is.na(cell_idx)])),
         " grid cell(s) of the dataset are not in the cell geometry lookup.")
  }
  # Index the bare list (pointer copies only) and restore the sfc attributes
  # (class, CRS, precision). Subsetting the sfc itself would recompute the
  # bounding box over every row. The bounding box kept is that of all cells.
  geometry_lookup <- cell_geometry$geometry
  geometry_rows   <- unclass(geometry_lookup)[cell_idx]
  attributes(geometry_rows) <- attributes(geometry_lookup)
  occ_data$geometry <- geometry_rows
  occ_data
}

#' Load a truth dataset, with its geometry column
#'
#' @param truth_file Path of a <level>.<Endemism|Richness>.sample_<stamp>.RData file.
#' @param verbose Logical. Default TRUE.
#' @return The truth dataset (data.table, one row per species x grid cell) with
#'   a `geometry` column: its own if the file holds one (files written before
#'   geometry was stored per cell), otherwise attached from the cell geometry
#'   file of the same truth set.
load_truth_dataset <- function(truth_file, verbose = TRUE) {
  truth_env   <- new.env()
  truth_names <- load(truth_file, envir = truth_env)
  truth       <- data.table::as.data.table(get(truth_names[1], envir = truth_env))
  if (!"geometry" %in% names(truth)) {
    name_pattern <- "^[^.]+\\.(Endemism|Richness)\\.sample_([0-9]{8}_[0-9]{6})\\.RData$"
    file_name    <- basename(truth_file)
    if (!grepl(name_pattern, file_name)) {
      stop("load_truth_dataset: cannot read dataset type and timestamp from ", file_name)
    }
    geometry_file <- truth_cell_geometry_file(dirname(truth_file),
                                              sub(name_pattern, "\\1", file_name),
                                              sub(name_pattern, "\\2", file_name))
    if (!file.exists(geometry_file)) {
      stop("load_truth_dataset: ", file_name, " has no geometry column and its cell geometry file is missing: ",
           geometry_file)
    }
    truth <- attach_cell_geometry(truth, readRDS(geometry_file))
  }
  if (verbose) {
    message("load_truth_dataset: ", basename(truth_file), " (", nrow(truth), " rows, ",
            data.table::uniqueN(truth$species), " species)")
  }
  truth
}


#' Community table for an abundance-based sample
#'
#' With abundance-based detection (sample_Sites(abundance_col = ...)) the sample
#' itself is the community: which species was recorded in which cell and how
#' many times (n_records). Unlike rebuild_community2(), nothing is restored from
#' the truth, so a species missed in one cell stays missed there even if it was
#' detected in another cell.
#'
#' @param animal_grid Unused. Kept so the function is a drop-in replacement for
#'   rebuild_community2() in output_sample_results().
#' @param sampled_df data.table from sample_Sites()$occurenceData with columns
#'   grid_id, species, n_records (and geometry).
#' @param scenario_name Optional scenario label added as column `scenario`.
#' @return data.table, one row per detected species x cell, with the columns the
#'   animal model and the simulation runner expect (scientificName, Morphotype).
rebuild_community_counts <- function(animal_grid = NULL, sampled_df, scenario_name = NULL) {
  out <- data.table::copy(data.table::as.data.table(sampled_df))
  out <- unique(out, by = c("species", "grid_id"))
  data.table::set(out, j = "scientificName", value = out$species)
  data.table::set(out, j = "Morphotype",     value = out$species)
  if (!is.null(scenario_name)) data.table::set(out, j = "scenario", value = scenario_name)
  return(out)
}


#the weights should add up to 1. They probably don't NEED to, but it makes sense to limit them to 1 so the weights across the different schemes are more easily compared

biased_species_sample <- function(data,
                                  n_quantiles = 5,
                                  weights,
                                  sample_frac = 0.8,
                                  seed = 1,
                                  smooth = TRUE) {
  set.seed(seed)
  
  df <- data
  
  # 1. assign quantile classes (kept for diagnostics regardless of smooth mode)
  df <- df %>%
    mutate(quantile_class = ntile(n_cells, n_quantiles))
  
  # 2. ensure weights are properly named
  if (is.numeric(weights)) {
    if (is.null(names(weights))) {
      names(weights) <- as.character(seq_along(weights))
    }
  }
  
  if (smooth) {
    # --- Smooth weighting: interpolate continuously across percentile rank ---
    
    # Percentile rank of each species by n_cells (0–1 scale)
    df <- df %>%
      mutate(pct_rank = rank(n_cells, ties.method = "average") / n())
    
    # Control points at the midpoint of each quantile class
    midpoints <- (seq_len(n_quantiles) - 0.5) / n_quantiles
    
    # Linearly interpolate weights; rule = 2 clamps at boundaries
    df <- df %>%
      mutate(weight = approx(midpoints, as.numeric(weights), 
                             xout = pct_rank, rule = 2)$y)
    
  } else {
    # --- Original discrete weighting ---
    df <- df %>%
      mutate(
        quantile_class_chr = as.character(quantile_class),
        weight = weights[quantile_class_chr]
      )
  }
  
  # 3. safety check: missing or non-positive weights
  if (any(is.na(df$weight))) {
    stop("Some species received NA weights.")
  }
  
  # 4. normalize probabilities
  df <- df %>%
    mutate(prob = weight / sum(weight))
  
  # 5. sample at a user-defined fraction (Default: 80% of species)
  n_target <- floor(sample_frac * nrow(df))
  
  sampled <- df %>%
    slice_sample(n = n_target, weight_by = prob, replace = FALSE)
  
  # 6. diagnostics: quantile composition shift (discrete bins, for interpretability)
  quantile_shift <- rbind(
    full = prop.table(table(df$quantile_class)),
    sample = prop.table(table(sampled$quantile_class))
  )
  
  list(
    sampled_data = sampled,
    full_data = df,
    quantile_shift = quantile_shift,
    weights_used = weights,
    smooth = smooth
  )
}


species_richness_sample <- function(data,
                                    richness = 10000,
                                    seed = 1) {
  set.seed(seed)
  
  df <- data
  weights<-make_weights()
  # 1. assign quantiles using ntile (robust to ties)
  df <- df %>%
    mutate(quantile_class = ntile(n_cells, 5))
  
  # 2. ensure weights are properly named
  if (is.numeric(weights)) {
    if (is.null(names(weights))) {
      names(weights) <- as.character(seq_along(weights))
    }
  }
  
  # 3. map weights to quantile classes safely
  df <- df %>%
    mutate(
      quantile_class_chr = as.character(quantile_class),
      weight = weights[quantile_class_chr]
    )
  
  # 4. safety check: missing weights
  if (any(is.na(df$weight))) {
    stop("Some quantile classes do not have matching weights.")
  }
  
  # 5. normalize probabilities
  df <- df %>%
    mutate(prob = weight / sum(weight))
  
  # 6. sample at a user-defined number of species
  n_target <- richness
  
  sampled <- df %>%
    slice_sample(n = n_target, weight_by = prob, replace = TRUE)#sampling with replacement so we can get hyperdiverse taxa with more than the source population
  
  # 6b. every draw is its own species: a source species drawn more than once
  # gets a unique ID per draw (source name kept in `source_species`), so the
  # truth really has `richness` species. rebuild_community() then gives each
  # copy the same range (grid cells) as its source species.
  sampled <- make_unique_species_ids(sampled)
  
  # 7. diagnostics: quantile composition shift
  quantile_shift <- rbind(
    full = prop.table(table(df$quantile_class)),
    sample = prop.table(table(sampled$quantile_class))
  )
  
  list(
    sampled_data = sampled,
    full_data = df,
    quantile_shift = quantile_shift,
    weights_used = weights,
    richness = richness,
    seed = seed,
    n_source_species = length(unique(sampled$source_species))
  )
}


#with this function, you input relative weights and it rescales the base weights appropriately. the relative weights should be addative differences between -1 and +1. 0 would be no change, positive values increase the weights and negative values decrease them. The input vector should sum to 0.
#NOTE: The input vector has 4 items but the output returns 5. This is because there are 5 quantile classes but the first two have the same endemism

make_weights<-function(weightKernel=c(
  0,#high endemism weights
  0, #mid endemism weights
  0, #low endemism weights
  0 #very low endemism weights
)){
  
  #baseWeights are the weights that would recreate the sampled data (raw animal occurences)
  #make
  baseWeights<-weights_df$sampling_weight
  
  #weightKernel is the multiplier to create an experimental rep that will increase or decrease certain endemism classes
  mult_weightKernel<-weightKernel+c(1, 1, 1, 1)
  
  #If the below is TRUE, the weights add up to zero
  (sum(weightKernel)+weightKernel[[1]])<0.001
  weights<-mult_weightKernel*baseWeights
  weights<-unlist(c(weights[[1]], weights))
  weights <- weights / sum(weights)
  return(weights)
}