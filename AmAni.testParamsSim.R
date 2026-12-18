#This notebook will take the simulated sampling from the simulated truth datasets and run the animal model for them using different run_animal_model parameters
#
#
#####NOTE:::: I think I need to do additional replicates and vary min_occurrences, while keeping min_completeness at 0 (the CHAO1 completeness estimation will fail on the simulated data because I did not simulate abundances)
library(sf)

source("AmAni.summarize.R")
library(dplyr)
library(purrr)


getwd()
# --- import 1 dataset to confirm it can run on the format ---
animal.dir<-"./2-ModellingAnimals/data"
# Abundance-based samples (with n_records), written by scripts 2 and 3 of
# 5-SensitivityTesting. The 2026-06 species-level samples are in
# ./5-SensitivityTesting/output/sampleDatasets/.
data.dir<-"./5-SensitivityTesting/output/sampleDatasets_abund/"

# Cap on records per species x cell when a sample is written out for the animal
# model. The model counts ROWS as abundance, so each species x cell is written
# min(n_records, cap) times. Chao1 only distinguishes 1, 2 and 3+ records, so 3
# keeps it exact while bounding the CSVs at 3x the species-level size. Raise it
# (or use Inf) if ACE or record-count filters (min_occurrences) matter; keep
# sim_max_records_per_species_cell in 5-IDParamSens.2.R equal to this value.
sim_max_records_per_species_cell <- 3

#' Darwin Core table handed to run_animal_model() for one simulated sample
#'
#' @param df Sample data.table with scientificName, species, decimalLatitude,
#'   decimalLongitude, occurrenceStatus and, for abundance-based samples,
#'   n_records.
#' @param keep Extra columns to carry along (e.g. "grid_id"). Default none.
#' @param max_records Cap on rows per species x cell.
#' @return data.frame with one row per record (species-level samples: one row
#'   per species x cell, as before).
sim_export_table <- function(df, keep = character(0),
                             max_records = sim_max_records_per_species_cell) {
  export_cols <- c(keep, "scientificName", "species", "decimalLatitude",
                   "decimalLongitude", "occurrenceStatus")
  out <- as.data.frame(df)[, export_cols, drop = FALSE]
  if ("n_records" %in% names(df)) {
    n_rep <- pmin(df$n_records, max_records)
    out   <- out[rep(seq_len(nrow(out)), n_rep), , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

files_full <- list.files(data.dir, pattern = "\\.RData$", full.names = TRUE)
files_short <- list.files(data.dir, pattern = "\\.RData$", full.names = FALSE)
if (length(files_full) == 0) {
  stop("No sample datasets in ", data.dir, ". Generate them first with ",
       "5-SensitivityTesting/scripts/2-SimBaselSampleScenarios.R (and 3-SimBioSampleScenarios.R).")
}

# Scenario sets run through the parameter grid: the organism-like sets, the
# site-evenness set and the blocked few-cell set (script 2, section 10).
sim_test_pattern <- "like|variedSiteEvenness|fewCellBlocks"
files_full_sub <- files_full[grepl(sim_test_pattern, files_full, ignore.case = TRUE)]
files_short_sub <- files_short[grepl(sim_test_pattern, files_short, ignore.case = TRUE)]

#' Compare truth-scenario labels ignoring case and punctuation
#'
#' The truth summaries written by 1-SimTruthScenarios.R label the very-low
#' level "very_low", while the truth and sample FILES call it "veryLow".
#'
#' @param x Character vector of labels.
#' @return Labels in lower case with everything but letters and digits removed.
normalise_truth_label <- function(x) tolower(gsub("[^A-Za-z0-9]", "", as.character(x)))

#' Row of a truth summary for one scenario level (always exactly one row)
#'
#' @param truthInfo data.frame read from an endemism/richness truth summary CSV.
#' @param level Character. Scenario level from the sample name, e.g. "veryLow".
#' @return The matching row; an all-NA row if the level is not in the summary.
lookup_truth_row <- function(truthInfo, level) {
  hit <- which(!is.na(truthInfo$scenario) &
                 normalise_truth_label(truthInfo$scenario) == normalise_truth_label(level))
  if (length(hit) == 1) return(truthInfo[hit, , drop = FALSE])
  blank_row <- truthInfo[1, , drop = FALSE]
  blank_row[] <- NA
  blank_row
}

#' True species richness of an endemism / richness truth scenario
#'
#' Uses the truth summary row when it has the value; otherwise counts the
#' species in the truth dataset itself. The fallback is needed for the
#' 2026-06-25 richness summary, whose very-low row has no label (NA).
#'
#' @param truth_row One-row data.frame from lookup_truth_row().
#' @param dataset_type "Endemism" or "Richness".
#' @param level Scenario level from the sample name, e.g. "veryLow".
#' @param truth_dir Folder holding <level>.<dataset_type>.sample_*.RData.
#' @return Number of species in the truth dataset (NA with a warning if unknown).
true_richness_for_scenario <- function(truth_row, dataset_type, level,
                                       truth_dir = "./5-SensitivityTesting/output/trueDatasets/") {
  if ("n_species" %in% names(truth_row) && !is.na(truth_row$n_species[1])) {
    return(truth_row$n_species[1])
  }
  truth_files <- list.files(truth_dir, full.names = TRUE,
                            pattern = paste0("^", level, "\\.", dataset_type, "\\.sample_.*\\.RData$"))
  if (length(truth_files) == 0) {
    warning("No truth summary row or truth dataset for ", dataset_type, ".", level,
            "; true richness set to NA.", call. = FALSE)
    return(NA_real_)
  }
  truth_env   <- new.env()
  truth_names <- load(sort(truth_files)[length(truth_files)], envir = truth_env)
  length(unique(get(truth_names[1], envir = truth_env)$species))
}

# --- Superseded samples -----------------------------------------------------------
# A sample whose model runs failed and that was redrawn (see "Redrawing sample
# datasets whose model runs fail" below) is listed in this file and left out of
# every step: the run grid, the completeness sweep and the scrape.
sim_superseded_file <- file.path(data.dir, "superseded_samples.csv")

#' Names of the sample files that have been replaced by a redraw
#' @return Character vector of file names (empty if none).
read_superseded_samples <- function() {
  if (!file.exists(sim_superseded_file)) return(character(0))
  as.character(read.csv(sim_superseded_file, stringsAsFactors = FALSE)$sample_file)
}

#' Sample files to run: matching sim_test_pattern and not superseded
#' @param sample_dir Folder holding the sample .RData files.
#' @param pattern Regular expression selecting the scenario sets.
#' @return Character vector of full paths.
list_sim_sample_files <- function(sample_dir = data.dir, pattern = sim_test_pattern) {
  all_files <- list.files(sample_dir, pattern = "\\.RData$", full.names = TRUE)
  keep <- grepl(pattern, basename(all_files), ignore.case = TRUE) &
    !basename(all_files) %in% read_superseded_samples()
  all_files[keep]
}

files_full_sub  <- list_sim_sample_files()
files_short_sub <- basename(files_full_sub)
length(files_full_sub)

# --- Output root for this round of simulations --------------------------------
# run_animal_model() writes to "<prefix>output/" and the scrape further down
# reads the same root. A fresh prefix keeps this training round apart from the
# 2026-08 runs in p_output/, which were made with the previous surrogate model:
# the scrape pools every run folder AND its archive/ subfolders as replicates,
# so the two rounds must not share a root.
sim_output_prefix <- "p2_"

# Count-only model runs: write the gamma report and dataset summary and skip the
# species-range simulation, the simulated-occurrence export, the plots and the
# correlation reports. The training table needs only the species count, which is
# computed before the simulation. Set to FALSE for the full output of every run.
sim_count_only <- TRUE
sim_output_root   <- paste0("./", sim_output_prefix, "output/")

# =============================================================================
# Redrawing sample datasets whose model runs fail
# -----------------------------------------------------------------------------
# Sparse samples (few cells, low completeness) can make run_animal_model() fail.
# Whether it fails is a property of the sample that was drawn, so re-running the
# same sample fails again; the remedy is a NEW draw of the same sampling design.
# After the main grid has run, every sample dataset that lacks a gamma report
# for a required setting is redrawn (same design, new seed) and ALL settings are
# run on the replacement, so a dataset's settings always share one sample. This
# repeats until the dataset is complete or sim_max_redraws is reached; the cap
# stops a design that can never succeed from looping forever.
# NOTE: datasets that survive are, by construction, ones the model can fit.
# =============================================================================
library(data.table)

sim_max_redraws           <- 10L          # redraws allowed per design
sim_abundance_col_redraw  <- "rel_abund"  # keep equal to sim_abundance_col in 2-SimBaselSampleScenarios.R
sim_abundance_seed_redraw <- 4318L        # keep equal to sim_abundance_seed in 2-SimBaselSampleScenarios.R
sim_last_run              <- NULL         # set by run_one_sim(): folder targeted by the latest call
sim_redraw_cache          <- new.env()    # truth + GBIF data, loaded once on the first redraw

#' Record that a sample file has been replaced by a redraw
#' @param old_file,new_file Paths of the failed sample and of its replacement.
#' @param reason Character. Why the old sample was replaced.
#' @return NULL, invisibly (appends one row to superseded_samples.csv).
record_superseded_sample <- function(old_file, new_file, reason) {
  entry <- data.frame(sample_file = basename(old_file), replaced_by = basename(new_file),
                      reason = reason, recorded = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                      stringsAsFactors = FALSE)
  write.table(entry, sim_superseded_file, sep = ",", row.names = FALSE,
              col.names = !file.exists(sim_superseded_file),
              append = file.exists(sim_superseded_file), qmethod = "double")
  invisible(NULL)
}

#' Sampling design of an existing sample file
#'
#' Reads the scenario from the sample itself and the sampling arguments from the
#' matching row of its summary CSV (<prefix>.summary_<timestamp>.csv).
#'
#' @param sample_file Path of a sample .RData file.
#' @return list: scenario, prefix (scenario set), sampling_level (middle part of
#'   the file name), design (one-row data.frame of sampling arguments, including
#'   the seed), sample_file.
read_sample_design <- function(sample_file) {
  sample_env   <- new.env()
  sample_names <- load(sample_file, envir = sample_env)
  scenario     <- as.character(unique(get(sample_names[1], envir = sample_env)$scenario))
  file_base    <- sub("\\.sample_.*$", "", basename(sample_file))
  stamp        <- sub("^.*\\.sample_([0-9]{8}_[0-9]{6})\\.RData$", "\\1", basename(sample_file))
  prefix       <- sub("^.*_", "", file_base)
  stopifnot(length(scenario) == 1,
            startsWith(file_base, paste0(scenario, "_")),
            endsWith(file_base, paste0("_", prefix)))
  sampling_level <- substr(file_base, nchar(scenario) + 2, nchar(file_base) - nchar(prefix) - 1)
  summary_file   <- file.path(dirname(sample_file), paste0(prefix, ".summary_", stamp, ".csv"))
  if (!file.exists(summary_file)) stop("Summary file not found for ", basename(sample_file))
  summary_info <- read.csv(summary_file, stringsAsFactors = FALSE)
  design       <- summary_info[summary_info$scenario == scenario, , drop = FALSE]
  if (nrow(design) != 1) stop("No unique summary row for scenario '", scenario, "' in ", basename(summary_file))
  list(scenario = scenario, prefix = prefix, sampling_level = sampling_level,
       design = design, sample_file = sample_file)
}

#' Truth and GBIF data needed to redraw a sample (loaded once, then cached)
#' @param verbose Logical. Default TRUE.
#' @return list: truth (baseline truth with latent abundances), gbif.
load_redraw_inputs <- function(verbose = TRUE) {
  if (is.null(sim_redraw_cache$truth)) {
    if (verbose) message("Loading truth and GBIF data for redraws (once)...")
    source("./5-SensitivityTesting/scripts/utils/helpers.R")
    source("./5-SensitivityTesting/scripts/utils/samplingFunctions.R")
    source("./5-SensitivityTesting/scripts/utils/outputSample.R")
    load_first <- function(path) {
      load_env <- new.env()
      get(load(path, envir = load_env)[1], envir = load_env)
    }
    gbif  <- load_first("./5-SensitivityTesting/data/rawData/animal_grid_data.RData")
    truth <- load_first("./5-SensitivityTesting/data/simFromPlant/animal_grid_data.RData")
    truth$species <- truth$scientificName
    # Same latent abundances as 2-SimBaselSampleScenarios.R (same data, same seed)
    truth <- assign_latent_abundance(truth, empirical_record_counts(gbif, verbose = verbose),
                                     abundance_col = sim_abundance_col_redraw,
                                     seed = sim_abundance_seed_redraw, verbose = verbose)
    sim_redraw_cache$truth <- truth
    sim_redraw_cache$gbif  <- gbif
  }
  list(truth = sim_redraw_cache$truth, gbif = sim_redraw_cache$gbif)
}

#' Draw a replacement sample with the design of an existing one
#'
#' Same sample_Sites() arguments as the original, with seed = original seed +
#' 20000 + attempt (outside the range the sampling scripts use). Written to
#' data.dir by output_sample_results() under the same name with a new timestamp.
#'
#' @param sample_design Output of read_sample_design() for the ORIGINAL sample.
#' @param attempt Integer. Redraw number for this design (1, 2, ...).
#' @param verbose Logical. Default TRUE.
#' @return Path of the new sample .RData file.
redraw_sample <- function(sample_design, attempt, verbose = TRUE) {
  design <- sample_design$design
  if (!identical(as.character(design$detection), "abundance")) {
    stop("Redrawing is implemented for abundance-based samples only: ",
         basename(sample_design$sample_file))
  }
  inputs     <- load_redraw_inputs(verbose = verbose)
  na_to_null <- function(x) if (length(x) == 0 || is.na(x)) NULL else x
  new_seed   <- if (is.na(design$seed)) NULL else as.integer(design$seed) + 20000L + as.integer(attempt)
  if (verbose) {
    message("Redrawing ", sample_design$scenario, " (", sample_design$prefix, "), attempt ", attempt,
            ", seed ", if (is.null(new_seed)) "NULL" else new_seed)
  }
  result <- sample_Sites(
    inputs$truth,
    prop_species      = design$prop_species,
    prop_sites        = if (is.na(design$prop_sites)) 1 else design$prop_sites,
    n_sites           = na_to_null(design$n_sites_requested),
    endemicity_sites  = na_to_null(as.character(design$endemicity_label)),
    richness_sites    = na_to_null(as.character(design$richness_label)),
    clustering        = na_to_null(as.character(design$clustering_label)),
    animal_occ_Samples = inputs$gbif,
    sampling_evenness = as.character(design$sampling_evenness),
    seed              = new_seed,
    abundance_col     = sim_abundance_col_redraw
  )
  file_base    <- paste0(sample_design$scenario, "_", sample_design$sampling_level, "_", sample_design$prefix)
  is_this_base <- function() {
    sample_files <- list.files(data.dir, pattern = "\\.RData$")
    sample_files[sub("\\.sample_.*$", "", sample_files) == file_base]
  }
  files_before <- is_this_base()
  Sys.sleep(1.1)   # file names carry a timestamp to the second
  output_sample_results(
    sampling_results = stats::setNames(list(result), sample_design$scenario),
    scenario_levels  = sample_design$scenario,
    sampling_levels  = sample_design$sampling_level,
    true_occ_data    = inputs$truth,
    output_folder    = data.dir,
    output_prefix    = sample_design$prefix,
    plot             = FALSE
  )
  new_file <- setdiff(is_this_base(), files_before)
  if (length(new_file) != 1) stop("Could not identify the redrawn sample file for ", file_base)
  file.path(data.dir, new_file)
}

#' Run one (sample file, setting) pair and report whether it produced a gamma report
#' @param fn Index into files_full_sub.
#' @param set Row of settingCombinations.
#' @return TRUE if the run folder holds a gamma report afterwards.
run_one_sim_checked <- function(fn, set) {
  run_one_sim(fn, set)
  !is.null(sim_last_run) &&
    sim_run_done(sim_last_run$folder_name, suffix = sim_last_run$run_suffix)
}

#' Redraw and re-run sample datasets with failed model runs
#'
#' For each failed sample file: redraw the sample, mark the failed one as
#' superseded, refresh files_full_sub (global) and run every setting on the
#' replacement; repeat until all required settings succeed or max_redraws is hit.
#'
#' @param failed_files Paths of sample files with at least one failed required run.
#' @param run_fun Function(fn, set) returning TRUE on success.
#' @param required_sets Rows of settingCombinations that must succeed.
#' @param max_redraws Maximum number of redraws per design.
#' @param verbose Logical. Default TRUE.
#' @return data.frame: one row per failed design (original and final sample
#'   file, number of redraws, whether the final sample is complete).
redo_failed_datasets <- function(failed_files, run_fun = run_one_sim_checked,
                                 required_sets = sim_required_sets,
                                 max_redraws = sim_max_redraws, verbose = TRUE) {
  redo_log <- NULL
  for (failed_file in failed_files) {
    sample_design <- read_sample_design(failed_file)
    current_file  <- failed_file
    attempt       <- 0L
    complete      <- FALSE
    while (!complete && attempt < max_redraws) {
      attempt  <- attempt + 1L
      new_file <- redraw_sample(sample_design, attempt, verbose = verbose)
      record_superseded_sample(current_file, new_file,
                               reason = "a required model run produced no gamma report")
      # The run functions index files_full_sub, so the global list is refreshed
      files_full_sub  <<- list_sim_sample_files()
      files_short_sub <<- basename(files_full_sub)
      fn_new <- match(basename(new_file), basename(files_full_sub))
      set_ok <- logical(nrow(settingCombinations))
      for (set in seq_len(nrow(settingCombinations))) set_ok[set] <- run_fun(fn_new, set)
      complete     <- all(set_ok[required_sets])
      current_file <- new_file
      if (verbose) {
        message("  ", basename(new_file), ": ", sum(set_ok), " of ", length(set_ok),
                " settings succeeded", if (complete) " - complete" else " - not complete")
      }
    }
    if (!complete) {
      warning("Design ", sample_design$scenario, " (", sample_design$prefix, ") still has failed runs after ",
              max_redraws, " redraws; its last sample is kept with incomplete results.", call. = FALSE)
    }
    redo_log <- rbind(redo_log, data.frame(
      scenario = sample_design$scenario, scenario_set = sample_design$prefix,
      original_sample = basename(failed_file), final_sample = basename(current_file),
      redraws = attempt, complete = complete, stringsAsFactors = FALSE))
  }
  redo_log
}

#' Short token that identifies one sample file in run-folder names
#'
#' Run folders used to be named from the design and the parameter set only, so
#' two sample files of the same design (replicates, which differ only in the
#' timestamp of their file name) shared one folder: the second was run over the
#' first and the scrape gave both files the same model result. The token makes
#' every sample file's folders unique. It is the file's timestamp
#' (...sample_YYYYMMDD_HHMMSS.RData) as seconds since 2026-01-01 in base 36,
#' prefixed with "s" - short, because the full timestamp would push paths past
#' the Windows 260-character limit.
#'
#' @param sample_file Character. Path or name of one sample .RData file.
#' @return Character token, e.g. "sk3f9a".
sample_file_token <- function(sample_file) {
  file_name <- basename(sample_file)
  stamp <- sub("^.*\\.sample_([0-9]{8}_[0-9]{6})\\.RData$", "\\1", file_name)
  if (identical(stamp, file_name)) {
    stop("Cannot read a YYYYMMDD_HHMMSS timestamp from sample file name: ", file_name)
  }
  seconds <- as.numeric(difftime(as.POSIXct(stamp, format = "%Y%m%d_%H%M%S", tz = "UTC"),
                                 as.POSIXct("2026-01-01", tz = "UTC"), units = "secs"))
  if (is.na(seconds) || seconds < 0) stop("Unusable timestamp in sample file name: ", file_name)
  base36_digits <- c(0:9, letters)
  token <- character(0)
  repeat {
    token   <- c(base36_digits[seconds %% 36 + 1], token)
    seconds <- seconds %/% 36
    if (seconds == 0) break
  }
  paste0("s", paste(token, collapse = ""))
}

#' Has this simulation run already produced a gamma report?
#'
#' run_animal_model() appends customOutputFolderSuffix to the organism folder,
#' so a run started as `folder_name` with suffix `suffix` writes to
#' <root>/<folder_name><suffix>/animal_model/. The bare <root>/<folder_name>/
#' layout (earliest p_output runs) is checked as well.
#'
#' @param folder_name Character. Organism/run folder name passed to run_animal_model().
#' @param suffix Character. The customOutputFolderSuffix passed to run_animal_model().
#' @param root Character. Output root (default sim_output_root).
#' @return TRUE if a gamma_richnessfromSPRICH*.txt report exists for the run.
sim_run_done <- function(folder_name, suffix, root = sim_output_root) {
  candidate_dirs <- paste0(root, c(paste0(folder_name, suffix), folder_name),
                           "/animal_model/")
  any(vapply(candidate_dirs, function(d) {
    length(list.files(d, pattern = "gamma_richnessfromSPRICH.*\\.txt$")) >= 1
  }, logical(1)))
}


fn<-1

settingCombinations1 <- tidyr::expand_grid(
  # Fixed parameters (same across all runs)
  # clean                  = FALSE,
  # force_clean          = FALSE,
  # redo                 = TRUE,
  # min_occurrences      = "auto",
  # min_completeness     = "auto",
  # max_richness         = NULL,
  # disable_outlier_filter = TRUE,
  # estimateBounds       = FALSE,
  # skipRawEndemism      = TRUE,

  # Varying parameters (one row per unique combination)
  fill_plants               = c(FALSE, TRUE),
  fill_animals              = c(FALSE, TRUE),
  filter_plant_completeness = NULL,
  fit_params                = list(
    # c("amplitude"),
    # c("amplitude", "meanlog"),
    # c("amplitude", "sdlog"),
    c("amplitude", "meanlog", "sdlog")
  )
)


settingCombinations2 <- tidyr::expand_grid(
  # Fixed parameters (same across all runs)
  # clean                  = FALSE,
  # force_clean          = FALSE,
  # redo                 = TRUE,
  # min_occurrences      = "auto",
  # min_completeness     = "auto",
  # max_richness         = NULL,
  # disable_outlier_filter = TRUE,
  # estimateBounds       = FALSE,
  # skipRawEndemism      = TRUE,
  
  # Varying parameters (one row per unique combination)
  fill_plants               = FALSE,
  fill_animals              = FALSE,
  filter_plant_completeness = list(NULL, 0.5, 0.75, 0.9),
  fit_params                = list(
    # c("amplitude"),
    # c("amplitude", "meanlog"),
    # c("amplitude", "sdlog"),
    c("amplitude", "meanlog", "sdlog")
  )
)

settingCombinations3 <- tidyr::expand_grid(
  # Fixed parameters (same across all runs)
  # clean                  = FALSE,
  # force_clean          = FALSE,
  # redo                 = TRUE,
  # min_occurrences      = "auto",
  # min_completeness     = "auto",
  # max_richness         = NULL,
  # disable_outlier_filter = TRUE,
  # estimateBounds       = FALSE,
  # skipRawEndemism      = TRUE,
  
  # Varying parameters (one row per unique combination)
  fill_plants               = FALSE,
  fill_animals              = FALSE,
  filter_plant_completeness = NULL,
  fit_params                = list(
     c("amplitude"),
     c("amplitude", "meanlog"),
     c("amplitude", "sdlog"),
    c("amplitude", "meanlog", "sdlog")
  )
)

# The 2026-08 settings table (kept for reference; `set` numbers in old p_output
# folder names and in target_specs below index THIS table). Rows 4, 5 and 9 were
# identical, so 2 of every 12 runs were repeats.
settingCombinations_2026_08 <- bind_rows(list(settingCombinations3, settingCombinations2, settingCombinations1))

# --- Parameter settings for this round ------------------------------------------
# Baseline: fill_animals = FALSE, no plant-completeness filter, all three
# fit_params. Each axis is varied one at a time around that baseline, as before:
#   fit_params (4 variants),
#   fill_animals (FALSE / TRUE)
# and the whole set is now repeated at BOTH fill_plants levels. In 2026-08 the
# fit_params axis was only run with fill_plants = FALSE, so it
# was never evaluated under the fill_plants = TRUE setting used in production.
#
# filter_plant_completeness is NOT varied (dropped 2026-12-17). It only restricts
# the plant cells used in the plant-animal correlation reports at the end of
# 02_animalAnalysis.R; it is read after the gamma report is written, so it cannot
# change the richness estimate (the 2026-08 table shows the same estimates at
# every filter level), and count-only runs skip the correlation reports
# altogether. Its three levels would be exact repeats of the baseline row.
# 2 x (4 + 1) = 10 distinct settings.
sim_fit_params_all <- c("amplitude", "meanlog", "sdlog")
sim_setting_axes <- bind_rows(
  # fit_params axis (includes the baseline row)
  tidyr::expand_grid(fill_animals = FALSE, filter_plant_completeness = list(NULL),
                     fit_params = list("amplitude", c("amplitude", "meanlog"),
                                       c("amplitude", "sdlog"), sim_fit_params_all)),
  # plant-completeness filter axis: dropped, it cannot change the estimate (see above)
  # tidyr::expand_grid(fill_animals = FALSE, filter_plant_completeness = list(0.5, 0.75, 0.9),
  #                    fit_params = list(sim_fit_params_all)),
  # fill_animals axis
  tidyr::expand_grid(fill_animals = TRUE, filter_plant_completeness = list(NULL),
                     fit_params = list(sim_fit_params_all))
)
settingCombinations <- tidyr::expand_grid(fill_plants = c(FALSE, TRUE), sim_setting_axes)

# No setting may appear twice
sim_setting_key <- paste(
  settingCombinations$fill_plants, settingCombinations$fill_animals,
  vapply(settingCombinations$filter_plant_completeness,
         function(x) if (is.null(x)) "none" else as.character(x), character(1)),
  vapply(settingCombinations$fit_params, toString, character(1)),
  sep = " | "
)
if (anyDuplicated(sim_setting_key)) {
  stop("Duplicated parameter settings: ",
       paste(unique(sim_setting_key[duplicated(sim_setting_key)]), collapse = "; "))
}
message("Parameter settings: ", nrow(settingCombinations), " (all distinct)")

fn=5
set=3
source("AmAni.manager.R")
files_full_sub[12:15*2]


# --- Re-run ONLY the 10 incomplete base x set combinations ------------------
# Each row is one (input file, parameter set) pair that never produced a
# gamma_richnessfromSPRICH*.txt output. `fn` is resolved to the most recent
# sample file matching each base simulation; `set` indexes settingCombinations.
# (Change tail(hits, 1L) to hits[1L] below to use the earliest file instead.)
target_specs <- data.frame(
  pattern = c(
    "blatt_blatt_roachLike\\.sample",             # sim_blatt_roachLike
    "butter_butter_butterflyLike\\.sample",       # sim_butter_butterflyLike
    "butter_butter_butterflyLike2\\.sample",      # sim_butter_butterflyLike2
    "butter_butter_butterflyLike3\\.sample",      # sim_butter_butterflyLike3
    "butter_butter_butterflyLike4\\.sample",      # sim_butter_butterflyLike4
    "coleo_coleo_beetleLike\\.sample",            # sim_coleo_beetleLike
    "coleo_coleo_beetleLike2\\.sample",           # sim_coleo_beetleLike2
    "coleo_coleo_beetleLike3\\.sample",           # sim_coleo_beetleLike3
    "low_run1_low2_variedSiteEvenness\\.sample",  # sim_low_run1_variedSiteEvenness
    "veryLow_veryLow1_variedSiteEvenness\\.sample" # sim_veryLow_variedSiteEvenness
  ),
  set = c(11L, 12L, 12L, 12L, 12L, 12L, 12L, 12L, 11L, 5L),
  stringsAsFactors = FALSE
)
# Resolve each pattern to the most recent matching file index in files_full_sub
target_specs$fn <- vapply(target_specs$pattern, function(p) {
  hits <- grep(p, basename(files_full_sub))
  if (length(hits) == 0L) NA_integer_ else tail(hits, 1L)
}, integer(1))
# Fail loudly if any target could not be matched to an input file

# --- Which (input file, parameter set) pairs to run --------------------------
# Default: the FULL grid (every sample file x every row of settingCombinations),
# which is what rebuilding the training table from scratch needs. Set
# rerun_incomplete_only <- TRUE to run only the hand-listed target_specs above.
# NOTE: target_specs$set indexes the 2026-08 settings table
# (settingCombinations_2026_08), not the current one; rewrite it before reuse
# (the 2026-08 patch for the 10 runs that never produced a gamma report).
rerun_incomplete_only <- FALSE
run_specs <- if (rerun_incomplete_only) {
  stopifnot(!anyNA(target_specs$fn))
  target_specs[, c("fn", "set")]
} else {
  # fn varies fastest: same order as the original nested loop (set outer, file inner)
  expand.grid(fn  = seq_along(files_full_sub),
              set = seq_len(nrow(settingCombinations)))
}
message("Simulation runs queued: ", nrow(run_specs), " -> ", sim_output_root)

#' Run the animal model for one (sample file, setting) pair
#'
#' Was the body of the main run loop; it is a function so that redrawn samples
#' (redo_failed_datasets()) go through exactly the same steps. Errors are caught
#' and reported, as before; use run_one_sim_checked() to learn whether the run
#' produced a gamma report.
#'
#' @param fn Index into files_full_sub.
#' @param set Row of settingCombinations.
#' @return NULL, invisibly. Sets the global sim_last_run to the run folder targeted.
run_one_sim <- function(fn, set) {
  # NULL until the run folder is known, so a failure before that point is not
  # mistaken for the previous call's folder
  sim_last_run <<- NULL
  tryCatch({
  
    loaded_objects <- load(files_full_sub[fn])
    fnElem<-unlist(lapply(  unlist(strsplit(basename(files_full_sub[fn]), split="\\.")), function(x){strsplit(x, "_")}))
    
    # alternatve code for fnElem 
    # m <- regmatches(basename(files_full_sub[fn]),
    #             regexpr("^(?P<term>[^.]+)\\.(?P<scen>[^_]+)_(?P<level>[^_]+)_(?P<rep>\\d+)\\.RData$",
    #                     basename(files_full_sub[fn]), perl = TRUE))
    
    
    
    # names(df)
    # unique(df$scenario )
    # head(df)
    # 
    occurrenceStatusVector<-rep("PRESENT",length(df$scientificName))
    df[["occurrenceStatus"]]<-occurrenceStatusVector
    
    # 1. Transform JUST the geometry column (sf knows how to handle an sfc column directly)
    geom_wgs84 <- st_transform(df$geometry, 4326)
    
    # 2. Turn off s2 temporarily for lightning-fast flat math
    sf_use_s2(FALSE)
    centroids <- st_coordinates(st_centroid(geom_wgs84))
    sf_use_s2(TRUE) # turn it back on
    
    # 3. Use data.table syntax (:=) to add the columns instantly in-place
    df[, `:=`(
      decimalLongitude = centroids[, "X"],
      decimalLatitude  = centroids[, "Y"]
    )]
    
    # 4. Subset for DarwinCore Export
    # We drop 'geometry' because CSVs cannot store spatial polygons
    final_export <- sim_export_table(df)  # one row per record when the sample has n_records
    
    # 1. Build the folder name and target directory path
    folder_name <- paste0("sim_", unique(df$scenario), "_", 
                          if(length(fnElem)==7){ fnElem[3]}
                             else {fnElem[4]}
                          , "_", sample_file_token(files_full_sub[fn])  # unique per sample file
                          , "_",toString(set))
    target_dir  <- file.path(animal.dir, folder_name)
    
    # 2. Build the full file path where the CSV will live
    file_name   <- paste0(folder_name, "_Data.csv")
    full_path   <- file.path(target_dir, file_name)
    
    # 3. Create the folder if it doesn't exist yet
    # (recursive = TRUE ensures all parent folders are built if missing)
    if (!dir.exists(target_dir)) {
      dir.create(target_dir, recursive = TRUE)
    }
    
    
    
    # 4. Now export the CSV safely
    write.csv(final_export, full_path, row.names = FALSE)

    # Suffix run_animal_model() appends to the output folder for this run
    run_suffix <- paste0("_", toString(set))
    sim_last_run <<- list(folder_name = folder_name, run_suffix = run_suffix)
    
#undebug(run_animal_model) ###NOTE: If there are only a handful of sites and the overlap with plant data happens to be very small, then the model will fail with the error:
#
#Error in numericDeriv(form[[3L]], names(ind), env, central = nDcentral) : 
#    Missing value or an infinity produced when evaluating the model
# Skip runs that already finished in sim_output_root, so an interrupted batch resumes
existingOut <- sim_run_done(folder_name, suffix = run_suffix)
if (existingOut) {
  message(paste0(
    folder_name, " simulation completed already. Continuing..."
      ))

}else{
    #undebug(simulateScaledSpeciesRichness)
    #undebug(run_animal_model)
    run_animal_model(folder_name,
                     data_file = sub("^.*?data/", "data/", full_path),
                     clean = FALSE,
                     redo = FALSE,
                     # Cell filtering OFF for the simulated data (was "auto" / "auto"):
                     # every sampled cell is modelled, so the predictors computed
                     # from the sample in 5-IDParamSens.2.R describe exactly the
                     # cells the model used.
                     min_occurrences = 1,
                     min_completeness = 0,
                     min_richness = 1,
                     estimateBounds=FALSE,
                     simulate_ranges = FALSE,
                     skipRawEndemism = TRUE,
                     customOutputFolderPrefix = sim_output_prefix,
                     disable_outlier_filter = TRUE,
                     customOutputFolderSuffix = run_suffix,
                     # Extension OFF: the training table must hold the surrogate-only
                     # estimate. Leaving it at the default (TRUE) would apply the
                     # current extension model to its own training data.
                     useSamplingExtension = FALSE, countOnly = sim_count_only,
                     fill_plants=settingCombinations$fill_plants[[set]],
                     fill_animals=settingCombinations$fill_animals[[set]],
                     fit_params = settingCombinations$fit_params[[set]],
                     filter_plant_completeness = settingCombinations$filter_plant_completeness[[set]]
                       )
}
  }, error = function(e) {
    message("Error at iteration ", fn, ": ", conditionMessage(e))
  })
}

# --- Run the grid ------------------------------------------------------------------
run_specs$sample_file <- files_full_sub[run_specs$fn]
run_specs$ok          <- FALSE
for (t in seq_len(nrow(run_specs))) {
  run_specs$ok[t] <- run_one_sim_checked(run_specs$fn[t], run_specs$set[t])
}
message(sum(!run_specs$ok), " of ", nrow(run_specs), " runs produced no gamma report")

# --- Redraw and re-run datasets with failed runs -----------------------------------
# Settings that must succeed for a dataset to count as complete: the settings
# with fill_plants = TRUE (2026-12-17; before, all settings). With unfilled plants
# the model often cannot be fitted to very small samples: in the pilot, 12 of 30
# runs on 5-cell samples stopped with "Insufficient plant range-size variation",
# against none with filled plants. Requiring those runs would redraw about 40% of
# the 5-cell datasets until a draw with enough plant overlap came up, biasing
# which few-cell samples the filled-plant model is trained on. A dataset whose
# unfilled runs fail is therefore KEPT: its filled rows are used and its unfilled
# rows are missing (the unfilled-plant model then has fewer few-cell rows).
# Use seq_len(nrow(settingCombinations)) to require every setting again.
sim_required_sets <- which(as.logical(settingCombinations$fill_plants))
message("Settings required for a dataset to be complete (fill_plants = TRUE): ",
        paste(sim_required_sets, collapse = ", "))
sim_redo_log      <- NULL
if (!rerun_incomplete_only) {
  failed_files <- unique(run_specs$sample_file[!run_specs$ok & run_specs$set %in% sim_required_sets])
  if (length(failed_files) > 0) {
    message(length(failed_files), " sample dataset(s) have failed runs; redrawing (up to ",
            sim_max_redraws, " times each)")
    sim_redo_log <- redo_failed_datasets(failed_files)
    print(sim_redo_log)
    write.csv(sim_redo_log,
              file.path(data.dir, paste0("redraw_log_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")),
              row.names = FALSE)
  }
}

#these functions will let me parameterize min_completeness in the loop below
compute_site_completeness <- function(occ_data,
                                      true_richness,
                                      site_col    = "grid_id",
                                      species_col = "species") {
  
  # Observed richness per site in the sample
  obs_richness <- aggregate(
    list(n_obs = occ_data[[species_col]]),
    by  = setNames(list(occ_data[[site_col]]), site_col),
    FUN = function(x) length(unique(x))
  )
  
  # Join true richness and take the ratio
  site_completeness <- merge(obs_richness, true_richness,
                             by = site_col, all.x = TRUE)
  site_completeness$completeness <- site_completeness$n_obs /
    site_completeness$n_true
  
  return(site_completeness)
}

compute_completeness_stats <- function(completeness_computed) {
  list(
    comp_mean   = mean(completeness_computed$completeness),
    comp_sd     = sd(completeness_computed$completeness),
    comp_spread = max(completeness_computed$completeness) - min(completeness_computed$completeness),
    comp_max = max(completeness_computed$completeness)
  )
}


# --- Completeness sweep: which per-cell completeness the floors apply to -----------
#   "chao1" - ESTIMATED completeness: Chao1 completeness of the cell (observed
#             species / Chao1 richness), from the record counts of the sample as
#             exported to the animal model, computed with the model's own
#             compute_cell_stats(). This is the quantity min_completeness filters
#             on in a real run, so the sweep tests a filter that can actually be
#             applied to real data. Needs abundance-based samples (n_records).
#   "true"  - observed distinct species / true species richness of the cell. Only
#             knowable in simulation. This was the 2026-08 sweep.
# Samples without n_records fall back to "true" (with a warning). Output folders
# carry the source in their tag ("e07" = estimated/Chao1 floor 0.7, "c07" = true
# floor 0.7), so runs made under the two definitions never share a folder.
sweep_completeness_source <- "chao1"

# Minimum number of records a cell needs before a Chao1 floor can retain it.
# Chao1 completeness is unreliable in cells with few records: a cell holding a
# single record has no doubletons and at most one singleton, so it reads as 100%
# complete, and such cells would pass every floor. In the 2026-12-17 test samples
# the mean |Chao1 - true| completeness was 0.61 for cells with 1-4 records, 0.27
# for 5-9, 0.22 for 10-19 and 0.15 or less from 20 records up, and 9 of the 10
# cells that read as >= 0.7 complete while truly < 0.35 had fewer than 20 records.
# Records are the sample's own n_records (all records drawn, NOT capped at
# sim_max_records_per_species_cell), as a real dataset would count them.
# Applies only when the floor is on Chao1 completeness; the "true" sweep is
# unchanged. Set to 1 to switch the requirement off.
# Output folders do not carry this value: changing it after sweep runs exist
# changes which cells a run should contain, which sweep_input_is_current()
# detects (the run is then skipped with a warning until its folders are removed).
sweep_min_records <- 20

source("./2-ModellingAnimals/scripts/utils/computeCellStats.R")  # compute_cell_stats(); no side effects

#' Per-cell completeness for the completeness sweep
#'
#' Chao1 completeness is computed exactly as 5-IDParamSens.2.R
#' (compute_estimated_completeness()) and the animal model compute it: one row
#' per record, each species x cell repeated min(n_records, max_records) times,
#' passed to compute_cell_stats(method = "Chao1").
#'
#' @param df Sample table (one row per species x cell) with grid_id, species
#'   and, for abundance-based samples, n_records.
#' @param true_richness data.frame with grid_id and n_true (true species per cell).
#' @param completeness_source "chao1" or "true" (default sweep_completeness_source).
#' @param max_records Cap on records per species x cell, as exported to the model.
#' @param verbose Logical. Print a one-line summary.
#' @return data.frame, one row per sampled cell: grid_id, n_obs, n_true,
#'   completeness_true, completeness_chao1 and n_records (records in the cell,
#'   uncapped; both NA without n_records) and
#'   completeness (the one the sweep thresholds on). The source actually used
#'   is in attr(, "completeness_source").
sweep_cell_completeness <- function(df, true_richness,
                                    completeness_source = sweep_completeness_source,
                                    max_records = sim_max_records_per_species_cell,
                                    verbose = TRUE) {
  completeness_source <- match.arg(completeness_source, c("chao1", "true"))
  # Plain data.frame: compute_cell_stats() relies on data.frame `[, cols]` semantics
  occ_data <- as.data.frame(df)

  # True completeness (always kept, for reference)
  sc_cells <- compute_site_completeness(occ_data, true_richness)
  names(sc_cells)[names(sc_cells) == "completeness"] <- "completeness_true"

  # Chao1 completeness from the records as the model sees them
  has_counts <- "n_records" %in% names(occ_data)
  sc_cells$completeness_chao1 <- NA_real_
  sc_cells$n_records          <- NA_real_
  if (has_counts) {
    occ_records <- data.frame(grid_id    = occ_data$grid_id,
                              Morphotype = occ_data$species,
                              stringsAsFactors = FALSE)
    n_rep       <- pmin(occ_data$n_records, max_records)
    occ_records <- occ_records[rep(seq_len(nrow(occ_records)), n_rep), , drop = FALSE]
    cell_stats  <- compute_cell_stats(occ_records, method = "Chao1", verbose = FALSE)$cell_stats
    sc_cells$completeness_chao1 <- cell_stats$completeness[match(sc_cells$grid_id, cell_stats$grid_id)]
    # Records per cell as drawn (uncapped), for the minimum-records requirement
    cell_records <- tapply(occ_data$n_records, occ_data$grid_id, sum)
    sc_cells$n_records <- as.numeric(cell_records[match(as.character(sc_cells$grid_id), names(cell_records))])
  }

  if (completeness_source == "chao1" && !has_counts) {
    warning("Completeness sweep: the sample has no n_records, so Chao1 completeness cannot ",
            "be computed; using TRUE completeness for this dataset.", call. = FALSE)
    completeness_source <- "true"
  }
  sc_cells$completeness <- if (completeness_source == "chao1") {
    sc_cells$completeness_chao1
  } else {
    sc_cells$completeness_true
  }
  attr(sc_cells, "completeness_source") <- completeness_source

  if (verbose) {
    message("Completeness sweep (", completeness_source, "): ", nrow(sc_cells), " cells, median ",
            "completeness ", round(stats::median(sc_cells$completeness, na.rm = TRUE), 3),
            " (true: ", round(stats::median(sc_cells$completeness_true, na.rm = TRUE), 3), ")")
  }
  sc_cells
}

#' Cells retained at one completeness floor
#'
#' The single definition of the sweep's cell rule, used by the sweep and by the
#' scrape: completeness >= floor and, when the floor is on Chao1 completeness,
#' at least min_records records in the cell.
#'
#' @param sc_cells Output of sweep_cell_completeness().
#' @param floor_c Numeric. Completeness floor.
#' @param min_records Minimum records per cell (default sweep_min_records).
#'   Ignored for a true-completeness floor.
#' @param verbose Logical. Report how many cells each criterion removes.
#' @return Vector of the grid_ids retained.
sweep_keep_cells <- function(sc_cells, floor_c, min_records = sweep_min_records,
                             verbose = FALSE) {
  passes_floor <- !is.na(sc_cells$completeness) & sc_cells$completeness >= floor_c
  uses_chao1   <- identical(attr(sc_cells, "completeness_source"), "chao1")
  enough_records <- if (uses_chao1) {
    !is.na(sc_cells$n_records) & sc_cells$n_records >= min_records
  } else {
    rep(TRUE, nrow(sc_cells))
  }
  if (verbose) {
    message("  floor ", floor_c, ": ", sum(passes_floor), " of ", nrow(sc_cells),
            " cells meet the completeness floor",
            if (uses_chao1) paste0("; ", sum(passes_floor & !enough_records),
                                   " of those have fewer than ", min_records, " records") else "",
            "; ", sum(passes_floor & enough_records), " retained.")
  }
  sc_cells$grid_id[passes_floor & enough_records]
}

#' Number of rows the model input of a sweep run should have
#'
#' @param df Sample table (grid_id and, for abundance-based samples, n_records).
#' @param keep_cells grid_ids retained (sweep_keep_cells()).
#' @param max_records Cap on rows per species x cell, as in sim_export_table().
#' @return Integer row count of the exported CSV for those cells.
sweep_expected_rows <- function(df, keep_cells,
                                max_records = sim_max_records_per_species_cell) {
  n_rep <- if ("n_records" %in% names(df)) pmin(df$n_records, max_records) else rep(1, nrow(df))
  sum(n_rep[df$grid_id %in% keep_cells])
}

#' Was an existing sweep input written under the current sweep settings?
#'
#' Sweep runs are resumable and their folders do not encode sweep_min_records,
#' so an input CSV left by a run made under different settings would silently be
#' reused. Its row count gives it away.
#'
#' @param csv_path Path of the existing model input CSV.
#' @param n_expected Rows the current settings would write.
#' @param label Run name used in the warning.
#' @return TRUE if the file is absent (nothing to check) or has n_expected rows;
#'   FALSE, with a warning, otherwise.
sweep_input_is_current <- function(csv_path, n_expected, label = basename(csv_path)) {
  if (!file.exists(csv_path)) return(TRUE)
  n_existing <- nrow(data.table::fread(csv_path, select = 1L, showProgress = FALSE))
  if (n_existing == n_expected) return(TRUE)
  warning(label, ": the existing model input has ", n_existing, " rows but the current sweep ",
          "settings (sweep_completeness_source, sweep_min_records) select ", n_expected,
          ". It was made under different settings; this run is skipped. Delete its data and ",
          "output folders to redo it.", call. = FALSE)
  FALSE
}

#' Folder tag of one completeness-sweep run
#'
#' @param floor_c Numeric. Completeness floor, e.g. 0.7.
#' @param completeness_source "chao1" or "true" (as used for the dataset).
#' @return Character tag: "e07" (estimated / Chao1) or "c07" (true), for 0.7.
sweep_floor_tag <- function(floor_c, completeness_source) {
  paste0(if (identical(completeness_source, "chao1")) "e" else "c",
         sub("\\.", "", format(floor_c, nsmall = 1)))
}

# Minimum per-cell completeness floors to test. A cell is retained only if its
# completeness (see sweep_completeness_source above) meets or exceeds the floor.
# Filtering happens upstream (cell subsetting), so the model's own
# min_occurrences / min_completeness filters stay disabled.
#
# 2026-08 note, describing sweep_completeness_source = "true" and the
# species-level samples of that round (the current samples DO carry abundances):
# A cell is retained only if its TRUE completeness (observed distinct species /
# true species richness in that cell) meets or exceeds the floor. Because the
# simulated data have no meaningful abundances (every species has a single
# occurrence per cell), CHAO1-based completeness is unusable. Since true richness
# varies enormously across cells, a single min_occurrences cutoff cannot target a
# completeness level; instead we threshold each cell's completeness directly using
# ground-truth richness. Filtering happens upstream (cell subsetting), so the
# model's own min_occurrences / min_completeness filters stay disabled.
completeness_floors <- c(0.3, 0.5, 0.7, 0.9)

#load the true richness
true_env <- new.env()
true_names <- load(
  file.path("C:/Users/dominice/OneDrive - University of Illinois - Urbana",
            "Projects/Peruvian Blattodea/Cockroaches in a coal mine",
            "AmAni/5-SensitivityTesting/data/simFromPlant/animal_grid_data.RData"),
  envir = true_env
)
true_data <- as.data.frame(get(true_names[1], envir = true_env))

# True species richness per grid cell (distinct species present in truth)
true_richness <- aggregate(
  list(n_true = true_data$species),
  by  = list(grid_id = true_data$grid_id),
  FUN = function(x) length(unique(x))
)


# --- Select datasets for the completeness sweep --------------------------
# All sampled datasets EXCEPT the roachLike simulations and the "even"
# variedSiteEvenness simulations. Where a base simulation was sampled more than
# once (multiple timestamps in the filename), keep only the most recent file.
#
# NOTE (2026-08-20): Each input trial has TWO sampled versions (two timestamps),
# so 22 files qualify after exclusions. To keep runtime manageable we run only
# the 11 most-recent versions here. The other 11 (older timestamps) can be run
# later -- e.g. swap tail(...) for head(...) in the dedup below, or drop the
# dedup entirely to process all 22.
sens_base <- sub("\\.sample.*$", "", basename(files_full_sub))
sens_idx  <- which(!grepl("roachLike", basename(files_full_sub)) &
                     !grepl("^even_",   basename(files_full_sub)) &
                     # few-cell designs have too few cells to thin further
                     !grepl("fewCellBlocks", basename(files_full_sub)))
sens_idx  <- vapply(unique(sens_base[sens_idx]), function(b) {
  hits <- sens_idx[sens_base[sens_idx] == b]
  # Filenames sort chronologically, so the last after ordering is the newest
  tail(hits[order(basename(files_full_sub)[hits])], 1L)
}, integer(1))

message("Completeness sweep: ", length(sens_idx), " datasets")
message(paste(" -", basename(files_full_sub)[sens_idx], collapse = "\n"))

# Fixed label for this experiment's output folders (run parameters are hardcoded
# below; the per-cell completeness floor is what varies).
set <- "comp"

for (fn in sens_idx) {
  tryCatch({
    
    loaded_objects <- load(files_full_sub[fn])
    
    # Per-cell completeness of this sample.
    # FIX: use `<-` (was `<`, a comparison) and pass the loaded data frame `df`,
    # not `loaded_objects` (the character vector of object names from load()).
    # Per-cell completeness the floors apply to (Chao1 by default; see
    # sweep_completeness_source) and the source actually used for this dataset.
    sc_cells <- sweep_cell_completeness(df, true_richness)
    sweep_source_used <- attr(sc_cells, "completeness_source")
    comp_stats <- compute_completeness_stats(sc_cells)
    meanSamplingCompletionOfAllCells <- comp_stats$comp_mean
    
    fnElem<-unlist(lapply(  unlist(strsplit(basename(files_full_sub[fn]), split="\\.")), function(x){strsplit(x, "_")}))
    
    # alternatve code for fnElem 
    # m <- regmatches(basename(files_full_sub[fn]),
    #             regexpr("^(?P<term>[^.]+)\\.(?P<scen>[^_]+)_(?P<level>[^_]+)_(?P<rep>\\d+)\\.RData$",
    #                     basename(files_full_sub[fn]), perl = TRUE))
    
    occurrenceStatusVector<-rep("PRESENT",length(df$scientificName))
    df[["occurrenceStatus"]]<-occurrenceStatusVector
    
    # 1. Transform JUST the geometry column (sf knows how to handle an sfc column directly)
    geom_wgs84 <- st_transform(df$geometry, 4326)
    
    # 2. Turn off s2 temporarily for lightning-fast flat math
    sf_use_s2(FALSE)
    centroids <- st_coordinates(st_centroid(geom_wgs84))
    sf_use_s2(TRUE) # turn it back on
    
    # 3. Use data.table syntax (:=) to add the columns instantly in-place
    df[, `:=`(
      decimalLongitude = centroids[, "X"],
      decimalLatitude  = centroids[, "Y"]
    )]
    
    # 4. Build a DarwinCore export table, keeping grid_id so we can subset cells
    #    by completeness floor below. grid_id is dropped before each CSV is written.
    export_all <- as.data.frame(
      df[, c("grid_id", "scientificName", "species",
             "decimalLatitude", "decimalLongitude", "occurrenceStatus")]
    )
    
    # Same table with one row per record when the sample has n_records
    # (identical to the table built above for species-level samples).
    export_all <- sim_export_table(df, keep = "grid_id")

    # Base folder identity for this dataset (scenario + level + set); the
    # completeness floor is appended per run below so runs never collide.
    base_folder <- paste0("sim_", unique(df$scenario), "_", 
                          if(length(fnElem)==7){ fnElem[3]}
                          else {fnElem[4]}
                          , "_", sample_file_token(files_full_sub[fn])  # unique per sample file
                          , "_",toString(set))
    
    # --- Sweep each minimum per-cell completeness floor ---------------------
    for (floor_c in completeness_floors) {
      
      # Cells whose completeness (Chao1 or true, see above) meets or exceeds the floor
      # and, under a Chao1 floor, that hold at least sweep_min_records records
      keep_cells <- sweep_keep_cells(sc_cells, floor_c, verbose = TRUE)
      
      # A high floor can leave no qualifying cells; skip rather than run an
      # empty dataset (which would fail the model fit).
      if (length(keep_cells) == 0L) {
        message(base_folder, " floor=", floor_c,
                ": no cells meet the completeness floor",
                if (identical(sweep_source_used, "chao1")) paste0(" with at least ", sweep_min_records, " records") else "",
                ". Skipping.")
        next
      }
      
      export_filt <- export_all[export_all$grid_id %in% keep_cells,
                                setdiff(names(export_all), "grid_id")]
      
      # Tag every path with the completeness floor and its source
      # (0.7 -> "e07" for a Chao1 floor, "c07" for a true-completeness floor)
      floor_tag   <- sweep_floor_tag(floor_c, sweep_source_used)
      folder_name <- paste0(base_folder, "_", floor_tag)
      # Suffix run_animal_model() appends to the output folder for this run
      run_suffix  <- paste0("_", toString(set), "_", floor_tag)
      target_dir  <- file.path(animal.dir, folder_name)
      file_name   <- paste0(folder_name, "_Data.csv")
      full_path   <- file.path(target_dir, file_name)
      
      # Create the folder if it doesn't exist yet
      if (!dir.exists(target_dir)) {
        dir.create(target_dir, recursive = TRUE)
      }
      
      # Write the filtered intermediate file, but NEVER overwrite an existing one
      if (file.exists(full_path)) {
        message(folder_name, ": intermediate file already exists. Not overwriting.")
        # It must be the input the current sweep settings would write
        if (!sweep_input_is_current(full_path, nrow(export_filt), folder_name)) next
      } else {
        write.csv(export_filt, full_path, row.names = FALSE)
        message(folder_name, ": wrote ", nrow(export_filt), " rows from ",
                length(keep_cells), " of ", nrow(sc_cells),
                " cells (", sweep_source_used, " completeness floor ", floor_c, ").")
      }
      
      #undebug(run_animal_model) ###NOTE: If there are only a handful of sites and the overlap with plant data happens to be very small, then the model will fail with the error:
      #
      #Error in numericDeriv(form[[3L]], names(ind), env, central = nDcentral) : 
      #    Missing value or an infinity produced when evaluating the model
      # Skip runs that already finished in sim_output_root, so an interrupted batch resumes
      existingOut <- sim_run_done(folder_name, suffix = run_suffix)
      if (existingOut) {
        message(paste0(
          folder_name, " simulation completed already. Continuing..."
        ))
        
      }else{
        #undebug(simulateScaledSpeciesRichness)
        #undebug(run_animal_model)
        run_animal_model(folder_name,
                         data_file = sub("^.*?data/", "data/", full_path),
                         clean = FALSE,
                         redo = FALSE,
                         # Completeness floor applied upstream via cell subsetting,
                         # so the model's own filters stay disabled.
                         min_occurrences = 1,
                         min_completeness = 0,
                         min_richness = 1,
                         estimateBounds=FALSE,
                         simulate_ranges = FALSE,
                         skipRawEndemism = TRUE,
                         customOutputFolderPrefix = sim_output_prefix,
                         disable_outlier_filter = TRUE,
                         customOutputFolderSuffix = run_suffix,
                         # Extension OFF (surrogate-only estimate; see first run loop)
                         useSamplingExtension = FALSE, countOnly = sim_count_only,
                         fill_plants=FALSE,
                         fill_animals=FALSE,
                         fit_params = c("amplitude", "meanlog", "sdlog"),
                         filter_plant_completeness = NULL
        )
      }
    }
  }, error = function(e) {
    message("Error at iteration ", fn, ": ", conditionMessage(e))
  })
}


###COMBINE ALL RESULTS TOGETHER#####
fn<-3
source("AmAni.manager.R")
list_idx <- 0
# Start from an empty list so entries left over from an earlier scrape in this
# session cannot leak into the table
comparisonList <- list()
for (fn in seq_along(files_full_sub)) {
  print(fn)
  loaded_objects <- load(files_full_sub[fn])
  
  fnElem<-unlist(lapply(  unlist(strsplit(basename(files_full_sub[fn]), split="\\.")), function(x){strsplit(x, "_")}))
  
  # alternatve code for fnElem 
  # m <- regmatches(basename(files_full_sub[fn]),
  #             regexpr("^(?P<term>[^.]+)\\.(?P<scen>[^_]+)_(?P<level>[^_]+)_(?P<rep>\\d+)\\.RData$",
  #                     basename(files_full_sub[fn]), perl = TRUE))
  
  # The test name always sits immediately before "sample" in fnElem,
  # regardless of how many run/replicate tokens precede it.
  test_name_fromFile   <- fnElem[which(fnElem == "sample") - 1]
  search_term_fromFile <- test_name_fromFile
  
  # If df failed to load (NULL), build an all-NA row for every set and move on
  if (is.null(df)) {
    message("df is NULL for file: ", basename(files_full_sub[fn]), " — recording NA rows.")
    prev_valid <- Filter(Negate(is.null), comparisonList)
    for (set in seq_len(nrow(settingCombinations))) {
      list_idx <- list_idx + 1
      if (length(prev_valid) > 0) {
        na_row <- prev_valid[[length(prev_valid)]][1, , drop = FALSE]
        na_row[1, ] <- NA
        na_row[[1]] <- search_term_fromFile
      } else {
        na_row <- tibble(search_term = search_term_fromFile)
      }
      comparisonList[[list_idx]] <- bind_cols(na_row, settingCombinations[set, ])
    }
    next
  }
  
  # names(df)
  # unique(df$scenario )
  # head(df)
  # 
  occurrenceStatusVector<-rep("PRESENT",length(df$scientificName))
  df[["occurrenceStatus"]]<-occurrenceStatusVector
  
  # 1. Transform JUST the geometry column (sf knows how to handle an sfc column directly)
  geom_wgs84 <- st_transform(df$geometry, 4326)
  
  # 2. Turn off s2 temporarily for lightning-fast flat math
  sf_use_s2(FALSE)
  centroids <- st_coordinates(st_centroid(geom_wgs84))
  sf_use_s2(TRUE) # turn it back on
  
  # 3. Use data.table syntax (:=) to add the columns instantly in-place
  df[, `:=`(
    decimalLongitude = centroids[, "X"],
    decimalLatitude  = centroids[, "Y"]
  )]
  
  # 4. Subset for DarwinCore Export
  # We drop 'geometry' because CSVs cannot store spatial polygons
  final_export <- sim_export_table(df)  # one row per record when the sample has n_records
  
  for (set in seq_len(nrow(settingCombinations))) {
    list_idx <- list_idx + 1
  
  # 1. Build the folder name and target directory path
  # Same naming as the run loop, including the per-sample-file token
  folder_name <- paste0("sim_", unique(df$scenario), "_", test_name_fromFile, "_",
                        sample_file_token(files_full_sub[fn]), "_", toString(set))
  target_dir  <- file.path(animal.dir, folder_name)
  
  # 2. Build the full file path where the CSV will live
  file_name   <- paste0(folder_name, "_Data.csv")
  full_path   <- file.path(target_dir, file_name)
  
  
    # Try single-suffix first, then double-suffix (from customOutputFolderSuffix)
    outdir <- paste0(sim_output_root, folder_name, "/animal_model/")
    if (!dir.exists(outdir)) {
      folder_name_alt <- paste0(folder_name, "_", toString(set))
      outdir <- paste0(sim_output_root, folder_name_alt, "/animal_model/")
    }
    scenarioFromOut <- unique(df$scenario)  # e.g. "10_1", "10_2", "high" — use df directly to avoid mis-parsing
    
    #get results from the predictive model
    gammaFileInfo <- extract_gamma_file(outdir)
    
    #get the summary of the input dataset from the predictive model
    datasetSummary<-extract_dataset_summary_file(outdir)
    
    #Get the summary of the input dataset from the sampling procedure
      # Extract the search term ("variEndemSampling")
      search_term <- test_name_fromFile
    
      # Find the file using correct Regex
      summaryInfoFile<-list.files(
      path = data.dir, 
      pattern = paste0("^", search_term, "\\.summary_", 
                       strsplit(strsplit( basename(files_full_sub[fn]), split ="sample_" )[[1]][2], split =".RData" )
                       ,"\\.csv$"), 
      full.names = TRUE
      )
      if (length(summaryInfoFile) == 0) {
        message("No dataset_summary files found in: ", data.dir)
        result_row<-NA
        truth_row<-NA
        trueSpeciesRichness<- NA
        }else{
      summaryInfo<-read.csv(summaryInfoFile)
      result_row <- summaryInfo[summaryInfo$scenario == scenarioFromOut, , drop = FALSE]
    
    #Get the summary of the true dataset
      # 1. Define the list of terms used for full dataset
      true_full_terms <- c(
        "lowtoHighSpeciesSampling",
        "lowtoHighSiteSampling",
        "lowtoHighSiteEnd",
        "lowtoHighSiteRichness",
        "variedSiteClustering",
        "variedSiteEvenness",
        "roachLike",
        "beetleLike",
        "butterflyLike"
      )
      
      # 2. Check and set the variable
      # Every scenario set samples the full baseline truth except the endemism /
      # richness sets, whose scenario names start with "Endemism." / "Richness.".
      # (The list above is no longer used for this test: it missed roachLike2,
      # beetleLike3, ... which then inherited the previous file's value.)
      if (!grepl("^(Endemism|Richness)\\.", scenarioFromOut)) {
        datasetType <- "trueFull"
        datasetlevel<-NULL
        
      } else {
      datasetlevel<-unlist(strsplit(scenarioFromOut, "\\."))[2]
      datasetType<-unlist(strsplit(scenarioFromOut, "\\."))[1]
      }
      
        #create blank truth row
      truthfileEx  <- "./5-SensitivityTesting/output/trueDatasets/endemismSamples.summary_20260625_082631.csv"
      truthInfo  <- read.csv(truthfileEx)
        truth_row  <- truthInfo[1, , drop = FALSE]
        truth_row[] <- NA
      
      switch(datasetType,
             "Endemism" = {
               truthfile  <- "./5-SensitivityTesting/output/trueDatasets/endemismSamples.summary_20260625_082631.csv"
               truthInfo  <- read.csv(truthfile)
               truth_row  <- lookup_truth_row(truthInfo, datasetlevel)
               trueSpeciesRichness <- true_richness_for_scenario(truth_row, datasetType, datasetlevel)
               
             },
             
             "Richness" = {
               truthfile  <- "./5-SensitivityTesting/output/trueDatasets/richnessSamples.summary_20260625_075324.csv"
               truthInfo  <- read.csv(truthfile)
               truth_row  <- lookup_truth_row(truthInfo, datasetlevel)
               trueSpeciesRichness <- true_richness_for_scenario(truth_row, datasetType, datasetlevel)
             },
             
             "trueFull" = {
               truth_row[] <- NA
               trueSpeciesRichness <- extract_gamma_file("./5-SensitivityTesting/data/simFromPlant")$best_estimate 
             }
      )
    
    #Combine all metadata for analysis
      }
      # Prefix overlapping columns to avoid name collisions across iterations
      if (!all(is.na(result_row))) {
        names(result_row) <- paste0("sample_", names(result_row))
      }
      if (!all(is.na(truth_row))) {
        names(truth_row) <- paste0("true_", names(truth_row))
      }
      
      comparisonList[[list_idx]]<-bind_cols(
        search_term,
          gammaFileInfo,
          datasetSummary,
          result_row,
          truth_row,
          tibble(trueSpeciesRichness = trueSpeciesRichness), # Converts the single value to a column
          settingCombinations[set, ],
          tibble(input_file = basename(files_full_sub[fn]))
        )
      
      # Also import results from archived runs in this output folder
      archive_parent <- file.path(outdir, "archive")
      if (dir.exists(archive_parent)) {
        archive_dirs <- list.dirs(archive_parent, recursive = FALSE)
        for (arch_dir in archive_dirs) {
          arch_gamma   <- extract_gamma_file(arch_dir)
          arch_summary <- extract_dataset_summary_file(arch_dir)
          # Skip if the archive produced no gamma file
          if (all(is.na(arch_gamma))) next
          list_idx <- list_idx + 1
          comparisonList[[list_idx]] <- bind_cols(
            search_term,
            arch_gamma,
            arch_summary,
            result_row,
            truth_row,
            tibble(trueSpeciesRichness = trueSpeciesRichness),
            settingCombinations[set, ],
            tibble(input_file = basename(files_full_sub[fn]))
          )
        }
      }

  } # end set loop

  # --- Scrape the completeness-sweep runs for this dataset -------------------
  # The sweep above filtered grid cells by completeness (Chao1 by default, see
  # sweep_completeness_source) before modeling and
  # wrote each run to a folder tagged with its floor (e.g. "..._comp_e07").
  # Reconstruct that folder identity exactly as the sweep did, pull the model
  # results, and tag each row with the completeness floor plus the number of grid
  # cells before and after filtering.
  comp_base_folder <- paste0("sim_", unique(df$scenario), "_",
                             if (length(fnElem) == 7) fnElem[3] else fnElem[4],
                             "_", sample_file_token(files_full_sub[fn]), "_comp")

  # Per-cell completeness for this dataset; the full cell count is the
  # pre-filter total, and each floor determines how many cells survive.
  # Same function and source as the sweep, so the folder tags and the number of
  # cells retained are reconstructed exactly.
  sc_cells_scrape <- sweep_cell_completeness(df, true_richness, verbose = FALSE)
  sweep_source_used <- attr(sc_cells_scrape, "completeness_source")
  n_cells_before  <- nrow(sc_cells_scrape)

  for (floor_c in completeness_floors) {
    # Same floor -> tag mapping as the sweep (0.7 -> "c07")
    floor_tag   <- sweep_floor_tag(floor_c, sweep_source_used)
    comp_folder <- paste0(comp_base_folder, "_", floor_tag)
    # run_animal_model appended customOutputFolderSuffix ("_comp_{floor_tag}") to
    # the folder name, producing a double-tagged path: comp_c03_comp_c03.
    comp_outdir <- paste0(sim_output_root, comp_folder, "_comp_", floor_tag, "/animal_model/")

    # This dataset/floor combination may not have been run; skip quietly
    if (!dir.exists(comp_outdir)) next

    # Cells this floor retains under the current settings (same rule as the
    # sweep), and a check that the run was made from exactly those cells
    keep_cells_scrape <- sweep_keep_cells(sc_cells_scrape, floor_c)
    comp_input <- file.path(animal.dir, comp_folder, paste0(comp_folder, "_Data.csv"))
    if (!sweep_input_is_current(comp_input, sweep_expected_rows(df, keep_cells_scrape), comp_folder)) next

    comp_gamma <- extract_gamma_file(comp_outdir)
    if (all(is.na(comp_gamma))) next
    comp_summary <- extract_dataset_summary_file(comp_outdir)

    # Cells retained at this floor (matches the sweep's keep_cells rule)
    n_cells_after <- length(keep_cells_scrape)
    # (completeness floor plus, under a Chao1 floor, the minimum-records requirement)

    list_idx <- list_idx + 1
    comparisonList[[list_idx]] <- bind_cols(
      search_term_fromFile,
      comp_gamma,
      comp_summary,
      result_row,
      truth_row,
      tibble(trueSpeciesRichness = trueSpeciesRichness),
      tibble(
        completeness_floor  = floor_c,
        # "chao1" (estimated, as min_completeness would filter) or "true"
        completeness_floor_source = sweep_source_used,
        # Minimum records per cell applied with a Chao1 floor (NA: true floor)
        completeness_floor_min_records = if (identical(sweep_source_used, "chao1")) sweep_min_records else NA_real_,
        n_grid_cells_before = n_cells_before,
        n_grid_cells_after  = n_cells_after
      ),
      tibble(input_file = basename(files_full_sub[fn]))
    )
  }
}

saveRDS(comparisonList, "./5-SensitivityTesting//results//p_FULLRAW_comparisonList.rds")
comparisonList[40]$fill_plants

names(comparisonList[[39]])
names(comparisonList[[40]])
summary(comparisonList)
names(comparisonList2)
comparisonList2 <- comparisonList[sapply(comparisonList, function(x) {
  # Keep any entry that has a best_estimate, even if sample_scenario is missing
  # (replicates whose summary CSV timestamp didn't match are still valid model outputs)
  is.data.frame(x) && "best_estimate" %in% names(x)
})]
#comparisonList3<-comparisonList2[!is.na(lapply(comparisonList2, function(x) x$best_estimate))] 
#summary(comparisonList2)
#summary(comparisonList3)


# More robust approach that avoids the warning
comparison_list_clean <- comparisonList2[!sapply(comparisonList2, is.null)]
summary(comparison_list_clean)
#comparison_list_clean
# Manually bind with more control
# 
#x$<-comparison_list_clean
names(comparison_list_clean[[1]])
comparison_listFull <- do.call(rbind, lapply(comparison_list_clean, function(x) {
  if (nrow(x) == 0) {
    return(NULL)
  }
  
  # Handle trueSpeciesRichness which may be nested data frame or numeric
  true_rich <- x$trueSpeciesRichness
  if (is.data.frame(true_rich)) {
    true_rich <- true_rich[[1, 1]]
  }
  
  get_col <- function(df, col, default = NA) {
    if (col %in% names(df)) df[[col]] else default
  }
  sc <- coalesce(get_col(x, "sample_scenario"), get_col(x, "sample_original_scenario_name"))
  data.frame(
    scenario = paste0(sc, "-", x$...1),
    test = x$...1,
    best_estimate = x$best_estimate,
    surrogate_floored = get_col(x, "surrogate_floored"),
    lower_bound = x$lower_bound,
    upper_bound = x$upper_bound,
    param_names_fit = get_col(x, "param_names_fit"),
    delta_meanlog = get_col(x, "delta_meanlog"),
    delta_meanlog_status = get_col(x, "delta_meanlog_status"),
    ratio_sdlog = get_col(x, "ratio_sdlog"),
    sample_endemism_min = get_col(x, "sample_endemism_min"),
    sample_endemism_max = get_col(x, "sample_endemism_max"),
    sample_median_range_size = get_col(x, "sample_median_range_size"),
    sample_mean_range_size = get_col(x, "sample_mean_range_size"),
    sample_sd_range_size = get_col(x, "sample_sd_range_size"),
    n_species = coalesce(get_col(x, "sample_n_species"), NA_integer_),
    n_grid_cells = coalesce(get_col(x, "sample_n_grid_cells"), NA_integer_),
    total_observations = coalesce(get_col(x, "sample_total_observations"), NA_integer_),
    prop_species = get_col(x, "sample_prop_species"),
    prop_sites = get_col(x, "sample_prop_sites"),
    clustering_label = get_col(x, "sample_clustering_label"),
    sample_numberStartSites = get_col(x, "sample_numberStartSites"),
    sample_diffusion = get_col(x, "sample_diffusion"),
    sampling_fraction = get_col(x, "sample_sampling_fraction"),
    sampling_evenness = get_col(x, "sample_sampling_evenness"),
    min_completeness = get_col(x, "min_completeness"),
    completeness_floor = get_col(x, "completeness_floor"),
    completeness_floor_source = get_col(x, "completeness_floor_source", NA_character_),
    completeness_floor_min_records = get_col(x, "completeness_floor_min_records", NA_real_),
    n_grid_cells_before = get_col(x, "n_grid_cells_before"),
    n_grid_cells_after = get_col(x, "n_grid_cells_after"),
    
    mean_range_size = coalesce(get_col(x, "mean_range_size"), NA_integer_),
    mean_rangeSize = coalesce(get_col(x, "mean_rangeSize"), NA_integer_),
    median_range_size = coalesce(get_col(x, "median_range_size"), NA_integer_),
    sd_range_size = coalesce(get_col(x, "sd_range_size"), NA_integer_),
    trueSpeciesRichness = true_rich,
    fill_plants = get_col(x, "fill_plants"),
    fill_animals = get_col(x, "fill_animals"),
    filter_plant_completeness = {
      val <- get_col(x, "filter_plant_completeness")
      if (is.list(val)) val <- val[[1]]
      if (is.null(val)) NA else val
    },
    fit_params = {
      val <- get_col(x, "fit_params")
      if (is.list(val)) val <- val[[1]]
      if (is.null(val)) NA_character_ else toString(val)
    },
    input_file = get_col(x, "input_file"),
    stringsAsFactors = FALSE
  )
}))

comparison_listFull
str(comparison_listFull)
write.csv(comparison_listFull, "./5-SensitivityTesting//results//p_comparison_results.csv", row.names = FALSE)



comparison_df <- do.call(rbind, lapply(comparison_list_clean, function(x) {
  if (nrow(x) == 0) {
    return(NULL)
  }
  
  # Handle trueSpeciesRichness which may be nested data frame or numeric
  true_rich <- x$trueSpeciesRichness
  if (is.data.frame(true_rich)) {
    true_rich <- true_rich[[1, 1]]
  }
  
  get_col <- function(df, col, default = NA) {
    if (col %in% names(df)) df[[col]] else default
  }
  data.frame(
    test = x$...1,
    scenario = coalesce(get_col(x, "sample_scenario"), get_col(x, "sample_original_scenario_name")),
    best_estimate = x$best_estimate,
    surrogate_floored = get_col(x, "surrogate_floored"),
    trueSpeciesRichness = true_rich,
    stringsAsFactors = FALSE
  )
}))

# Calculate difference
comparison_df$difference <- comparison_df$best_estimate - comparison_df$trueSpeciesRichness
comparison_df$diff_prop <- comparison_df$difference/comparison_df$trueSpeciesRichness


# Reset row names for clarity
rownames(comparison_df) <- NULL

print(comparison_df)



# Keep only the columns we need
plot_df <- comparison_df[, c("test","scenario", "best_estimate", "trueSpeciesRichness", "difference", "diff_prop")]

print(plot_df)

# Helper: assign a sort rank to a scenario label.
# "true", "sample", "GBIF" (case-insensitive) go to the end;
# common ordinal words get numeric ranks; others sort alphabetically in the middle.
scenario_sort_key <- function(scen) {
  # Strip any "Xxx." prefix (e.g. "Endemism.") to get the core label
  core <- sub("^[A-Za-z]+\\.", "", scen)
  ordinal_rank <- c(
    lowest = 1, min = 1, minimum = 1, 
    verylow  = 2, vlow = 2, quarter = 1,
    low      = 3, 
    medium   = 4, med = 4, even = 4, half = 3,
    high     = 5,
    higher = 6, veryhigh = 6,
    highest  = 7
  )
  end_labels <- c("true", "sample", "gbif")
  rank <- vapply(tolower(core), function(s) {
    if (s %in% end_labels) return(1000L)
    r <- ordinal_rank[s]
    if (!is.na(r)) return(as.integer(r * 10))
    # Plain numeric labels (e.g. "10", "100")
    num <- suppressWarnings(as.numeric(s))
    if (!is.na(num)) return(as.integer(num * 10))
    # Replicate-numbered numeric labels (e.g. "10_1", "20_6"): sort by base level, then replicate
    num_base <- suppressWarnings(as.numeric(sub("_[0-9]+$", "", s)))
    rep_idx  <- suppressWarnings(as.integer(sub("^[0-9]+_", "", s)))
    if (!is.na(num_base) && !is.na(rep_idx)) return(as.integer(num_base * 10000L + rep_idx))
    # fallback: alphabetical via utf8 value of first char
    500L + utf8ToInt(substr(s, 1, 1))
  }, integer(1))
  rank
}

# Single-scenario organism-type tests are merged into one combined facet
single_scen_tests <- c("beetleLike", "butterflyLike", "roachLike")

# Build ordered scenario factor within each facet group.
# Replicates (same test + scenario) get a numeric suffix so they appear as
# separate bars rather than being aggregated at the same x position.
plot_df_ordered <- plot_df |>
  filter(!is.na(scenario)) |>
  mutate(
    facet_group = ifelse(test %in% single_scen_tests, "organismType", test),
    scen_rank   = scenario_sort_key(scenario)
  ) |>
  group_by(facet_group, scenario) |>
  mutate(
    rep_num = row_number(),
    n_reps  = n()
  ) |>
  ungroup() |>
  mutate(
    # Reformat "10_1" → "10run1" for display; leave word-based scenarios unchanged
    scenario_display = if_else(
      grepl("^[0-9]+_[0-9]+$", scenario),
      sub("^([0-9]+)_([0-9]+)$", "\\1run\\2", scenario),
      scenario
    ),
    # For word-based scenarios with true duplicates, append [rep] suffix
    scenario_label = if_else(
      n_reps > 1 & !grepl("^[0-9]+_[0-9]+$", scenario),
      paste0(scenario_display, " [", rep_num, "]"),
      scenario_display
    ),
    # Sort key: scenario level first, then replicate index
    sort_key       = scen_rank * 1000L + rep_num,
    scenario_label = reorder(scenario_label, sort_key)
  )

# ── Plot 1: Best Estimate vs Actual, faceted by test ──────────────────────────
plot_data1 <- plot_df_ordered |>
  pivot_longer(
    cols      = c(best_estimate, trueSpeciesRichness, difference),
    names_to  = "metric",
    values_to = "value"
  ) |>
  mutate(
    metric = factor(recode_values(metric,
      "best_estimate"       ~ "Best Estimate",
      "trueSpeciesRichness" ~ "True Species Richness",
      "difference"          ~ "Difference (Est - Actual)"
    ), levels = c("Best Estimate", "True Species Richness", "Difference (Est - Actual)"))
  )

p1 <- ggplot(plot_data1, aes(x = scenario_label, y = value, fill = metric)) +
  geom_col(position = "dodge") +
  facet_wrap(~ facet_group, scales = "free_x") +
  labs(
    title = "Comparison of Best Estimate vs Actual Species Count",
    x     = "Scenario",
    y     = "Value",
    fill  = "Metric"
  ) +
  theme_minimal() +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1),
    strip.text       = element_text(face = "bold"),
    panel.spacing    = unit(1, "lines")
  )

# ── Plot 2: Proportional difference, faceted by test ─────────────────────────
plot_data2 <- plot_df_ordered |>
  pivot_longer(
    cols      = diff_prop,
    names_to  = "metric",
    values_to = "value"
  ) |>
  mutate(metric = "Proportional difference (difference / actual)")

p2 <- ggplot(plot_data2, aes(x = scenario_label, y = value, fill = metric)) +
  geom_col(position = "dodge") +
  facet_wrap(~ facet_group, scales = "free_x") +
  labs(
    title = "Relative difference (0 is best, −1 or 1 is worst)",
    x     = "Scenario",
    y     = "Value",
    fill  = "Metric"
  ) +
  theme_minimal() +
  theme(
    axis.text.x   = element_text(angle = 45, hjust = 1),
    strip.text    = element_text(face = "bold"),
    panel.spacing = unit(1, "lines"),
    legend.position = "none"
  )

# ── PDF output ────────────────────────────────────────────────────────────────
pdf_dir  <- "C:/Users/dominice/OneDrive - University of Illinois - Urbana/Projects/Peruvian Blattodea/Cockroaches in a coal mine/AmAni/5-SensitivityTesting/results"
pdf_path <- file.path(pdf_dir, paste0("p_sensitivity_plots_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf"))

pdf(pdf_path, width = 20, height = 8)
print(p1)
print(p2)
dev.off()

message("Plots saved to: ", pdf_path)
