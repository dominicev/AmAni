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
# Simulated model inputs get their own subfolder so they do not mix with the
# empirical taxa in 2-ModellingAnimals/data/. Must stay under that data/ folder:
# run_animal_model() takes data_file relative to 2-ModellingAnimals/.
animal.dir<-"./2-ModellingAnimals/data/sim"
# Abundance-based samples (with n_records), written by scripts 2 and 3 of
# 5-SensitivityTesting. The 2026-06 species-level samples, and the inputs and
# runs of the earlier rounds (sim_output/, p_output/), are archived in
# ./5-SensitivityTesting/archive/2026-12-18_pre-abund/ (see its README.md).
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
# site-evenness set and the blocked few-cell set (script 2, section 10), all
# sampled from the baseline truth, plus the samples of the alternative truth
# organisms (3-SimBioSampleScenarios.R): variEndemSampling (6 endemism truths)
# and variRichSampling (5 richness truths), and the organism-like designs drawn
# from the richness and endemism truths (section 3). Their scenario names start with
# "Endemism." / "Richness."; everything that needs the truth (true richness,
# per-cell true completeness, redraws) resolves it per sample from that name,
# see truth_scenario_parts().
# Also the dedicated sampling treatments of script 2, sections 1-5 (2026-12-22):
# lowtoHighSpeciesSampling (S.Sp.Completeness), lowtoHighSiteSampling
# (S.Cell.Number), lowtoHighSiteEnd (S.Cell.Endemicity), lowtoHighSiteRichness
# (S.Cell.Richness) and variedSiteClustering (S.Cell.Clustering). Their samples
# are drawn only with sim_draw_unused_sets = TRUE in 2-SimBaselSampleScenarios.R.
sim_test_pattern <- "like|variedSiteEvenness|fewCellBlocks|variEndemSampling|variRichSampling|lowtoHigh|variedSiteClustering"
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
#' @param truth_stamp Timestamp (YYYYMMDD_HHMMSS) of the truth set the sample was
#'   drawn from (see truth_set_stamp()). NULL / NA = newest file, as before.
#' @return Number of species in the truth dataset (NA with a warning if unknown).
true_richness_for_scenario <- function(truth_row, dataset_type, level,
                                       truth_dir = sim_truth_dir,
                                       truth_stamp = NULL) {
  if ("n_species" %in% names(truth_row) && !is.na(truth_row$n_species[1])) {
    return(truth_row$n_species[1])
  }
  stamp_pattern <- if (is.null(truth_stamp) || is.na(truth_stamp)) ".*" else truth_stamp
  truth_files <- list.files(truth_dir, full.names = TRUE,
                            pattern = paste0("^", level, "\\.", dataset_type, "\\.sample_",
                                             stamp_pattern, "\\.RData$"))
  if (length(truth_files) == 0) {
    warning("No truth summary row or truth dataset for ", dataset_type, ".", level,
            "; true richness set to NA.", call. = FALSE)
    return(NA_real_)
  }
  truth_env   <- new.env()
  truth_names <- load(sort(truth_files)[length(truth_files)], envir = truth_env)
  length(unique(get(truth_names[1], envir = truth_env)$species))
}

# --- Which truth set does a sample belong to? -------------------------------------
# 1-SimTruthScenarios.R stamps every file of a truth set (the summary CSV and the
# <level>.<Endemism|Richness>.sample_<stamp>.RData datasets) with the time the
# set was written, and 3-SimBioSampleScenarios.R always samples the newest set.
# The set a sample was drawn from is therefore the newest one written BEFORE the
# sample. Resolving it per sample (instead of a hard-coded summary file name)
# means resimulated truths are picked up automatically, and samples drawn from an
# older truth set are still scored against that older set.
sim_truth_dir <- "./5-SensitivityTesting/output/trueDatasets/"

#' Timestamp embedded in a sample file name (...sample_YYYYMMDD_HHMMSS.RData)
#' @param sample_file Path or name of a sample .RData file.
#' @return Character timestamp.
sample_file_stamp <- function(sample_file) {
  sub("^.*\\.sample_([0-9]{8}_[0-9]{6})\\.RData$", "\\1", basename(sample_file))
}

#' Sample file name without its ".sample_<timestamp>.RData" ending
#'
#' Anchored on the timestamp: sub("\\.sample.*$", "", x) cuts
#' "Endemism.sample_sample_variEndemSampling.sample_<stamp>.RData" (the endemism
#' truth called "sample") at the FIRST ".sample" and returns "Endemism".
#'
#' @param sample_file Path(s) or name(s) of sample .RData files.
#' @return Character vector, e.g. "Endemism.sample_sample_variEndemSampling".
sample_file_base <- function(sample_file) {
  sub("\\.sample_[0-9]{8}_[0-9]{6}\\.RData$", "", basename(sample_file))
}

#' Scenario set (test name) of a sample file: the last "_"-separated part of its base
#' @param sample_file Path(s) or name(s) of sample .RData files.
#' @return Character vector, e.g. "variEndemSampling", "roachLike2".
sample_file_test_name <- function(sample_file) {
  sub("^.*_", "", sample_file_base(sample_file))
}

#' Truth organism a scenario was sampled from
#'
#' @param scenario Scenario name of a sample (unique(df$scenario)).
#' @return NULL for a sample of the baseline truth; for a scenario named
#'   "<Endemism|Richness>.<level>" a list: dataset_type, level.
truth_scenario_parts <- function(scenario) {
  scenario <- as.character(scenario)
  if (length(scenario) != 1 || !grepl("^(Endemism|Richness)\\.", scenario)) return(NULL)
  scenario_parts <- strsplit(scenario, ".", fixed = TRUE)[[1]]
  list(dataset_type = scenario_parts[1], level = scenario_parts[2])
}

# Per-cell true richness of the truth organisms, filled by true_richness_for_sample()
sim_truth_cell_cache <- new.env()

#' True species richness per grid cell of the truth a sample was drawn from
#'
#' Samples of the baseline truth get `baseline_richness`. Samples of a truth
#' organism ("Endemism.<level>" / "Richness.<level>") get the per-cell richness
#' of THAT truth, from the truth set the sample was drawn from: read from
#' <level>.<type>.cellRichness_<stamp>.csv (written by 1-SimTruthScenarios.R)
#' or, for truth sets without that file, counted from the truth dataset itself.
#' Dividing a truth organism's sample by the baseline richness would give a
#' meaningless "true completeness" (above 1 for the richness truths, whose
#' cells hold more species than the baseline).
#'
#' @param scenario Scenario name of the sample (unique(df$scenario)).
#' @param sample_file Path or name of the sample file; its timestamp selects
#'   the truth set.
#' @param baseline_richness data.frame (grid_id, n_true) of the baseline truth.
#'   Default: the global `true_richness`.
#' @param truth_dir Folder holding the truth datasets.
#' @param verbose Logical. Default TRUE.
#' @return data.frame with grid_id and n_true (no rows, with a warning, if the
#'   truth cannot be found: true completeness is then NA for that sample).
true_richness_for_sample <- function(scenario, sample_file,
                                     baseline_richness = true_richness,
                                     truth_dir = sim_truth_dir, verbose = TRUE) {
  truth_parts <- truth_scenario_parts(scenario)
  if (is.null(truth_parts)) return(baseline_richness)

  truth_stamp <- truth_set_stamp(truth_parts$dataset_type, sample_file_stamp(sample_file), truth_dir)
  cache_key   <- paste(truth_parts$dataset_type, truth_parts$level, truth_stamp, sep = "|")
  if (!is.null(sim_truth_cell_cache[[cache_key]])) return(sim_truth_cell_cache[[cache_key]])

  file_stub     <- paste0(truth_parts$level, ".", truth_parts$dataset_type)
  richness_file <- file.path(truth_dir, paste0(file_stub, ".cellRichness_", truth_stamp, ".csv"))
  truth_file    <- file.path(truth_dir, paste0(file_stub, ".sample_", truth_stamp, ".RData"))
  if (!is.na(truth_stamp) && file.exists(richness_file)) {
    cell_richness <- read.csv(richness_file)[, c("grid_id", "n_true")]
  } else if (!is.na(truth_stamp) && file.exists(truth_file)) {
    if (verbose) message("  counting species per cell in ", basename(truth_file), " (no cellRichness file)")
    truth_env   <- new.env()
    truth_names <- load(truth_file, envir = truth_env)
    truth_data  <- get(truth_names[1], envir = truth_env)
    cell_richness <- as.data.frame(
      data.table::data.table(grid_id = truth_data$grid_id, species = truth_data$species)[
        , .(n_true = data.table::uniqueN(species)), by = grid_id])
  } else {
    warning("No truth dataset for scenario '", scenario, "' at or before sample ",
            sample_file_stamp(sample_file), "; its true completeness is NA.", call. = FALSE)
    cell_richness <- data.frame(grid_id = integer(0), n_true = numeric(0))
  }
  if (verbose) {
    message("  true richness per cell for ", scenario, " (truth set ", truth_stamp, "): ",
            nrow(cell_richness), " cells")
  }
  sim_truth_cell_cache[[cache_key]] <- cell_richness
  cell_richness
}

#' Timestamp of the truth set a sample was drawn from
#'
#' @param dataset_type "Endemism" or "Richness".
#' @param sample_stamp Timestamp of the sample (sample_file_stamp()). NULL = no
#'   upper limit, i.e. the newest truth set.
#' @param truth_dir Folder holding the truth datasets.
#' @return Timestamp of the newest truth set of that type written at or before
#'   `sample_stamp`; NA_character_ if there is none.
truth_set_stamp <- function(dataset_type, sample_stamp = NULL, truth_dir = sim_truth_dir) {
  truth_pattern <- paste0("^[^.]+\\.", dataset_type, "\\.sample_([0-9]{8}_[0-9]{6})\\.RData$")
  truth_files   <- list.files(truth_dir, pattern = truth_pattern)
  truth_stamps  <- sort(unique(sub(truth_pattern, "\\1", truth_files)))
  # Timestamps are YYYYMMDD_HHMMSS, so they sort (and compare) chronologically
  if (!is.null(sample_stamp)) truth_stamps <- truth_stamps[truth_stamps <= sample_stamp]
  if (length(truth_stamps) == 0) return(NA_character_)
  truth_stamps[length(truth_stamps)]
}

#' Read the summary CSV of the truth set a sample was drawn from
#'
#' @param dataset_type "Endemism" or "Richness".
#' @param sample_stamp Timestamp of the sample; NULL = newest truth set.
#' @param truth_dir Folder holding the truth datasets and their summaries.
#' @param verbose Logical. Report which truth set is used. Default FALSE.
#' @return list: truth_stamp, truthfile, truthInfo (data.frame; NULL with a
#'   warning if no truth set or no summary CSV for it exists).
read_truth_summary <- function(dataset_type, sample_stamp = NULL,
                               truth_dir = sim_truth_dir, verbose = FALSE) {
  summary_prefix <- c(Endemism = "endemismSamples", Richness = "richnessSamples")[[dataset_type]]
  truth_stamp    <- truth_set_stamp(dataset_type, sample_stamp, truth_dir)
  truthfile      <- file.path(truth_dir, paste0(summary_prefix, ".summary_", truth_stamp, ".csv"))
  if (is.na(truth_stamp) || !file.exists(truthfile)) {
    warning("No ", dataset_type, " truth summary in ", truth_dir,
            if (!is.null(sample_stamp)) paste0(" written at or before sample ", sample_stamp),
            if (!is.na(truth_stamp)) paste0(" (expected ", basename(truthfile), ")"),
            ".", call. = FALSE)
    return(list(truth_stamp = truth_stamp, truthfile = NA_character_, truthInfo = NULL))
  }
  if (verbose) message("  truth set for ", dataset_type, ": ", truth_stamp)
  list(truth_stamp = truth_stamp, truthfile = truthfile, truthInfo = read.csv(truthfile))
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
# 2026-08 runs in p_output/ (now archived under
# 5-SensitivityTesting/archive/2026-12-18_pre-abund/), which were made with the
# previous surrogate model:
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

# Latent abundances of the truth organisms, as 3-SimBioSampleScenarios.R assigns
# them: truth i of a dataset type gets seed  base + offset + i,  with i its
# position in that script's scenario_levels. KEEP ALL THREE EQUAL to that script
# (sim_abundance_seed, the seed_offset passed to add_abundance_to_truths() and
# the order of scenario_levels), otherwise a redraw samples different abundances
# than the original sample did.
sim_truth_abundance_seed_redraw <- 7261L
sim_truth_seed_offset_redraw    <- c(Endemism = 10L, Richness = 20L)
# (Endemism levels 7-10: the organism endemism truths of 1-SimTruthScenarios.R
# TRUTH 4, sampled by 3-SimBioSampleScenarios.R section 3, as org_truth_level_order.)
sim_truth_levels_redraw         <- list(
  Endemism = c("veryLow", "low", "medium", "high", "sample", "true",
               "range6", "range10", "range17", "range30"),
  Richness = c("veryLow", "low", "medium", "high", "highest")
)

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
  file_base    <- sample_file_base(sample_file)
  stamp        <- sample_file_stamp(sample_file)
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
#'
#' The truth is the one the ORIGINAL sample was drawn from: the baseline truth,
#' or, for a scenario named "Endemism.<level>" / "Richness.<level>", that truth
#' organism from the truth set the sample belongs to, with the latent abundances
#' 3-SimBioSampleScenarios.R gave it (same data, same seed). The baseline truth
#' stays cached; of the truth organisms only the last one used is kept, since
#' the largest (Richness.highest) takes several GB.
#'
#' @param sample_design Output of read_sample_design() for the original sample.
#'   NULL = baseline truth.
#' @param verbose Logical. Default TRUE.
#' @return list: truth (with latent abundances), gbif.
load_redraw_inputs <- function(sample_design = NULL, verbose = TRUE) {
  load_first <- function(path) {
    load_env <- new.env()
    get(load(path, envir = load_env)[1], envir = load_env)
  }
  # --- GBIF sample data and empirical record counts (shared by every truth) ---
  if (is.null(sim_redraw_cache$gbif)) {
    if (verbose) message("Loading GBIF data for redraws (once)...")
    source("./5-SensitivityTesting/scripts/utils/helpers.R")
    source("./5-SensitivityTesting/scripts/utils/samplingFunctions.R")
    source("./5-SensitivityTesting/scripts/utils/outputSample.R")
    gbif <- load_first("./5-SensitivityTesting/data/rawData/animal_grid_data.RData")
    sim_redraw_cache$gbif          <- gbif
    sim_redraw_cache$record_counts <- empirical_record_counts(gbif, verbose = verbose)
  }
  truth_parts <- if (is.null(sample_design)) NULL else truth_scenario_parts(sample_design$scenario)

  # --- Baseline truth -----------------------------------------------------------
  if (is.null(truth_parts)) {
    if (is.null(sim_redraw_cache$truth)) {
      if (verbose) message("Loading baseline truth for redraws (once)...")
      truth <- load_first("./5-SensitivityTesting/data/simFromPlant/animal_grid_data.RData")
      truth$species <- truth$scientificName
      # Same latent abundances as 2-SimBaselSampleScenarios.R (same data, same seed)
      truth <- assign_latent_abundance(truth, sim_redraw_cache$record_counts,
                                       abundance_col = sim_abundance_col_redraw,
                                       seed = sim_abundance_seed_redraw, verbose = verbose)
      sim_redraw_cache$truth <- truth
    }
    return(list(truth = sim_redraw_cache$truth, gbif = sim_redraw_cache$gbif))
  }

  # --- Truth organism -----------------------------------------------------------
  dataset_type <- truth_parts$dataset_type
  level        <- truth_parts$level
  truth_stamp  <- truth_set_stamp(dataset_type, sample_file_stamp(sample_design$sample_file))
  if (is.na(truth_stamp)) {
    stop("No ", dataset_type, " truth set at or before sample ",
         basename(sample_design$sample_file), "; it cannot be redrawn.")
  }
  # The redraw gets a new timestamp, and the scrape assigns every sample to the
  # newest truth set written before it. A redraw from an older set would then be
  # scored against the wrong truth.
  if (!identical(truth_stamp, truth_set_stamp(dataset_type))) {
    stop(basename(sample_design$sample_file), " was drawn from the ", dataset_type,
         " truth set ", truth_stamp, ", but a newer set (", truth_set_stamp(dataset_type),
         ") exists. Re-run 3-SimBioSampleScenarios.R on the new truths instead of redrawing.")
  }
  truth_key <- paste(dataset_type, level, truth_stamp, sep = "|")
  if (!identical(sim_redraw_cache$organism_key, truth_key)) {
    truth_file <- file.path(sim_truth_dir, paste0(level, ".", dataset_type, ".sample_", truth_stamp, ".RData"))
    level_idx  <- match(level, sim_truth_levels_redraw[[dataset_type]])
    if (!file.exists(truth_file)) stop("Truth dataset not found: ", truth_file)
    if (is.na(level_idx)) {
      stop("Level '", level, "' is not in sim_truth_levels_redraw$", dataset_type,
           "; its abundance seed is unknown.")
    }
    if (verbose) message("Loading truth ", basename(truth_file), " for redraws...")
    # Drop the previous organism first so two large truths are never held at once
    sim_redraw_cache$organism_truth <- NULL
    sim_redraw_cache$organism_key   <- NULL
    # load_truth_dataset() (utils/helpers.R, sourced above): as script 3 loads it,
    # including the geometry column when the truth was saved without one
    truth <- load_truth_dataset(truth_file, verbose = verbose)
    # Same latent abundances as 3-SimBioSampleScenarios.R (same data, same seed)
    truth <- assign_latent_abundance(
      truth, sim_redraw_cache$record_counts, abundance_col = sim_abundance_col_redraw,
      seed = sim_truth_abundance_seed_redraw + sim_truth_seed_offset_redraw[[dataset_type]] + level_idx,
      verbose = verbose)
    sim_redraw_cache$organism_truth <- truth
    sim_redraw_cache$organism_key   <- truth_key
  }
  list(truth = sim_redraw_cache$organism_truth, gbif = sim_redraw_cache$gbif)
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
  # Truth the original sample was drawn from (baseline or a truth organism)
  inputs     <- load_redraw_inputs(sample_design, verbose = verbose)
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
    sample_files[sample_file_base(sample_files) == file_base]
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

# =============================================================================
# Sample loading and model-input preparation (one definition for every step)
# -----------------------------------------------------------------------------
# The run grid, the completeness sweep and the scrape each used to load the
# sample, add coordinates and build the export table and the folder name with
# their own copy of the code, and the run grid repeated all of it, and wrote an
# identical input CSV, for each of the parameter settings of a sample.
#   load_sim_sample()    - the sample and the names derived from it (all steps)
#   prepare_sim_sample() - + cell-centre coordinates and the export table
#                          (run grid and sweep; the scrape does not need them)
#   ensure_sim_input()   - the model input CSV of a sample, written ONCE and
#                          shared by all of its parameter settings
# =============================================================================

#' Load one sample dataset and the names derived from it
#'
#' @param sample_file Path of a sample .RData file.
#' @return list: sample_file, df (the sample, one row per species x cell),
#'   scenario, test_name (scenario set) and base_folder
#'   ("sim_<scenario>_<test_name>_<token>", the stem of every run folder of
#'   this sample; the token makes it unique per sample file).
load_sim_sample <- function(sample_file) {
  sample_env   <- new.env()
  sample_names <- load(sample_file, envir = sample_env)
  df           <- get(sample_names[1], envir = sample_env)
  scenario     <- as.character(unique(df$scenario))
  if (length(scenario) != 1) {
    stop("Expected one scenario in ", basename(sample_file), ", found ", length(scenario))
  }
  test_name <- sample_file_test_name(sample_file)
  list(sample_file = sample_file, df = df, scenario = scenario, test_name = test_name,
       base_folder = paste0("sim_", scenario, "_", test_name, "_", sample_file_token(sample_file)))
}

#' A sample ready for the animal model: coordinates added, export table built
#'
#' Cell centres are computed once per grid cell and matched to the rows (a
#' sample has many rows per cell), instead of once per row.
#'
#' @param sample_file Path of a sample .RData file.
#' @return The list of load_sim_sample() with df gaining occurrenceStatus,
#'   decimalLongitude and decimalLatitude, plus export_all: the Darwin Core
#'   table (sim_export_table(), one row per record) with grid_id kept so cells
#'   can be subset. Drop grid_id before writing a model input.
prepare_sim_sample <- function(sample_file) {
  sample_info <- load_sim_sample(sample_file)
  df <- data.table::copy(data.table::as.data.table(sample_info$df))
  df[["occurrenceStatus"]] <- rep("PRESENT", nrow(df))

  # Centre of every sampled grid cell in WGS84 (flat maths, as before: s2 off)
  first_of_cell <- !duplicated(df$grid_id)
  geom_wgs84    <- st_transform(df$geometry[first_of_cell], 4326)
  s2_was_on     <- suppressMessages(sf_use_s2(FALSE))
  centroids     <- st_coordinates(st_centroid(geom_wgs84))
  suppressMessages(sf_use_s2(s2_was_on))
  cell_idx      <- match(df$grid_id, df$grid_id[first_of_cell])
  df[, `:=`(
    decimalLongitude = centroids[cell_idx, "X"],
    decimalLatitude  = centroids[cell_idx, "Y"]
  )]

  sample_info$df         <- df
  sample_info$export_all <- sim_export_table(df, keep = "grid_id")
  sample_info
}

# Model inputs already written in this session (one entry per sample file)
sim_input_registry <- new.env()

#' Model input CSV of a sample, written once and shared by all its settings
#'
#' The input is the same for every parameter setting of a sample, so it lives
#' in one folder, <animal.dir>/<base_folder>_input/, and every setting's run
#' points at it. It is written the first time the sample is asked for in a
#' session (through a temporary file and a rename, so a reader never sees a
#' half-written file) and reused afterwards without loading the sample again.
#'
#' @param sample_file Path of a sample .RData file.
#' @param verbose Logical. Default TRUE.
#' @return list: sample_file, scenario, test_name, base_folder, full_path (the
#'   CSV), n_rows.
ensure_sim_input <- function(sample_file, verbose = TRUE) {
  registry_key <- basename(sample_file)
  sim_input    <- sim_input_registry[[registry_key]]
  if (!is.null(sim_input) && file.exists(sim_input$full_path)) return(sim_input)

  sample_info  <- prepare_sim_sample(sample_file)
  input_folder <- paste0(sample_info$base_folder, "_input")
  target_dir   <- file.path(animal.dir, input_folder)
  full_path    <- file.path(target_dir, paste0(input_folder, "_Data.csv"))
  if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)

  final_export <- sample_info$export_all[, setdiff(names(sample_info$export_all), "grid_id"), drop = FALSE]
  tmp_path     <- paste0(full_path, ".tmp", Sys.getpid())
  write.csv(final_export, tmp_path, row.names = FALSE)
  if (!file.rename(tmp_path, full_path)) stop("Could not write model input: ", full_path)
  if (verbose) message("Model input written: ", full_path, " (", nrow(final_export), " rows)")

  sim_input <- list(sample_file = sample_file, scenario = sample_info$scenario,
                    test_name = sample_info$test_name, base_folder = sample_info$base_folder,
                    full_path = full_path, n_rows = nrow(final_export))
  sim_input_registry[[registry_key]] <- sim_input
  sim_input
}

#' Write the model inputs of a set of samples and list them
#'
#' Run before the grid so every input exists up front (and, for a parallel
#' grid, so no two workers prepare the same sample).
#'
#' @param sample_files Paths of sample .RData files (default: files_full_sub).
#' @param verbose Logical. Default TRUE.
#' @return data.frame, one row per sample: sample_file, scenario, test_name,
#'   base_folder, full_path, n_rows.
prepare_sim_inputs <- function(sample_files = files_full_sub, verbose = TRUE) {
  input_list <- lapply(sample_files, function(sample_file) {
    as.data.frame(ensure_sim_input(sample_file, verbose = FALSE), stringsAsFactors = FALSE)
  })
  sim_input_table <- do.call(rbind, input_list)
  if (verbose) {
    message("Model inputs ready: ", nrow(sim_input_table), " samples, ",
            sum(sim_input_table$n_rows), " rows in total, under ", animal.dir)
  }
  sim_input_table
}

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
  
    # Model input of this sample: written once, shared by all of its settings
    # (see ensure_sim_input()). Only the run folder differs between settings.
    sim_input   <- ensure_sim_input(files_full_sub[fn])
    folder_name <- paste0(sim_input$base_folder, "_", toString(set))
    full_path   <- sim_input$full_path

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

#' Build (or load) the plant-side caches of count-only runs before the grid
#'
#' Count-only runs take the plant inputs that do not depend on the animal data
#' from two caches per plant-data type (2-ModellingAnimals/scripts/utils/
#' plantSideCache.R): the plant-side cache (grid, plant range sizes, species x
#' cell pairs) and the Amazon-clip cache (grid clipped to the basin). Each is
#' built by the first run that needs it and written to
#' 1-FilteringPlantData/output/. Building them here, before any model run,
#' (a) takes that cost out of the first runs and (b) means no two runs ever
#' build or write the same cache at the same time, which matters as soon as
#' runs are made in parallel. The calls and inputs are those of the pipeline
#' (run_animal_model() and ModelAnimal.R), so the caches carry the stamps the
#' runs expect and are reused, not rebuilt.
#'
#' @param fill_plants_levels Logical vector. Plant-data types to warm.
#' @param project_dir Character. Project root (default: the working directory).
#' @param verbose Logical. Default TRUE.
#' @return data.frame, one row per cache: cache, fill_plants, cache_source
#'   ("built", "disk" or "memory"), file, size_mb.
warm_plant_caches <- function(fill_plants_levels = c(FALSE, TRUE),
                              project_dir = getwd(), verbose = TRUE) {
  dataDir         <- file.path(project_dir, "1-FilteringPlantData", "output")
  amazon_shp_file <- file.path(project_dir, "0-CuratingPlantData", "data", "amazon_shapefile",
                               "amazon_sensulatissimo_gmm_v1.shp")
  source(file.path(project_dir, "2-ModellingAnimals", "scripts", "utils", "plantSideCache.R"))
  cache_log <- NULL
  for (fill_plants in fill_plants_levels) {
    # 1. Plant-side cache: same call as run_animal_model()
    plant_side <- get_plant_side_cache(fill_plants, dataDir, verbose = verbose)
    # 2. Amazon-clip cache: same grid as ModelAnimal.R (the endemism grid, with
    #    grid_id.x renamed to grid_id) and the same shapefile
    grid_sf <- readRDS(plant_data_files(fill_plants, dataDir)$endemism)
    names(grid_sf)[names(grid_sf) == "grid_id.x"] <- "grid_id"
    clip_cache <- get_amazon_clip_cache(grid_sf, fill_plants = fill_plants, dataDir = dataDir,
                                        shapefile = amazon_shp_file, verbose = verbose)
    cache_files <- file.path(dataDir, paste0(c("plant_side_", "amazon_clip_"),
                                             if (fill_plants) "filled" else "unfilled", "_cache.rds"))
    cache_log <- rbind(cache_log, data.frame(
      cache        = c("plant_side", "amazon_clip"),
      fill_plants  = fill_plants,
      cache_source = c(plant_side$cache_source, clip_cache$cache_source),
      file         = basename(cache_files),
      size_mb      = round(file.size(cache_files) / 2^20, 1),
      stringsAsFactors = FALSE))
  }
  cache_log
}

# --- Before the grid: plant caches and model inputs ---------------------------------
# Both are done once, up front: the caches so no run has to build them, the
# inputs so each sample's CSV exists before any of its settings is run.
sim_plant_cache_log <- warm_plant_caches()
print(sim_plant_cache_log)
sim_input_table <- prepare_sim_inputs(files_full_sub)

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
# Relative to the project root, like every other path in this script (the
# previous hard-coded C:/Users/... path only existed on the Windows machine).
true_names <- load(
  "./5-SensitivityTesting/data/simFromPlant/animal_grid_data.RData",
  envir = true_env
)
true_data <- as.data.frame(get(true_names[1], envir = true_env))

# True species richness per grid cell (distinct species present in truth).
# This is the BASELINE truth; samples of the endemism / richness truth organisms
# get the richness of their own truth through true_richness_for_sample().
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
sens_base <- sample_file_base(files_full_sub)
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
    
    # Sample with coordinates and export table (same preparation as the run grid)
    sample_info <- prepare_sim_sample(files_full_sub[fn])
    df          <- sample_info$df
    
    # Per-cell completeness of this sample.
    # FIX: use `<-` (was `<`, a comparison) and pass the loaded data frame `df`,
    # not `loaded_objects` (the character vector of object names from load()).
    # Per-cell completeness the floors apply to (Chao1 by default; see
    # sweep_completeness_source) and the source actually used for this dataset.
    # True richness per cell is that of the truth THIS sample was drawn from
    # (baseline, or the endemism / richness truth organism).
    sc_cells <- sweep_cell_completeness(
      df, true_richness_for_sample(unique(df$scenario), files_full_sub[fn]))
    sweep_source_used <- attr(sc_cells, "completeness_source")
    comp_stats <- compute_completeness_stats(sc_cells)
    meanSamplingCompletionOfAllCells <- comp_stats$comp_mean
    
    # Darwin Core export table, with grid_id kept so cells can be subset by
    # completeness floor below. grid_id is dropped before each CSV is written.
    export_all <- sample_info$export_all

    # Base folder identity for this dataset (scenario + set + sample token +
    # "comp"); the completeness floor is appended per run below so runs never collide.
    base_folder <- paste0(sample_info$base_folder, "_", toString(set))
    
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


# =============================================================================
# Controlled test: sampling unevenness x completeness floor (evennessFloor)
# -----------------------------------------------------------------------------
# The sweep above applies the floors to samples made for other tests, which
# differ in cell number, fauna, clustering and mean completeness as well as in
# unevenness. Here only two things vary:
#   unevenness   even / low / veryLow, at the SAME mean target completeness
#                (samples: 2-SimBaselSampleScenarios.R, section 11; 4 replicates)
#   floor        unfiltered, or Chao1 completeness >= 0.3 / 0.5 / 0.7 / 0.9
# Each filtered run has a control with the SAME NUMBER of cells kept at random, so
# the gain from keeping better-sampled cells can be told from the cost of having
# fewer cells. Everything else is at the baseline: plants and animals not filled,
# all three parameters fitted, no sampling extension.
#
# The filter is sweep_keep_cells(), as in the sweep: the floor plus at least
# sweep_min_records records per cell. The record minimum is applied in filtered
# runs only, so "filtered" means both rules together; unfiltered runs keep every
# cell, and the controls draw from every cell.
#
# Results go to their own table (evenness_floor_file), NOT to
# p_comparison_results.csv, so they do not enter the training data of the sampling
# extension model. Finished runs are skipped, so the block can be run again.
# =============================================================================
sim_run_evenness_floor <- TRUE        # FALSE = skip these runs
evenness_floor_file    <- "./5-SensitivityTesting/results/p_evenness_floor_results.csv"

#' Runs of the evenness x floor test for one sample
#'
#' The control cells are drawn with a seed made from the sample's own seed and the
#' floor, so the same cells are found again when the results are collected.
#'
#' @param sc_cells Output of sweep_cell_completeness().
#' @param sample_seed Integer. Seed the sample was drawn with (its summary CSV).
#' @param floors Numeric. Chao1 completeness floors.
#' @return List of runs: treatment ("unfiltered", "floor" or "random"),
#'   completeness_floor (NA if unfiltered), tag (folder ending) and keep_cells.
evenness_floor_runs <- function(sc_cells, sample_seed, floors = completeness_floors) {
  stopifnot(identical(attr(sc_cells, "completeness_source"), "chao1"), !is.na(sample_seed))
  runs <- list(list(treatment = "unfiltered", completeness_floor = NA_real_, tag = "all",
                    keep_cells = sc_cells$grid_id))
  for (floor_c in floors) {
    keep_cells <- sweep_keep_cells(sc_cells, floor_c)
    set.seed(as.integer(sample_seed) * 10L + as.integer(round(floor_c * 10)))
    random_cells <- sc_cells$grid_id[sample.int(nrow(sc_cells), length(keep_cells))]
    floor_digits <- sub("\\.", "", format(floor_c, nsmall = 1))
    runs <- c(runs, list(
      list(treatment = "floor",  completeness_floor = floor_c, tag = paste0("e", floor_digits), keep_cells = keep_cells),
      list(treatment = "random", completeness_floor = floor_c, tag = paste0("r", floor_digits), keep_cells = random_cells)))
  }
  runs
}

#' Run the evenness x floor test for one sample and return its results
#'
#' @param sample_file Path of an evennessFloor sample .RData file.
#' @param true_total Number of species in the baseline truth.
#' @param run_models Logical. FALSE = only collect runs that already exist.
#' @param verbose Logical. Default TRUE.
#' @return data.frame, one row per run, including those without a result
#'   (status "no cells left" or "no gamma report").
run_evenness_floor_sample <- function(sample_file, true_total, run_models = TRUE, verbose = TRUE) {
  sample_info <- prepare_sim_sample(sample_file)
  design      <- read_sample_design(sample_file)$design
  sc_cells    <- sweep_cell_completeness(sample_info$df, true_richness, "chao1", verbose = verbose)
  runs        <- evenness_floor_runs(sc_cells, design$seed)

  rows <- lapply(runs, function(run) {
    folder_name <- paste0(sample_info$base_folder, "_", run$tag)
    n_kept      <- length(run$keep_cells)
    status      <- if (n_kept == 0L) "no cells left" else "no gamma report"
    if (n_kept > 0L) {
      target_dir <- file.path(animal.dir, folder_name)
      full_path  <- file.path(target_dir, paste0(folder_name, "_Data.csv"))
      n_rows     <- sweep_expected_rows(sample_info$df, run$keep_cells)
      if (run_models && !file.exists(full_path)) {
        if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)
        export_run <- sample_info$export_all[sample_info$export_all$grid_id %in% run$keep_cells,
                                             setdiff(names(sample_info$export_all), "grid_id")]
        stopifnot(nrow(export_run) == n_rows)
        write.csv(export_run, full_path, row.names = FALSE)
      }
      if (!file.exists(full_path)) {
        status <- "not run"
      } else if (!sweep_input_is_current(full_path, n_rows, folder_name)) {
        status <- "input made under other settings"
      } else {
        if (run_models && !sim_run_done(folder_name, suffix = "")) {
          tryCatch(
            run_animal_model(folder_name,
                             data_file = sub("^.*?data/", "data/", full_path),
                             clean = FALSE,
                             redo = FALSE,
                             # Cells were filtered above: the model's own filters stay off
                             min_occurrences = 1,
                             min_completeness = 0,
                             min_richness = 1,
                             estimateBounds = FALSE,
                             simulate_ranges = FALSE,
                             skipRawEndemism = TRUE,
                             customOutputFolderPrefix = sim_output_prefix,
                             disable_outlier_filter = TRUE,
                             useSamplingExtension = FALSE, countOnly = sim_count_only,
                             fill_plants = FALSE,
                             fill_animals = FALSE,
                             fit_params = c("amplitude", "meanlog", "sdlog"),
                             filter_plant_completeness = NULL),
            error = function(e) message("Error in ", folder_name, ": ", conditionMessage(e)))
        }
        if (sim_run_done(folder_name, suffix = "")) status <- "ok"
      }
    }
    gamma <- if (status == "ok") {
      extract_gamma_file(paste0(sim_output_root, folder_name, "/animal_model/"), verbose = FALSE)
    } else {
      NULL
    }
    get_gamma <- function(col, default) if (is.null(gamma) || is.null(gamma[[col]])) default else gamma[[col]]
    kept     <- sc_cells$grid_id %in% run$keep_cells
    estimate <- as.numeric(get_gamma("best_estimate", NA_real_))
    data.frame(
      input_file         = basename(sample_file),
      replicate          = (design$seed - 4318L) %/% 100000L + 1L,    # sim_seed_base_for() of script 2
      sampling_evenness  = as.character(design$sampling_evenness),
      prop_species       = design$prop_species,
      treatment          = run$treatment,
      completeness_floor = run$completeness_floor,
      min_records        = if (run$treatment == "floor") sweep_min_records else NA_real_,
      status             = status,
      n_cells_before     = nrow(sc_cells),
      n_cells_after      = n_kept,
      # Sample before filtering
      comp_mean_true     = mean(sc_cells$completeness_true),
      comp_sd_true       = sd(sc_cells$completeness_true),
      comp_mean_chao1    = mean(sc_cells$completeness_chao1, na.rm = TRUE),
      comp_sd_chao1      = sd(sc_cells$completeness_chao1, na.rm = TRUE),
      # Cells the run kept
      kept_comp_mean_true = if (n_kept > 0L) mean(sc_cells$completeness_true[kept]) else NA_real_,
      n_species_kept     = length(unique(sample_info$df$species[sample_info$df$grid_id %in% run$keep_cells])),
      best_estimate      = estimate,
      true_richness      = true_total,
      signed_prop_error  = estimate / true_total - 1,
      abs_prop_error     = abs(estimate / true_total - 1),
      delta_meanlog      = as.numeric(get_gamma("delta_meanlog", NA_real_)),
      ratio_sdlog        = as.numeric(get_gamma("ratio_sdlog", NA_real_)),
      run_folder         = folder_name,
      stringsAsFactors   = FALSE)
  })
  do.call(rbind, rows)
}

#' Run the whole evenness x floor test and write its table
#'
#' @param sample_files Paths of the evennessFloor samples.
#' @param out_file CSV to write (rewritten after every sample, so an interrupted
#'   batch keeps what it has). NULL = do not write.
#' @param run_models Logical. FALSE = only collect runs that already exist.
#' @return data.frame of run_evenness_floor_sample() rows; NULL without samples.
run_evenness_floor_test <- function(sample_files = list_sim_sample_files(pattern = "_evennessFloor\\.sample_"),
                                    out_file = evenness_floor_file, run_models = TRUE) {
  if (length(sample_files) == 0) {
    message("evennessFloor test: no samples in ", data.dir,
            ". Draw them with section 11 of 2-SimBaselSampleScenarios.R.")
    return(invisible(NULL))
  }
  true_total <- extract_gamma_file("./5-SensitivityTesting/data/simFromPlant")$best_estimate
  results <- NULL
  for (sample_file in sample_files) {
    message("== evennessFloor test: ", basename(sample_file), " ==")
    results <- rbind(results, run_evenness_floor_sample(sample_file, true_total, run_models))
    if (!is.null(out_file)) write.csv(results, out_file, row.names = FALSE)
  }
  message("evennessFloor test: ", sum(results$status == "ok"), " of ", nrow(results), " runs have a result",
          if (!is.null(out_file)) paste0("; written to ", out_file))
  print(table(results$status, paste(results$treatment, results$completeness_floor)))
  results
}

if (sim_run_evenness_floor) evenness_floor_results <- run_evenness_floor_test()


###COMBINE ALL RESULTS TOGETHER#####
fn<-3
source("AmAni.manager.R")
list_idx <- 0
# Start from an empty list so entries left over from an earlier scrape in this
# session cannot leak into the table
comparisonList <- list()
for (fn in seq_along(files_full_sub)) {
  print(fn)
  # The sample and its names (no coordinates or export table: the scrape reads
  # model outputs and only needs the sample's species, cells and record counts).
  sample_info <- tryCatch(load_sim_sample(files_full_sub[fn]), error = function(e) {
    message("Could not load ", basename(files_full_sub[fn]), ": ", conditionMessage(e))
    NULL
  })
  df <- if (is.null(sample_info)) NULL else sample_info$df
  
  # The test name always sits immediately before "sample" in fnElem,
  # regardless of how many run/replicate tokens precede it.
  # (Taken from the file base, not from fnElem == "sample": the endemism truth
  # called "sample" puts extra "sample" tokens in the name, which made this a
  # vector of three and broke the folder names below.)
  test_name_fromFile   <- sample_file_test_name(files_full_sub[fn])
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
  
  for (set in seq_len(nrow(settingCombinations))) {
    list_idx <- list_idx + 1
  
  # 1. Build the folder name and target directory path
  # Same naming as the run loop, including the per-sample-file token
  folder_name <- paste0(sample_info$base_folder, "_", toString(set))
  
  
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
      # timestamp via sample_file_stamp(): splitting the name on "sample_" returned
      # an empty stamp for Endemism.sample_sample_variEndemSampling...
      pattern = paste0("^", search_term, "\\.summary_", 
                       sample_file_stamp(files_full_sub[fn])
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
      
        #create blank truth row (template: columns of the newest endemism truth
        #summary; the file name is no longer hard-coded, see truth_set_stamp())
      truthInfo  <- read_truth_summary("Endemism")$truthInfo
        truth_row  <- truthInfo[1, , drop = FALSE]
        truth_row[] <- NA
      
      # The endemism / richness truth summary is the one of the truth set THIS
      # sample was drawn from (newest set written before the sample).
      sample_stamp <- sample_file_stamp(files_full_sub[fn])
      
      switch(datasetType,
             "Endemism" = ,
             "Richness" = {
               truth_set <- read_truth_summary(datasetType, sample_stamp, verbose = TRUE)
               truthfile <- truth_set$truthfile
               if (is.null(truth_set$truthInfo)) {
                 # No truth set for this sample: leave the truth row blank rather
                 # than score the sample against a truth it was not drawn from.
                 trueSpeciesRichness <- NA
               } else {
                 truthInfo <- truth_set$truthInfo
                 truth_row <- lookup_truth_row(truthInfo, datasetlevel)
                 trueSpeciesRichness <- true_richness_for_scenario(
                   truth_row, datasetType, datasetlevel,
                   truth_stamp = truth_set$truth_stamp)
               }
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
  comp_base_folder <- paste0(sample_info$base_folder, "_comp")

  # Per-cell completeness for this dataset; the full cell count is the
  # pre-filter total, and each floor determines how many cells survive.
  # Same function and source as the sweep, so the folder tags and the number of
  # cells retained are reconstructed exactly.
  # The completeness source decides the folder tags and is known from the sample
  # alone; the per-cell completeness itself is computed only if a sweep run
  # exists for this dataset (most datasets, e.g. fewCellBlocks, are not swept).
  sweep_source_used <- if (identical(sweep_completeness_source, "chao1") && !"n_records" %in% names(df)) {
    "true"
  } else {
    sweep_completeness_source
  }
  sc_cells_scrape <- NULL

  for (floor_c in completeness_floors) {
    # Same floor -> tag mapping as the sweep (0.7 -> "c07")
    floor_tag   <- sweep_floor_tag(floor_c, sweep_source_used)
    comp_folder <- paste0(comp_base_folder, "_", floor_tag)
    # run_animal_model appended customOutputFolderSuffix ("_comp_{floor_tag}") to
    # the folder name, producing a double-tagged path: comp_c03_comp_c03.
    comp_outdir <- paste0(sim_output_root, comp_folder, "_comp_", floor_tag, "/animal_model/")

    # This dataset/floor combination may not have been run; skip quietly
    if (!dir.exists(comp_outdir)) next

    if (is.null(sc_cells_scrape)) {
      sc_cells_scrape <- sweep_cell_completeness(
        df, true_richness_for_sample(unique(df$scenario), files_full_sub[fn], verbose = FALSE),
        verbose = FALSE)
      stopifnot(identical(attr(sc_cells_scrape, "completeness_source"), sweep_source_used))
      n_cells_before <- nrow(sc_cells_scrape)
    }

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
# names(comparisonList2)  # (commented out 2026-12-23: not yet defined here, stopped batch runs)
comparisonList2 <-comparisonList[sapply(comparisonList, function(x) {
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
pdf_dir  <- "./5-SensitivityTesting/results"
if (!dir.exists(pdf_dir)) dir.create(pdf_dir, recursive = TRUE)
pdf_path <- file.path(pdf_dir, paste0("p_sensitivity_plots_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf"))

pdf(pdf_path, width = 20, height = 8)
print(p1)
print(p2)
dev.off()

message("Plots saved to: ", pdf_path)
