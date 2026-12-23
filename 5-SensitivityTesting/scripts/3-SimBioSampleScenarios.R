{
  library(knitr)
  library(rstudioapi)
  
  if (exists(".amani_wd")) {
    setwd(.amani_wd)
  } else {
    # 1. Get the directory of the currently active script
    script_dir <- dirname(rstudioapi::getActiveDocumentContext()$path)
    
    # 2. Define the parent directory using a relative path ("..")
    parent_dir <- file.path(script_dir, "../..")
    
    # 3. Set the directory for knitr (Markdown chunks) and the current R session
    knitr::opts_knit$set(root.dir = parent_dir)
    setwd(parent_dir)
  }
  
  data_folder <- "./5-SensitivityTesting/output/trueDatasets/"
  # Abundance-based samples (with n_records) go to their own folder so they never
  # mix with the 2026-06 species-level samples in output/sampleDatasets/.
  output_folder <- "./5-SensitivityTesting/output/sampleDatasets_abund/"
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(sf)
  library(purrr)
  library(ggplot2)
  library(fitdistrplus)
  library(MASS)
  library(e1071)
  source("./5-SensitivityTesting/scripts/utils/helpers.R")
  source("./5-SensitivityTesting/scripts/utils/samplingFunctions.R")
  source("./5-SensitivityTesting/scripts/utils/outputSample.R")
  
  # Base RNG seed for this script (see start_seed_section() / next_sim_seed() in
  # samplingFunctions.R). Run a section from its start_seed_section() line to
  # regenerate that section's samples exactly.
  # Replicate of the whole sample set: raise sim_replicate to draw a new,
  # independent sample of every design (re-running unchanged regenerates
  # identical samples). The truth abundances keep their own fixed seed.
  sim_replicate <- 1L
  sim_seed_base <- 7261L + 100000L * (sim_replicate - 1L)
  sim_abundance_seed <- 7261L
  
  # Detection mode for every sample_Sites() call below ("rel_abund" = abundance-
  # based detection with n_records; NULL = original species-level sampling).
  sim_abundance_col <- "rel_abund"

  # Sections this run draws. Sections 1-2 (variEndemSampling, variRichSampling)
  # were drawn on 2026-12-18 from the current truth sets: drawing them again
  # writes duplicates (same seeds, new timestamps) that AmAni.testParamsSim.R
  # would run as extra samples. Section 3 skips samples that already exist,
  # so it can be sourced again after an interruption.
  sim_bio_sections <- 3L
  # Section 3 (organism-like designs on the richness and endemism truths):
  # truth levels and replicates. Richness: "low" = 1K, "medium" = 10K,
  # "high" = 100K species; add "highest" for 1M (several GB in memory, much
  # larger samples). Endemism: the four truths of 1-SimTruthScenarios.R TRUTH 4
  # (21,578 species; mean range 5.6, 9.8, 17.1, 29.9 cells). character(0) = none.
  sim_org_rich_levels  <- c("low", "medium", "high")
  sim_org_endem_levels <- c("range6", "range10", "range17", "range30")
  sim_org_replicates   <- 1:4
}


######Import datasets######

#Import datasets 
list.files(data_folder, pattern = "\\.RData$")

#' Truth dataset files of the newest truth set
#'
#' 1-SimTruthScenarios.R writes <level>.<Endemism|Richness>.sample_<stamp>.RData
#' and gives all files of one set (per dataset type) the same timestamp. After a
#' resimulation the folder holds several sets; loading every file would let old
#' and new truths overwrite each other by name (in alphabetical order of level,
#' not by date). Only the newest set of each dataset type is returned.
#'
#' @param truth_dir Folder holding the truth .RData files.
#' @param verbose Logical. Report the sets used and the files skipped. Default TRUE.
#' @return data.frame, one row per file to load: file (full path), file_short,
#'   level, dataset_type, stamp.
list_current_truth_files <- function(truth_dir, verbose = TRUE) {
  truth_pattern <- "^([^.]+)\\.(Endemism|Richness)\\.sample_([0-9]{8}_[0-9]{6})\\.RData$"
  files_full  <- list.files(truth_dir, pattern = truth_pattern, full.names = TRUE)
  files_short <- basename(files_full)
  if (length(files_full) == 0) {
    stop("No truth datasets in ", truth_dir,
         ". Generate them first with 1-SimTruthScenarios.R.")
  }
  truth_files <- data.frame(
    file         = files_full,
    file_short   = files_short,
    level        = sub(truth_pattern, "\\1", files_short),
    dataset_type = sub(truth_pattern, "\\2", files_short),
    stamp        = sub(truth_pattern, "\\3", files_short),
    stringsAsFactors = FALSE
  )
  # Timestamps are YYYYMMDD_HHMMSS, so the character maximum is the newest
  newest_stamp <- tapply(truth_files$stamp, truth_files$dataset_type, max)
  is_current   <- truth_files$stamp == newest_stamp[truth_files$dataset_type]
  if (verbose) {
    for (dataset_type in names(newest_stamp)) {
      message("Truth set used for ", dataset_type, ": ", newest_stamp[[dataset_type]], " (",
              sum(is_current & truth_files$dataset_type == dataset_type), " datasets)")
    }
    if (any(!is_current)) {
      message("Skipped ", sum(!is_current), " dataset(s) of older truth sets: ",
              paste(sort(unique(truth_files$stamp[!is_current])), collapse = ", "))
    }
  }
  truth_files <- truth_files[is_current, , drop = FALSE]
  rownames(truth_files) <- NULL
  truth_files
}

# 1. Get the full file paths and the short file names (newest truth set only)
truth_files <- list_current_truth_files(data_folder)
files_full  <- truth_files$file
files_short <- truth_files$file_short
# Timestamp of the truth set each dataset type is sampled from. The scrape in
# AmAni.testParamsSim.R matches samples to truth sets by timestamp (newest set
# written before the sample), which relies on this section having been run
# AFTER the last run of 1-SimTruthScenarios.R and before sampling.
truth_set_stamps <- tapply(truth_files$stamp, truth_files$dataset_type, max)

# 2. Loop through each file. Only sections 1-2 use these globals; section 3
#    loads its truths one at a time (the 1M-species truth takes several GB).
for (i in seq_along(files_full)[any(c(1L, 2L) %in% sim_bio_sections)]) {
  
  # Extract the first two terms (splitting by the period '.')
  # This grabs index 1 and 2, then pastes them back together with a dot
  name_parts <- unlist(strsplit(files_short[i], "\\."))
  custom_name <- paste(name_parts[2], name_parts[1], sep = ".")
  
  # Load the truth and assign it to the Global Environment under the custom
  # name. load_truth_dataset() (utils/helpers.R) reads the single object in the
  # file and puts the geometry column back when the truth was saved without it
  # (geometry is now stored once per grid cell, not on every row).
  assign(custom_name, load_truth_dataset(files_full[i], verbose = FALSE), envir = .GlobalEnv)
  
  # Clean up messaging (optional)
  message(paste("Loaded:", custom_name))
}

###The purpose of this document is to make sampled datasets based on simulated truth datasets that vary
###in their biological properties.
###We can think of this as simulating sampling of different types of organisms.
###Some organisms have very low spatial endemism (like many birds, especially larger ones)
###Some organisms have very high spatial endemism (like hemiptera, frogs, beetles, etc)
###Same goes for richness (high richness organisms like insects, low richness organisms like mammals)

###Does the model work better for one type of organism or another?

# GBIF sample data: site-sampling weights for sample_Sites() and the empirical
# records-per-species-per-cell distribution for the latent abundances. Loaded
# here so this script no longer depends on objects left over from script 2.
{
  gbif_env <- new.env()
  load("./5-SensitivityTesting/data/rawData/animal_grid_data.RData", envir = gbif_env)
  sampleGBIF_animal_occ_data <- gbif_env$animal_grid
  rm(gbif_env)
  if (!is.null(sim_abundance_col)) {
    empirical_counts <- empirical_record_counts(sampleGBIF_animal_occ_data)
  }
}

#' Add latent abundances to each truth dataset of a scenario list
#'
#' @param scenario_dataSets List of truth datasets (one row per species x cell).
#' @param seed_offset Integer added to sim_abundance_seed; dataset i uses
#'   sim_abundance_seed + seed_offset + i.
#' @return The list, each element with the sim_abundance_col column added
#'   (unchanged if sim_abundance_col is NULL).
add_abundance_to_truths <- function(scenario_dataSets, seed_offset) {
  if (is.null(sim_abundance_col)) return(scenario_dataSets)
  lapply(seq_along(scenario_dataSets), function(i) {
    assign_latent_abundance(scenario_dataSets[[i]], empirical_counts,
                            abundance_col = sim_abundance_col,
                            seed = sim_abundance_seed + seed_offset + i)
  })
}


#2. Assessing sampling of endemism data############################

##Sampling scenarios 1: Organisms varying in their endemism level#######
if (1L %in% sim_bio_sections) {
start_seed_section(1, base = sim_seed_base)

scenario_levels <- c("Endemism.veryLow", "Endemism.low", "Endemism.medium", "Endemism.high", "Endemism.sample", "Endemism.true")
rm(animal_weighted_endemism)
scenario_dataSets <-list(Endemism.veryLow, Endemism.low, Endemism.medium, Endemism.high, Endemism.sample, Endemism.true)
scenario_dataSets <- add_abundance_to_truths(scenario_dataSets, seed_offset = 10L)
# Loop over sampling fractions and create labeled results
sampling_results <- list()
for (i in seq_along(scenario_dataSets)) {
  result <- sample_Sites(
    true_animal_occ_data=scenario_dataSets[[i]],
    prop_species = 0.8,
    prop_sites = 1, 
    n_sites = 100,
    endemicity_sites = NULL, 
    richness_sites = NULL, 
    clustering = NULL, 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = "even"
  )
  
  sampling_results[[scenario_levels[i]]] <- result
}

length(sampling_results)

####Combine results, summarize, and export
samplingLevels <- c("veryLow", "low", "medium", "high", "sample", "true")

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "variEndemSampling"
)
}  # end section 1

#3. Assessing sampling of richness data############################
if (2L %in% sim_bio_sections) {
start_seed_section(2, base = sim_seed_base)

scenario_levels <- c("Richness.veryLow", "Richness.low", "Richness.medium", "Richness.high", "Richness.highest")
scenario_dataSets <-list(Richness.veryLow, Richness.low, Richness.medium, Richness.high, Richness.highest)
scenario_dataSets <- add_abundance_to_truths(scenario_dataSets, seed_offset = 20L)
# Loop over sampling fractions and create labeled results
sampling_results <- list()
for (i in seq_along(scenario_dataSets)) {
  result <- sample_Sites(
    true_animal_occ_data=scenario_dataSets[[i]],
    prop_species = 0.8,
    prop_sites = 1, 
    n_sites = 100,
    endemicity_sites = NULL, 
    richness_sites = NULL, 
    clustering = NULL, 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = "even"
  )
  
  sampling_results[[scenario_levels[i]]] <- result
}

length(sampling_results)

####Combine results, summarize, and export
samplingLevels <- c("veryLow", "low", "medium", "high", "highest")


results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "variRichSampling"
)
}  # end section 2


#4. Organism-like designs on the richness and endemism truths############################
# The roach-, beetle- and butterfly-like samples of 2-SimBaselSampleScenarios.R
# (sections 7-9) all come from the baseline truth (43,156 species, mean range
# 17.5 cells), so they cannot show how accuracy changes with true richness or
# endemism, both predictors of error in the variRichSampling /
# variEndemSampling tests. This section draws the SAME 10 designs, 4
# replicates each (as on the baseline truth), from
#   - the richness truths of section 2 (sim_org_rich_levels; 1K-100K species),
#   - the organism endemism truths of 1-SimTruthScenarios.R TRUTH 4
#     (sim_org_endem_levels; 21,578 species, mean range 5.6-29.9 cells).
# The baseline-truth samples are kept and sit inside both ranges.
#
# Names: scenario "<Richness|Endemism>.<level>", so AmAni.testParamsSim.R and
# 5-IDParamSens.2.R score every sample against its own truth (and redraw it
# from that truth); sampling level = the organism code of script 2 (blatt /
# coleo / butter); prefix = the script 2 set (roachLike ... butterflyLike4).
# Example: Endemism.range6_blatt_roachLike2.sample_<stamp>.RData. The test name
# (prefix) still contains "Like", so sim_test_pattern already picks them up,
# and 5-IDParamSens.2.R assigns the organism group from it.
#
# Seeds: replicate r, truth level k (position in org_truth_level_order of its
# type) and design d get  7261 + 100000 * (r - 1)  plus
#   Richness: 3000 + 100 * k + d        (3101 - 3510)
#   Endemism: 3600 + 10 * (k - 1) + d   (3601 - 3700)
# inside this script's section-3 block and independent of which levels are
# drawn, so adding a level later does not change the other samples. A sample
# whose seed is already in a summary CSV of its set is skipped.
#
# NOTE: richness and endemism are not fully separated. The richness truths are
# more endemic than the baseline truth (mean range 10-11 cells, median 2,
# against 17.5 and 4); the endemism truths have half the baseline richness.
if (3L %in% sim_bio_sections) {
start_seed_section(3, base = sim_seed_base)

# All truth levels of each type in the order of sections 1-2 (and TRUTH 4 for
# the endemism levels after "true"): the position sets the latent abundance
# seed (sim_abundance_seed + offset + position), which the redraws of
# AmAni.testParamsSim.R repeat (sim_truth_levels_redraw). KEEP EQUAL.
org_truth_level_order <- list(
  Endemism = c("veryLow", "low", "medium", "high", "sample", "true",
               "range6", "range10", "range17", "range30"),
  Richness = c("veryLow", "low", "medium", "high", "highest"))
org_truth_abundance_offset <- c(Endemism = 10L, Richness = 20L)
stopifnot(all(sim_org_rich_levels %in% org_truth_level_order$Richness),
          all(sim_org_endem_levels %in% org_truth_level_order$Endemism))
# One row per truth to sample (endemism first: the smaller truths)
org_truths <- data.frame(
  dataset_type = c(rep("Endemism", length(sim_org_endem_levels)), rep("Richness", length(sim_org_rich_levels))),
  level        = c(sim_org_endem_levels, sim_org_rich_levels),
  stringsAsFactors = FALSE)
org_truths$level_idx <- mapply(function(type, level) match(level, org_truth_level_order[[type]]),
                               org_truths$dataset_type, org_truths$level)

# The 10 organism-like designs, as in 2-SimBaselSampleScenarios.R sections 7-9
# (checked against that script's summary CSVs below)
org_rich_designs <- data.frame(
  prefix            = c("roachLike", "roachLike2", "roachLike3",
                        "beetleLike", "beetleLike2", "beetleLike3",
                        "butterflyLike", "butterflyLike2", "butterflyLike3", "butterflyLike4"),
  organism          = c(rep("blatt", 3), rep("coleo", 3), rep("butter", 4)),
  prop_species      = c(0.7, 0.8, 0.6, 0.6, 0.4, 0.3, 0.8, 0.6, 0.5, 0.8),
  n_sites           = c(20, 20, 20, 1400, 1000, 2000, 2000, 30, 300, 20),
  clustering        = c("high", "high", "medium", "low", "low", "low", "low", "medium", "medium", "high"),
  sampling_evenness = c("even", "low", "low", "veryLow", "veryLow", "veryLow",
                        "veryLow", "low", "low", "even"),
  stringsAsFactors  = FALSE
)

#' Summary rows of the sets of the organism-like designs
#'
#' Reads every <prefix>.summary_<stamp>.csv of the given sets.
#'
#' @param prefixes Character. Set names (roachLike, ...).
#' @param output_folder Folder the samples are written to.
#' @param verbose Logical. Default TRUE.
#' @return data.frame: prefix, scenario, seed, prop_species, n_sites_requested,
#'   clustering_label, sampling_evenness (one row per sample).
read_org_set_summaries <- function(prefixes, output_folder, verbose = TRUE) {
  # (no trailing slash: list.files() can return nothing for "folder/" on Windows)
  summary_files <- list.files(sub("[/\\\\]+$", "", output_folder), full.names = TRUE,
                              pattern = "^[A-Za-z0-9]+\\.summary_[0-9]{8}_[0-9]{6}\\.csv$")
  summary_prefix <- sub("\\.summary_.*$", "", basename(summary_files))
  summary_files  <- summary_files[summary_prefix %in% prefixes]
  keep_cols <- c("scenario", "seed", "prop_species", "n_sites_requested",
                 "clustering_label", "sampling_evenness")
  rows <- lapply(summary_files, function(f) {
    s <- utils::read.csv(f, stringsAsFactors = FALSE)
    data.frame(prefix = sub("\\.summary_.*$", "", basename(f)), s[, keep_cols], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (verbose) message("Organism-like summaries read: ", length(summary_files), " files, ",
                       if (is.null(out)) 0 else nrow(out), " samples")
  out
}

#' Check the design table against the baseline-truth samples of script 2
#'
#' @param designs data.frame org_rich_designs.
#' @param org_summaries Output of read_org_set_summaries().
#' @param verbose Logical. Default TRUE.
#' @return TRUE, invisibly; stops on the first design that differs.
check_org_designs <- function(designs, org_summaries, verbose = TRUE) {
  for (d in seq_len(nrow(designs))) {
    base_rows <- org_summaries[org_summaries$prefix == designs$prefix[d] &
                                 org_summaries$scenario == designs$organism[d], , drop = FALSE]
    if (nrow(base_rows) == 0) {
      warning("No baseline-truth sample of ", designs$prefix[d], " to check the design against.", call. = FALSE)
      next
    }
    same <- isTRUE(all.equal(unique(base_rows$prop_species), designs$prop_species[d])) &&
      isTRUE(all.equal(unique(base_rows$n_sites_requested), designs$n_sites[d])) &&
      identical(unique(as.character(base_rows$clustering_label)), designs$clustering[d]) &&
      identical(unique(as.character(base_rows$sampling_evenness)), designs$sampling_evenness[d])
    if (!same) stop("Design ", designs$prefix[d], " differs from its baseline-truth samples (script 2).")
  }
  if (verbose) message("All ", nrow(designs), " organism-like designs match script 2.")
  invisible(TRUE)
}

#' Seed of one organism-like sample on a richness or endemism truth
#'
#' @param replicate Integer replicate number.
#' @param dataset_type "Richness" or "Endemism".
#' @param level_idx Integer position of the truth level in org_truth_level_order.
#' @param design_idx Integer row of org_rich_designs.
#' @return Integer seed (see the section header).
org_truth_seed <- function(replicate, dataset_type, level_idx, design_idx) {
  level_offset <- switch(dataset_type,
                         Richness = 3000L + 100L * as.integer(level_idx),
                         Endemism = 3600L + 10L * (as.integer(level_idx) - 1L),
                         stop("Unknown dataset type: ", dataset_type))
  as.integer(7261L + 100000L * (as.integer(replicate) - 1L) + level_offset + as.integer(design_idx))
}

#' Wait until the clock reaches a new second
#'
#' output_sample_results() stamps its files to the second; two calls in the same
#' second for one design would write the same file names.
#'
#' @param last_stamp Character. Stamp ("%Y%m%d_%H%M%S") of the previous call.
#' @return NULL, invisibly.
wait_for_new_stamp <- function(last_stamp) {
  while (identical(format(Sys.time(), "%Y%m%d_%H%M%S"), last_stamp)) Sys.sleep(0.2)
  invisible(NULL)
}

org_summaries <- read_org_set_summaries(org_rich_designs$prefix, output_folder)
check_org_designs(org_rich_designs, org_summaries)

n_planned <- nrow(org_truths) * length(sim_org_replicates) * nrow(org_rich_designs)
message("Organism-like designs on the alternative truths: ", nrow(org_truths), " truths (",
        paste(org_truths$dataset_type, org_truths$level, sep = ".", collapse = ", "), ") x ",
        length(sim_org_replicates), " replicates x ", nrow(org_rich_designs), " designs = ",
        n_planned, " samples")

n_drawn   <- 0L
n_skipped <- 0L
last_stamp <- ""
# Truth level outer: each truth is loaded (and given its latent abundances) once
for (t in seq_len(nrow(org_truths))) {
  dataset_type <- org_truths$dataset_type[t]
  level        <- org_truths$level[t]
  level_idx    <- org_truths$level_idx[t]
  scenario     <- paste0(dataset_type, ".", level)
  planned   <- expand.grid(design_idx = seq_len(nrow(org_rich_designs)),
                           replicate  = sim_org_replicates)
  planned$seed <- org_truth_seed(planned$replicate, dataset_type, level_idx, planned$design_idx)
  done_keys <- if (is.null(org_summaries)) character(0) else
    paste(org_summaries$prefix, org_summaries$scenario, org_summaries$seed)
  planned$done <- paste(org_rich_designs$prefix[planned$design_idx], scenario, planned$seed) %in% done_keys
  n_skipped <- n_skipped + sum(planned$done)
  if (all(planned$done)) {
    message(scenario, ": all ", nrow(planned), " samples already drawn - skipping this truth")
    next
  }

  # Truth of this level, from the newest truth set of its type, with the latent
  # abundances sections 1-2 give the truths of that type (same seed rule)
  truth_file <- truth_files$file[truth_files$dataset_type == dataset_type & truth_files$level == level]
  if (length(truth_file) != 1) stop("Expected one ", scenario, " truth in ", data_folder, ", found ", length(truth_file))
  truth <- load_truth_dataset(truth_file, verbose = TRUE)
  truth <- assign_latent_abundance(truth, empirical_counts, abundance_col = sim_abundance_col,
                                   seed = sim_abundance_seed + org_truth_abundance_offset[[dataset_type]] + level_idx)

  # Replicate before design: one design's files are written 9 calls apart
  for (p in which(!planned$done)) {
    design <- org_rich_designs[planned$design_idx[p], ]
    message(sprintf("Drawing %s %s, replicate %d (seed %d)", scenario, design$prefix,
                    planned$replicate[p], planned$seed[p]))
    result <- sample_Sites(
      true_animal_occ_data = truth,
      prop_species         = design$prop_species,
      prop_sites           = 1,
      n_sites              = design$n_sites,
      endemicity_sites     = NULL,
      richness_sites       = NULL,
      clustering           = design$clustering,
      animal_occ_Samples   = sampleGBIF_animal_occ_data, seed = planned$seed[p],
      abundance_col        = sim_abundance_col,
      sampling_evenness    = design$sampling_evenness
    )
    wait_for_new_stamp(last_stamp)
    results <- output_sample_results(
      sampling_results = stats::setNames(list(result), scenario),
      scenario_levels  = scenario,
      sampling_levels  = design$organism,
      true_occ_data    = truth,
      output_folder    = output_folder,
      output_prefix    = design$prefix,
      plot             = FALSE
    )
    last_stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
    n_drawn <- n_drawn + 1L
  }
  rm(truth, result, results)
  invisible(gc(verbose = FALSE))
}
message("Section 3 (organism-like designs on the richness and endemism truths) finished: ", n_drawn, " samples drawn, ", n_skipped, " already present (of ", n_planned, ")")
}  # end section 3


