# 01_runBirdGroups.R — Stage 6, ground-truth test 1: bird gamma richness
#
# Runs the AmAni gamma richness estimator (Stage 2, run_animal_model) for three
# bird groups, each on two datasets:
#   ranges : stand-in occurrences from the BirdLife/HBW range maps (one record per
#            species x 22 km cell, in GBIF backbone names). Near-complete, so the
#            number of species in this file is the group's TRUE Amazon gamma.
#   gbif   : the cleaned GBIF occurrence data used for the group's Stage 2 run.
# Groups: antbirds (Thamnophilidae), finches (Fringillidae), tyrannidae
# (Tyrannidae, plus Myiobius / Onychorhynchus / Terenotriccus as in the GBIF
# download). See 2-ModellingAnimals/data/allBirds_fromRanges/birdTaxonSubsets.R.
#
# Settings (same for all six runs unless noted):
#   - no cell filtering of either dataset (min_occurrences = 0) and no outlier
#     cutoff (disable_outlier_filter = TRUE)
#   - plant range filling ON (fill_plants = TRUE), animal filling OFF
#   - gamma estimator only: countOnly = TRUE writes the gamma report and skips the
#     range simulation, so no extinction model is (or can be) run on these
#   - fit_params = amplitude + meanlog + sdlog (as in the Stage 2 bird runs)
#   - sampling extension: ON for gbif (the report then gives the surrogate AND the
#     extended estimate), OFF for ranges (the extension corrects for incomplete
#     sampling from per-cell completeness, which is undefined for one-record-per-
#     cell range data; the surrogate estimate is the one to compare)
#   - estimateBounds = FALSE: no bootstrap of the plant extent model, so the
#     "(plant CI)" bounds are NA (set gt_estimate_bounds <- TRUE for them)
#
# Output: 6-GroundTruthTesting/output/runs/gt_<group>_<dataset>/animal_model/
#   (gamma_richnessfromSPRICH.<stamp>.txt is what 02_compareBirdGamma.R reads)
# Finished runs are skipped unless gt_rerun <- TRUE.
#
# Usage: from RStudio (source the file) or
#   Rscript 6-GroundTruthTesting/scripts/01_runBirdGroups.R

# Settings (kept if already set before this file is sourced)
if (!exists("gt_rerun"))           gt_rerun           <- FALSE  # TRUE = rerun runs that already have a gamma report
if (!exists("gt_estimate_bounds")) gt_estimate_bounds <- FALSE
if (!exists("gt_only"))            gt_only            <- NULL   # e.g. "gt_finches_ranges" to run a subset

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
})
gt_root <- gt_project_root()
gt_source_manager(gt_root)

# Write into this stage's folder instead of <root>/output (organism_dirs() reads
# output_root); restored at the end.
output_root_main <- output_root
output_root      <- file.path(gt_root, "6-GroundTruthTesting", "output", "runs")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

runs <- gt_bird_runs()
if (!is.null(gt_only)) runs <- runs[runs$organism %in% gt_only, ]

log_dir <- file.path(gt_root, "6-GroundTruthTesting", "output", "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
run_log <- file.path(log_dir, "run_log_birdGroups.txt")
log_line <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  message(line); cat(line, "\n", file = run_log, append = TRUE)
}

for (i in seq_len(nrow(runs))) {
  r <- runs[i, ]
  am_dir <- organism_dirs(r$organism)$animal_model
  done <- length(list.files(am_dir, pattern = "^gamma_richnessfromSPRICH.*\\.txt$")) > 0
  if (done && !gt_rerun) { log_line(r$organism, ": gamma report exists, skipped"); next }
  if (!file.exists(file.path(gt_root, "2-ModellingAnimals", r$data_file))) {
    log_line(r$organism, ": INPUT MISSING ", r$data_file, " (skipped)"); next
  }
  log_line(r$organism, ": start (", r$data_file, ")")
  t0 <- Sys.time()
  ok <- tryCatch({
    run_animal_model(r$organism,
                     data_file              = r$data_file,
                     clean                  = FALSE,
                     fix_taxon_names        = FALSE,
                     redo                   = FALSE,
                     min_occurrences        = 0,        # no cell filtering
                     disable_outlier_filter = TRUE,     # no outlier cutoff
                     fill_plants            = TRUE,
                     fill_animals           = FALSE,
                     useSamplingExtension   = r$dataset == "gbif",
                     gammaErrorType         = "narrow",
                     fit_params             = c("amplitude", "meanlog", "sdlog"),
                     countOnly              = TRUE,     # gamma report only
                     simulate_ranges        = FALSE,
                     skipRawEndemism        = TRUE,
                     estimateBounds         = gt_estimate_bounds)
    TRUE
  }, error = function(e) { log_line(r$organism, ": ERROR ", conditionMessage(e)); FALSE })
  if (ok) log_line(r$organism, ": done in ",
                   round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  setwd(gt_root)
}

output_root <- output_root_main
log_line("01_runBirdGroups.R finished")
