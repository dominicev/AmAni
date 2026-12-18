# 04_runBirdTests.R — Stage 6, ground-truth test 2: run the GBIF filtering / sampling tests
#
# Runs every row of 6-GroundTruthTesting/output/bird_test_design.csv (written by
# 03_buildBirdTestInputs.R) through run_animal_model(). The input files already
# hold exactly the selected records, so the model's own filters are OFF:
#   min_occurrences = 0 (no cell filtering), disable_outlier_filter = TRUE
# Other settings, the same for every test:
#   - fill_plants from the design row (TRUE/FALSE for baseline, completeness and
#     band tests; TRUE otherwise); fill_animals = FALSE
#   - countOnly = TRUE: gamma estimator only, no range simulation, no extinction model
#   - useSamplingExtension = TRUE: the report gives the surrogate AND the extended
#     estimate (05_compareBirdTests.R evaluates both)
#   - fit_params = amplitude + meanlog + sdlog; estimateBounds = FALSE
#
# Output: 6-GroundTruthTesting/output/tests/<test_id>/animal_model/
# Finished tests are skipped unless gt_rerun <- TRUE.
#
# Usage: from RStudio (source the file) or
#   Rscript 6-GroundTruthTesting/scripts/04_runBirdTests.R

# Settings (kept if already set before this file is sourced)
if (!exists("gt_rerun"))           gt_rerun           <- FALSE
if (!exists("gt_estimate_bounds")) gt_estimate_bounds <- FALSE
if (!exists("gt_families"))        gt_families        <- NULL  # e.g. c("completeness", "band"); NULL = all
if (!exists("gt_only_tests"))      gt_only_tests      <- NULL  # vector of test_id; NULL = all

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
})
gt_root <- gt_project_root()
design_file <- file.path(gt_root, "6-GroundTruthTesting", "output", "bird_test_design.csv")
if (!file.exists(design_file)) stop("Run 03_buildBirdTestInputs.R first: ", design_file, " not found.")
design <- read.csv(design_file, stringsAsFactors = FALSE)
if (!is.null(gt_families))   design <- design[design$family %in% gt_families, ]
if (!is.null(gt_only_tests)) design <- design[design$test_id %in% gt_only_tests, ]

gt_source_manager(gt_root)
output_root_main <- output_root
output_root      <- file.path(gt_root, "6-GroundTruthTesting", "output", "tests")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

run_log <- file.path(gt_root, "6-GroundTruthTesting", "output", "run_log_birdTests.txt")
log_line <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  message(line); cat(line, "\n", file = run_log, append = TRUE)
}
log_line("04_runBirdTests.R: ", nrow(design), " tests")

for (i in seq_len(nrow(design))) {
  d <- design[i, ]
  am_dir <- organism_dirs(d$test_id)$animal_model
  if (length(list.files(am_dir, pattern = "^gamma_richnessfromSPRICH.*\\.txt$")) > 0 && !gt_rerun) {
    log_line(sprintf("[%d/%d] %s: gamma report exists, skipped", i, nrow(design), d$test_id)); next
  }
  if (!file.exists(file.path(gt_root, "2-ModellingAnimals", d$data_file))) {
    log_line(sprintf("[%d/%d] %s: INPUT MISSING %s (skipped)", i, nrow(design), d$test_id, d$data_file)); next
  }
  log_line(sprintf("[%d/%d] %s: start (%d cells, %d species)", i, nrow(design), d$test_id, d$n_cells, d$n_species))
  t0 <- Sys.time()
  ok <- tryCatch({
    run_animal_model(d$test_id,
                     data_file              = d$data_file,
                     clean                  = FALSE,
                     fix_taxon_names        = FALSE,
                     redo                   = FALSE,
                     min_occurrences        = 0,
                     disable_outlier_filter = TRUE,
                     fill_plants            = as.logical(d$fill_plants),
                     fill_animals           = FALSE,
                     useSamplingExtension   = TRUE,
                     gammaErrorType         = "narrow",
                     fit_params             = c("amplitude", "meanlog", "sdlog"),
                     countOnly              = TRUE,
                     simulate_ranges        = FALSE,
                     skipRawEndemism        = TRUE,
                     estimateBounds         = gt_estimate_bounds)
    TRUE
  }, error = function(e) { log_line(sprintf("[%d/%d] %s: ERROR %s", i, nrow(design), d$test_id, conditionMessage(e))); FALSE })
  if (ok) log_line(sprintf("[%d/%d] %s: done in %.1f min", i, nrow(design), d$test_id,
                           as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  setwd(gt_root)
}

output_root <- output_root_main
log_line("04_runBirdTests.R finished")
