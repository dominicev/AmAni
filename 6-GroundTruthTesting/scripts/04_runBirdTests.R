# 04_runBirdTests.R — Stage 6, ground-truth test 2: run the GBIF filtering / sampling tests
#
# Runs every row of 6-GroundTruthTesting/output/bird_test_design.csv (written by
# 03_buildBirdTestInputs.R) through run_animal_model(). The input files already
# hold exactly the selected records, so the model's own filters are OFF:
#   min_occurrences = 0 (no cell filtering), disable_outlier_filter = TRUE
# Settings per row:
#   - fill_plants and fit_params from the design row; fill_animals = FALSE
#   - useSamplingExtension = TRUE only when all three log-normal parameters are
#     fitted (the extension model needs amplitude + meanlog + sdlog); the
#     fit-parameter variants report the surrogate only
#   - countOnly = TRUE: gamma estimator only, no range simulation, no extinction model
#   - estimateBounds = FALSE
#
# Parallel: with gt_workers > 1 this script starts gt_workers Rscript worker
# processes (each runs every gt_workers-th row, own log
# output/logs/run_log_birdTests_w<k>.txt) and waits for them. Separate processes, not
# forks, because run_animal_model() works through global state and setwd().
#
# Output: 6-GroundTruthTesting/output/tests/<test_id>/animal_model/
# Finished tests are skipped unless gt_rerun <- TRUE.
#
# Usage: from RStudio (source the file) or
#   Rscript 6-GroundTruthTesting/scripts/04_runBirdTests.R [--workers=N]

# Settings (kept if already set before this file is sourced)
if (!exists("gt_rerun"))           gt_rerun           <- FALSE
if (!exists("gt_estimate_bounds")) gt_estimate_bounds <- FALSE
if (!exists("gt_families"))        gt_families        <- NULL  # e.g. c("completeness", "band"); NULL = all
if (!exists("gt_only_tests"))      gt_only_tests      <- NULL  # vector of test_id; NULL = all
if (!exists("gt_workers"))         gt_workers         <- 1L    # parallel worker processes

# Command-line overrides: --workers=N (launcher) and --worker=k (one worker)
gt_args   <- commandArgs(trailingOnly = TRUE)
arg_value <- function(key) {
  a <- grep(paste0("^--", key, "="), gt_args, value = TRUE)
  if (length(a)) as.integer(sub("^[^=]*=", "", a[1])) else NA_integer_
}
if (!is.na(arg_value("workers"))) gt_workers <- arg_value("workers")
gt_worker_id <- arg_value("worker")              # NA = launcher / single process

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  gt_this_script <<- file.path(here, "04_runBirdTests.R")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
})
gt_root  <- gt_project_root()
gt_out   <- file.path(gt_root, "6-GroundTruthTesting", "output")
gt_logs  <- file.path(gt_out, "logs")
dir.create(gt_logs, recursive = TRUE, showWarnings = FALSE)
design_file <- file.path(gt_out, "bird_test_design.csv")
if (!file.exists(design_file)) stop("Run 03_buildBirdTestInputs.R first: ", design_file, " not found.")
design <- read.csv(design_file, stringsAsFactors = FALSE)
if (!is.null(gt_families))   design <- design[design$family %in% gt_families, ]
if (!is.null(gt_only_tests)) design <- design[design$test_id %in% gt_only_tests, ]

# ── Launcher: start the workers and wait for them ───────────────────────────────
if (is.na(gt_worker_id) && gt_workers > 1) {
  rscript <- file.path(R.home("bin"), "Rscript")
  done_files <- file.path(gt_out, sprintf("run_birdTests_w%d.done", seq_len(gt_workers)))
  invisible(file.remove(done_files[file.exists(done_files)]))
  message("Starting ", gt_workers, " workers for ", nrow(design), " tests ...")
  for (k in seq_len(gt_workers)) {
    system2(rscript, c(shQuote(gt_this_script), paste0("--worker=", k), paste0("--workers=", gt_workers)),
            stdout = file.path(gt_logs, sprintf("run_birdTests_w%d.console.txt", k)),
            stderr = file.path(gt_logs, sprintf("run_birdTests_w%d.console.txt", k)), wait = FALSE)
  }
  while (!all(file.exists(done_files))) Sys.sleep(20)
  message("All ", gt_workers, " workers finished (logs: output/logs/run_log_birdTests_w*.txt)")
} else {

# ── Worker (or single process): run its share of the rows ───────────────────────
rows <- seq_len(nrow(design))
if (!is.na(gt_worker_id)) {
  rows <- rows[(rows - 1) %% gt_workers == gt_worker_id - 1]
  # The launcher waits for this marker; write it however the worker ends
  gt_done_marker <- file.path(gt_out, sprintf("run_birdTests_w%d.done", gt_worker_id))
  reg.finalizer(globalenv(), function(e) file.create(gt_done_marker), onexit = TRUE)
}

gt_source_manager(gt_root)
output_root_main <- output_root
output_root      <- file.path(gt_out, "tests")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

run_log <- file.path(gt_logs, if (is.na(gt_worker_id)) "run_log_birdTests.txt" else
  sprintf("run_log_birdTests_w%d.txt", gt_worker_id))
log_line <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  message(line); cat(line, "\n", file = run_log, append = TRUE)
}
log_line("04_runBirdTests.R: ", length(rows), " of ", nrow(design), " tests",
         if (!is.na(gt_worker_id)) sprintf(" (worker %d of %d)", gt_worker_id, gt_workers) else "")

for (j in seq_along(rows)) {
  i <- rows[j]
  d <- design[i, ]
  tag <- sprintf("[%d/%d] %s", j, length(rows), d$test_id)
  am_dir <- organism_dirs(d$test_id)$animal_model
  if (length(list.files(am_dir, pattern = "^gamma_richnessfromSPRICH.*\\.txt$")) > 0 && !gt_rerun) {
    log_line(tag, ": gamma report exists, skipped"); next
  }
  if (!file.exists(file.path(gt_root, "2-ModellingAnimals", d$data_file))) {
    log_line(tag, ": INPUT MISSING ", d$data_file, " (skipped)"); next
  }
  fit <- trimws(strsplit(d$fit_params, ",")[[1]])
  use_ext <- setequal(fit, c("amplitude", "meanlog", "sdlog"))
  log_line(sprintf("%s: start (%d cells, %d species, fit %s)", tag, d$n_cells, d$n_species, d$fit_params))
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
                     useSamplingExtension   = use_ext,
                     gammaErrorType         = "narrow",
                     fit_params             = fit,
                     countOnly              = TRUE,
                     simulate_ranges        = FALSE,
                     skipRawEndemism        = TRUE,
                     estimateBounds         = gt_estimate_bounds)
    TRUE
  }, error = function(e) { log_line(tag, ": ERROR ", conditionMessage(e)); FALSE })
  if (ok) log_line(sprintf("%s: done in %.1f min", tag, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  setwd(gt_root)
}

output_root <- output_root_main
log_line("04_runBirdTests.R finished")
if (!is.na(gt_worker_id)) file.create(gt_done_marker)
}
