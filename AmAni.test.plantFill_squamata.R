# AmAni.test.plantFill_squamata.R — single-use test (2026-11-25)
#
# Effect of plant range filling (fill_plants) on extinction estimates.
# Runs the squamata animal model twice with the parameters from AmAni.run.R,
# changing ONLY fill_plants (TRUE vs FALSE), then runs the extinction model on
# each. Outputs go to a separate tree so the main output/squamata is untouched:
#
#   output_plantFillTest/fillON/squamata/{animal_model,extinction_model}
#   output_plantFillTest/fillOFF/squamata/{animal_model,extinction_model}
#
# The organism name stays "squamata" so nothing name-dependent differs from
# the original run; only output_root is redirected.
#
# Run on Ubuntu (no RStudio):
#   cd <project folder> && nohup setsid Rscript AmAni.test.plantFill_squamata.R \
#     > ~/AmAni_runs/plantFill_squamata.log 2>&1 < /dev/null &

find_amani_root <- function() {
  # Looks for the folder holding AmAni.manager.R, going up from: this script
  # (Rscript), the open script (RStudio), then the working directory.
  starts <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    starts <- c(starts, tryCatch(rstudioapi::getSourceEditorContext()$path,
                                 error = function(e) NULL))
  }
  starts <- starts[nzchar(starts)]
  for (d in c(dirname(normalizePath(starts, mustWork = FALSE)), getwd())) {
    while (!file.exists(file.path(d, "AmAni.manager.R")) && dirname(d) != d) d <- dirname(d)
    if (file.exists(file.path(d, "AmAni.manager.R"))) return(normalizePath(d, winslash = "/"))
  }
  stop("AmAni project folder not found: open this script from the project, or setwd() to it.")
}
AMANI_ROOT <- find_amani_root()
setwd(AMANI_ROOT)
TEST_ROOT <- file.path(AMANI_ROOT, "output_plantFillTest")

.load_manager <- function() {
  # AmAni.manager.R gets project_root from RStudio; substitute the folder found above.
  src <- readLines("AmAni.manager.R")
  old <- "project_root <- dirname(rstudioapi::getSourceEditorContext()$path)"
  hit <- trimws(src) == old
  stopifnot(sum(hit) == 1)
  src[hit] <- 'project_root <- AMANI_ROOT'
  eval(parse(text = src), envir = .GlobalEnv)
}
.fresh <- function(variant) {
  keep <- c("AMANI_ROOT", "TEST_ROOT", ".load_manager", ".fresh", ".step", "results", "variant", "fp", "r")
  rm(list = setdiff(ls(envir = .GlobalEnv, all.names = TRUE), keep), envir = .GlobalEnv)
  gc(full = TRUE); setwd(AMANI_ROOT); .load_manager()
  assign("coresNow", 55, envir = .GlobalEnv)
  # Redirect all organism output to the test tree for this variant
  assign("output_root", file.path(TEST_ROOT, variant), envir = .GlobalEnv)
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  message("output_root -> ", output_root)
}
.step <- function(label, expr) {
  cat(sprintf("\n=== START %s  %s ===\n", label, format(Sys.time())))
  res <- tryCatch({ force(expr); "OK" }, error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(sprintf("=== END %s  %s  %s ===\n", label, format(Sys.time()), res))
  res
}

results <- list()
for (variant in c("fillON", "fillOFF")) {
  fp <- variant == "fillON"

  .fresh(variant)
  r <- .step(paste("animal squamata", variant), {
    # --- squamata block copied from AmAni.run.R; only fill_plants varies ---
    run_animal_model("squamata", clean = FALSE, redo = FALSE,
                     animalFilterType = "extraStrict",
                     completenessMethod ="Chao1",
                     min_completeness = 0.85,
                     min_occurrences = 100,

                     fill_plants = fp,
                     useSamplingExtension=TRUE,
                     gammaErrorType = "narrow",
                     fill_animals = FALSE,
                     fix_taxon_names = FALSE,
                     simulate_ranges = "SkipUpper",
                     fit_params = c("amplitude", "meanlog","sdlog" ),
                     data_file = "data/squamates/0063428-260226173443078_cleaned_taxaFixed.csv")
  })
  results[[paste0("animal_", variant)]] <- r

  if (r == "OK") {
    .fresh(variant)
    results[[paste0("ext_", variant)]] <- .step(paste("ext squamata", variant),
                                                run_extinction_model("squamata"))
  }
}

print(unlist(results))
cat("\n=== ALL DONE ===\n")
