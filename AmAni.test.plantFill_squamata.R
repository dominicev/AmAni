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
#   cd ~/Desktop/AmAni && nohup setsid Rscript AmAni.test.plantFill_squamata.R \
#     > ~/AmAni_runs/plantFill_squamata.log 2>&1 < /dev/null &

setwd("~/Desktop/AmAni")
TEST_ROOT <- file.path(normalizePath("~/Desktop/AmAni"), "output_plantFillTest")

.load_manager <- function() {
  # AmAni.manager.R gets project_root from RStudio; substitute a fixed path.
  src <- readLines("AmAni.manager.R")
  old <- "project_root <- dirname(rstudioapi::getSourceEditorContext()$path)"
  hit <- trimws(src) == old
  stopifnot(sum(hit) == 1)
  src[hit] <- 'project_root <- normalizePath("~/Desktop/AmAni")'
  eval(parse(text = src), envir = .GlobalEnv)
}
.fresh <- function(variant) {
  keep <- c("TEST_ROOT", ".load_manager", ".fresh", ".step", "results", "variant", "fp", "r")
  rm(list = setdiff(ls(envir = .GlobalEnv, all.names = TRUE), keep), envir = .GlobalEnv)
  gc(full = TRUE); setwd("~/Desktop/AmAni"); .load_manager()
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
