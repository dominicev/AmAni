# 00_runAll.R — Stage 6: run every ground-truth step in order
#
#   01_runBirdGroups.R      range maps vs GBIF, no filtering (6 runs)
#   02_compareBirdGamma.R   -> output/bird_gamma_comparison.csv / .pdf
#   03_buildBirdTestInputs.R  GBIF filtering / sampling test inputs + design table
#   04_runBirdTests.R       runs every test in the design table (gt_workers
#                           parallel worker processes)
#   05_compareBirdTests.R   -> output/bird_test_results.csv / .pdf
#   06_analyseBirdTestAccuracy.R  accuracy vs dataset characteristics -> output/accuracy/
#   07_plotSamplingEffects.R   accuracy by organism and sampling (as step 5's
#                              8-PlotSignificantEffects.R)
#   08_plotParameterEffects.R  bird-only tests, then accuracy by run setting
#                              (as step 5's 9-PlotParameterEffects.R)
#   09_plotSpeciesRecovery.R   predicted total and 95% PI per run, by organism
#                              (as step 5's total_expected_species_recovery)
#   10_plotRangeSizeAccuracy.R reconstructed vs true range sizes, by fit setting
#                              (as step 5's rangeSize_accuracy_byFauna)
#
# Each step skips work that is already done (finished runs), so this can be
# re-run after an interruption. Settings live at the top of each script.
#
# Usage: from RStudio (source the file) or
#   Rscript 6-GroundTruthTesting/scripts/00_runAll.R

if (!exists("gt_workers")) gt_workers <- 1L   # parallel workers for 04 (e.g. 16 on the Ubuntu workstation)

gt_scripts_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
})

for (s in c("01_runBirdGroups.R", "02_compareBirdGamma.R", "03_buildBirdTestInputs.R",
            "04_runBirdTests.R", "05_compareBirdTests.R", "06_analyseBirdTestAccuracy.R",
            "07_plotSamplingEffects.R", "08_plotParameterEffects.R", "09_plotSpeciesRecovery.R",
            "10_plotRangeSizeAccuracy.R")) {
  message("\n######## ", s, " ########")
  # Each step finds utils/ from --file= or the RStudio editor, which both point
  # at this folder when 00_runAll.R is the script being run.
  setwd(dirname(dirname(gt_scripts_dir)))
  source(file.path(gt_scripts_dir, s), echo = FALSE)
}
