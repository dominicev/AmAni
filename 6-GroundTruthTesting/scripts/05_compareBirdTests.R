# 05_compareBirdTests.R — Stage 6, ground-truth test 2: evaluate the GBIF tests
#
# Joins the design table (03_buildBirdTestInputs.R) with the gamma report of each
# test (04_runBirdTests.R) and compares the estimates with the range-map truth.
#
# Per test:
#   observed_ratio   species in the input / truth
#   surrogate_ratio  plant-surrogate gamma (before the observed-richness floor) / truth
#   total_ratio      surrogate + sampling extension / truth
#   *_error          ratio - 1
#
# Output (6-GroundTruthTesting/output/):
#   bird_test_results.csv   one row per test (design columns + estimates)
#   bird_test_results.pdf   one page per test family (and the fit variants); y = estimate / truth (log
#                           scale, 1 = correct), grey = observed / truth
#
# Usage: from RStudio (source the file) or
#   Rscript 6-GroundTruthTesting/scripts/05_compareBirdTests.R

suppressMessages({
  library(data.table)
  library(ggplot2)
})

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
})
gt_root <- gt_project_root()
out_dir <- file.path(gt_root, "6-GroundTruthTesting", "output")
design  <- fread(file.path(out_dir, "bird_test_design.csv"))
for (col in c("completeness_floor", "band_cap", "block", "rank_from", "quarter", "clustering", "rep",
              "n_sites_design", "source_input"))
  if (!col %in% names(design)) design[, (col) := NA]

reports <- rbindlist(lapply(design$test_id, function(id)
  as.data.table(gt_read_gamma_report(file.path(out_dir, "tests", id, "animal_model")))))
res <- cbind(design, reports)
res[, `:=`(observed_ratio  = n_species / truth_species,
           surrogate_ratio = surrogate_estimate / truth_species,
           total_ratio     = total_estimate / truth_species)]
res[, `:=`(surrogate_error = surrogate_ratio - 1, total_error = total_ratio - 1)]
fwrite(res, file.path(out_dir, "bird_test_results.csv"))
message(res[!is.na(report), .N], " of ", nrow(res), " tests have a gamma report")

# ── Figures: one page per test family, baseline fit (all three parameters) ──────
long <- rbind(
  res[, .(test_id, what = "observed",  ratio = observed_ratio)],
  res[, .(test_id, what = "surrogate", ratio = surrogate_ratio)],
  res[, .(test_id, what = "surrogate + extension", ratio = total_ratio)]
)
long <- merge(long, res, by = "test_id")
long[, what := factor(what, levels = c("observed", "surrogate", "surrogate + extension"))]
long[, fill := ifelse(fill_plants, "plant filling on", "plant filling off")]
long <- long[!is.na(ratio) & ratio > 0]
base_fit <- long[fit_params == "amplitude, meanlog, sdlog"]

base_theme <- theme_bw() + theme(legend.position = "bottom")
ratio_y <- list(geom_hline(yintercept = 1, linetype = "dashed"),
                scale_y_log10(), labs(y = "estimate / truth (log scale)"))
cols <- c(observed = "grey55", surrogate = "#1b9e77", "surrogate + extension" = "#d95f02")
pts  <- geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.6), alpha = 0.7)
pages <- list()

# x of each family: what was varied
x_of <- list(
  richness       = list(x = quote(factor(group)), lab = "data set (truth = range-map species of the group)"),
  truth_endemism = list(x = quote(factor(quarter, levels = c("Q1", "Q2", "Q3", "Q4"))),
                        lab = "species set (pooled groups; Q1 = smallest Amazon ranges)"),
  cells          = list(x = quote(factor(n_sites_design)), lab = "cells sampled (medium / high clustering)"),
  completeness   = list(x = quote(factor(completeness_floor)), lab = "Chao1 completeness floor (cells kept >= floor)"),
  band           = list(x = quote(factor(band_cap)), lab = "max. cell completeness kept (min. 0.15)"),
  endemism_blocks = list(x = quote(factor(block)), lab = "30-cell block by weighted endemism (1 = most endemic)"),
  clustering     = list(x = quote(factor(clustering, levels = c("random", "low", "medium", "high"))),
                        lab = "spatial clustering of the 30 sampled cells"))
for (fam in intersect(names(x_of), unique(base_fit$family))) {
  d <- base_fit[family == fam]
  d[, x := eval(x_of[[fam]]$x, d)]
  pages[[fam]] <- ggplot(d, aes(x, ratio, colour = what, shape = fill)) + ratio_y + pts +
    facet_wrap(~ group, scales = "free_x") + scale_colour_manual(values = cols) +
    labs(x = x_of[[fam]]$lab, colour = NULL, shape = NULL,
         title = paste0(fam, " (", unique(d$set), " set): estimate / truth")) + base_theme
}
# Fit-parameter variants: surrogate only (the extension needs all three)
if (nrow(long[what == "surrogate"])) {
  d <- long[what == "surrogate" & family %in% c("richness", "truth_endemism", "cells")]
  pages$fit_params <- ggplot(d, aes(fit_params, ratio, colour = family, shape = fill)) + ratio_y + pts +
    labs(x = "log-normal parameters fitted", colour = NULL, shape = NULL,
         title = "Fit-parameter variants: surrogate estimate / truth") + base_theme +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
}
if (length(pages)) {
  pdf(file.path(out_dir, "bird_test_results.pdf"), width = 10, height = 5)
  for (p in pages) print(p)
  invisible(dev.off())
}
message("Wrote ", file.path(out_dir, "bird_test_results.csv"), " and .pdf")
