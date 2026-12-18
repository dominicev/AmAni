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
#   bird_test_results.pdf   one page per test family; y = estimate / truth (log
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
for (col in c("min_completeness", "band_cap", "block", "rank_from", "quarter", "clustering", "rep"))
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

# ── Figures ─────────────────────────────────────────────────────────────────────
long <- rbind(
  res[, .(test_id, family, group, fill_plants, what = "observed",  ratio = observed_ratio)],
  res[, .(test_id, family, group, fill_plants, what = "surrogate", ratio = surrogate_ratio)],
  res[, .(test_id, family, group, fill_plants, what = "surrogate + extension", ratio = total_ratio)]
)
long <- merge(long, res[, .(test_id, min_completeness, band_cap, block, rank_from, quarter, clustering, rep)],
              by = "test_id")
long[, what := factor(what, levels = c("observed", "surrogate", "surrogate + extension"))]
long[, fill := ifelse(fill_plants, "plant filling on", "plant filling off")]
long <- long[!is.na(ratio) & ratio > 0]

base_theme <- theme_bw() + theme(legend.position = "bottom")
ratio_y <- list(geom_hline(yintercept = 1, linetype = "dashed"),
                scale_y_log10(), labs(y = "estimate / truth (log scale)"))
cols <- c(observed = "grey55", surrogate = "#1b9e77", "surrogate + extension" = "#d95f02")
pages <- list()

if (nrow(long[family %in% c("baseline", "completeness")])) {
  d <- long[family %in% c("baseline", "completeness")]
  d[, x := fifelse(family == "baseline", 0, min_completeness)]
  pages$completeness <- ggplot(d, aes(x, ratio, colour = what, linetype = fill)) +
    ratio_y + geom_line() + geom_point() + facet_wrap(~ group) +
    scale_colour_manual(values = cols) +
    labs(x = "min. cell completeness (0 = no filter)", colour = NULL, linetype = NULL,
         title = "Completeness filter (Track A; cells >= 20 records and >= 6 species, finches >= 5 and >= 3)") + base_theme
}
if (nrow(long[family == "band"])) {
  pages$band <- ggplot(long[family == "band"], aes(band_cap, ratio, colour = what, linetype = fill)) +
    ratio_y + geom_line() + geom_point() + facet_wrap(~ group) +
    scale_colour_manual(values = cols) +
    labs(x = "max. cell completeness kept (min. fixed)", colour = NULL, linetype = NULL,
         title = "Band filter: no well-sampled and no extremely under-sampled cells") + base_theme
}
if (nrow(long[family == "endemism"])) {
  pages$endemism <- ggplot(long[family == "endemism"], aes(rank_from, ratio, colour = what)) +
    ratio_y + geom_line() + geom_point() + facet_wrap(~ group, scales = "free_x") +
    scale_colour_manual(values = cols) +
    labs(x = "first endemism rank of the 30-cell block (1 = most endemic)", colour = NULL,
         title = "30-cell blocks by weighted endemism (range data), top to median") + base_theme
}
if (nrow(long[family == "species"])) {
  pages$species <- ggplot(long[family == "species"],
                          aes(factor(quarter, levels = c("Q1", "Q2", "Q3", "Q4", "all")), ratio, colour = what)) +
    ratio_y + geom_point(size = 3, position = position_dodge(width = 0.4)) +
    scale_colour_manual(values = cols) +
    labs(x = "species set (Q1 = smallest Amazon ranges)", colour = NULL,
         title = "Species sampled by range size (three groups pooled)") + base_theme
}
if (nrow(long[family == "clustering"])) {
  d <- long[family == "clustering"]
  d[, clustering := factor(clustering, levels = c("random", "low", "medium", "high"))]
  pages$clustering <- ggplot(d, aes(clustering, ratio, colour = what)) +
    ratio_y + geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.6), alpha = 0.7) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4, position = position_dodge(width = 0.6)) +
    facet_wrap(~ group) + scale_colour_manual(values = cols) +
    labs(x = "spatial clustering of the 30 sampled cells", colour = NULL,
         title = "30 cells sampled with step-5 clustering (bar = median of replicates)") + base_theme
}

if (length(pages)) {
  pdf(file.path(out_dir, "bird_test_results.pdf"), width = 10, height = 5)
  for (p in pages) print(p)
  invisible(dev.off())
}
message("Wrote ", file.path(out_dir, "bird_test_results.csv"), " and .pdf")
