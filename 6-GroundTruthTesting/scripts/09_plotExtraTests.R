# 09_plotExtraTests.R — Stage 6: bird-only tests (no simulation counterpart)
#
# The EXTRA set of 03_buildBirdTestInputs.R, in the panel style of the step 5
# figures (utils/gt_plot_helpers.R), one row of four panels:
#   Completeness Band        cells with 0.15 <= Chao1 completeness < cap (x = cap)
#   Endemism Blocks          30-cell blocks ranked by range-data weighted
#                            endemism (1 = most endemic, 6 = around the median)
#   Clustering of 30 Cells   random / low / medium / high (design level)
#   Spacing of 30 Cells      measured spacing ratio of the same samples
# Both fill_plants levels on the same inputs (gt_pair_samples()); all three fit
# parameters.
#
# Four versions, as 07: surrogate and surrogate + extension, absolute and
# signed proportional error.
#
# Output (6-GroundTruthTesting/output/accuracy/):
#   bird_extra_tests_<dv>.png / .pdf / .svg
#   bird_extra_tests_stats.csv
#
# Usage: after 06_analyseBirdTestAccuracy.R
#   Rscript 6-GroundTruthTesting/scripts/09_plotExtraTests.R

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
  source(file.path(here, "utils", "gt_plot_helpers.R"), local = globalenv())
})
gt_root <- gt_project_root()
acc_dir <- file.path(gt_root, "6-GroundTruthTesting", "output", "accuracy")

d <- fread(file.path(acc_dir, "bird_accuracy_data.csv"), na.strings = c("", "NA"))
d <- d[!is.na(report) & set == "extra" & fit_params == "amplitude, meanlog, sdlog"]
message("Extra-set rows: ", nrow(d))

message("Pairing fill_plants levels per panel:")
pd <- list(
  band  = gt_pair_samples(copy(d[family == "band"])[, x := band_cap]),
  endem = gt_pair_samples(copy(d[family == "endemism_blocks"])[, x := factor(block)]),
  clust = gt_pair_samples(copy(d[family == "clustering"])[, x := factor(clustering,
                                                                        levels = c("random", "low", "medium", "high"),
                                                                        labels = c("Random", "Low", "Medium", "High"))]),
  space = gt_pair_samples(copy(d[family == "clustering"])[, x := spacing_ratio]))
specs <- list(
  band  = list(dd = pd$band, type = "num", title = "Completeness\nBand", xlab = "Upper Chao1 completeness (lower = 0.15)"),
  endem = list(dd = pd$endem, type = "cat", title = "Endemism\nBlocks (30 cells)",
               xlab = "Block (1 = most endemic, 6 = median)"),
  clust = list(dd = pd$clust, type = "cat", title = "Clustering of\n30 Cells", xlab = "Clustering design"),
  space = list(dd = pd$space, type = "num", title = "Spacing of\n30 Cells", xlab = "Cell spacing / random (1 = random)",
               x_ref = 1))

#' Draw and save one DV version of the figure
#' @param dv_name Name in gt_dv_versions.
#' @return data.table of panel statistics.
plot_extra_tests <- function(dv_name) {
  dv <- gt_dv_versions[[dv_name]]
  message("== ", dv_name, " ==")
  y_all <- unlist(lapply(specs, function(s) s$dd[[dv$col]]))
  if (!length(y_all[is.finite(y_all)])) { message("  no data, skipped"); return(NULL) }
  ctx <- list(dv = dv_name, y_col = dv$col, sign_col = dv$sign_col,
              y_lim = gt_y_limits(y_all, dv$signed), signed = dv$signed)
  panels <- lapply(setNames(names(specs), names(specs)), function(k) gt_make_panel(specs[[k]], k, ctx))
  lay <- gt_layout_rows(lapply(panels, function(pn) ggplotGrob(pn$plot)),
                        "Bird-only tests (no simulation counterpart)", dv$ylab)
  leg <- gt_legend_grob(11)
  leg$layout$clip <- "off"
  fig <- arrangeGrob(lay$fig, arrangeGrob(leg, textGrob("GBIF birds; truth = range maps. Both fill_plants levels on the same inputs.",
                                                        gp = gpar(fontsize = 10, col = "grey30")), nrow = 1),
                     ncol = 1, heights = unit.c(unit(1, "null"), unit(1.1, "in")))
  gt_save_figure(fig, file.path(acc_dir, paste0("bird_extra_tests_", dv_name)), lay$w, lay$h + 1.1)
  rbindlist(lapply(panels, `[[`, "stats"))
}

stats <- rbindlist(lapply(names(gt_dv_versions), plot_extra_tests))
fwrite(stats, file.path(acc_dir, "bird_extra_tests_stats.csv"))
print(stats[, .(dv, panel, n, eta2 = round(eta2, 3), p_value = signif(p_value, 2))])
