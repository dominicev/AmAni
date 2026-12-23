# 08_plotParameterEffects.R — Stage 6: bird accuracy by AmAni run setting
#
# Bird ground-truth counterpart of 5-SensitivityTesting/scripts/9-PlotParameterEffects.R:
# same panels, layout and style (utils/gt_plot_helpers.R).
#
# Panels (2 x 4):
#   Row 1, AmAni run settings
#     Plant Range Filling   fill_plants FALSE / TRUE on the same inputs (every
#                           main-set baseline sample). Animal range filling is
#                           not tested on the birds, so the sim's four filling
#                           combinations reduce to two.
#     Model Fitting Parameters  the four fit_params variants on the same inputs
#                           (richness, truth_endemism and cells tests)
#     Filtering by Animal Completeness  Chao1 floor 0.3 / 0.5 / 0.7 / 0.9
#                           (completeness tests; both fill_plants levels, the
#                           sim sweep used FALSE only)
#     Number of Animal Cells Filtered  cells the floor removed (log)
#   Row 2, fitted range-size distribution (baseline settings, both fill_plants)
#     Animal Range-size Mean Fitted (or the plant value used: not estimable),
#     Shift in Range-size Mean (animal - plant meanlog; dashed line at 0),
#     Ratio of Range-size S.D. (animal / plant sdlog; dashed line at 1),
#     legend and caption.
# Every panel holds the other settings at their baseline (all three fit
# parameters, no completeness floor), as balance_focal() in the step 5 script.
#
# Two versions, on the SURROGATE error as step 5 (the fit-parameter variants
# have no sampling extension, which needs all three parameters):
#   surr_abs_prop_error, surr_signed_prop_error
#
# Output (6-GroundTruthTesting/output/accuracy/):
#   bird_parameter_effects_<dv>.png / .pdf / .svg
#   bird_parameter_effects_stats.csv
#
# Usage: after 06_analyseBirdTestAccuracy.R
#   Rscript 6-GroundTruthTesting/scripts/08_plotParameterEffects.R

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
d <- d[!is.na(report) & set == "main"]
fit_all <- "amplitude, meanlog, sdlog"
main_fams <- c("richness", "truth_endemism", "cells")
d_base <- d[fit_params == fit_all & family %in% main_fams]

# ── Panel data ──────────────────────────────────────────────────────────────────
message("Pairing fill_plants levels per panel:")
d_fi <- copy(d_base)[, x := factor(fifelse(fill_plants, "Plants", "None"), levels = c("None", "Plants"))]
d_fit <- copy(d[family %in% main_fams])[, x := factor(fit_params,
  levels = c("amplitude", "amplitude, meanlog", "amplitude, meanlog, sdlog", "amplitude, sdlog"),
  labels = c("Amplitude", "Amplitude,\nmean", "Amplitude,\nmean, S.D.", "Amplitude,\nS.D."))]
d_floor <- copy(d[family == "completeness"])[, x := completeness_floor]
d_nfilt <- copy(d[family == "completeness" & n_cells_filtered > 0])[, x := log(n_cells_filtered)]
d_stage <- copy(d_base[!is.na(meanlog_status)])[, x := factor(fifelse(meanlog_status == "fitted", "Fitted",
                                                                       "Plant value\n(not estimable)"),
                                                               levels = c("Fitted", "Plant value\n(not estimable)"))]
d_dml <- copy(d_base)[, x := delta_meanlog]
d_rsd <- copy(d_base)[, x := ratio_sdlog]
pd <- list(fi = gt_pair_samples(d_fi), fit = gt_pair_samples(d_fit, by_x = TRUE),
           floor = gt_pair_samples(d_floor), nfilt = gt_pair_samples(d_nfilt),
           stage = gt_pair_samples(d_stage), dml = gt_pair_samples(d_dml), rsd = gt_pair_samples(d_rsd))

specs <- list(
  fill_plants  = list(dd = pd$fi, type = "cat", title = "Plant\nRange Filling", xlab = "Range filling"),
  fit_params   = list(dd = pd$fit, type = "cat", title = "Model Fitting\nParameters", xlab = "Log-normal fit parameters"),
  completeness_floor = list(dd = pd$floor, type = "num", title = "Filtering by\nAnimal Completeness",
                            xlab = "Chao1 completeness floor"),
  n_cells_filtered = list(dd = pd$nfilt, type = "num", title = "Number of\nAnimal Cells Filtered",
                          xlab = "log(number of cells filtered)"),
  fit_stage    = list(dd = pd$stage, type = "cat", title = "Animal Range-size\nMean Fitted", xlab = "Animal meanlog"),
  delta_meanlog = list(dd = pd$dml, type = "num", title = "Shift in\nRange-size Mean",
                       xlab = "Animal - plant meanlog", x_ref = 0),
  ratio_sdlog  = list(dd = pd$rsd, type = "num", title = "Ratio of\nRange-size S.D.",
                      xlab = "Animal / plant sdlog", x_ref = 1))
caption <- "GBIF birds; truth = range maps.\nRichness, truth-endemism and\ncells tests (main set)."

#' Draw and save one DV version of the figure
#' @param dv_name Name in gt_dv_versions (surrogate versions).
#' @return data.table of panel statistics.
plot_parameter_effects <- function(dv_name) {
  dv <- gt_dv_versions[[dv_name]]
  message("== ", dv_name, " ==")
  y_all <- unlist(lapply(specs, function(s) s$dd[[dv$col]]))
  ctx <- list(dv = dv_name, y_col = dv$col, sign_col = dv$sign_col,
              y_lim = gt_y_limits(y_all, dv$signed, top = if (dv$signed) 0.15 else 0.12), signed = dv$signed)
  panels <- lapply(setNames(names(specs), names(specs)), function(k) gt_make_panel(specs[[k]], k, ctx))
  slot <- arrangeGrob(gt_legend_grob(11), textGrob(caption, gp = gpar(fontsize = 10, col = "grey30", lineheight = 1.05)),
                      ncol = 1, heights = unit(c(1.4, 1), "null"))
  g <- c(lapply(panels, function(pn) ggplotGrob(pn$plot)), list(slot))
  lay <- gt_layout_rows(g, c("AmAni run settings", "Fitted range-size distribution (baseline settings)"), dv$ylab)
  gt_save_figure(lay$fig, file.path(acc_dir, paste0("bird_parameter_effects_", dv_name)), lay$w, lay$h)
  rbindlist(lapply(panels, `[[`, "stats"))
}

stats <- rbindlist(lapply(c("surr_abs_prop_error", "surr_signed_prop_error"), plot_parameter_effects))
fwrite(stats, file.path(acc_dir, "bird_parameter_effects_stats.csv"))
print(stats[, .(dv, panel, n, eta2 = round(eta2, 3), p_value = signif(p_value, 2))])
