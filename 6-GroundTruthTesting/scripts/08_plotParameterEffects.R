# 08_plotParameterEffects.R — Stage 6: bird-only tests and bird accuracy by AmAni run setting
#
# Bird ground-truth counterpart of 5-SensitivityTesting/scripts/9-PlotParameterEffects.R
# (same panels and style, utils/gt_plot_helpers.R), with the bird-only tests of
# the EXTRA set of 03_buildBirdTestInputs.R in a section above it, separated by
# a black line.
#
# Panels (3 x 4):
#   Section 1, bird-only tests (no simulation counterpart; all three fit
#   parameters requested, both fill_plants levels on the same inputs)
#     Completeness Band     cells with 0.15 <= Chao1 completeness < cap (x = cap)
#     Endemism Blocks       30-cell blocks ranked by range-data weighted
#                           endemism (1 = most endemic, 6 = around the median)
#     Clustering of 30 Cells  random / low / medium / high (design level)
#     Spacing of 30 Cells   measured spacing ratio of the same samples
#   Section 2, row 1, AmAni run settings
#     Plant Range Filling   fill_plants FALSE / TRUE on the same inputs (main-set
#                           baseline samples). Animal range filling is not tested
#                           on the birds, so the sim's four filling combinations
#                           reduce to two.
#     Model Fitting Parameters  the four fit_params variants (richness,
#                           truth_endemism and cells tests); fill levels are
#                           paired within each variant, so the variants keep
#                           different inputs (a variant whose shape fit falls
#                           back often keeps fewer)
#     Filtering by Animal Completeness  Chao1 floor 0.3 / 0.5 / 0.7 / 0.9
#                           (completeness tests; both fill_plants levels, the
#                           sim sweep used FALSE only)
#     Number of Animal Cells Filtered  cells the floor removed (log)
#   Section 2, row 2, fitted range-size distribution (baseline settings)
#     Animal Range-size Shape Fitted (meanlog only, sdlog held at the plant
#       value, vs both meanlog and sdlog),
#     Shift in Range-size Mean (animal - plant meanlog; dashed line at 0),
#     Ratio of Range-size S.D. (animal / plant sdlog, 3-parameter fits only,
#       since a 2-parameter fit holds it at 1; dashed line at 1),
#     legend and caption.
# Every section 2 panel holds the other settings at their baseline (all three
# fit parameters, no completeness floor), as balance_focal() in the step 5
# script.
#
# In section 2, runs whose requested shape parameters were not fit are left
# out: the log-normal fit fell back to amplitude only and used the plant shape
# unchanged (meanlog_status "plant value"). These are not a fair comparison
# with fitted runs. The "amplitude" fit variant keeps its runs, as that is what
# it asked for. Each panel pairs its own fill_plants levels (within each
# variant in the fit panel), so panels differ in their inputs.
#
# Each panel has its own y range; the colour gradient spans the whole figure,
# so a colour means the same error in every panel.
#
# Four versions, as 07: surrogate and surrogate + extension, absolute and
# signed proportional error. In the extension versions the fit-parameter panel
# is a note: only the all-three variant has a sampling extension.
#
# Output (6-GroundTruthTesting/output/accuracy/):
#   bird_parameter_effects_<dv>.png / .pdf / .svg
#   bird_parameter_effects_stats.csv (column section: extra / settings)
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

d_all <- fread(file.path(acc_dir, "bird_accuracy_data.csv"), na.strings = c("", "NA"))
d_all <- d_all[!is.na(report)]
fit_all <- "amplitude, meanlog, sdlog"
main_fams <- c("richness", "truth_endemism", "cells")

# ── Section 1: bird-only tests (extra set) ──────────────────────────────────────
dx <- d_all[set == "extra" & fit_params == fit_all]
message("Extra-set rows: ", nrow(dx))
message("Pairing fill_plants levels, bird-only tests:")
px <- list(
  band  = gt_pair_samples(copy(dx[family == "band"])[, x := band_cap]),
  endem = gt_pair_samples(copy(dx[family == "endemism_blocks"])[, x := factor(block)]),
  clust = gt_pair_samples(copy(dx[family == "clustering"])[, x := factor(clustering,
                                                                         levels = c("random", "low", "medium", "high"),
                                                                         labels = c("Random", "Low", "Medium", "High"))]),
  space = gt_pair_samples(copy(dx[family == "clustering"])[, x := spacing_ratio]))
specs_extra <- list(
  band  = list(dd = px$band, type = "num", title = "Completeness\nBand", xlab = "Upper Chao1 completeness (lower = 0.15)"),
  endem = list(dd = px$endem, type = "cat", title = "Endemism\nBlocks (30 cells)",
               xlab = "Block (1 = most endemic, 6 = median)"),
  clust = list(dd = px$clust, type = "cat", title = "Clustering of\n30 Cells", xlab = "Clustering design"),
  space = list(dd = px$space, type = "num", title = "Spacing of\n30 Cells", xlab = "Cell spacing / random (1 = random)",
               x_ref = 1))

# ── Section 2: AmAni run settings (main set) ────────────────────────────────────
d <- d_all[set == "main"]
# Was the shape the run asked for actually fit? (2-par = meanlog fit, sdlog
# held at the plant value; 3-par = both fit; amplitude only = plant shape used)
d[, shape_fit := !is.na(animal_fit_stage) &
    (animal_fit_stage %in% c("2-par", "3-par") | (fit_params == "amplitude" & animal_fit_stage == "amplitude only"))]
message("Run-setting runs dropped because the requested shape was not fit: ", d[shape_fit == FALSE, .N], " of ", nrow(d))
d <- d[shape_fit == TRUE]
d_base <- d[fit_params == fit_all & family %in% main_fams]

message("Pairing fill_plants levels, run settings:")
d_fi <- copy(d_base)[, x := factor(fifelse(fill_plants, "Plants", "None"), levels = c("None", "Plants"))]
d_fit <- copy(d[family %in% main_fams])[, x := factor(fit_params,
  levels = c("amplitude", "amplitude, meanlog", "amplitude, meanlog, sdlog", "amplitude, sdlog"),
  labels = c("Amplitude", "Amplitude,\nmean", "Amplitude,\nmean, S.D.", "Amplitude,\nS.D."))]
d_floor <- copy(d[family == "completeness"])[, x := completeness_floor]
d_nfilt <- copy(d[family == "completeness" & n_cells_filtered > 0])[, x := log(n_cells_filtered)]
d_stage <- copy(d_base)[, x := factor(fifelse(animal_fit_stage == "3-par", "Mean and S.D.", "Mean only\n(S.D. = plant)"),
                                      levels = c("Mean only\n(S.D. = plant)", "Mean and S.D."))]
d_dml <- copy(d_base)[, x := delta_meanlog]
d_rsd <- copy(d_base[animal_fit_stage == "3-par"])[, x := ratio_sdlog]
pd <- list(fi = gt_pair_samples(d_fi), fit = rbindlist(lapply(levels(d_fit$x), function(lv) gt_pair_samples(d_fit[x == lv]))),
           floor = gt_pair_samples(d_floor), nfilt = gt_pair_samples(d_nfilt),
           stage = gt_pair_samples(d_stage), dml = gt_pair_samples(d_dml), rsd = gt_pair_samples(d_rsd))

specs_settings <- list(
  fill_plants  = list(dd = pd$fi, type = "cat", title = "Plant\nRange Filling", xlab = "Range filling"),
  fit_params   = list(dd = pd$fit, type = "cat", title = "Model Fitting\nParameters", xlab = "Log-normal fit parameters"),
  completeness_floor = list(dd = pd$floor, type = "num", title = "Filtering by\nAnimal Completeness",
                            xlab = "Chao1 completeness floor"),
  n_cells_filtered = list(dd = pd$nfilt, type = "num", title = "Number of\nAnimal Cells Filtered",
                          xlab = "log(number of cells filtered)"),
  fit_stage    = list(dd = pd$stage, type = "cat", title = "Animal Range-size\nShape Fitted", xlab = "Animal shape parameters fitted"),
  delta_meanlog = list(dd = pd$dml, type = "num", title = "Shift in\nRange-size Mean",
                       xlab = "Animal - plant meanlog", x_ref = 0),
  ratio_sdlog  = list(dd = pd$rsd, type = "num", title = "Ratio of\nRange-size S.D.",
                      xlab = "Animal / plant sdlog", x_ref = 1))
fit_note <- list(type = "note", title = "Model Fitting\nParameters",
                 text = "Not drawn:\nthe sampling extension\nneeds all three\nfit parameters")
caption <- paste("GBIF birds; truth = range maps.", "Bird-only tests: extra set.",
                 "Run settings: richness, truth-\nendemism and cells tests (main\nset); runs whose requested shape\nwas not fit (amplitude-only\nfallback) omitted.", sep = "\n")

#' Draw and save one DV version of the figure
#' @param dv_name Name in gt_dv_versions.
#' @return data.table of panel statistics (column section).
plot_parameter_effects <- function(dv_name) {
  dv <- gt_dv_versions[[dv_name]]
  message("== ", dv_name, " ==")
  s_set <- specs_settings
  if (!grepl("^surr_", dv_name)) s_set$fit_params <- fit_note
  all_specs <- c(specs_extra, s_set)
  y_all <- unlist(lapply(all_specs, function(s) if (!is.null(s$dd)) s$dd[[dv$col]]))
  ctx <- list(dv = dv_name, y_col = dv$col, sign_col = dv$sign_col, signed = dv$signed,
              g_lim = gt_y_limits(y_all, dv$signed), y_top = if (dv$signed) 0.15 else 0.12)
  make <- function(sp) lapply(setNames(names(sp), names(sp)), function(k) gt_make_panel(sp[[k]], k, ctx))
  p_extra <- make(specs_extra)
  p_set   <- make(s_set)
  slot <- arrangeGrob(gt_legend_grob(11), textGrob(caption, gp = gpar(fontsize = 10, col = "grey30", lineheight = 1.05)),
                      ncol = 1, heights = unit(c(1.2, 1), "null"))
  top <- gt_layout_rows(lapply(p_extra, function(pn) ggplotGrob(pn$plot)),
                        "Bird-only tests (no simulation counterpart)", dv$ylab)
  bot <- gt_layout_rows(c(lapply(p_set, function(pn) ggplotGrob(pn$plot)), list(slot)),
                        c("AmAni run settings", "Fitted range-size distribution (baseline settings)"), dv$ylab)
  sep_h <- 0.6                                                   # cm, room around the separating line
  sep <- linesGrob(x = unit(c(0.01, 0.99), "npc"), y = unit(c(0.5, 0.5), "npc"), gp = gpar(col = "black", lwd = 2))
  fig <- arrangeGrob(top$fig, sep, bot$fig, ncol = 1,
                     heights = unit.c(unit(top$h, "in"), unit(sep_h, "cm"), unit(bot$h, "in")))
  gt_save_figure(fig, file.path(acc_dir, paste0("bird_parameter_effects_", dv_name)), top$w, top$h + bot$h + sep_h / 2.54)
  rbind(rbindlist(lapply(p_extra, `[[`, "stats"))[, section := "extra"],
        rbindlist(lapply(p_set, `[[`, "stats"))[, section := "settings"])
}

stats <- rbindlist(lapply(names(gt_dv_versions), plot_parameter_effects))
setcolorder(stats, c("dv", "section"))
fwrite(stats, file.path(acc_dir, "bird_parameter_effects_stats.csv"))
print(stats[, .(dv, section, panel, n, eta2 = round(eta2, 3), p_value = signif(p_value, 2))])
