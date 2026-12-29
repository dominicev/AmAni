# 07_plotSamplingEffects.R — Stage 6: bird accuracy by organism and sampling
#
# Bird ground-truth counterpart of 5-SensitivityTesting/scripts/8-PlotSignificantEffects.R:
# same panels, layout and style (utils/gt_plot_helpers.R), so the two figures
# can be read side by side. Every panel is plotted, significant or not, with a
# bivariate linear fit (slope, R2, p) or one-way ANOVA (eta2, p).
#
# Layout (as the step 5 main figure):
#   upper left  "Accuracy by organism"
#     True Species Richness   richness tests: each group's full GBIF data and
#                             the three groups pooled (truth 25 - 507 species)
#     True Endemism           truth_endemism tests: pooled species quarters by
#                             range size; x = their true mean range size (log)
#     Range Size of Sampled Species   every main-set sample (measured)
#     legend and data note
#   upper right "Accuracy by sampling parameter"
#     Number of Cells Sampled cells tests (5, 10, 20, 40 cells)
#     Share of Species Sampled, Sampling Evenness: not varied (note panels): the
#                             GBIF records are used as recorded
#     Spatial Clustering      measured cell spacing of the cells tests
#                             (spacing_ratio; dashed line at 1 = random)
#   lower "Accuracy by sample completeness (measured)"
#     records per cell, Chao2 completeness, mean and S.D. of Chao1 cell
#     completeness, over every main-set sample
# Main-set samples: richness, truth_endemism and cells tests at the baseline
# settings (all three fit parameters, no completeness floor), both fill_plants
# levels on the same inputs (gt_pair_samples()).
#
# Every panel is down-sampled to equal numbers of samples along its x axis, as in
# step 5 (5-SensitivityTesting/scripts/utils/balanceSamples.R): the cells tests to
# the smallest level with the same mix of bird groups, measured variables to the
# same number in each of five equal-width bins (sparse bins keep all they have).
#
# Four versions: the surrogate (as step 5) and the surrogate + sampling
# extension, each as absolute and signed proportional error
# (estimate / truth - 1; the surrogate unfloored, as step 5's best_estimate).
#
# Output (6-GroundTruthTesting/output/accuracy/):
#   bird_sampling_effects_<dv>.png / .pdf / .svg
#   bird_sampling_effects_stats.csv   n and test statistics of every DV x panel
#   bird_sampling_effects_balance.csv samples per group before / after down-sampling
#
# Usage: after 06_analyseBirdTestAccuracy.R
#   Rscript 6-GroundTruthTesting/scripts/07_plotSamplingEffects.R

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
fit_all <- "amplitude, meanlog, sdlog"
d_base <- d[!is.na(report) & set == "main" & fit_params == fit_all &
              family %in% c("richness", "truth_endemism", "cells")]
message("Main-set baseline rows: ", nrow(d_base))

# ── Panel data ──────────────────────────────────────────────────────────────────
setx <- function(dd, expr) { out <- copy(dd); out[, x := eval(expr, out)]; out }
message("Pairing fill_plants levels per panel:")
pd <- list(
  true_richness = setx(d_base[family == "richness"], quote(log10(truth_species))),
  true_endemism = setx(d_base[family == "truth_endemism"], quote(log10(truth_mean_range_cells))),
  sampled_range = setx(d_base, quote(log10(sample_mean_range_cells))),
  n_cells       = setx(d_base[family == "cells"], quote(log10(n_sites_design))),
  clustering    = setx(d_base[family == "cells"], quote(spacing_ratio)),
  records_per_cell = setx(d_base, quote(log10(records_per_cell))),
  chao2         = setx(d_base, quote(chao2_completeness)),
  chao1_mean    = setx(d_base, quote(chao1_comp_mean)),
  chao1_sd      = setx(d_base, quote(chao1_comp_sd)))
for (k in names(pd)) { message(sprintf("  %-16s", k)); pd[[k]] <- gt_pair_samples(pd[[k]]) }

# Axis breaks
truth_br  <- c(25, 50, 100, 200, 500)
range_br  <- c(10, 30, 100, 300, 1000, 3000)
srange_br <- c(1, 2, 3, 5, 10, 20, 50)
rpc_br    <- c(1, 3, 10, 30, 100, 300, 1000, 3000)
not_varied <- "Not varied:\nthe GBIF records are\nused as recorded\n(no species thinning)"

specs <- list(
  true_richness = list(dd = pd$true_richness, type = "num", title = "True Species\nRichness", subtitle = "(sim: Rich)",
                       xlab = "True species richness (log scale)",
                       x_breaks = log10(truth_br), x_labels = as.character(truth_br)),
  true_endemism = list(dd = pd$true_endemism, type = "num", title = "True Endemism\n(Mean Range Size)", subtitle = "(sim: End)",
                       xlab = "True mean range size (cells, log scale)",
                       x_breaks = log10(range_br), x_labels = format(range_br, big.mark = ",", trim = TRUE)),
  sampled_range = list(dd = pd$sampled_range, type = "num", title = "Range Size of\nSampled Species",
                       xlab = "Mean range size, sampled species (cells, log)",
                       x_breaks = log10(srange_br), x_labels = as.character(srange_br)),
  n_cells       = list(dd = pd$n_cells, type = "num", title = "Number of\nCells Sampled", subtitle = "(sim: S.Cell.Number)",
                       xlab = "Cells sampled (log scale)",
                       x_breaks = log10(c(5, 10, 20, 40)), x_labels = c("5", "10", "20", "40")),
  share_species = list(type = "note", title = "Share of Species\nSampled", subtitle = "(sim: S.Sp.Completeness)",
                       text = not_varied),
  evenness      = list(type = "note", title = "Sampling\nEvenness", subtitle = "(sim: S.Sp.Evenness)",
                       text = not_varied),
  clustering    = list(dd = pd$clustering, type = "num", title = "Spatial\nClustering", subtitle = "(sim: S.Cell.Clustering)",
                       xlab = "Cell spacing / random (1 = random)", x_ref = 1),
  records_per_cell = list(dd = pd$records_per_cell, type = "num", title = "Records\nper Cell",
                          xlab = "Records per sampled cell (log scale)",
                          x_breaks = log10(rpc_br), x_labels = format(rpc_br, big.mark = ",", trim = TRUE)),
  chao2         = list(dd = pd$chao2, type = "num", title = "Chao2\nCompleteness", xlab = "Observed / Chao2 species"),
  chao1_mean    = list(dd = pd$chao1_mean, type = "num", title = "Mean Chao1\nCell Completeness",
                       xlab = "Mean Chao1 cell completeness"),
  chao1_sd      = list(dd = pd$chao1_sd, type = "num", title = "Chao1 Completeness\nVariation",
                       xlab = "S.D. of Chao1 cell completeness"))

message("Balancing (samples per group):")
specs <- balance_specs(specs, list(true_richness = list(by = "level"), true_endemism = list(by = "level"),
                                   n_cells = list(by = "level", strata = "group")), "input_id", gt_balance_features)
fwrite(balance_table(specs), file.path(acc_dir, "bird_sampling_effects_balance.csv"))

note <- paste0("GBIF birds; truth = range maps.\n",
               "Designed characteristics use only the\n",
               "test that varied them; measured ones\n",
               "(range size of sampled species and the\n",
               "lower section) use the whole main set.\n",
               "Down-sampled to equal numbers along\n",
               "each x axis. Baseline settings, both\n",
               "fill_plants levels on the same inputs.\n",
               "Clustering: measured spacing of the\n",
               "cells-test samples.")
sections <- list(
  list(head_left = "Accuracy by organism",
       left = c("true_richness", "true_endemism", "sampled_range", "legend_note"),
       head_right = "Accuracy by sampling parameter",
       right = c("n_cells", "share_species", "evenness", "clustering")),
  list(head = "Accuracy by sample completeness (measured)",
       left = c("records_per_cell", "chao2"), right = c("chao1_mean", "chao1_sd")))

#' Draw and save one DV version of the figure
#' @param dv_name Name in gt_dv_versions.
#' @return data.table of panel statistics.
plot_sampling_effects <- function(dv_name) {
  dv <- gt_dv_versions[[dv_name]]
  message("== ", dv_name, " ==")
  keys  <- names(specs)
  y_all <- unlist(lapply(keys, function(k) specs[[k]]$dd[[dv$col]]))
  if (!length(y_all[is.finite(y_all)])) { message("  no data, skipped"); return(NULL) }
  ctx <- list(dv = dv_name, y_col = dv$col, sign_col = dv$sign_col,
              g_lim = gt_y_limits(y_all, dv$signed), signed = dv$signed)   # colour scale; y range per panel
  panels <- lapply(setNames(keys, keys), function(k) gt_make_panel(specs[[k]], k, ctx))
  g <- lapply(panels, function(pn) ggplotGrob(pn$plot))
  g$legend_note <- arrangeGrob(gt_legend_grob(dv$signed), textGrob(note, gp = gpar(fontsize = 10, col = "grey30", lineheight = 1.05)),
                               ncol = 1, heights = unit(c(1.2, 1), "null"))
  lay <- gt_layout_blocks(g, sections, dv$ylab)
  gt_save_figure(lay$fig, file.path(acc_dir, paste0("bird_sampling_effects_", dv_name)), lay$w, lay$h)
  rbindlist(lapply(panels, `[[`, "stats"))
}

stats <- rbindlist(lapply(names(gt_dv_versions), plot_sampling_effects))
fwrite(stats, file.path(acc_dir, "bird_sampling_effects_stats.csv"))
print(stats[, .(dv, panel, fill_plants, n, r2 = round(r2, 3), eta2 = round(eta2, 3), p_value = signif(p_value, 2))])
