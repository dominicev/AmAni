# 9-PlotParameterEffects.R — Step 5 simulations: figure of the model-setting effects
#
# Update of the step 5 combined figure
# (results/p_new_param_plots/Combined figure2.v1.21Aug26.png) for the
# 2026-12-18 simulation round. Same panels and style (green = accurate to red =
# inaccurate gradient, boxes with dashed median and thick mean, linear fit for
# continuous variables, grey = underestimate, white = overestimate).
# Accuracy = SURROGATE absolute proportional error |best_estimate / truth - 1|
# (abs_prop_error of 5-IDParamSens.2.R); the sampling extension is not shown.
#
# Changes in the tests since the August figure, and how the panels follow them:
#   * Range filling, filling combinations and log-normal fit parameters: same
#     one-factor-at-a-time design. Each panel holds the OTHER settings at their
#     baseline (5-IDParamSens.2.R's balance_focal(): fill_plants = FALSE,
#     fill_animals = FALSE, fit_params = all three, no completeness floor), so
#     every level is compared on the same samples.
#   * Filtering by plant completeness: dropped from the tests (it cannot change
#     the estimate). Its panel is replaced by a note.
#   * Animal site completeness: now the Chao1 completeness the model itself
#     computes from the record counts (abundance-based samples), not the true
#     completeness. Shown for the baseline-setting rows (one row per sample).
#   * Filtering by animal completeness / number of cells filtered: the floors
#     are now Chao1 floors (0.3, 0.5, 0.7, 0.9) applied to cells with enough
#     records (completeness sweep of AmAni.testParamsSim.R).
#   * Sampling evenness: variedSiteEvenness samples, baseline settings.
#
# Output (5-SensitivityTesting/results/p_significant_effects/):
#   sim_parameter_effects.png / .pdf / .svg
#   sim_parameter_effects_stats.csv   n and test statistics of every panel
#
# Usage (from the project root, after 5-IDParamSens.2.R):
#   Rscript 5-SensitivityTesting/scripts/9-PlotParameterEffects.R

suppressMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
  library(grid)
})

# ── Project root ────────────────────────────────────────────────────────────────
if (exists(".amani_wd")) setwd(.amani_wd) else if (!file.exists("AmAni.manager.R")) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    dirname(rstudioapi::getSourceEditorContext()$path)
  setwd(file.path(here, "..", ".."))
}
res_dir <- "./5-SensitivityTesting/results"
out_dir <- file.path(res_dir, "p_significant_effects")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ── Data ────────────────────────────────────────────────────────────────────────
d <- fread(file.path(res_dir, "p_df_analysis.csv"), na.strings = c("", "NA"))
d <- d[!is.na(abs_prop_error)]
d[, y := abs_prop_error]
d[, direction := factor(fifelse(bias_prop < 1, "under", "over"), levels = c("under", "over"))]
for (v in c("fill_plants", "fill_animals")) d[, (v) := as.character(as.logical(get(v)))]

# Baseline of the one-factor-at-a-time settings (5-IDParamSens.2.R)
baseline <- list(fill_plants = "FALSE", fill_animals = "FALSE",
                 fit_params = "amplitude, meanlog, sdlog", completeness_floor = NA)

#' Rows holding every setting except the focal one(s) at baseline
#'
#' @param data data.table of results.
#' @param focal Character. Setting(s) allowed to vary.
#' @param verbose Logical. Default TRUE.
#' @return Subset of data.
balance_focal <- function(data, focal, verbose = TRUE) {
  keep <- rep(TRUE, nrow(data))
  for (ax in setdiff(names(baseline), focal)) {
    keep <- keep & (if (is.na(baseline[[ax]])) is.na(data[[ax]]) else data[[ax]] %in% baseline[[ax]])
  }
  if (verbose) message("  [balance] ", paste(focal, collapse = " x "), ": ", sum(keep), " rows")
  data[keep]
}

# ── Panel data ──────────────────────────────────────────────────────────────────
d_base  <- balance_focal(d, character(0))                       # all settings at baseline
d_sweep <- d[!is.na(completeness_floor)]                        # Chao1 completeness sweep
message("  baseline rows: ", nrow(d_base), "; completeness-sweep rows: ", nrow(d_sweep))

d_fa <- balance_focal(d, "fill_animals")
d_fa[, x := factor(fifelse(fill_animals == "TRUE", "True", "False"), levels = c("False", "True"))]
d_fp <- balance_focal(d, "fill_plants")
d_fp[, x := factor(fifelse(fill_plants == "TRUE", "True", "False"), levels = c("False", "True"))]
d_fi <- balance_focal(d, c("fill_plants", "fill_animals"))
d_fi[, x := factor(paste(fill_plants, fill_animals),
                   levels = c("FALSE FALSE", "FALSE TRUE", "TRUE FALSE", "TRUE TRUE"),
                   labels = c("None", "Animals", "Plants", "Animals\n& Plants"))]
d_fit <- balance_focal(d, "fit_params")
d_fit[, x := factor(fit_params,
                    levels = c("amplitude", "amplitude, meanlog", "amplitude, meanlog, sdlog", "amplitude, sdlog"),
                    labels = c("Amplitude", "Amplitude,\nmean", "Amplitude,\nmean, S.D.", "Amplitude,\nS.D."))]
d_even <- d_base[organism_group == "variedSiteEvenness"][, x := as.numeric(sampling_evenness)]
d_comp <- copy(d_base)[, x := comp_mean]
d_floor <- copy(d_sweep)[, x := completeness_floor]
d_nfilt <- copy(d_sweep)[, x := n_cells_filtered]

# ── Panel style (as 8-PlotSignificantEffects.R) ─────────────────────────────────
grad_cols <- c("#00ff2c", "#00fbff", "#9d01ff", "#ff0000")
grad <- c(colorRampPalette(grad_cols[1:2])(50), colorRampPalette(grad_cols[2:3])(100)[-1],
          colorRampPalette(grad_cols[3:4])(51)[-1])
grad <- matrix(rev(adjustcolor(grad, alpha.f = 0.5)), ncol = 1)
bg <- annotation_raster(grad, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, interpolate = TRUE)
dir_fill <- scale_fill_manual(values = c(under = "grey45", over = "white"),
                              labels = c(under = "Under-estimated gamma richness",
                                         over = "Over-estimated gamma richness"),
                              name = NULL, drop = FALSE)
panel_theme <- theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14, lineheight = 0.9),
        axis.title.x = element_text(size = 12), axis.title.y = element_blank(),
        axis.text = element_text(size = 8, colour = "grey40"),
        panel.grid = element_line(colour = "white", linewidth = 0.3),
        legend.position = "none")
y_max <- max(d$y) * 1.12          # one y-scale for every panel
panel_stats <- list()

#' Box panel for a categorical setting (one-way ANOVA in the label)
box_panel <- function(dd, title, xlab, key) {
  a  <- anova(lm(y ~ x, data = dd))
  eta <- a[["Sum Sq"]][1] / sum(a[["Sum Sq"]])
  panel_stats[[key]] <<- data.table(panel = key, type = "anova", n = nrow(dd), eta2 = eta,
                                    F_value = a[["F value"]][1], p_value = a[["Pr(>F)"]][1],
                                    slope = NA_real_, r2 = NA_real_)
  lab <- sprintf("eta2 = %.3f,  p = %s  |  n = %d", eta, format.pval(a[["Pr(>F)"]][1], digits = 2), nrow(dd))
  ggplot(dd, aes(x, y)) + bg +
    geom_boxplot(fill = "white", colour = "grey20", outlier.shape = NA, width = 0.6, fatten = 0) +
    stat_summary(fun = median, geom = "crossbar", width = 0.6, linetype = "dashed", linewidth = 0.6, fatten = 1) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.3, linewidth = 1.1, fatten = 1) +
    geom_jitter(aes(fill = direction), shape = 21, colour = "grey15", width = 0.15, height = 0,
                size = 1.4, alpha = 0.7) +
    annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
             fill = adjustcolor("white", 0.6), label = lab) +
    dir_fill + coord_cartesian(ylim = c(0, y_max), expand = FALSE, xlim = c(0.4, nlevels(dd$x) + 0.6)) +
    labs(title = title, x = xlab) + panel_theme
}

#' Scatter panel for a continuous variable (bivariate linear fit in the label)
lm_panel <- function(dd, title, xlab, key) {
  dd <- dd[!is.na(x)]
  sm <- summary(lm(y ~ x, data = dd))
  panel_stats[[key]] <<- data.table(panel = key, type = "lm", n = nrow(dd), eta2 = sm$r.squared,
                                    F_value = sm$fstatistic[1], p_value = coef(sm)[2, 4],
                                    slope = coef(sm)[2, 1], r2 = sm$r.squared)
  lab <- sprintf("slope = %s,  R2 = %.3f,  p = %s  |  n = %d", signif(coef(sm)[2, 1], 3), sm$r.squared,
                 format.pval(coef(sm)[2, 4], digits = 2), nrow(dd))
  ggplot(dd, aes(x, y)) + bg +
    geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey40", alpha = 0.35, linewidth = 0.7) +
    geom_point(aes(fill = direction), shape = 21, colour = "grey15", size = 1.6, alpha = 0.8) +
    annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
             fill = adjustcolor("white", 0.6), label = lab) +
    dir_fill + coord_cartesian(ylim = c(0, y_max), expand = FALSE,
                               xlim = range(dd$x) + c(-1, 1) * 0.04 * diff(range(dd$x))) +
    labs(title = title, x = xlab) + panel_theme
}

note_panel <- function(title, text) {
  ggplot() + annotate("text", x = 0.5, y = 0.5, label = text, size = 3.6, colour = "grey30", lineheight = 1) +
    xlim(0, 1) + ylim(0, 1) + labs(title = title, x = " ") + panel_theme +
    theme(axis.text = element_blank(), panel.grid = element_blank())
}

panels <- list(
  box_panel(d_fa,  "Animal Range Filling", "Animal ranges filled", "fill_animals"),
  box_panel(d_fp,  "Plant Range Filling",  "Plant ranges filled",  "fill_plants"),
  box_panel(d_fi,  "Animal & Plant Filling", "Range filling combinations", "fill_interaction"),
  lm_panel(d_even, "Sampling Evenness", "Sampling evenness", "sampling_evenness"),
  lm_panel(d_comp, "Animal Site\nCompleteness", "Mean Chao1 cell completeness", "comp_mean"),
  note_panel("Filtering by\nPlant Completeness",
             "Removed from the tests:\nfiltering plant cells by\ncompleteness cannot change\nthe surrogate estimate"),
  lm_panel(d_floor, "Filtering by\nAnimal Completeness", "Chao1 completeness floor", "completeness_floor"),
  lm_panel(d_nfilt, "Number of\nAnimal Cells Filtered", "log(number of cells filtered)", "n_cells_filtered"),
  box_panel(d_fit, "Model Fitting Parameters", "Log-normal fit parameters", "fit_params"))

# ── Assemble (3 x 3, row labels on the left) ────────────────────────────────────
grobs <- lapply(panels, ggplotGrob)
row_grobs <- lapply(1:3, function(k) {
  ylab <- textGrob("Absolute proportional error", rot = 90, gp = gpar(fontsize = 15))
  arrangeGrob(grobs = c(list(ylab), grobs[(3 * k - 2):(3 * k)]), nrow = 1,
              widths = unit.c(unit(1, "cm"), rep(unit(1, "null"), 3)))
})
leg_plot <- ggplot(data.frame(x = 1:2, y = 1, direction = factor(c("under", "over"), levels = c("under", "over"))),
                   aes(x, y, fill = direction)) + geom_point(shape = 21, size = 5, stroke = 1.2) + dir_fill +
  theme_void() + theme(legend.position = "bottom", legend.text = element_text(face = "bold", size = 12))
leg <- gtable::gtable_filter(ggplotGrob(leg_plot), "guide-box")
fig <- arrangeGrob(grobs = c(row_grobs, list(leg)), ncol = 1,
                   heights = unit.c(rep(unit(1, "null"), 3), unit(1, "cm")))

w <- 1 / 2.54 + 3 * 4.2; h <- 3 * 4.3 + 0.5
for (ext in c("png", "pdf", "svg")) {
  f <- file.path(out_dir, paste0("sim_parameter_effects.", ext))
  switch(ext,
         png = png(f, width = w, height = h, units = "in", res = 150),
         pdf = cairo_pdf(f, width = w, height = h),
         svg = svglite::svglite(f, width = w, height = h))
  grid.newpage(); grid.draw(fig); invisible(dev.off())
}
stats <- rbindlist(panel_stats)
fwrite(stats, file.path(out_dir, "sim_parameter_effects_stats.csv"))
print(stats)
message("Wrote ", file.path(out_dir, "sim_parameter_effects.png / .pdf / .svg"))
