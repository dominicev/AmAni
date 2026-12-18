# 07_plotSignificantEffects.R — Stage 6, ground-truth test 2: figure of the significant effects
#
# One combined figure, in the style of the step 5 figure
# (5-SensitivityTesting/results/p_new_param_plots/Combined figure2.v1.21Aug26.png):
# one panel per significant dataset characteristic, a green (accurate) to red
# (inaccurate) gradient behind each panel, boxes for categories and a linear fit
# for continuous variables, grey points = underestimates, white = overestimates.
#
# "Significant" = p < gt_sig_p for that characteristic in the multivariable
# Type III model of 06_analyseBirdTestAccuracy.R (bird_variable_importance.csv),
# i.e. significant while holding the other characteristics constant. Rows:
#   1. Surrogate model accuracy            |log2(surrogate before floor / truth)|
#   2. Surrogate + extension accuracy      |log2(total / truth)|
#   3. Extension interval precision        log2(upper / lower)
# Accuracy is on the log2 scale (0 = exact, 1 = 2-fold off) rather than step 5's
# absolute proportional error, because the bird estimates range from 1/8 to 100+
# times the truth and proportional error is not symmetric.
#
# Each panel: eta2p and p from the multivariable model; for continuous
# characteristics also the bivariate slope, R2 and p of the line drawn. Boxes:
# dashed line = median, thick bar = mean.
#
# Output: 6-GroundTruthTesting/output/accuracy/bird_significant_effects.png / .svg / .pdf
#
# Usage: after 06_analyseBirdTestAccuracy.R
#   Rscript 6-GroundTruthTesting/scripts/07_plotSignificantEffects.R

if (!exists("gt_sig_p")) gt_sig_p <- 0.05

suppressMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
  library(grid)
})

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
})
acc_dir <- file.path(gt_project_root(), "6-GroundTruthTesting", "output", "accuracy")
d  <- fread(file.path(acc_dir, "bird_accuracy_data.csv"))[!is.na(report)]
vi <- fread(file.path(acc_dir, "bird_variable_importance.csv"))

# ── Rows and labels ─────────────────────────────────────────────────────────────
rows <- list(
  list(dv = "surr_abs_log2_error",  sign = "surr_log2_ratio",  title = "Surrogate model",
       ylab = "Absolute log2 error"),
  list(dv = "total_abs_log2_error", sign = "total_log2_ratio", title = "Surrogate + extension",
       ylab = "Absolute log2 error"),
  list(dv = "total_pi_log2_width",  sign = "total_log2_ratio", title = "Extension interval",
       ylab = "log2(upper / lower)"))

labs_iv <- list(   # panel title, x-axis label
  fill_plants              = c("Plant Range\nFilling",            "Plant ranges filled"),
  animal_fit_stage         = c("Log-normal\nFit Reached",         "Animal fit stage"),
  delta_meanlog            = c("Animal Range\nShape Shift",       "delta meanlog (animal - plant)"),
  ratio_sdlog              = c("Animal Range\nSpread Ratio",      "sdlog ratio (animal / plant)"),
  log_truth_species        = c("True Species\nRichness",          "log(true richness)"),
  truth_mean_log_range     = c("Range Size of\nTrue Species",     "Mean log(range size, cells)"),
  sample_mean_log_range    = c("Range Size of\nSampled Species",  "Mean log(range size, cells)"),
  sample_cell_endemism_log = c("Endemism of\nSampled Cells",      "Mean log(weighted endemism)"),
  true_cell_richness       = c("True Richness of\nSampled Cells", "Mean true species per cell"),
  log_n_cells              = c("Number of\nCells",                "log(number of cells)"),
  prop_species_total       = c("Share of Species\nSampled",       "Species sampled / true species"),
  chao2_completeness       = c("Regional\nCompleteness",          "Chao2 completeness"),
  chao1_comp_mean          = c("Animal Cell\nCompleteness",       "Mean (cell completeness)"),
  chao1_comp_sd            = c("Variation in Cell\nCompleteness", "SD (cell completeness)"),
  true_cell_comp_mean      = c("True Cell\nCompleteness",         "Mean (observed / true per cell)"),
  log_records_per_cell     = c("Records\nper Cell",               "log(records per cell)"),
  singleton_prop           = c("Singleton\nSpecies",              "Share of species with 1 record"),
  cell_cover_prop          = c("Share of Range\nCells Sampled",   "Sampled / occupied cells"),
  clark_evans              = c("Spatial\nClustering",             "Clark-Evans ratio (<1 clustered)"),
  hull_prop                = c("Spatial\nSpread",                 "Convex hull / Amazon hull"))
cat_levels <- list(fill_plants = c("FALSE" = "False", "TRUE" = "True"),
                   animal_fit_stage = c("amplitude only" = "Amplitude\nonly", "2-par" = "2-par", "3-par" = "3-par"))

# ── Panel style (step 5 figure) ─────────────────────────────────────────────────
# Gradient: green (bottom) - cyan - purple - red (top), as in the Inkscape figure
# (stops at 0, 0.25, 0.75 and 1 of the panel height). Raster row 1 = top.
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

stat_label <- function(row_vi, x, y) {
  s <- sprintf("eta2p = %.2f,  p = %s", row_vi$partial_eta_sq, format.pval(row_vi$p_value, digits = 2))
  if (!is.null(x)) {
    sm <- summary(lm(y ~ x))
    s <- paste0(s, "\nslope = ", signif(coef(sm)[2, 1], 3), ",  R2 = ", round(sm$r.squared, 3),
                ",  p = ", format.pval(coef(sm)[2, 4], digits = 2))
  }
  s
}

make_panel <- function(r, iv) {
  row_vi <- vi[DV == r$dv & IV == iv]
  dd <- d[!is.na(get(r$dv)) & !is.na(get(iv)) & !is.na(get(r$sign))]
  dd[, y := get(r$dv)]
  dd[, direction := factor(fifelse(get(r$sign) < 0, "under", "over"), levels = c("under", "over"))]
  lab <- labs_iv[[iv]] %||% c(iv, iv)
  if (is.numeric(dd[[iv]])) {
    dd[, x := get(iv)]
    p <- ggplot(dd, aes(x, y)) + bg +
      geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey40", alpha = 0.35, linewidth = 0.7) +
      geom_point(aes(fill = direction), shape = 21, colour = "grey15", size = 1.6, alpha = 0.85) +
      annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
               fill = adjustcolor("white", 0.6), label = stat_label(row_vi, dd$x, dd$y))
  } else {
    map <- cat_levels[[iv]]
    dd[, x := factor(if (is.null(map)) as.character(get(iv)) else map[as.character(get(iv))],
                     levels = if (is.null(map)) sort(unique(as.character(get(iv)))) else unname(map))]
    dd <- dd[!is.na(x)]
    p <- ggplot(dd, aes(x, y)) + bg +
      geom_boxplot(fill = "white", colour = "grey20", outlier.shape = NA, width = 0.6, fatten = 0) +
      stat_summary(fun = median, geom = "crossbar", width = 0.6, linetype = "dashed", linewidth = 0.6, fatten = 1) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.3, linewidth = 1.1, fatten = 1) +
      geom_jitter(aes(fill = direction), shape = 21, colour = "grey15", width = 0.15, height = 0,
                  size = 1.6, alpha = 0.85) +
      annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
               fill = adjustcolor("white", 0.6), label = stat_label(row_vi, NULL, NULL))
  }
  p <- p + dir_fill + scale_y_continuous(expand = expansion(mult = c(0.03, 0.22)))
  if (grepl("abs_log2_error$", r$dv))   # errors start at 0 (green = exact)
    p <- p + coord_cartesian(
      xlim = if (is.numeric(dd$x)) range(dd$x) + c(-1, 1) * 0.04 * diff(range(dd$x)) else c(0.4, nlevels(dd$x) + 0.6),
      ylim = c(0, max(dd$y) * 1.18), expand = FALSE)
  p + labs(title = lab[1], x = lab[2]) + panel_theme
}

# ── Assemble ────────────────────────────────────────────────────────────────────
sig <- lapply(rows, function(r) vi[DV == r$dv & p_value < gt_sig_p][order(-partial_eta_sq), IV])
n_col <- max(lengths(sig))
if (n_col == 0) stop("No characteristic is significant at p < ", gt_sig_p)
row_grobs <- list(); row_heights <- numeric(0)
for (k in seq_along(rows)) {
  if (!length(sig[[k]])) next
  panels <- lapply(sig[[k]], function(iv) ggplotGrob(make_panel(rows[[k]], iv)))
  while (length(panels) < n_col) panels <- c(panels, list(nullGrob()))
  ylab <- textGrob(paste0(rows[[k]]$title, "\n", rows[[k]]$ylab), rot = 90,
                   gp = gpar(fontsize = 15, lineheight = 0.95))
  row_grobs[[length(row_grobs) + 1]] <- arrangeGrob(grobs = c(list(ylab), panels), nrow = 1,
                                                     widths = unit.c(unit(1.3, "cm"), rep(unit(1, "null"), n_col)))
  row_heights <- c(row_heights, 1)
}

# Legend (as in the step 5 figure)
leg_plot <- ggplot(data.frame(x = 1:2, y = 1, direction = factor(c("under", "over"), levels = c("under", "over"))),
                   aes(x, y, fill = direction)) + geom_point(shape = 21, size = 5, stroke = 1.2) + dir_fill +
  theme_void() + theme(legend.position = "bottom", legend.text = element_text(face = "bold", size = 12))
leg <- gtable::gtable_filter(ggplotGrob(leg_plot), "guide-box")
fig <- arrangeGrob(grobs = c(row_grobs, list(leg)), ncol = 1,
                   heights = unit.c(rep(unit(1, "null"), length(row_grobs)), unit(1, "cm")))

w <- 1.3 / 2.54 + 3.6 * n_col; h <- 4.3 * length(row_grobs) + 0.5
for (ext in c("png", "pdf", "svg")) {
  f <- file.path(acc_dir, paste0("bird_significant_effects.", ext))
  switch(ext,
         png = png(f, width = w, height = h, units = "in", res = 150),
         pdf = pdf(f, width = w, height = h),
         svg = svglite::svglite(f, width = w, height = h))
  grid.newpage(); grid.draw(fig); invisible(dev.off())
}
message("Panels: ", paste(mapply(function(r, s) paste0(r$title, " (", paste(s, collapse = ", "), ")"), rows, sig), collapse = "; "))
message("Wrote ", file.path(acc_dir, "bird_significant_effects.png / .pdf / .svg"))
