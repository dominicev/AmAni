# 8-PlotSignificantEffects.R — Step 5 simulations: figure of the significant effects
#
# Simulated-data counterpart of 6-GroundTruthTesting/scripts/07_plotSignificantEffects.R
# (same figure layout and style): one panel per significant dataset
# characteristic, a green (accurate) to red (inaccurate) gradient behind each
# panel, boxes for categories and a linear fit for continuous variables, grey
# points = underestimates, white = overestimates.
#
# Differences from the ground-truth figure:
#   * Accuracy is the ABSOLUTE PROPORTIONAL ERROR |estimate / truth - 1|
#     (0 = exact, 0.5 = off by half of the true species), so the error reads
#     directly as a share of the total species, comparable with the share of
#     species sampled. (The bird figure uses |log2 ratio| because its estimates
#     span 1/8 to 100+ times the truth.)
#   * Only the SURROGATE model's error is shown (one row); the sampling
#     extension is not evaluated here.
#
# Panels ("significant" = p < sim_sig_p for that characteristic in a
# multivariable Type III model of all characteristics, as in
# 06_analyseBirdTestAccuracy.R: numeric IVs z-scored, factors sum-coded, IVs
# with |r| > sim_collinear_r with an earlier IV dropped):
#   Surrogate model accuracy   |surrogate / truth - 1|
#
# Data: results/p_df_analysis_predictions.csv (rows with fill_animals = FALSE,
# all three fit parameters, no plant-completeness filter; both fill_plants
# levels).
# Note that n_grid_cells and trueSpeciesRichness are already log-transformed in
# those tables (5-IDParamSens.2.R).
#
# Output (5-SensitivityTesting/results/p_significant_effects/):
#   sim_significant_effects.png / .pdf / .svg
#   sim_accuracy_data.csv          one row per dataset x fill_plants, DVs and IVs
#   sim_variable_importance.csv    Type III partial eta-squared per DV x IV
#
# Usage (from the project root, after 7-PredictiveModel.R):
#   Rscript 5-SensitivityTesting/scripts/8-PlotSignificantEffects.R

if (!exists("sim_sig_p"))       sim_sig_p       <- 0.05
if (!exists("sim_collinear_r")) sim_collinear_r <- 0.9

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
d <- fread(file.path(res_dir, "p_df_analysis_predictions.csv"))
d[, fill_plants := as.character(as.logical(fill_plants))]
d[, id := basename(input_file)]
message("Rows: ", nrow(d))

# ── Dependent variable: surrogate error ─────────────────────────────────────────
d[, truth_species := exp(trueSpeciesRichness)]          # stored as log
d[, surr_estimate := best_estimate]
d[, surr_signed_prop_error := surr_estimate / truth_species - 1]
d[, surr_abs_prop_error := abs(surr_signed_prop_error)]

# ── Independent variables (dataset characteristics) ────────────────────────────
d[, `:=`(
  log_truth_species     = trueSpeciesRichness,                 # already log
  log_n_cells           = n_grid_cells,                        # already log
  sample_mean_log_range = log(sample_mean_range_size),
  log_records_per_cell  = log(total_observations / exp(n_grid_cells)),
  chao1_comp_mean       = comp_mean,
  chao1_comp_sd         = comp_sd,
  true_cell_comp_mean   = comp_mean_true,
  animal_fit_stage      = fifelse(grepl("^active", delta_meanlog_status), "fitted", "plant value"),
  sampling_evenness     = as.character(sampling_evenness),
  clustering            = fifelse(is.na(clustering_label) | clustering_label == "", "none", clustering_label))]

iv_groups <- list(
  biological = c("log_truth_species", "sample_mean_log_range"),
  sampling   = c("log_n_cells", "prop_species_total", "chao2_completeness", "chao1_comp_mean",
                 "true_cell_comp_mean", "log_records_per_cell", "chao1_comp_sd",
                 "sampling_evenness", "clustering"),
  model      = c("fill_plants", "animal_fit_stage", "delta_meanlog", "ratio_sdlog"))
iv_all  <- unlist(iv_groups, use.names = FALSE)
iv_type <- setNames(rep(names(iv_groups), lengths(iv_groups)), iv_all)

rows <- list(
  list(dv = "surr_abs_prop_error",  sign = "surr_signed_prop_error",  title = "Surrogate model",
       ylab = "Absolute proportional error"))

fwrite(d[, c("id", "scenario", "test", "organism_group", "fill_plants", "truth_species", "n_species",
             "surr_estimate", "surr_abs_prop_error", "surr_signed_prop_error", iv_all), with = FALSE],
       file.path(out_dir, "sim_accuracy_data.csv"))

# ── Variable importance (06_analyseBirdTestAccuracy.R method) ───────────────────
iv_priority <- unique(c("prop_species_total", "log_n_cells", iv_all))
usable_ivs <- function(d) {
  keep <- character(0)
  for (iv in iv_priority) {
    v <- d[[iv]]
    if (is.null(v) || mean(is.na(v)) > 0.5 || uniqueN(na.omit(v)) < 2) next
    if (!is.numeric(v) && any(table(v) < 3)) { message("    dropping ", iv, " (a level with < 3 rows)"); next }
    if (is.numeric(v)) {
      num_kept <- keep[vapply(keep, function(k) is.numeric(d[[k]]), logical(1))]
      r <- vapply(num_kept, function(k) abs(suppressWarnings(cor(v, d[[k]], use = "pairwise.complete.obs"))), numeric(1))
      if (length(r) && any(r > sim_collinear_r, na.rm = TRUE)) {
        message("    dropping ", iv, " (|r| > ", sim_collinear_r, " with ", num_kept[which.max(r)], ")"); next
      }
    }
    keep <- c(keep, iv)
  }
  keep
}
rank_vi <- function(d, dv, ivs) {
  md <- na.omit(d[, c(dv, ivs), with = FALSE])
  ivs <- ivs[vapply(ivs, function(iv) uniqueN(md[[iv]]) > 1, logical(1))]
  if (nrow(md) < length(ivs) + 10) { message("  ", dv, ": too few complete cases (", nrow(md), ")"); return(NULL) }
  for (iv in ivs) {
    if (is.numeric(md[[iv]])) md[[iv]] <- as.numeric(scale(md[[iv]])) else {
      md[[iv]] <- factor(md[[iv]]); contrasts(md[[iv]]) <- contr.sum(nlevels(md[[iv]]))
    }
  }
  m  <- lm(as.formula(paste0("`", dv, "` ~ ", paste0("`", ivs, "`", collapse = " + "))), data = md)
  a  <- tryCatch(car::Anova(m, type = "III"), error = function(e) car::Anova(m, type = "II"))
  rn <- rownames(a); ss_res <- a[["Sum Sq"]][rn == "Residuals"]; k <- !rn %in% c("(Intercept)", "Residuals")
  data.table(DV = dv, IV = gsub("`", "", rn[k]), IV_type = iv_type[gsub("`", "", rn[k])],
             partial_eta_sq = a[["Sum Sq"]][k] / (a[["Sum Sq"]][k] + ss_res),
             std_coef = coef(m)[match(rn[k], names(coef(m)))],
             F_value = a[["F value"]][k], p_value = a[["Pr(>F)"]][k],
             n = nrow(md), adj_r2 = summary(m)$adj.r.squared)[order(-partial_eta_sq)]
}
message("Variable importance ...")
vi_ivs <- usable_ivs(d)
message("  IVs used: ", paste(vi_ivs, collapse = ", "))
vi <- rbindlist(lapply(rows, function(r) rank_vi(d, r$dv, vi_ivs)))
fwrite(vi, file.path(out_dir, "sim_variable_importance.csv"))

# ── Labels ──────────────────────────────────────────────────────────────────────
labs_iv <- list(   # panel title, x-axis label
  fill_plants           = c("Plant Range\nFilling",            "Plant ranges filled"),
  animal_fit_stage      = c("Animal Shape\nShift Fitted",      "delta meanlog source"),
  delta_meanlog         = c("Animal Range\nShape Shift",       "delta meanlog (animal - plant)"),
  ratio_sdlog           = c("Animal Range\nSpread Ratio",      "sdlog ratio (animal / plant)"),
  log_truth_species     = c("True Species\nRichness",          "log(true richness)"),
  sample_mean_log_range = c("Range Size of\nSampled Species",  "log(mean range size, cells)"),
  log_n_cells           = c("Number of\nCells",                "log(number of cells)"),
  prop_species_total    = c("Share of Species\nSampled",       "Species sampled / true species"),
  chao2_completeness    = c("Regional\nCompleteness",          "Chao2 completeness"),
  chao1_comp_mean       = c("Animal Cell\nCompleteness",       "Mean (cell completeness)"),
  chao1_comp_sd         = c("Variation in Cell\nCompleteness", "SD (cell completeness)"),
  true_cell_comp_mean   = c("True Cell\nCompleteness",         "Mean (observed / true per cell)"),
  log_records_per_cell  = c("Records\nper Cell",               "log(records per cell)"),
  sampling_evenness     = c("Sampling\nEvenness",              "Evenness of records among species"),
  clustering            = c("Spatial\nClustering",             "Clustering of sampled cells"))
cat_levels <- list(fill_plants = c("FALSE" = "False", "TRUE" = "True"),
                   animal_fit_stage = c("plant value" = "Plant\nvalue", "fitted" = "Fitted"),
                   clustering = c("none" = "None", "low" = "Low", "medium" = "Medium", "high" = "High"))

# ── Panel style (as 07_plotSignificantEffects.R) ────────────────────────────────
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
    lv  <- if (is.null(map)) sort(unique(as.character(dd[[iv]]))) else unname(map[names(map) %in% dd[[iv]]])
    dd[, x := factor(if (is.null(map)) as.character(get(iv)) else map[as.character(get(iv))], levels = lv)]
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
  # Errors and widths start at 0 (green = exact / narrow)
  p <- p + coord_cartesian(
    xlim = if (is.numeric(dd$x)) range(dd$x) + c(-1, 1) * 0.04 * diff(range(dd$x)) else c(0.4, nlevels(dd$x) + 0.6),
    ylim = c(0, max(dd$y) * 1.18), expand = FALSE)
  p + labs(title = lab[1], x = lab[2]) + panel_theme
}

# ── Assemble ────────────────────────────────────────────────────────────────────
sig <- lapply(rows, function(r) vi[DV == r$dv & p_value < sim_sig_p][order(-partial_eta_sq), IV])
n_col <- max(lengths(sig))
if (n_col == 0) stop("No characteristic is significant at p < ", sim_sig_p)
row_grobs <- list()
for (k in seq_along(rows)) {
  if (!length(sig[[k]])) next
  panels <- lapply(sig[[k]], function(iv) ggplotGrob(make_panel(rows[[k]], iv)))
  while (length(panels) < n_col) panels <- c(panels, list(nullGrob()))
  ylab <- textGrob(paste0(rows[[k]]$title, "\n", rows[[k]]$ylab), rot = 90,
                   gp = gpar(fontsize = 15, lineheight = 0.95))
  row_grobs[[length(row_grobs) + 1]] <- arrangeGrob(grobs = c(list(ylab), panels), nrow = 1,
                                                     widths = unit.c(unit(1.3, "cm"), rep(unit(1, "null"), n_col)))
}

leg_plot <- ggplot(data.frame(x = 1:2, y = 1, direction = factor(c("under", "over"), levels = c("under", "over"))),
                   aes(x, y, fill = direction)) + geom_point(shape = 21, size = 5, stroke = 1.2) + dir_fill +
  theme_void() + theme(legend.position = "bottom", legend.text = element_text(face = "bold", size = 12))
leg <- gtable::gtable_filter(ggplotGrob(leg_plot), "guide-box")
fig <- arrangeGrob(grobs = c(row_grobs, list(leg)), ncol = 1,
                   heights = unit.c(rep(unit(1, "null"), length(row_grobs)), unit(1, "cm")))

w <- 1.3 / 2.54 + 3.6 * n_col; h <- 4.3 * length(row_grobs) + 0.5
for (ext in c("png", "pdf", "svg")) {
  f <- file.path(out_dir, paste0("sim_significant_effects.", ext))
  switch(ext,
         png = png(f, width = w, height = h, units = "in", res = 150),
         pdf = cairo_pdf(f, width = w, height = h),
         svg = svglite::svglite(f, width = w, height = h))
  grid.newpage(); grid.draw(fig); invisible(dev.off())
}

message("Median abs. proportional error of the surrogate: ",
        round(median(d$surr_abs_prop_error, na.rm = TRUE), 3))
message("Panels: ", paste(mapply(function(r, s) paste0(r$title, " (", paste(s, collapse = ", "), ")"), rows, sig),
                          collapse = "; "))
message("Wrote ", file.path(out_dir, "sim_significant_effects.png / .pdf / .svg"))
