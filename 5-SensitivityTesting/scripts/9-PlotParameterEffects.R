# 9-PlotParameterEffects.R — Step 5 simulations: figure of the model-setting effects
#
# Update of the step 5 combined figure
# (results/p_new_param_plots/Combined figure2.v1.21Aug26.png) for the
# 2026-12-18 simulation round. Same panels and style (green = accurate to red =
# inaccurate gradient, boxes with dashed median and thick mean, linear fit for
# continuous variables), with a semi-transparent white grid drawn over the
# gradient so values can be read off.
#
# Two versions of the figure, both on the PROPORTIONAL error of the SURROGATE
# estimate (the sampling extension is not shown):
#   abs_prop_error     |best_estimate / truth - 1|  (unsigned; gradient green at 0)
#   signed_prop_error   best_estimate / truth - 1   (negative = underestimate;
#                       gradient green at 0, red at large |error| either way;
#                       dashed line at 0)
#
# fill_plants: both levels are shown wherever they are evenly represented.
# pair_samples() keeps only samples run at BOTH fill_plants levels (and, for
# categorical settings, at every level of the setting), so each treatment level
# holds the same samples under both fill_plants values. Circles = fill_plants
# FALSE, triangles = TRUE. Point colour: on the absolute error, grey =
# underestimate, white = overestimate; on the signed error, where the axis already
# shows the direction, fill_plants again (white = FALSE, black = TRUE).
# Every panel holds two models, one per fill_plants level: white line = FALSE,
# black line = TRUE, each with its own statistics (utils/fillTrends.R). The completeness sweep was run with fill_plants =
# FALSE only (AmAni.testParamsSim.R), so those two panels hold FALSE only.
#
# Panels (2 x 3, legend and caption below):
#   Row 1, AmAni run settings:
#   * Animal & plant range filling (the four fill_plants x fill_animals
#     combinations). The separate animal-filling and plant-filling panels of the
#     earlier version are dropped: both are contained in this panel.
#   * Completeness filtering, uneven sampling: only samples whose completeness varies
#     strongly between cells (het_min_sd), each from its unfiltered run through the
#     Chao1 floors; the main figure pools these over all tests, organism-like included.
#   * Number of cells filtered (all sweep samples): Chao1 floors
#     (0.3, 0.5, 0.7, 0.9) applied to cells with enough records (completeness
#     sweep of AmAni.testParamsSim.R).
#   Row 2, fitted range-size distribution (baseline settings, both fill_plants
#   levels; moved here from 8-PlotSignificantEffects.R):
#   * Whether the animal meanlog was fitted or the plant value used (not
#     estimable).
#   * Shift in the range-size mean: animal - plant meanlog (dashed line at 0).
#   * Ratio of the range-size S.D.: animal / plant sdlog (dashed line at 1).
# The "Model Fitting Parameters" panel of earlier versions was dropped
# (2026-12-27): fit_params only reshapes the range-size distribution and cannot
# change the surrogate richness, so its boxes were identical by construction. What
# fit_params does change, the reconstructed range sizes, is checked in the
# range-size accuracy figure (last section of this script).
# Sampling evenness and Chao1 site completeness, in the earlier version of this
# figure, are in 8-PlotSignificantEffects.R (same data).
# Every panel holds the OTHER settings at their baseline (balance_focal():
# fill_animals = FALSE, fit_params = all three, no completeness floor).
# Filtering by plant completeness is not shown: it was dropped from the tests
# (2026-12-17) because it cannot change the estimate, and no other run_animal_model
# setting was tested in this round (AmAni.testParamsSim.R, sim_setting_axes).
#
# Every panel is down-sampled to equal numbers along its x axis
# (utils/balanceSamples.R, as in 8-PlotSignificantEffects.R): categories to the
# smallest one (the completeness-filter panel is not down-sampled), measured variables to the same number in each of five equal-width bins.
#
# Two sample sets, each drawn as its own figure (sample_sets below):
#   main           every simulation test EXCEPT the organism-like samples
#   organism_like  roach-, beetle- and butterfly-like samples only, same panels.
#
# Output (5-SensitivityTesting/results/p_significant_effects/):
#   sim_parameter_effects_<dv>.png / .pdf / .svg                 main set
#   sim_parameter_effects_organism_like_<dv>.png / .pdf / .svg   organism-like set
#     (<dv> = abs_prop_error or signed_prop_error)
#   sim_parameter_effects_stats.csv   n and test statistics of every set x DV x panel
#   sim_parameter_effects_balance.csv  runs / samples per group before and after
#                                     down-sampling
#   rangeSize_accuracy_byFauna.png / .pdf / .svg           reconstructed vs true range
#   rangeSize_accuracy_controlledFauna.png / .pdf / .svg   sizes (varied truths; baseline truth)
#   rangeSize_accuracy_stats.csv   medians per truth type x setting x descriptor
#   rangeSize_accuracy_data.csv    one row per run
#   sim_truth_range_sizes.csv           true range-size frequencies (cache)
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
source("./5-SensitivityTesting/scripts/utils/balanceSamples.R")
source("./5-SensitivityTesting/scripts/utils/fillTrends.R")
res_dir <- "./5-SensitivityTesting/results"
out_dir <- file.path(res_dir, "p_significant_effects")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ── Data ────────────────────────────────────────────────────────────────────────
d_all <- fread(file.path(res_dir, "p_df_analysis.csv"), na.strings = c("", "NA"))
d_all <- d_all[!is.na(abs_prop_error)]
d_all[, direction := factor(fifelse(bias_prop < 1, "under", "over"), levels = c("under", "over"))]
d_all[, signed_prop_error := bias_prop - 1]                       # (estimate - truth) / truth
for (v in c("fill_plants", "fill_animals")) d_all[, (v) := as.character(as.logical(get(v)))]
# fill_plants of the run, for the point shape. The completeness-sweep rows carry
# NA settings in the table but were run with fill_plants = FALSE.
d_all[, fp_run := fifelse(is.na(fill_plants) & !is.na(completeness_floor), "FALSE", fill_plants)]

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
  if (verbose) message("  [balance] ", if (length(focal)) paste(focal, collapse = " x ") else "baseline",
                       ": ", sum(keep), " rows")
  data[keep]
}

#' Keep samples present at every fill_plants level (and every treatment level)
#'
#' Makes fill_plants evenly represented across the treatment levels of a panel:
#' a sample is kept only if it has exactly one row for every fill_plants level
#' in dd (by_x = FALSE) or for every fill_plants x treatment combination
#' (by_x = TRUE, for categorical settings run on the same samples).
#'
#' @param dd data.table with input_file, fill_plants and x.
#' @param by_x Logical. Also require every level of x. Default FALSE.
#' @param verbose Logical. Default TRUE.
#' @return Subset of dd.
pair_samples <- function(dd, by_x = FALSE, verbose = TRUE) {
  dd <- copy(dd)[, combo_key := if (by_x) paste(fill_plants, x) else fill_plants]
  n_need <- uniqueN(dd$combo_key)
  cover  <- dd[, .(n_combo = uniqueN(combo_key), n_row = .N), by = input_file]
  keep_files <- cover[n_combo == n_need & n_row == n_need, input_file]
  out <- dd[input_file %in% keep_files][, combo_key := NULL]
  # Balance check: every treatment level holds the same number of rows per
  # fill_plants level it contains (a level that IS a fill_plants value, as in
  # the filling-combination panel, contains only one), and both levels have the
  # same total.
  tab <- table(as.character(out$x), out$fill_plants)
  uneven_level <- apply(tab, 1, function(r) length(unique(r[r > 0])) > 1)
  if (ncol(tab) > 1 && (any(uneven_level) || length(unique(colSums(tab))) > 1)) {
    warning("fill_plants is not balanced across treatment levels after pairing.", call. = FALSE)
  }
  if (verbose) message("    [pair] ", length(keep_files), " of ", nrow(cover), " samples kept; rows per fill_plants: ",
                       paste(names(table(out$fill_plants)), table(out$fill_plants), sep = " = ", collapse = ", "))
  out
}

# ── DV versions ─────────────────────────────────────────────────────────────────
dv_versions <- list(
  abs_prop_error    = list(col = "abs_prop_error", signed = FALSE,
                           ylab = "Absolute proportional error"),
  signed_prop_error = list(col = "signed_prop_error", signed = TRUE,
                           ylab = "Signed proportional error"))

# ── Panel style (as 8-PlotSignificantEffects.R) ─────────────────────────────────
grad_cols <- c("#00ff2c", "#00fbff", "#9d01ff", "#ff0000")
grad_ramp <- c(colorRampPalette(grad_cols[1:2])(50), colorRampPalette(grad_cols[2:3])(100)[-1],
               colorRampPalette(grad_cols[3:4])(51)[-1])          # green (exact) -> red

#' Accuracy gradient behind a panel
#'
#' Unsigned: green at the bottom of the axis (0) to red at the top.
#' Signed: colour follows |error|, green at 0 and red at the largest |limit|.
#'
#' @param y_lim Numeric length-2 y limits of the panel.
#' @param signed Logical. Signed error axis.
#' @param n Integer. Raster resolution.
#' @return annotation_raster layer.
bg_layer <- function(y_lim, signed, n = 400) {
  ys  <- seq(y_lim[2], y_lim[1], length.out = n)              # raster row 1 = top
  mag <- if (signed) abs(ys) / max(abs(y_lim)) else (ys - y_lim[1]) / diff(y_lim)
  col <- grad_ramp[pmin(length(grad_ramp), floor(mag * (length(grad_ramp) - 1)) + 1)]
  annotation_raster(matrix(adjustcolor(col, alpha.f = 0.5), ncol = 1),
                    xmin = -Inf, xmax = Inf, ymin = y_lim[1], ymax = y_lim[2], interpolate = TRUE)
}
# Points, trend lines and statistics per fill_plants level: utils/fillTrends.R
panel_theme <- theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14, lineheight = 0.9),
        axis.title.x = element_text(size = 12), axis.title.y = element_blank(),
        axis.text = element_text(size = 8, colour = "grey40"),
        panel.grid = element_blank(),            # replaced by grid_layers() over the gradient
        legend.position = "none")

#' Semi-transparent white grid drawn as layers on top of the gradient
#'
#' The theme grid sits below the gradient raster and is hidden by it, so the
#' grid is drawn as hline / vline layers between the gradient and the data.
#' Minor lines fall halfway between major breaks.
#'
#' @param y_breaks Numeric. Major y breaks (also passed to the y scale).
#' @param x_breaks Numeric or NULL. Major x breaks of a continuous x axis; NULL
#'   for categorical axes (horizontal lines only).
#' @param alpha_major,alpha_minor Opacity of the white lines.
#' @return List of ggplot layers.
grid_layers <- function(y_breaks, x_breaks = NULL, alpha_major = 0.6, alpha_minor = 0.3) {
  mid <- function(b) if (length(b) > 1) head(b, -1) + diff(b) / 2 else numeric(0)
  major <- adjustcolor("white", alpha_major)
  minor <- adjustcolor("white", alpha_minor)
  out <- list(geom_hline(yintercept = mid(y_breaks), colour = minor, linewidth = 0.25),
              geom_hline(yintercept = y_breaks, colour = major, linewidth = 0.45))
  if (!is.null(x_breaks)) {
    out <- c(out, list(geom_vline(xintercept = mid(x_breaks), colour = minor, linewidth = 0.25),
                       geom_vline(xintercept = x_breaks, colour = major, linewidth = 0.45)))
  }
  out
}

#' Breaks inside a range (the breaks ggplot would choose by default)
#' @param lim Numeric length-2 limits.
#' @return Numeric breaks within lim.
inner_breaks <- function(lim) {
  b <- scales::breaks_extended(n = 5)(lim)
  b[b >= lim[1] & b <= lim[2]]
}

#' Background, grid and (signed axis) zero line shared by every panel
#' @param ctx List with y_lim and signed.
#' @param x_breaks Passed to grid_layers().
#' @return List of ggplot layers.
panel_base <- function(ctx, x_breaks = NULL) {
  out <- c(list(bg_layer(ctx$y_lim, ctx$signed)), grid_layers(inner_breaks(ctx$y_lim), x_breaks))
  if (ctx$signed) out <- c(out, list(geom_hline(yintercept = 0, linetype = "dashed",
                                                colour = "grey20", linewidth = 0.5)))
  out
}

#' Box panel for a categorical setting (one-way ANOVA in the label)
#'
#' @param dd data.table with x (factor), y, direction and fp_run.
#' @param title,xlab Panel title and x-axis label.
#' @param key Panel id for the stats table.
#' @param ctx List with dv, y_lim and signed (one DV version).
#' @return list(plot, stats).
box_panel <- function(dd, title, xlab, key, ctx) {
  fs <- fill_stats(dd, "cat", ctx$dv, key)
  dd <- copy(dd)[, `:=`(y_plot = y, x = droplevels(x))]
  pf <- point_fill(ctx$signed)
  p <- ggplot(dd, aes(x, y)) + panel_base(ctx) +
    box_layers(dd, pf, size = 1.4, alpha = 0.7) +
    scale_x_continuous(breaks = seq_len(nlevels(dd$x)), labels = levels(dd$x)) +
    annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
             fill = adjustcolor("white", 0.6), label = fs$label, lineheight = 1) +
    pf$scales + fp_shape + scale_y_continuous(breaks = inner_breaks(ctx$y_lim)) +
    coord_cartesian(ylim = ctx$y_lim, expand = FALSE, xlim = c(0.4, nlevels(dd$x) + 0.6)) +
    labs(title = title, x = xlab) + panel_theme
  list(plot = p, stats = fs$stats)
}

#' Scatter panel for a continuous variable (bivariate linear fit in the label)
#'
#' @inheritParams box_panel
#' @param x_ref Numeric or NULL. Optional x reference (dashed vertical line,
#'   kept in view), e.g. 0 for no shift or 1 for an unchanged ratio.
#' @return list(plot, stats).
lm_panel <- function(dd, title, xlab, key, ctx, x_ref = NULL) {
  dd <- dd[!is.na(x)]
  fs <- fill_stats(dd, "num", ctx$dv, key)
  tr <- trend_layers(dd)
  x_rng <- range(c(dd$x, x_ref))                                # keep the reference line in view
  x_lim <- x_rng + c(-1, 1) * 0.04 * diff(x_rng)
  x_br  <- inner_breaks(x_lim)
  pf <- point_fill(ctx$signed)
  p <- ggplot(dd, aes(x, y)) + panel_base(ctx, x_br)
  if (!is.null(x_ref)) p <- p + geom_vline(xintercept = x_ref, linetype = "dashed", colour = "grey20", linewidth = 0.5)
  p <- p +
    tr$band + geom_point(aes(fill = .data[[pf$var]], shape = fp_run, colour = fp_run), size = 1.6, stroke = 0.4,
                         alpha = 0.8) + tr$line +
    annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
             fill = adjustcolor("white", 0.6), label = fs$label, lineheight = 1) +
    pf$scales + fp_shape + scale_y_continuous(breaks = inner_breaks(ctx$y_lim)) +
    scale_x_continuous(breaks = x_br) +
    coord_cartesian(ylim = ctx$y_lim, expand = FALSE, xlim = x_lim) +
    labs(title = title, x = xlab) + panel_theme
  list(plot = p, stats = fs$stats)
}

#' Completeness-filter panel: one line per sample, from unfiltered to the strictest floor
#'
#' The trend is fitted within samples (one intercept per sample), so samples that
#' drop out at strict floors do not bend it. R2 is the within-sample share explained.
#'
#' @inheritParams box_panel
#' @return list(plot, stats).
filter_panel <- function(dd, title, xlab, key, ctx) {
  m0 <- lm(y ~ input_file, data = dd)
  m1 <- lm(y ~ input_file + x, data = dd)
  an <- anova(m0, m1)
  slope <- coef(m1)[["x"]]
  r2    <- 1 - deviance(m1) / deviance(m0)
  st <- data.table(dv = ctx$dv, panel = key, type = "lm within sample", n = nrow(dd), fill_plants = "FALSE",
                   eta2 = r2, F_value = an$F[2], p_value = an[["Pr(>F)"]][2], slope = slope, r2 = r2)
  lab <- sprintf("Not filled, within sample: slope = %s,  R2 = %.3f,  p = %s\nsamples per level: %s", signif(slope, 3), r2,
                 format(st$p_value, digits = 2), paste(dd[, .N, keyby = x]$N, collapse = " / "))
  tr <- data.table(x = range(dd$x))
  tr[, y := mean(dd[, mean(y) - slope * mean(x), by = input_file]$V1) + slope * x]
  x_br <- sort(unique(dd$x))
  pf <- point_fill(ctx$signed)
  p <- ggplot(dd, aes(x, y)) + panel_base(ctx, x_br) +
    geom_line(aes(group = input_file), colour = "grey25", linewidth = 0.3, alpha = 0.55) +
    geom_point(aes(fill = .data[[pf$var]], shape = fp_run, colour = fp_run), size = 1.6, stroke = 0.4, alpha = 0.8) +
    geom_line(data = tr, colour = fp_edge[["FALSE"]], linewidth = 1.9) +
    geom_line(data = tr, colour = fp_line[["FALSE"]], linewidth = 1) +
    annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 2.4, label.size = 0,
             fill = adjustcolor("white", 0.6), label = lab, lineheight = 1) +
    pf$scales + fp_shape + scale_y_continuous(breaks = inner_breaks(ctx$y_lim)) +
    scale_x_continuous(breaks = x_br, labels = c("Unfiltered", x_br[-1])) +
    coord_cartesian(ylim = ctx$y_lim, expand = FALSE, xlim = range(x_br) + c(-0.09, 0.05)) +
    labs(title = title, x = xlab) + panel_theme
  list(plot = p, stats = st)
}

# ── Sample sets ─────────────────────────────────────────────────────────────────
# main          every simulation test EXCEPT the organism-like samples
# organism_like roach-, beetle- and butterfly-like samples only (10 designs x 4
#               replicates, all from the baseline truth)
org_groups <- c("roach", "beetle", "butterfly")
sample_sets <- list(
  main          = list(rows = !d_all$organism_group %in% org_groups, file_tag = "",
                       caption = "All simulation tests except\nthe organism-like samples, down-sampled to equal numbers along each x axis"),
  organism_like = list(rows = d_all$organism_group %in% org_groups, file_tag = "organism_like_",
                       caption = "Organism-like samples only\n(roach-, beetle- and butterfly-like), down-sampled to equal numbers along each x axis"))

# Heterogeneously sampled data: SD over cells of the true per-cell completeness
# (observed / true species) above this. The completeness-filter panel uses only
# these samples: where every cell is nearly complete, a floor removes next to nothing.
het_min_sd <- 0.15

#' Completeness-filter panel data: heterogeneous samples, unfiltered and filtered
#'
#' x = 0 is the unfiltered run of the same sample (baseline settings); the other x
#' are the Chao1 floors. Not balanced over x: a sample without a result at a strict
#' floor (no cell left) stays in, and the fit is made within samples instead
#' (filter_panel()). A floor also drops cells under completeness_floor_min_records.
#'
#' @param data data.table of results.
#' @param verbose Logical. Default TRUE.
#' @return data.table with x.
filter_panel_data <- function(data, verbose = TRUE) {
  d_filt <- data[!is.na(completeness_floor) & comp_sd_true > het_min_sd][, x := completeness_floor]
  d_unf  <- balance_focal(data, character(0), verbose)[input_file %in% d_filt$input_file][, x := 0]
  stopifnot(!anyDuplicated(d_unf$input_file), all(d_filt$input_file %in% d_unf$input_file))
  if (verbose) message("    [filter] ", nrow(d_unf), " heterogeneous samples; with a result per floor: ",
                       paste(d_filt[, .N, keyby = x][, paste(x, N, sep = " = ")], collapse = ", "))
  rbind(d_unf, d_filt)
}

#' Panel data of one sample set (identical for both DV versions)
#'
#' Run settings: range filling and the completeness sweep.
#' Fit outcome: how the animal range-size log-normal moved away from the plant
#' prior, measured on the baseline-setting runs (both fill_plants levels).
#'
#' @param set_name Name in sample_sets.
#' @param verbose Logical. Default TRUE.
#' @return Named list of panel data.tables (fi, floor, nfilt, stage, dml, rsd).
build_panel_data <- function(set_name, verbose = TRUE) {
  set <- sample_sets[[set_name]]
  d_set <- d_all[set$rows]
  if (verbose) message("Panel data [", set_name, "]: ", nrow(d_set), " rows")
  d_sweep <- d_set[!is.na(completeness_floor)]                    # Chao1 completeness sweep (fill_plants = FALSE)
  d_fi <- balance_focal(d_set, c("fill_plants", "fill_animals"), verbose)
  d_fi[, x := factor(paste(fill_plants, fill_animals),
                     levels = c("FALSE FALSE", "FALSE TRUE", "TRUE FALSE", "TRUE TRUE"),
                     labels = c("None", "Animals", "Plants", "Animals\n& Plants"))]
  # Baseline settings, both fill_plants levels, paired by sample
  d_base_fp <- pair_samples(balance_focal(d_set, "fill_plants", verbose)[, x := input_file], verbose = verbose)
  pd <- list(fi = pair_samples(d_fi, by_x = TRUE, verbose),
       nfilt = copy(d_sweep)[, x := n_cells_filtered],
       stage = copy(d_base_fp)[, x := factor(fifelse(grepl("^active", delta_meanlog_status),
                                                     "Fitted", "Plant value\n(not estimable)"),
                                             levels = c("Fitted", "Plant value\n(not estimable)"))],
       dml   = copy(d_base_fp)[, x := delta_meanlog],
       rsd   = copy(d_base_fp)[, x := ratio_sdlog])
  # Equal numbers along the x axis; features = sample characteristics, not the error
  features <- c("n_grid_cells", "trueSpeciesRichness", "prop_species", "evenness_num", "log_records",
                "log_range", "chao2_completeness", "comp_mean", "comp_sd")
  rules <- list(fi = list(by = "level", strata = "input_file"), 
                stage = list(by = "level"))
  specs <- lapply(pd, function(dd) list(type = "num", dd = copy(dd)[, `:=`(
    evenness_num = as.numeric(sampling_evenness), log_records = log(total_observations),
    log_range = log(sample_mean_range_size))]))
  specs <- balance_specs(specs, rules, "input_file", features, verbose)
  out <- lapply(specs, `[[`, "dd")
  out$floor <- filter_panel_data(if (set_name == "main") d_all else d_set, verbose)  # main: every heterogeneous sample
  setattr(out, "balance", cbind(sample_set = set_name, balance_table(specs)))
  out
}

# ── Figure assembly (shared by both figures) ────────────────────────────────────
legend_h <- 1                                                    # height of the legend strip (inches)

#' Legend and caption strip drawn below the panels
#'
#' @param leg_plot ggplot from fill_legend_plot().
#' @param caption Character. Text below the legend.
#' @return A grob.
legend_strip <- function(leg_plot, caption) {
  leg_plot <- leg_plot +
    theme_void() + theme(legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal",
                         legend.key.width = unit(1.3, "cm"), legend.text = element_text(face = "bold", size = 11, margin = margin(l = 4, r = 12)))
  leg_gt <- ggplotGrob(leg_plot)                               # the guide grob itself, so it centres in its slot
  leg_i  <- which(grepl("guide-box", leg_gt$layout$name) &
                    !vapply(leg_gt$grobs, inherits, logical(1), "zeroGrob"))[1]
  foot <- textGrob(caption, gp = gpar(fontsize = 10, col = "grey30", lineheight = 1.05))
  arrangeGrob(leg_gt$grobs[[leg_i]], foot, ncol = 1, heights = unit(c(1.4, 1), "null"))
}

#' One figure row: header, y label on the left, then the panels
#'
#' @param grobs List of panel grobs.
#' @param row_head,ylab Character. Row header and y-axis label.
#' @return A grob.
panel_row <- function(grobs, row_head, ylab) {
  ylab_grob <- textGrob(ylab, rot = 90, gp = gpar(fontsize = 15))
  arrangeGrob(textGrob(row_head, gp = gpar(fontsize = 15, fontface = "bold", col = "grey20")),
              arrangeGrob(grobs = c(list(ylab_grob), grobs), nrow = 1,
                          widths = unit.c(unit(1, "cm"), rep(unit(1, "null"), length(grobs)))),
              ncol = 1, heights = unit.c(unit(0.8, "cm"), unit(1, "null")))
}

#' Save a figure as png, pdf and svg in out_dir
#'
#' @param fig Grob to draw.
#' @param stem File name without extension.
#' @param w,h Width and height in inches.
#' @param verbose Logical. Default TRUE.
save_figure <- function(fig, stem, w, h, verbose = TRUE) {
  for (ext in c("png", "pdf", "svg")) {
    f <- file.path(out_dir, paste0(stem, ".", ext))
    switch(ext,
           png = png(f, width = w, height = h, units = "in", res = 150),
           pdf = cairo_pdf(f, width = w, height = h),
           svg = svglite::svglite(f, width = w, height = h))
    grid.newpage(); grid.draw(fig); invisible(dev.off())
  }
  if (verbose) message("  wrote ", file.path(out_dir, paste0(stem, ".png / .pdf / .svg")))
}

#' Build, draw and save one version of the figure
#'
#' Layout (2 x 3): row 1 = AmAni run settings (range filling, completeness floor,
#' cells filtered); row 2 = fitted range-size distribution (meanlog fitted or
#' plant value, meanlog shift, sdlog ratio). Legend and caption below.
#'
#' @param dv_name Name in dv_versions ("abs_prop_error" or "signed_prop_error").
#' @param set_name Name in sample_sets.
#' @param pd Panel data from build_panel_data().
#' @param verbose Logical. Default TRUE.
#' @return data.table of panel statistics (with the DV and sample-set names).
plot_parameter_effects <- function(dv_name, set_name, pd, verbose = TRUE) {
  dv_spec <- dv_versions[[dv_name]]
  set     <- sample_sets[[set_name]]
  if (verbose) message("== ", set_name, " / ", dv_name, " ==")
  set_y <- function(dd) copy(dd)[, y := as.numeric(get(dv_spec$col))]

  # One y-scale for every panel, from the rows the panels show
  y_all <- unlist(lapply(pd, `[[`, dv_spec$col))
  y_lim <- if (dv_spec$signed) {
    span <- diff(range(y_all))
    c(min(y_all) - 0.04 * span, max(y_all) + 0.2 * span)
  } else c(0, max(y_all) * 1.18)
  ctx <- list(dv = dv_name, y_lim = y_lim, signed = dv_spec$signed)

  panels <- list(
    box_panel(set_y(pd$fi),    "Animal & Plant\nRange Filling", "Range filling combinations", "fill_interaction", ctx),
    filter_panel(set_y(pd$floor), "Completeness Filtering,\nUneven Sampling", "Chao1 completeness floor", "completeness_floor", ctx),
    lm_panel(set_y(pd$nfilt),  "Number of\nAnimal Cells Filtered", "log(number of cells filtered)", "n_cells_filtered", ctx),
    box_panel(set_y(pd$stage), "Animal Range-size\nMean Fitted", "Animal meanlog", "fit_stage", ctx),
    lm_panel(set_y(pd$dml),    "Shift in\nRange-size Mean", "Animal - plant meanlog", "delta_meanlog", ctx, x_ref = 0),
    lm_panel(set_y(pd$rsd),    "Ratio of\nRange-size S.D.", "Animal / plant sdlog", "ratio_sdlog", ctx, x_ref = 1))

  # ── Legend + caption (strip below the panels) ──
  leg_plot <- fill_legend_plot(dv_spec$signed)
  slot <- legend_strip(leg_plot, paste0(gsub("\n", " ", set$caption, fixed = TRUE),
    "\nCompleteness filtering: the ", uniqueN(pd$floor$input_file), " unevenly sampled ",
    if (set_name == "main") "samples of all tests, organism-like included" else "organism-like samples",
    " (SD of true cell completeness > ", het_min_sd, "), one line per sample, not down-sampled"))

  # ── Assemble: row header, then three panels with the y label on the left ──
  grobs <- lapply(panels, function(pn) ggplotGrob(pn$plot))
  row_heads <- c("AmAni run settings", "Fitted range-size distribution (baseline settings)")
  row_grobs <- lapply(1:2, function(k) panel_row(grobs[(3 * k - 2):(3 * k)], row_heads[k], dv_spec$ylab))
  fig <- arrangeGrob(grobs = c(row_grobs, list(slot)), ncol = 1,
                     heights = unit.c(unit(c(1, 1), "null"), unit(legend_h, "in")))

  save_figure(fig, paste0("sim_parameter_effects_", set$file_tag, dv_name),
              w = 1 / 2.54 + 3 * 4.2, h = 2 * (4.3 + 0.8 / 2.54) + legend_h, verbose = verbose)
  cbind(sample_set = set_name, rbindlist(lapply(panels, `[[`, "stats")))
}

panel_sets <- lapply(setNames(names(sample_sets), names(sample_sets)), build_panel_data)
fwrite(rbindlist(lapply(panel_sets, attr, "balance")), file.path(out_dir, "sim_parameter_effects_balance.csv"))
stats <- rbindlist(lapply(names(sample_sets), function(set_name)
  rbindlist(lapply(names(dv_versions), plot_parameter_effects, set_name = set_name, pd = panel_sets[[set_name]]))))
fwrite(stats, file.path(out_dir, "sim_parameter_effects_stats.csv"))
print(stats[, .(sample_set, dv, panel, fill_plants, n, eta2 = round(eta2, 3), p_value = signif(p_value, 2))])

# ══ Accuracy of the reconstructed range sizes ═══════════════════════════════════
# What fit_params actually changes: the Amazon-wide range-size distribution given
# to the modelled animals (and from there the extinction projections). For every
# run that distribution is rebuilt and compared with the true range sizes of the
# organism the sample was drawn from: mean, spread, skewness, narrow-ranged and
# widespread species, and the whole distribution. Reconstruction, descriptors and
# panels are in utils/rangeSizeAccuracy.R (shared with the bird figure,
# 6-GroundTruthTesting/scripts/10_plotRangeSizeAccuracy.R). No model reruns.
#
# Two figures:
#   rangeSize_accuracy_byFauna           truths varying in endemism or richness
#   rangeSize_accuracy_controlledFauna   baseline truth. It was itself simulated from
#     the unfilled plant range sizes with fit_params = amplitude, so with unfilled
#     plants "None (plant shape)" is near-exact there by construction.
# The other truths are resampled from the baseline truth, so every true range is on
# the unfilled scale: compare settings WITHIN a fill_plants level, not filled
# against unfilled. Both sample sets are pooled.

source("./5-SensitivityTesting/scripts/utils/rangeSizeAccuracy.R")
truth_dir       <- "./5-SensitivityTesting/output/trueDatasets"
baseline_truth  <- "./5-SensitivityTesting/data/simFromPlant/simulatedOccurencesForAnimal.rds"
truth_freq_file <- file.path(out_dir, "sim_truth_range_sizes.csv")

#' True range-size frequencies of the truth organisms
#'
#' Counted once per truth file and kept in truth_freq_file (truth files carry a
#' timestamp in their name, so a new truth set is a new entry).
#'
#' @param truth_names Character. "baseline" or truth file names without .RData.
#' @param verbose Logical. Default TRUE.
#' @return data.table: truth, num_grid_cells, n (species of that range size).
get_truth_range_sizes <- function(truth_names, verbose = TRUE) {
  truth_freq <- if (file.exists(truth_freq_file)) fread(truth_freq_file) else NULL
  for (tn in setdiff(truth_names, truth_freq$truth)) {
    if (verbose) message("  counting true range sizes: ", tn)
    if (tn == "baseline") {
      truth_data <- readRDS(baseline_truth)
    } else {
      truth_env  <- new.env()
      truth_obj  <- load(file.path(truth_dir, paste0(tn, ".RData")), envir = truth_env)
      truth_data <- get(truth_obj[1], envir = truth_env)
    }
    species_col <- if ("species" %in% names(truth_data)) "species" else "scientificName"
    pairs  <- unique(data.table(species = as.character(truth_data[[species_col]]), grid_id = truth_data$grid_id))
    ranges <- pairs[, .(num_grid_cells = .N), by = species]
    truth_freq <- rbind(truth_freq, ranges[, .(truth = tn, n = .N), by = num_grid_cells][
      order(num_grid_cells), .(truth, num_grid_cells, n)])
    fwrite(truth_freq, truth_freq_file)
  }
  truth_freq[truth %in% truth_names]
}

#' Truth organism each run was sampled from
#'
#' Same rule as truth_set_stamp() in AmAni.testParamsSim.R: KEEP EQUAL. Scenarios
#' named "<Endemism|Richness>.<level>-..." use the newest truth file of that
#' level written at or before the sample; all others use the baseline truth.
#'
#' @param scenario,input_file Columns of the results table.
#' @return Character vector: "baseline" or a truth file name without .RData.
find_truth_name <- function(scenario, input_file) {
  truth_files  <- sub("\\.RData$", "", list.files(truth_dir, pattern = "\\.sample_[0-9_]+\\.RData$"))
  truth_stamps <- sub("^.*\\.sample_", "", truth_files)
  sample_stamp <- sub("^.*\\.sample_([0-9]{8}_[0-9]{6})\\.RData$", "\\1", input_file)
  out <- rep("baseline", length(scenario))
  for (i in grep("^(Endemism|Richness)\\.", scenario)) {
    parts <- strsplit(sub("-.*$", "", scenario[i]), ".", fixed = TRUE)[[1]]
    ok <- startsWith(truth_files, paste0(parts[2], ".", parts[1], ".sample_")) & truth_stamps <= sample_stamp[i]
    out[i] <- if (any(ok)) truth_files[ok][which.max(rank(truth_stamps[ok]))] else NA_character_
  }
  out
}

#' Range-size accuracy of every run of the fit_params axis
#'
#' @param verbose Logical. Default TRUE.
#' @return list from add_range_accuracy(); runs also hold truth and truth_type.
build_range_data <- function(verbose = TRUE) {
  dd <- balance_focal(d_all, c("fit_params", "fill_plants"), verbose)
  dd[, x := fit_params]
  dd <- pair_samples(dd, by_x = TRUE, verbose)
  dd[, truth := find_truth_name(scenario, input_file)]
  if (anyNA(dd$truth)) {
    warning(sum(is.na(dd$truth)), " runs dropped: truth dataset not found.", call. = FALSE)
    dd <- dd[!is.na(truth)]
  }
  dd[, truth_type := fifelse(truth == "baseline", "baseline", sub("\\..*$", "", scenario))]
  truth_freq <- get_truth_range_sizes(unique(dd$truth), verbose)
  truth_list <- lapply(split(truth_freq, by = "truth"), function(d) list(x = d$num_grid_cells, n = d$n))
  plant_list <- lapply(c("FALSE" = "FALSE", "TRUE" = "TRUE"), load_plant_ranges, results_file = file.path(res_dir, "p_df_analysis.csv"))
  add_range_accuracy(dd[, .(input_file, scenario, truth, truth_type, fit_params, fill_plants, delta_meanlog, ratio_sdlog)],
                     truth_list, plant_list, verbose)
}

message("== range-size accuracy ==")
range_acc <- build_range_data()
range_versions <- list(
  list(stem = "rangeSize_accuracy_byFauna", types = c("Endemism", "Richness"),
       note = "Simulated samples of truths varying in endemism\nor richness. All true ranges are on the unfilled\nscale: compare settings within a fill level, not\nfilled against unfilled."),
  list(stem = "rangeSize_accuracy_controlledFauna", types = "baseline",
       ref_label = "Reference:\nexact by\nconstruction",
       note = "Simulated samples of the baseline truth, which was\nsimulated from unfilled plant ranges with their shape\nunchanged: that combination is a reference, not a test."))
for (rv in range_versions) {
  keep <- range_acc$runs$truth_type %in% rv$types
  acc  <- list(runs = range_acc$runs[keep], profile = range_acc$profile[keep, , drop = FALSE])
  rf   <- range_figure(acc, paste0("n = ", uniqueN(acc$runs$input_file), " samples, each run with every setting.\n", rv$note), rv$ref_label)
  save_figure(rf$fig, rv$stem, w = rf$w, h = rf$h)
}

range_stats <- rbind(summarise_range_accuracy(copy(range_acc$runs)[truth_type != "baseline"][, truth_type := "Endemism + Richness"],
                                              c("truth_type", "fill_plants", "fit_params")),
                     summarise_range_accuracy(range_acc$runs, c("truth_type", "fill_plants", "fit_params")))
fwrite(range_stats, file.path(out_dir, "rangeSize_accuracy_stats.csv"))
fwrite(range_acc$runs, file.path(out_dir, "rangeSize_accuracy_data.csv"))
print(dcast(range_stats, truth_type + fill_plants + fit_params ~ factor(measure, levels = names(range_measures)),
            value.var = "median")[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
