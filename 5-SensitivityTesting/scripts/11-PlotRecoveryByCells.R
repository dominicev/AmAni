# 11-PlotRecoveryByCells.R - recovery of the total expected richness against the
# number of cells sampled, coloured by how clustered the cells are
#
# Companion of total_expected_species_recovery (7-PredictiveModel.R Section 4e):
# same runs, y axis and intervals; x = number of grid cells sampled (log axis),
# colour = measured cell spacing instead of comp_spread.
#
# Clustering = spacing_ratio of 8-PlotSignificantEffects.R: mean nearest-neighbour
# distance of the sampled cells / the same for as many cells drawn at random
# (1 = random, < 1 = clustered). Samples of the whole grid are 1 by definition.
#
# Also draws both figures as one with 4 panels, without the rolling error lines:
# top row = completeness (x) and comp_spread (colour), bottom row = cells sampled
# and spacing ratio.
#
# Input : results/p_total_expected_species.csv, p_df_analysis.csv,
#         p_significant_effects/sim_sample_spacing.csv (cache; missing samples
#         are computed from output/sampleDatasets_abund and added)
# Output: results/p_model_plots/total_expected_species_recovery_by_cells.svg / .png
#         results/p_model_plots/total_expected_species_recovery_4panel.svg / .png
#         results/p_total_expected_rolling_accuracy_by_cells.csv
# Usage : after 7-PredictiveModel.R, from the project root
suppressMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
if (exists(".amani_wd")) setwd(.amani_wd)
if (!file.exists("AmAni.manager.R")) stop("Run from the AmAni project root.")
step_dir <- "5-SensitivityTesting"
res_dir  <- file.path(step_dir, "results")

# --- Runs, number of cells ----------------------------------------------------
pdat    <- fread(file.path(res_dir, "p_total_expected_species.csv"))
# Same jitter as script 7: same seed and row order, so draw it before any merge
set.seed(4172)
pdat[, comp_median_j := comp_median + runif(.N, -0.02, 0.02)]
samples <- unique(fread(file.path(res_dir, "p_df_analysis.csv"))[
  , .(input_file, comp_spread, n_cells = round(exp(n_grid_cells)))])   # stored as log
stopifnot(!anyDuplicated(samples$input_file), all(pdat$input_file %in% samples$input_file))
samples <- samples[input_file %in% pdat$input_file]

# --- Cell clustering ----------------------------------------------------------
# compute_sample_spacing() is defined inside script 8, which runs a full analysis
# when sourced; evaluate only that definition so there is one copy of the method.
exprs  <- parse(file.path(step_dir, "scripts/8-PlotSignificantEffects.R"), encoding = "UTF-8")
is_def <- vapply(exprs, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                   identical(e[[2]], as.name("compute_sample_spacing")), logical(1))
stopifnot(sum(is_def) == 1)
eval(exprs[[which(is_def)]])

n_grid_total <- 10673
spacing <- compute_sample_spacing(samples[n_cells < n_grid_total, input_file],
                                  samp_dir   = file.path(step_dir, "output/sampleDatasets_abund"),
                                  truth_dir  = file.path(step_dir, "output/trueDatasets"),
                                  cache_file = file.path(res_dir, "p_significant_effects/sim_sample_spacing.csv"))
samples[spacing, `:=`(spacing_ratio = i.spacing_ratio, n_cells_file = i.n_cells), on = "input_file"]
samples[n_cells == n_grid_total, spacing_ratio := 1]
stopifnot(!anyNA(samples$spacing_ratio), samples[!is.na(n_cells_file), all(n_cells == n_cells_file)])
pdat <- merge(pdat, samples[, .(input_file, n_cells, spacing_ratio, comp_spread)], by = "input_file")

# --- Proportional error (as in script 7) --------------------------------------
pdat[, prop_err     := total_expected_species / trueSpeciesRichness - 1]
pdat[, prop_err_lwr := total_expected_lwr / trueSpeciesRichness - 1]
pdat[, prop_err_upr := fifelse(is.na(total_expected_upr), Inf, total_expected_upr) / trueSpeciesRichness - 1]
n_no_total <- pdat[!is.finite(prop_err), .N]
pdat <- pdat[is.finite(prop_err)]
message("Runs plotted: ", nrow(pdat), " (", n_no_total, " without a total left out)")

# Designs use a few fixed numbers of cells: jitter on the log axis
set.seed(4172)
pdat[, n_cells_j := n_cells * 10^runif(.N, -0.035, 0.035)]
pdat <- pdat[sample(.N)]                                         # random draw order

# --- Rolling error ------------------------------------------------------------
# Mean and median of the runs within a factor roll_factor of each number of
# cells. Windows with < roll_min_runs are NA, so lines break where runs are lacking.
roll_factor   <- 1.5
roll_min_runs <- 10
roll_at <- 10^seq(log10(min(pdat$n_cells)), log10(max(pdat$n_cells)), length.out = 150)
rolling <- rbindlist(lapply(c(FALSE, TRUE), function(fp) {
  d <- pdat[fill_plants == fp]
  rbindlist(lapply(roll_at, function(x) {
    e  <- d[abs(log(n_cells / x)) <= log(roll_factor) + 1e-9, prop_err]
    ok <- length(e) >= roll_min_runs
    data.table(fill_plants = fp, n_cells = x, n_runs = length(e), statistic = c("Mean", "Median"),
               prop_err = if (ok) c(mean(e), median(e)) else NA_real_,
               roll_factor = roll_factor, roll_min_runs = roll_min_runs)
  }))
}))
fwrite(rolling, file.path(res_dir, "p_total_expected_rolling_accuracy_by_cells.csv"))

# --- Figure -------------------------------------------------------------------
# Linear from -1 to 1, logarithmic above 1 (as in script 7)
y_trans <- scales::trans_new("lin_log",
                             transform = function(y) ifelse(y > 1, 1 + log(pmax(y, 1)), y),
                             inverse   = function(t) ifelse(t > 1, exp(t - 1), t))

recovery_plot <- ggplot(pdat, aes(n_cells_j, prop_err, color = spacing_ratio)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
  geom_linerange(aes(ymin = prop_err_lwr, ymax = prop_err_upr), alpha = 0.3) +
  geom_point(size = 1.5, alpha = 0.6) +
  geom_line(data = rolling, aes(n_cells, prop_err, linetype = statistic),
            inherit.aes = FALSE, color = "#D7301F", linewidth = 0.9, na.rm = TRUE) +
  scale_linetype_manual(values = c(Mean = "solid", Median = "11"),
                        name = paste0("Rolling error\n(cells within \u00d7/\u00f7", roll_factor, ")")) +
  facet_wrap(~ fill_plants, labeller = label_both) +
  scale_x_log10(breaks = c(5, 20, 100, 500, 2000, 10000),
                labels = function(b) format(b, big.mark = ",", trim = TRUE, scientific = FALSE)) +
  scale_y_continuous(trans = y_trans, breaks = c(-1, -0.5, 0, 0.5, 1, 2, 5, 10, 20, 50, 100),
                     labels = function(b) format(b, trim = TRUE, drop0trailing = TRUE)) +
  # Ratios above 1 (chance, few cells) take the colour of 1
  scale_color_viridis_c(option = "cividis", limits = c(0, 1), oob = scales::squish,
                        breaks = c(0, 0.25, 0.5, 0.75, 1),
                        labels = c("0 (clustered)", "0.25", "0.50", "0.75", "\u2265 1 (random)")) +
  guides(color = guide_colorbar(order = 1), linetype = guide_legend(order = 2)) +
  labs(x = "Number of cells sampled (log scale, jittered)",
       y = "Proportional error of the predicted total\n(estimate / true richness \u2212 1)",
       color = "Cell spacing ratio",
       title = "Recovery of total expected species by number of cells sampled (log-ratio model)",
       subtitle = paste0("Lines = 95% PI (lower \u2265 observed richness; ",
                         "upper capped at max(6\u00d7 best_estimate, total)); dashed = true richness.\n",
                         "Spacing ratio = nearest-neighbour distance of the sampled cells / that of randomly drawn cells. ",
                         "Y axis linear to 1, logarithmic above.")) +
  theme_minimal(base_size = 11) +
  theme(plot.subtitle = element_text(size = 9.5))

for (ext in c("svg", "png")) {
  ggsave(file.path(res_dir, "p_model_plots", paste0("total_expected_species_recovery_by_cells.", ext)),
         recovery_plot, width = 10.5, height = 6, dpi = 150)
}

# --- 4-panel figure: completeness (top) and cells sampled (bottom) ------------
#' One row of the 4-panel figure (fill_plants FALSE | TRUE), no rolling lines
#'
#' @param x_var,color_var Character. Columns of pdat.
#' @param x_lab,color_lab Character. Axis and legend titles.
#' @param x_scale,color_scale ggplot2 scales.
#' @return ggplot object.
recovery_row <- function(x_var, color_var, x_lab, color_lab, x_scale, color_scale) {
  ggplot(pdat, aes(.data[[x_var]], prop_err, color = .data[[color_var]])) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
    geom_linerange(aes(ymin = prop_err_lwr, ymax = prop_err_upr), alpha = 0.3) +
    geom_point(size = 1.5, alpha = 0.6) +
    facet_wrap(~ fill_plants, labeller = label_both) +
    x_scale + color_scale +
    scale_y_continuous(trans = y_trans, breaks = c(-1, -0.5, 0, 0.5, 1, 2, 5, 10, 20, 50, 100),
                       labels = function(b) format(b, trim = TRUE, drop0trailing = TRUE)) +
    labs(x = x_lab, color = color_lab,
         y = "Proportional error of the predicted total\n(estimate / true richness \u2212 1)") +
    theme_minimal(base_size = 11)
}
row_comp <- recovery_row("comp_median_j", "comp_spread",
                         "Median Chao1 cell completeness (jittered)", "Completeness spread\n(comp_spread)",
                         scale_x_continuous(), scale_color_viridis_c(option = "cividis"))
row_cells <- recovery_row("n_cells_j", "spacing_ratio",
                          "Number of cells sampled (log scale, jittered)", "Cell spacing ratio",
                          recovery_plot$scales$get_scales("x"), recovery_plot$scales$get_scales("colour"))
panel4 <- row_comp / row_cells +
  plot_annotation(
    tag_levels = "A",
    title = "Recovery of total expected species (log-ratio model)",
    subtitle = paste0("Lines = 95% PI (lower \u2265 observed richness; ",
                      "upper capped at max(6\u00d7 best_estimate, total)); dashed = true richness.\n",
                      "Spacing ratio = nearest-neighbour distance of the sampled cells / that of randomly drawn cells. ",
                      "Y axis linear to 1, logarithmic above."),
    theme = theme(plot.subtitle = element_text(size = 9.5)))
for (ext in c("svg", "png")) {
  ggsave(file.path(res_dir, "p_model_plots", paste0("total_expected_species_recovery_4panel.", ext)),
         panel4, width = 10.5, height = 10.5, dpi = 150)
}

print(pdat[, .(runs = .N, median_err = round(median(prop_err), 2), mean_err = round(mean(prop_err), 2),
               med_abs_err = round(median(abs(prop_err)), 2), spacing = round(median(spacing_ratio), 2)),
           keyby = .(fill_plants, n_cells)])
print(pdat[, .(runs = .N, median_err = round(median(prop_err), 2), med_abs_err = round(median(abs(prop_err)), 2)),
           keyby = .(fill_plants, small = n_cells <= 50, clustered = spacing_ratio < 0.6)])
