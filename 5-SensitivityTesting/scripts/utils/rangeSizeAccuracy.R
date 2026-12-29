# rangeSizeAccuracy.R — accuracy of the range-size distribution given to the animals
#
# Shared by 5-SensitivityTesting/scripts/9-PlotParameterEffects.R (simulations) and
# 6-GroundTruthTesting/scripts/10_plotRangeSizeAccuracy.R (birds), so both figures
# use the same reconstruction, descriptors and panels.
#
# The distribution a run gives its animals is rebuilt from the fitted delta_meanlog
# and ratio_sdlog and the plant range sizes (no model rerun), then compared with the
# true one. A right mean can hide a wrong spread or wrong tails, so several
# descriptors of LOG range size (grid cells) are compared:
#   mean       geometric mean, reconstructed / true
#   sd         S.D. of log range size, reconstructed / true (> 1 = too spread out)
#   skew       skewness of log range size, reconstructed - true. The shifted
#              distribution is a log-normal cut off below 1 cell and above the grid
#              size, so its skewness follows from the fitted mean and spread.
#   narrow     share of species in <= narrow_cells cells, reconstructed - true
#              (percentage points)
#   p90        90th percentile range size, reconstructed / true (widespread species)
#   fold       typical fold error over the whole distribution: exp of the mean
#              absolute difference in log range size between species of equal rank
#   profile    reconstructed / true range size at every percentile (medians of runs)
#
# Sizes are those assigned to the species BEFORE ranges are grown on the map. A size
# above the number of grid cells is set to the grid size here; the map simulation
# leaves such species out (simulate loop of SimulateScaledRichness.R).
#
# The calling script supplies the style: bg_layer(), grid_layers(), fp_shape and
# panel_theme.

narrow_cells  <- 10L
profile_probs <- seq(0.01, 0.99, by = 0.01)
fit_levels <- c("amplitude", "amplitude, meanlog", "amplitude, sdlog", "amplitude, meanlog, sdlog")
# Amplitude is fitted in every setting but sets the number of species, not their range
# sizes, so the labels name only the range-size parameters
fit_labels <- c("None\n(plant shape)", "Mean", "S.D.", "Mean, S.D.")

# type: "ratio" = difference of logs, drawn on a log2 axis; "diff" = plain difference;
# "fold" = as ratio, never below 1
range_measures <- list(
  mean   = list(col = "log_ratio",   type = "ratio", title = "Mean\n(geometric)",          ylab = "Reconstructed / true range mean"),
  sd     = list(col = "log_sd",      type = "ratio", title = "Spread\n(S.D. of log size)", ylab = "Reconstructed / true range S.D."),
  skew   = list(col = "skew_diff",   type = "diff",  title = "Skewness\n(of log size)",    ylab = "Reconstructed - true range skewness"),
  narrow = list(col = "narrow_diff", type = "diff",  title = paste0("Narrow-ranged Species\n(", narrow_cells, " cells or fewer)"),
                ylab = "Reconstructed - true share\nof narrow-ranged species (% points)"),
  p90    = list(col = "log_p90",     type = "ratio", title = "Widespread Species\n(90th percentile)", ylab = "Reconstructed / true\n90th-percentile range size"),
  fold   = list(col = "log_fold",    type = "fold",  title = "Whole Distribution\n(typical fold error)", ylab = "Fold error in range size (1 = exact)"))

# ── Reconstruction ──────────────────────────────────────────────────────────────

#' Bin range sizes the way the model does
#'
#' Same binning as simulateScaledSpeciesRichness() (SimulateScaledRichness.R):
#' KEEP EQUAL. Sizes up to 50 cells are kept, larger ones go into 80 log bins.
#'
#' @param pd data.table with num_grid_cells and n.
#' @return data.table, ascending.
bin_range_sizes <- function(pd) {
  pd_small <- pd[num_grid_cells <= 50, .(num_grid_cells, n)]
  pd_large <- pd[num_grid_cells > 50]
  if (nrow(pd_large) > 0) {
    log_edges <- exp(seq(log(50), log(max(pd$num_grid_cells) + 1), length.out = 81))
    pd_large[, bin_id := findInterval(num_grid_cells, log_edges, rightmost.closed = TRUE)]
    pd_large <- pd_large[, .(num_grid_cells = round(median(num_grid_cells)), n = sum(n)), by = bin_id][, .(num_grid_cells, n)]
  }
  rbind(pd_small, pd_large)[order(num_grid_cells)]
}

# First day of the maximum-likelihood fit and redraw shift. Older runs used the
# least-squares fit and the old warp, which this file no longer reproduces.
ml_shift_since <- as.POSIXct("2026-12-29 11:00:00")

#' Plant range sizes used by the model
#'
#' @param fill_plants "TRUE" or "FALSE".
#' @param results_file Results table the runs come from; a newer plant cache gives
#'   a warning, as the runs may then have used other plant data.
#' @param cache_dir Folder of the plant-side caches.
#' @param runs_since POSIXct. Date of the oldest run in the table; a warning is given
#'   if it is before ml_shift_since. The default, the date of the table, misses old
#'   runs in a table that was rewritten later, so pass the run date where it is known.
#' @return list: x, n (binned range sizes and species), pd (unbinned table), fit
#'   (log-normal fit of the unbinned table) and grid_ids.
load_plant_ranges <- function(fill_plants, results_file, cache_dir = "./1-FilteringPlantData/output",
                              runs_since = file.mtime(results_file)) {
  if (!exists("shift_lognormal_extent", mode = "function")) {
    source(file.path(cache_dir, "../../2-ModellingAnimals/scripts/utils/fitLognormalExtent.R"))
  }
  cache_file <- file.path(cache_dir, paste0("plant_side_", if (fill_plants == "TRUE") "filled" else "unfilled", "_cache.rds"))
  if (file.mtime(cache_file) > file.mtime(results_file)) {
    warning(basename(cache_file), " is newer than ", basename(results_file), ": the runs may have used other plant data.", call. = FALSE)
  }
  if (runs_since < ml_shift_since) {
    warning(basename(results_file), " has runs from before the maximum-likelihood range-size fit (2026-12-29): they used the old ",
            "shift, so the range sizes rebuilt here are not the ones they gave the animals. Rerun them first.", call. = FALSE)
  }
  plant_side <- readRDS(cache_file)
  pd       <- as.data.table(plant_side$plant_distribution)[, .(num_grid_cells, n)]
  grid_ids <- unique(plant_side$grid_sf$grid_id)
  binned   <- bin_range_sizes(pd)
  list(x = binned$num_grid_cells, n = binned$n, pd = pd, grid_ids = grid_ids,
       fit = fit_plant_extent_staged(pd$num_grid_cells, pd$n, n_cells = length(grid_ids)))
}

#' Range-size distribution the model gives the animals
#'
#' Same shape shift as simulateScaledSpeciesRichness() (shift_lognormal_extent()
#' in fitLognormalExtent.R): KEEP EQUAL. The species total (scaling factor) is
#' left out because it does not change the shape.
#'
#' @param plant list from load_plant_ranges().
#' @param delta_ml,ratio_sd Fitted delta_meanlog and ratio_sdlog of the run.
#' @return list: x (range sizes, ascending, at most the grid size), n (plant
#'   species) and share_over (share of species assigned more than the grid).
reconstruct_ranges <- function(plant, delta_ml, ratio_sd) {
  x <- plant$x; n <- plant$n
  n_grid <- length(plant$grid_ids)
  if (delta_ml != 0 || ratio_sd != 1) {
    shifted <- shift_lognormal_extent(plant$pd$num_grid_cells, plant$pd$n, delta_ml, ratio_sd,
                                      n_cells = n_grid, fit = plant$fit)
    binned  <- bin_range_sizes(as.data.table(shifted$table))
    x <- binned$num_grid_cells; n <- binned$n
  }
  list(x = pmin(x, n_grid), n = n, share_over = sum(n[x > n_grid]) / sum(n))
}

# OLD reconstruction, for runs made before 2026-12-29 (least-squares fit, old warp)
# #' Plant range sizes as binned by the model
# #'
# #' Same binning as simulateScaledSpeciesRichness() (SimulateScaledRichness.R):
# #' KEEP EQUAL. Sizes up to 50 cells are kept, larger ones go into 80 log bins.
# #'
# #' @param fill_plants "TRUE" or "FALSE".
# #' @param results_file Results table the runs come from; a newer plant cache gives
# #'   a warning, as the runs may then have used other plant data.
# #' @param cache_dir Folder of the plant-side caches.
# #' @return list: x, n (binned range sizes and species), ref_ml (mean log range size
# #'   of the unbinned distribution, the pivot of the shape shift) and grid_ids.
# load_plant_ranges <- function(fill_plants, results_file, cache_dir = "./1-FilteringPlantData/output") {
#   cache_file <- file.path(cache_dir, paste0("plant_side_", if (fill_plants == "TRUE") "filled" else "unfilled", "_cache.rds"))
#   if (file.mtime(cache_file) > file.mtime(results_file)) {
#     warning(basename(cache_file), " is newer than ", basename(results_file), ": the runs may have used other plant data.", call. = FALSE)
#   }
#   plant_side <- readRDS(cache_file)
#   pd <- as.data.table(plant_side$plant_distribution)[, .(num_grid_cells, n)]
#   ref_ml    <- sum(pd$n * log(pd$num_grid_cells)) / sum(pd$n)
#   pd_small  <- pd[num_grid_cells <= 50]
#   pd_large  <- pd[num_grid_cells > 50]
#   if (nrow(pd_large) > 0) {
#     log_edges <- exp(seq(log(50), log(max(pd$num_grid_cells) + 1), length.out = 81))
#     pd_large[, bin_id := findInterval(num_grid_cells, log_edges, rightmost.closed = TRUE)]
#     pd_large <- pd_large[, .(num_grid_cells = round(median(num_grid_cells)), n = sum(n)), by = bin_id][, .(num_grid_cells, n)]
#   }
#   pd <- rbind(pd_small, pd_large)[order(num_grid_cells)]
#   list(x = pd$num_grid_cells, n = pd$n, ref_ml = ref_ml, grid_ids = unique(plant_side$grid_sf$grid_id))
# }
#
# #' Range-size distribution the model gives the animals
# #'
# #' Same shape shift as simulateScaledSpeciesRichness(): KEEP EQUAL. The species
# #' total (scaling factor) is left out because it does not change the shape.
# #'
# #' @param plant list from load_plant_ranges().
# #' @param delta_ml,ratio_sd Fitted delta_meanlog and ratio_sdlog of the run.
# #' @return list: x (range sizes, ascending, may repeat, at most the grid size), n
# #'   (plant species) and share_over (share of species assigned more than the grid).
# reconstruct_ranges <- function(plant, delta_ml, ratio_sd) {
#   x <- plant$x; n <- plant$n
#   if (delta_ml != 0 || ratio_sd != 1) {
#     x_new  <- pmax(1, exp(plant$ref_ml + delta_ml + (log(plant$x) - plant$ref_ml) * ratio_sd))
#     x_low  <- floor(x_new)
#     w_high <- x_new - x_low
#     x <- c(x_low, x_low + 1); n <- c(plant$n * (1 - w_high), plant$n * w_high)
#     ord <- order(x); x <- x[ord]; n <- n[ord]
#   }
#   n_grid <- length(plant$grid_ids)
#   list(x = pmin(x, n_grid), n = n, share_over = sum(n[x > n_grid]) / sum(n))
# }

# ── Comparison ──────────────────────────────────────────────────────────────────

#' Descriptors of a range-size distribution (log scale)
#' @param d List with x (ascending range sizes) and n (species, may be fractional).
#' @return list: mean, sd, skew (NA if every range is equal), narrow (share) and q
#'   (log range size at profile_probs).
describe_ranges <- function(d) {
  w <- d$n / sum(d$n); lx <- log(d$x)
  m <- sum(w * lx); s <- sqrt(sum(w * (lx - m)^2))
  q <- lx[pmin(findInterval(profile_probs - 1e-9, cumsum(w)) + 1L, length(lx))]     # smallest size reaching each share
  list(mean = m, sd = s, skew = if (s > 1e-8) sum(w * (lx - m)^3) / s^3 else NA_real_,
       narrow = sum(w[d$x <= narrow_cells]), q = q)
}

#' Compare two range-size distributions
#'
#' @param recon,truth Lists with x (ascending range sizes) and n (species).
#' @return list: measures (named numeric, the columns of range_measures plus
#'   share_over) and profile (log reconstructed / true size at profile_probs).
compare_ranges <- function(recon, truth) {
  dr <- describe_ranges(recon); dt <- describe_ranges(truth)
  # Area between the two cumulative curves over log range size (= mean absolute
  # difference in log range size between species of equal rank)
  cum_at <- function(d, at) c(0, cumsum(d$n) / sum(d$n))[findInterval(at, d$x) + 1]
  x_all  <- sort(unique(c(recon$x, truth$x)))
  gap    <- abs(cum_at(recon, x_all) - cum_at(truth, x_all))
  list(measures = c(log_ratio = dr$mean - dt$mean,
                    log_sd = if (dr$sd > 1e-8 && dt$sd > 1e-8) log(dr$sd / dt$sd) else NA_real_,
                    skew_diff = dr$skew - dt$skew, narrow_diff = 100 * (dr$narrow - dt$narrow),
                    log_p90 = dr$q[which.min(abs(profile_probs - 0.9))] - dt$q[which.min(abs(profile_probs - 0.9))],
                    log_fold = sum(head(gap, -1) * diff(log(x_all))), share_over = recon$share_over),
       profile = dr$q - dt$q)
}

#' Range-size accuracy of a table of runs
#'
#' @param dd data.table of runs: fill_plants ("TRUE" / "FALSE"), delta_meanlog,
#'   ratio_sdlog, fit_params and truth (a name of truth_list).
#' @param truth_list Named list of true distributions (x ascending, n).
#' @param plant_list List from load_plant_ranges(), named "FALSE" and "TRUE".
#' @param verbose Logical. Default TRUE.
#' @return list: runs (dd with the measures added) and profile (matrix, runs x
#'   profile_probs).
add_range_accuracy <- function(dd, truth_list, plant_list, verbose = TRUE) {
  if (verbose) message("  comparing range sizes of ", nrow(dd), " runs with ", uniqueN(dd$truth), " truths")
  stopifnot(all(dd$truth %in% names(truth_list)), !anyNA(dd$delta_meanlog), !anyNA(dd$ratio_sdlog))
  cmp <- lapply(seq_len(nrow(dd)), function(i)
    compare_ranges(reconstruct_ranges(plant_list[[dd$fill_plants[i]]], dd$delta_meanlog[i], dd$ratio_sdlog[i]),
                   truth_list[[dd$truth[i]]]))
  list(runs = cbind(dd, as.data.table(do.call(rbind, lapply(cmp, `[[`, "measures")))),
       profile = do.call(rbind, lapply(cmp, `[[`, "profile")))
}

#' Medians and quartiles of every measure
#'
#' @param runs data.table from add_range_accuracy().
#' @param by Character. Grouping columns.
#' @return data.table, one row per group x measure. Ratios and folds are back on
#'   the natural scale (1 = exact); differences are 0 when exact.
summarise_range_accuracy <- function(runs, by) {
  rbindlist(lapply(names(range_measures), function(k) {
    ms   <- range_measures[[k]]
    back <- if (ms$type == "diff") identity else exp
    runs[!is.na(get(ms$col)), .(measure = k, n = .N, median = back(median(get(ms$col))),
                                q25 = back(quantile(get(ms$col), 0.25)), q75 = back(quantile(get(ms$col), 0.75))), by = by]
  }))
}

# ── Figure ──────────────────────────────────────────────────────────────────────
point_fill  <- "grey70"
range_lines <- scale_linetype_manual(values = setNames(c("dotted", "42", "dotdash", "solid"), fit_levels),
                                     labels = setNames(gsub("\n", " ", fit_labels), fit_levels), name = NULL)

#' Labels of a log2 axis as multiples (1/4, 1/2, 1, 2, 4)
#' @param y_lim Numeric length-2 limits in log2 units.
#' @return list(breaks, labels).
multiple_breaks <- function(y_lim) {
  span <- diff(y_lim)
  step <- if (span <= 2) 0.5 else if (span <= 7) 1 else if (span <= 14) 2 else 3
  b    <- seq(ceiling(y_lim[1] / step), floor(y_lim[2] / step)) * step
  lab  <- if (step < 1) format(round(2^b, 2), trim = TRUE, drop0trailing = TRUE) else
    ifelse(b < 0, paste0("1/", 2^pmax(-b, 0)), 2^pmax(b, 0))
  list(breaks = b, labels = unname(vapply(lab, function(s) trimws(as.character(s)), "")))
}

#' Gradient, grid, reference line and y scale of a range-size panel
#' @param y_lim Numeric length-2 limits (plotted units).
#' @param type Measure type (range_measures).
#' @return List of ggplot layers.
range_base <- function(y_lim, type) {
  signed <- type != "fold"
  br <- if (type == "diff") { b <- scales::breaks_extended(n = 5)(y_lim); b <- b[b >= y_lim[1] & b <= y_lim[2]]; list(breaks = b, labels = b) } else
    multiple_breaks(y_lim)
  c(list(bg_layer(y_lim, signed)), grid_layers(br$breaks),
    if (signed) list(geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.5)),
    list(scale_y_continuous(breaks = br$breaks, labels = br$labels)))
}
range_theme <- function() panel_theme + theme(axis.title.y = element_text(size = 11, angle = 90, margin = margin(r = 6)))

#' Box panel of one descriptor
#'
#' Boxes side by side for unfilled (circles) and filled (triangles) plant ranges.
#' @param runs data.table from add_range_accuracy().
#' @param ms One element of range_measures.
#' @param ref_label Character or NULL. Text beside the unfilled "None (plant shape)" box,
#'   for truths made from the unfilled plant ranges (exact by construction).
#' @return ggplot.
range_panel <- function(runs, ms, ref_label = NULL) {
  dd <- copy(runs)[!is.na(get(ms$col))]
  dd[, y := get(ms$col) / (if (ms$type == "diff") 1 else log(2))]
  dd[, x := factor(fit_params, levels = fit_levels, labels = fit_labels)]
  dd[, fp_run := fill_plants]
  span  <- max(diff(range(dd$y)), 0.5)
  y_lim <- c(if (ms$type == "fold") 0 else min(dd$y, 0) - 0.04 * span, max(dd$y, 0) + 0.1 * span)
  dodge <- position_dodge(width = 0.8)
  ggplot(dd, aes(x, y, group = interaction(x, fp_run))) + range_base(y_lim, ms$type) +
    geom_boxplot(fill = "white", colour = "grey20", outlier.shape = NA, width = 0.7, position = dodge, linewidth = 0.4) +
    geom_point(aes(shape = fp_run), fill = point_fill, colour = "grey15", size = 1.1, stroke = 0.3, alpha = 0.5,
               position = position_jitterdodge(jitter.width = 0.25, jitter.height = 0, dodge.width = 0.8, seed = 1)) +
    stat_summary(fun = median, geom = "crossbar", width = 0.7, position = dodge, linewidth = 0.7, fatten = 1) +
    (if (!is.null(ref_label)) annotate("text", x = 0.44, y = 0.03 * diff(y_lim), label = ref_label, hjust = 0, vjust = 0,
                                       size = 2.7, fontface = "italic", lineheight = 0.9, colour = "grey10")) +
    fp_shape +
    coord_cartesian(ylim = y_lim, expand = FALSE, xlim = c(0.4, length(fit_levels) + 0.6)) +
    labs(title = ms$title, x = "Log-normal fit parameters", y = ms$ylab) + range_theme()
}

#' Error at every percentile of the distribution, for one fill_plants level
#'
#' Lines = median of the runs per fit setting; band = middle half of the runs with
#' all three parameters fitted.
#' @param acc list from add_range_accuracy().
#' @param fp "TRUE" or "FALSE".
#' @param y_lim Numeric length-2 limits (log2), shared by both levels.
#' @return ggplot.
profile_panel <- function(acc, fp, y_lim) {
  prof <- profile_summary(acc)[fill_plants == fp]
  ggplot(prof, aes(percentile, mid)) + range_base(y_lim, "ratio") +
    geom_ribbon(data = prof[fit_params == fit_levels[4]], aes(ymin = lo, ymax = hi), fill = "grey20", alpha = 0.25) +
    geom_line(aes(linetype = fit_params), linewidth = 0.8, colour = "black") + range_lines +
    scale_x_continuous(breaks = c(1, 25, 50, 75, 99)) + coord_cartesian(ylim = y_lim, xlim = c(1, 99), expand = FALSE) +
    labs(title = if (fp == "TRUE") "Plant Ranges\nFilled" else "Plant Ranges\nNot Filled",
         x = "Species ranked by range size\n(percentile, 1 = narrowest)", y = "Reconstructed / true range size") + range_theme()
}

#' Median and quartiles of the percentile profile (log2 units)
#' @param acc list from add_range_accuracy().
#' @return data.table: fill_plants, fit_params, percentile, mid, lo, hi.
profile_summary <- function(acc) {
  acc$runs[, {
    m <- acc$profile[.I, , drop = FALSE] / log(2)
    .(percentile = 100 * profile_probs, mid = apply(m, 2, median), lo = apply(m, 2, quantile, 0.25), hi = apply(m, 2, quantile, 0.75))
  }, by = .(fill_plants, fit_params)]
}

#' Guide box of a legend plot, as a grob that centres in its slot
#' @param leg_plot ggplot with its legend.
#' @return grob.
guide_grob <- function(leg_plot) {
  leg_gt <- ggplotGrob(leg_plot)
  leg_gt$grobs[[which(grepl("guide-box", leg_gt$layout$name) & !vapply(leg_gt$grobs, inherits, logical(1), "zeroGrob"))[1]]]
}

#' Range-size accuracy figure (3 x 3)
#'
#' Row 1 = mean, spread and skewness; row 2 = narrow-ranged species, widespread
#' species, whole distribution; row 3 = error along the distribution, legend.
#' @param acc list from add_range_accuracy() (rows to draw).
#' @param caption Character. Sample size and data notes.
#' @param ref_label Passed to range_panel().
#' @return list(fig, w, h), sizes in inches.
range_figure <- function(acc, caption, ref_label = NULL) {
  row_of <- function(grobs, head) arrangeGrob(textGrob(head, gp = gpar(fontsize = 15, fontface = "bold", col = "grey20")),
                                              arrangeGrob(grobs = grobs, nrow = 1),
                                              ncol = 1, heights = unit.c(unit(0.8, "cm"), unit(1, "null")))
  boxes <- lapply(range_measures, function(ms) ggplotGrob(range_panel(acc$runs, ms, ref_label)))
  prof  <- profile_summary(acc)
  y_lim <- range(prof[, .(mid, mid)], prof[fit_params == fit_levels[4], .(lo, hi)], 0) + c(-0.3, 0.3)
  pts <- data.frame(x = 1:2, y = 1, fp_run = c("FALSE", "TRUE"))
  leg_theme <- theme_void() + theme(legend.position = "bottom", legend.direction = "vertical", legend.box = "horizontal",
                                    legend.text = element_text(face = "bold", size = 10))
  leg_pts <- guide_grob(ggplot(pts, aes(x, y, shape = fp_run)) + geom_point(size = 4, stroke = 1, fill = point_fill) + fp_shape + leg_theme)
  leg_lin <- guide_grob(ggplot(data.frame(x = rep(1:2, 4), y = 1, fit_params = factor(rep(fit_levels, each = 2), levels = fit_levels)),
                               aes(x, y, linetype = fit_params)) + geom_line(linewidth = 0.8) + range_lines +
    leg_theme + theme(legend.key.width = unit(1.3, "cm")))
  small <- gpar(fontsize = 9.5, col = "grey30", lineheight = 1.05)
  slot <- arrangeGrob(leg_pts, textGrob("Lines (bottom row): median of the runs. Band: middle half\nof the runs with mean and S.D. fitted.", gp = small),
                      leg_lin, textGrob(caption, gp = small), ncol = 1, heights = unit(c(0.8, 0.6, 1.4, 1.9), "null"))
  rows <- list(row_of(boxes[1:3], "Centre, spread and shape of the range-size distribution (dashed line = exact)"),
               row_of(boxes[4:6], "Tails and whole distribution"),
               row_of(list(ggplotGrob(profile_panel(acc, "FALSE", y_lim)), ggplotGrob(profile_panel(acc, "TRUE", y_lim)), slot),
                      "Error along the distribution"))
  list(fig = arrangeGrob(grobs = rows, ncol = 1), w = 3 * 4.6, h = 3 * (4.1 + 0.8 / 2.54))
}
