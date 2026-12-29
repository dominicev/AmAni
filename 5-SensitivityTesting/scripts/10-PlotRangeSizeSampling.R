# 10-PlotRangeSizeSampling.R — Step 5 simulations: range-size accuracy and under-sampling
#
# How accurate are the inferred range sizes when the animals are under-sampled?
# One figure per set of fitted range-size parameters:
#   rangeSize_accuracy_bySampling_mean     mean fitted, S.D. kept at the plant value
#   rangeSize_accuracy_bySampling_SD       S.D. fitted, mean kept at the plant value
#   rangeSize_accuracy_bySampling_meanSD   both fitted
# Rows = the accuracy measures of the rangeSize_accuracy_* figures (same data, same
# y axes: 9-PlotParameterEffects.R, utils/rangeSizeAccuracy.R). Columns = sampling
# factors. A panel is drawn only where the factor is significantly correlated with
# the measure (for unfilled or filled plant ranges); the others are listed in the
# caption.
#
# Data: every simulated sample of a fauna with at least min_fauna_samples samples,
# controlled and varied faunas together, both fill_plants levels. Only runs in which
# EVERY parameter of the figure was estimated: a run that fell back to the plant
# shape tells nothing about inference, and on the controlled fauna (made from the
# unfilled plant ranges) it would be exact by construction. The numbers left out are
# in the caption.
#
# Test: linear, one per measure x factor x fill_plants level.
#   * Within faunas: x and y are centred on the mean of their fauna, because faunas
#     differ in range size whatever the sampling (with only the S.D. fitted, the
#     fauna explains ~90% of the error of the mean). r is this within-fauna
#     correlation.
#   * p is the larger of the ordinary p and the p clustered by sampling design
#     (replicates of a design are not independent).
#   * Benjamini-Hochberg correction over all tests of a figure (q < sig_q).
# The factors vary together across the designs, so a correlation does not isolate the
# effect of one factor. Signed measures show bias; an error that only becomes more
# variable has no slope. The same test on the size of the error is in the stats
# table (measure_type = "size").
#
# Input (run 8- and 9- first):
#   results/p_significant_effects/rangeSize_accuracy_data.csv   (9-)
#   results/p_significant_effects/sim_sample_spacing.csv        (8-)
#   results/p_df_analysis.csv                                   (5-IDParamSens.2.R)
# Output (5-SensitivityTesting/results/p_significant_effects/):
#   the three figures (.png / .pdf / .svg)
#   rangeSize_accuracy_bySampling_stats.csv      every test
#   rangeSize_accuracy_bySampling_captions.txt   the captions as text
#
# Usage (from the project root):
#   Rscript 5-SensitivityTesting/scripts/10-PlotRangeSizeSampling.R

suppressMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
  library(grid)
})
if (!exists("sig_q")) sig_q <- 0.05
min_fauna_samples <- 10

# ── Project root ────────────────────────────────────────────────────────────────
if (exists(".amani_wd")) setwd(.amani_wd) else if (!file.exists("AmAni.manager.R")) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    dirname(rstudioapi::getSourceEditorContext()$path)
  setwd(file.path(here, "..", ".."))
}
source("./5-SensitivityTesting/scripts/utils/fillTrends.R")
source("./5-SensitivityTesting/scripts/utils/rangeSizeAccuracy.R")
res_dir <- "./5-SensitivityTesting/results"
out_dir <- file.path(res_dir, "p_significant_effects")

# ── Panel style (as 9-PlotParameterEffects.R; used by range_base()) ─────────────
grad_cols <- c("#00ff2c", "#00fbff", "#9d01ff", "#ff0000")
grad_ramp <- c(colorRampPalette(grad_cols[1:2])(50), colorRampPalette(grad_cols[2:3])(100)[-1],
               colorRampPalette(grad_cols[3:4])(51)[-1])          # green (exact) -> red
bg_layer <- function(y_lim, signed, n = 400) {
  ys  <- seq(y_lim[2], y_lim[1], length.out = n)
  mag <- if (signed) abs(ys) / max(abs(y_lim)) else (ys - y_lim[1]) / diff(y_lim)
  col <- grad_ramp[pmin(length(grad_ramp), floor(mag * (length(grad_ramp) - 1)) + 1)]
  annotation_raster(matrix(adjustcolor(col, alpha.f = 0.5), ncol = 1),
                    xmin = -Inf, xmax = Inf, ymin = y_lim[1], ymax = y_lim[2], interpolate = TRUE)
}
grid_layers <- function(y_breaks) {
  list(geom_hline(yintercept = y_breaks, colour = adjustcolor("white", 0.6), linewidth = 0.45))
}
panel_theme <- theme_minimal(base_size = 11) +
  theme(axis.title = element_text(size = 10), axis.text = element_text(size = 8, colour = "grey40"),
        panel.grid = element_blank(), legend.position = "none", plot.margin = margin(3, 5, 3, 3))

# ── Factors and figures ─────────────────────────────────────────────────────────
log_axis <- function(b) list(breaks = log10(b), labels = format(b, big.mark = ",", trim = TRUE, scientific = FALSE, drop0trailing = TRUE))
factors <- list(
  n_cells     = list(title = "Number of\nCells Sampled", xlab = "Cells sampled (log scale)", axis = log_axis(c(5, 30, 200, 1000, 10000))),
  records     = list(title = "Records\nper Cell", xlab = "Records per cell (log scale)", axis = log_axis(c(1, 10, 100, 1000))),
  chao1_mean  = list(title = "Mean Cell\nCompleteness", xlab = "Mean Chao1 cell completeness"),
  chao1_sd    = list(title = "Cell Completeness\nVariation", xlab = "S.D. of Chao1 completeness"),
  chao2       = list(title = "Regional\nCompleteness", xlab = "Observed / Chao2 species"),
  share       = list(title = "Share of Species\nSampled", xlab = "Target share of species (design)"),
  evenness    = list(title = "Sampling\nEvenness", xlab = "Evenness (1 = even)"),
  spacing     = list(title = "Spatial\nClustering", xlab = "Cell spacing (1 = random)"))
factor_names <- c(n_cells = "number of cells", records = "records per cell", chao1_mean = "mean cell completeness",
                  chao1_sd = "cell completeness variation", chao2 = "regional completeness", share = "share of species",
                  evenness = "sampling evenness", spacing = "spatial clustering")
measure_names <- c(mean = "Mean", sd = "Spread", skew = "Skewness", narrow = "Narrow-ranged species",
                   p90 = "Widespread species", fold = "Whole distribution")
stopifnot(setequal(names(measure_names), names(range_measures)), identical(names(factor_names), names(factors)))

figures <- list(
  mean = list(fit = "amplitude, meanlog", head = "Only the mean range size fitted",
              note = "The fitted curve keeps the plant sdlog; reconstructed spread and skewness still change, as the curve is cut off below 1 cell and above the grid size."),
  SD = list(fit = "amplitude, sdlog", head = "Only the S.D. of range size fitted",
            note = "The fitted curve keeps the plant meanlog; the reconstructed mean still changes with the S.D., as the curve is cut off below 1 cell and above the grid size."),
  meanSD = list(fit = "amplitude, meanlog, sdlog", head = "Mean and S.D. of range size fitted together", note = ""))

# ── Data ────────────────────────────────────────────────────────────────────────
#' Range-size accuracy of every run, with the sampling factors of its sample
#'
#' @param verbose Logical. Default TRUE.
#' @return data.table, one row per sample x fit setting x fill_plants level; adds the
#'   factors, y columns in plotted units (y_<measure>) and estimated (logical).
load_runs <- function(verbose = TRUE) {
  acc_file <- file.path(out_dir, "rangeSize_accuracy_data.csv")
  res_file <- file.path(res_dir, "p_df_analysis.csv")
  if (file.mtime(res_file) > file.mtime(acc_file)) warning("p_df_analysis.csv is newer than the range-size table: rerun 9-PlotParameterEffects.R.", call. = FALSE)
  acc     <- fread(acc_file)[fit_params != "amplitude"]
  samples <- unique(fread(res_file, na.strings = c("", "NA"))[, .(
    input_file, n_cells = n_grid_cells / log(10), records = log10(total_observations) - n_grid_cells / log(10),   # n_grid_cells is stored as log
    chao1_mean = comp_mean, chao1_sd = comp_sd, chao2 = chao2_completeness, share = prop_species,
    evenness = as.numeric(sampling_evenness))])
  # The completeness-floor runs may carry other values for a sample: keep the samples' own
  samples <- samples[input_file %in% acc$input_file]
  if (anyDuplicated(samples$input_file)) stop("A sample has more than one set of characteristics.")
  spacing <- fread(file.path(out_dir, "sim_sample_spacing.csv"))[, .(input_file, spacing = spacing_ratio)]
  dd <- merge(merge(acc, samples, by = "input_file"), spacing, by = "input_file", all.x = TRUE)
  stopifnot(nrow(dd) == nrow(acc))
  # Samples of the whole grid are not in the spacing table; their spacing is the grid's own
  grid_cells <- max(dd$n_cells)
  dd[is.na(spacing) & abs(n_cells - grid_cells) < 1e-9 & 10^grid_cells > 10000, spacing := 1]
  if (anyNA(dd$spacing)) stop("No cell spacing for ", uniqueN(dd[is.na(spacing)]$input_file), " sample(s): rerun 8-PlotSignificantEffects.R.")
  dd[, fauna_n := uniqueN(input_file), by = truth]
  if (verbose) message("  ", uniqueN(dd[fauna_n < min_fauna_samples]$input_file), " samples dropped (fauna with < ", min_fauna_samples, " samples)")
  dd <- dd[fauna_n >= min_fauna_samples]
  dd[, estimated := (!grepl("meanlog", fit_params) | delta_meanlog != 0) & (!grepl("sdlog", fit_params) | ratio_sdlog != 1)]
  for (k in names(range_measures)) dd[, paste0("y_", k) := get(range_measures[[k]]$col) / (if (range_measures[[k]]$type == "diff") 1 else log(2))]
  dd[, fp_run := as.character(as.logical(fill_plants))][]
}

# ── Tests ───────────────────────────────────────────────────────────────────────
#' Within-fauna linear correlation, p clustered by sampling design
#'
#' @param x,y Numeric.
#' @param fauna,design Fauna and sampling design of each run.
#' @return one-row data.table: n, designs, r, slope, x_mid, y_mid (means, where the
#'   line passes), p_plain, p_cluster, p (the larger one).
within_fauna_test <- function(x, y, fauna, design) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]; fauna <- fauna[ok]; design <- design[ok]
  xc <- x - ave(x, fauna); yc <- y - ave(y, fauna)
  n  <- length(x); df <- n - uniqueN(fauna) - 1; sxx <- sum(xc^2)
  b  <- sum(xc * yc) / sxx; e <- yc - b * xc
  g  <- uniqueN(design)
  se_plain   <- sqrt(sum(e^2) / df / sxx)
  se_cluster <- sqrt(g / (g - 1) * (n - 1) / df * sum(tapply(xc * e, design, sum)^2)) / sxx
  p <- c(2 * pt(-abs(b / se_plain), df), 2 * pt(-abs(b / se_cluster), g - 1))
  data.table(n = n, designs = g, r = cor(xc, yc), slope = b, x_mid = mean(x), y_mid = mean(y),
             p_plain = p[1], p_cluster = p[2], p = max(p))
}

#' All tests of one figure, corrected together
#'
#' @param dd Runs of the figure (estimated only).
#' @param size_only Logical. Test the size of the error (|y|) instead of y.
#' @return data.table, one row per measure x factor x fp_run, with q and sig.
test_figure <- function(dd, size_only = FALSE) {
  st <- rbindlist(lapply(names(range_measures), function(m) rbindlist(lapply(names(factors), function(k)
    dd[, within_fauna_test(get(k), if (size_only) abs(get(paste0("y_", m))) else get(paste0("y_", m)), truth, scenario),
       by = fp_run][, `:=`(measure = m, factor = k)]))))
  st[, `:=`(measure_type = if (size_only) "size" else "as plotted", q = p.adjust(p, "BH"))]
  st[, sig := q < sig_q][]
}

# ── Panels ──────────────────────────────────────────────────────────────────────
#' One measure against one factor
#'
#' White = unfilled, black = filled plant ranges. A line (within-fauna slope through
#' the means) only for the levels with a significant correlation.
#' @param dd Runs of the figure. @param m,k Measure and factor.
#' @param st Tests of this panel (one row per fp_run). @param y_lim Limits (plotted units).
#' @return ggplot.
sampling_panel <- function(dd, m, k, st, y_lim) {
  ms <- range_measures[[m]]; fc <- factors[[k]]
  pd <- dd[, .(x = get(k), y = get(paste0("y_", m)), fp_run)][is.finite(y)]
  x_lim <- range(dd[[k]]) + c(-0.05, 0.05) * diff(range(dd[[k]]))
  ln <- st[sig == TRUE, {
    x <- range(pd$x[pd$fp_run == fp_run]); .(x = x, y = y_mid + slope * (x - x_mid))
  }, by = fp_run]
  lab <- st[order(fp_run), paste0(fp_short[fp_run], ": r = ", sprintf("%.2f", r), fifelse(sig, "*", ""), collapse = "\n")]
  p <- ggplot(pd[sample(.N)], aes(x, y)) + range_base(y_lim, ms$type) +
    geom_point(aes(fill = fp_run, shape = fp_run, colour = fp_run), size = 1.1, stroke = 0.25, alpha = 0.55)
  for (fp in ln[, unique(fp_run)]) p <- p +
    geom_line(data = ln[fp_run == fp], colour = fp_edge[[fp]], linewidth = 2.1) +
    geom_line(data = ln[fp_run == fp], colour = fp_line[[fp]], linewidth = 1.1)
  p + annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, label = lab, size = 2.6, lineheight = 0.95,
               border.colour = NA, fill = adjustcolor("white", 0.7)) +
    fp_fill + fp_shape + scale_colour_manual(values = c("FALSE" = "grey15", "TRUE" = "grey80")) +
    (if (is.null(fc$axis)) scale_x_continuous(n.breaks = 4) else scale_x_continuous(breaks = fc$axis$breaks, labels = fc$axis$labels)) +
    coord_cartesian(xlim = x_lim, ylim = y_lim, expand = FALSE) + labs(x = fc$xlab, y = NULL) + panel_theme
}

#' Caption of a figure
#' @param dd_all,dd Runs of the setting before and after leaving out fallbacks.
#' @param st Tests. @param fig Entry of figures.
#' @return Character vector of paragraphs.
figure_caption <- function(dd_all, dd, st, fig) {
  ns <- st[, .(sig = any(sig)), by = .(measure, factor)][sig == FALSE]
  ns_txt <- if (!nrow(ns)) "none" else paste(vapply(intersect(names(measure_names), ns$measure), function(m)
    paste0(measure_names[[m]], " - ", paste(factor_names[intersect(names(factors), ns[measure == m, factor])], collapse = ", ")), ""), collapse = "; ")
  n_used <- dd[, .N, by = fp_run][, setNames(N, fp_run)]
  n_all  <- dd_all[, .N, by = fp_run][, setNames(N, fp_run)]
  c(paste0("Error of the reconstructed range sizes against sampling effort. ", fig$head, ". Points: one simulated sample each, from ",
           uniqueN(dd$truth), " simulated faunas. Lines: linear fit within faunas, drawn where significant (* q < ", sig_q,
           ", corrected for all tests in the figure). r: correlation within faunas. Dashed line: exact."),
    paste0("Not significantly correlated (panels left out): ", ns_txt, "."),
    paste0("Only runs in which ", if (grepl("meanlog", fig$fit) && grepl("sdlog", fig$fit)) "both parameters" else "the parameter",
           " could be estimated: ", n_used[["FALSE"]], " of ", n_all[["FALSE"]], " samples with unfilled and ", n_used[["TRUE"]], " of ", n_all[["TRUE"]],
           " with filled plant ranges. True ranges are on the unfilled scale: compare trends, not levels, between the two. ",
           "Sampling factors vary together across the simulated designs, so the panels are not independent tests.",
           if (nzchar(fig$note)) paste0(" ", fig$note) else ""))
}

#' Draw and save one figure
#' @param tag Name in figures. @param runs data.table from load_runs().
#' @param verbose Logical. Default TRUE.
#' @return list(stats, caption).
plot_sampling_figure <- function(tag, runs, verbose = TRUE) {
  fig    <- figures[[tag]]
  dd_all <- runs[fit_params == fig$fit]
  dd     <- dd_all[estimated == TRUE]
  st     <- test_figure(dd)
  shown  <- st[, .(sig = any(sig)), by = .(measure, factor)][sig == TRUE]
  cols   <- intersect(names(factors), shown$factor)              # a factor with no panel gets no column
  if (verbose) message("== ", tag, ": ", nrow(shown), " of ", length(range_measures) * length(factors), " panels significant ==")
  set.seed(1)                                                    # drawing order of the points
  pw <- 2.35; ph <- 2.15; lab_w <- 1.05; head_h <- 0.55
  head_row <- c(list(nullGrob()), lapply(cols, function(k) textGrob(factors[[k]]$title, gp = gpar(fontsize = 13, fontface = "bold", lineheight = 0.9))))
  body <- unlist(lapply(names(range_measures), function(m) {
    ms <- range_measures[[m]]; y <- dd[[paste0("y_", m)]]; y <- y[is.finite(y)]
    span  <- max(diff(range(y)), 0.5)
    y_lim <- c(if (ms$type == "fold") 0 else min(y, 0) - 0.04 * span, max(y, 0) + 0.28 * span)   # room for the label
    left <- arrangeGrob(textGrob(ms$title, rot = 90, gp = gpar(fontsize = 11.5, fontface = "bold", lineheight = 0.9)),
                        textGrob(ms$ylab, rot = 90, gp = gpar(fontsize = 8.5, lineheight = 0.9)), nrow = 1)
    c(list(left), lapply(cols, function(k) {
      if (!nrow(shown[measure == m & factor == k])) return(textGrob("n.s.", gp = gpar(fontsize = 11, col = "grey65")))
      ggplotGrob(sampling_panel(dd, m, k, st[measure == m & factor == k], y_lim))
    }))
  }), recursive = FALSE)
  fig_w <- lab_w + pw * length(cols)
  leg <- guide_grob(fill_legend_plot(TRUE) + theme_void() +
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.key.width = unit(1.3, "cm"),
          legend.text = element_text(face = "bold", size = 12)))
  caption <- figure_caption(dd_all, dd, st, fig)
  cap_txt <- paste(unlist(lapply(caption, strwrap, width = floor(fig_w * 72 / 5.05))), collapse = "\n")
  cap_h   <- 0.19 * (1 + lengths(gregexpr("\n", cap_txt)))
  main <- arrangeGrob(grobs = c(head_row, body), ncol = length(cols) + 1,
                      widths = unit(c(lab_w, rep(pw, length(cols))), "in"),
                      heights = unit(c(head_h, rep(ph, length(range_measures))), "in"))
  out <- arrangeGrob(textGrob(fig$head, gp = gpar(fontsize = 17, fontface = "bold", col = "grey20")), main, leg,
                     textGrob(cap_txt, x = 0.15 / fig_w, hjust = 0, gp = gpar(fontsize = 10.5, col = "grey20", lineheight = 1.1)),
                     ncol = 1, heights = unit(c(0.45, head_h + ph * length(range_measures), 0.45, cap_h + 0.15), "in"))
  fig_h <- 0.45 + head_h + ph * length(range_measures) + 0.45 + cap_h + 0.15
  stem <- file.path(out_dir, paste0("rangeSize_accuracy_bySampling_", tag))
  png(paste0(stem, ".png"), width = fig_w, height = fig_h, units = "in", res = 150); grid.draw(out); invisible(dev.off())
  cairo_pdf(paste0(stem, ".pdf"), width = fig_w, height = fig_h); grid.draw(out); invisible(dev.off())
  svglite::svglite(paste0(stem, ".svg"), width = fig_w, height = fig_h); grid.draw(out); invisible(dev.off())
  if (verbose) message("  wrote ", stem, " (png, pdf, svg)")
  list(stats = cbind(figure = tag, rbind(st, test_figure(dd, size_only = TRUE))), caption = caption)
}

runs <- load_runs()
res  <- lapply(setNames(names(figures), names(figures)), plot_sampling_figure, runs = runs)
stats <- rbindlist(lapply(res, `[[`, "stats"))
setcolorder(stats, c("figure", "measure_type", "measure", "factor", "fp_run"))
setnames(stats, "fp_run", "fill_plants")
fwrite(stats, file.path(out_dir, "rangeSize_accuracy_bySampling_stats.csv"))
writeLines(unlist(lapply(names(res), function(tag) c(paste0("rangeSize_accuracy_bySampling_", tag), res[[tag]]$caption, ""))),
           file.path(out_dir, "rangeSize_accuracy_bySampling_captions.txt"))
print(stats[measure_type == "as plotted", .(significant = sum(sig), of = .N, largest_r = r[which.max(abs(r))]), by = .(figure, factor)])
