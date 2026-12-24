# 10-AppraisePredictionBounds.R - how the bounds of the extension-model interval
# affect how often it contains the true richness
#
# The interval of the total expected richness has three choices in it
# (7-PredictiveModel.R Section 4e; SamplingExtensionModel.R for real data):
#   level  nominal level of the lm prediction interval           (now 95%)
#   cap    upper bound <= max(cap x surrogate estimate, total)   (now 6)
#   floor  lower bound >= observed richness of the sample        (now "observed")
# Each is varied with the others at their current value. Coverage = % of runs
# whose true richness lies inside the bounds.
#
# HELD-OUT predictions are used (leave-one-design-out, model MS_step): every run
# is predicted by models that never saw its design. All simulated truths are
# pooled; coverage and width (upper / lower bound) do not depend on the truth.
# The model predicts the log ratio log(estimate / true) (since 2026-12-24), so
# every run has a total: surrogate / exp(predicted).
#
# Input : results/p_model_lodo_cv_predictions.csv, p_total_expected_species.csv
# Output: results/p_prediction_bounds/bounds_{sweep,combinations,by_group}.csv,
#         bounds_appraisal.svg / .png
# Usage : after 7-PredictiveModel.R, from the project root
suppressMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
if (exists(".amani_wd")) setwd(.amani_wd)
if (!file.exists("AmAni.manager.R")) stop("Run from the AmAni project root.")
res_dir <- "5-SensitivityTesting/results"
out_dir <- file.path(res_dir, "p_prediction_bounds")
dir.create(out_dir, showWarnings = FALSE)
now <- list(level = 0.95, cap = 6, floor = "observed")

# --- Held-out predictions + what the bounds need ------------------------------
cv <- fread(file.path(res_dir, "p_model_lodo_cv_predictions.csv"))[model == "MS_step"]
tot <- fread(file.path(res_dir, "p_total_expected_species.csv"))
cv[, fill_plants := as.character(fill_plants)]
tot[, fill_plants := as.character(fill_plants)]
d <- merge(cv, tot[, .(id = input_file, fill_plants, test, surr = best_estimate, n_obs = n_species,
                       truth = trueSpeciesRichness)], by = c("id", "fill_plants"))
stopifnot(nrow(d) == nrow(cv), !anyNA(d$truth), d[, max(abs(log(surr / truth) - observed))] < 1e-6)
# Prediction SE recovered from the stored 95% interval. The residual df of a
# fold is n_train minus at most 9 coefficients (> 500), so t is known to 4 digits.
d[, df := n_train - 9]
d[, se := (upr - lwr) / 2 / qt(0.975, df)]

#' Bounds of the total for one choice of level, cap and floor
#' @param x data.table with surr, n_obs, truth, predicted, se, df.
#' @param level Nominal level. @param cap Multiple of surr (Inf = no cap).
#' @param floor "observed", "surrogate" or "none".
#' @return data.table: lwr, upr, and whether cap / floor set the bound.
make_bounds <- function(x, level = now$level, cap = now$cap, floor = now$floor) {
  t_q   <- qt(1 - (1 - level) / 2, x$df)
  inv   <- function(r) x$surr / exp(r)
  total <- inv(x$predicted)
  lwr0  <- inv(x$predicted + t_q * x$se)
  upr0  <- inv(x$predicted - t_q * x$se)
  cap_v <- if (is.finite(cap)) pmax(cap * x$surr, total) else rep(Inf, nrow(x))
  low   <- switch(floor, observed = x$n_obs, surrogate = x$surr, none = rep(0, nrow(x)))
  data.table(lwr = pmax(lwr0, low), upr = pmax(pmin(upr0, cap_v), low),
             cap_sets = upr0 > cap_v, floor_sets = lwr0 < low)
}
summarise_bounds <- function(x, ...) {
  b <- make_bounds(x, ...)
  data.table(n = nrow(x), coverage = 100 * mean(x$truth >= b$lwr & x$truth <= b$upr),
             true_below = 100 * mean(x$truth < b$lwr), true_above = 100 * mean(x$truth > b$upr),
             median_width = median(b$upr / b$lwr), pct_cap_sets_upper = 100 * mean(b$cap_sets),
             pct_floor_sets_lower = 100 * mean(b$floor_sets))
}

# --- 1. One choice at a time ---------------------------------------------------
levels_ <- c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99)
caps    <- c(2, 3, 4, 5, 6, 8, 10, 15, 20, Inf)
floors  <- c("none", "observed", "surrogate")
sweep <- rbind(
  rbindlist(lapply(levels_, function(v) d[, summarise_bounds(.SD, level = v), by = fill_plants][, `:=`(varied = "level", value = as.character(v))])),
  rbindlist(lapply(caps,    function(v) d[, summarise_bounds(.SD, cap = v),   by = fill_plants][, `:=`(varied = "cap",   value = as.character(v))])),
  rbindlist(lapply(floors,  function(v) d[, summarise_bounds(.SD, floor = v), by = fill_plants][, `:=`(varied = "floor", value = v)])))
setcolorder(sweep, c("varied", "value", "fill_plants"))
fwrite(sweep, file.path(out_dir, "bounds_sweep.csv"))

# --- 2. Level x cap ------------------------------------------------------------
combos <- rbindlist(lapply(c(0.8, 0.9, 0.95, 0.99), function(l) rbindlist(lapply(caps, function(k)
  d[, summarise_bounds(.SD, level = l, cap = k), by = fill_plants][, `:=`(level = l, cap = k)]))))
fwrite(combos, file.path(out_dir, "bounds_combinations.csv"))

# --- 3. Where the current bounds fail --------------------------------------------
cur <- cbind(d[, !c("lwr", "upr")], make_bounds(d))
cur[, `:=`(inside = truth >= lwr & truth <= upr)]
cells <- fread(file.path(res_dir, "p_df_analysis_predictions.csv"), select = c("input_file", "model_fill_plants", "n_grid_cells"))
cells[, fill_plants := as.character(model_fill_plants)]
cur[cells, n_cells := exp(i.n_grid_cells), on = c(id = "input_file", "fill_plants")]
groupings <- list(
  true_richness = cur[, format(round(truth), big.mark = ",", scientific = FALSE, trim = TRUE)],
  cells_sampled = as.character(cut(cur$n_cells, c(0, 7, 15, 30, 100, 500, Inf),
                                   c("5-7", "8-15", "16-30", "31-100", "101-500", ">500"))),
  sample_set    = sub("[0-9]+$", "", cur$test))
by_group <- rbindlist(lapply(names(groupings), function(g) {
  cur[, grp := groupings[[g]]]
  cur[, .(grouping = g, n = .N, n_designs = uniqueN(design), coverage = 100 * mean(inside),
          true_below = 100 * mean(truth < lwr), true_above = 100 * mean(truth > upr),
          median_width = median(upr / lwr)), by = .(fill_plants, group = grp)]
}))
fwrite(by_group, file.path(out_dir, "bounds_by_group.csv"))

# Uncertainty of the current coverage: bootstrap over designs, not runs
# (replicates of a design are not independent)
set.seed(4172)
boot <- cur[, {
  k <- .SD[, .(hit = sum(inside), n = .N), by = design]
  b <- replicate(2000, { i <- sample.int(nrow(k), replace = TRUE); 100 * sum(k$hit[i]) / sum(k$n[i]) })
  .(coverage = 100 * mean(inside), ci_lo = quantile(b, 0.025), ci_hi = quantile(b, 0.975))
}, by = fill_plants]
fwrite(boot, file.path(out_dir, "bounds_current_coverage_ci.csv"))
print(sweep, digits = 3, nrows = 100); print(by_group[order(grouping, fill_plants)], digits = 3, nrows = 200); print(boot)

# --- Figure ----------------------------------------------------------------------
fill_cols <- c("FALSE" = "#0072B2", "TRUE" = "#D55E00")
base <- list(scale_color_manual(values = fill_cols, name = "fill_plants"), theme_minimal(base_size = 11),
             scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)))
s_lev <- sweep[varied == "level"][, x := 100 * as.numeric(value)]
p1 <- ggplot(s_lev, aes(x, coverage, color = fill_plants)) +
  geom_abline(slope = 1, linetype = "dashed", color = "grey40") + geom_line() + geom_point() +
  geom_vline(xintercept = 95, linetype = "dotted") + base + coord_cartesian(xlim = c(50, 100)) +
  labs(title = "Interval level", subtitle = "Dashed = coverage equals the nominal level", x = "Nominal level (%)",
       y = "True richness inside the bounds (%)")
s_cap <- sweep[varied == "cap"][, x := factor(ifelse(value == "Inf", "none", value), levels = c(caps[is.finite(caps)], "none"))]
p2 <- ggplot(s_cap, aes(x, coverage, color = fill_plants, group = fill_plants)) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "grey40") + geom_line() + geom_point() +
  geom_vline(xintercept = "6", linetype = "dotted") + base +
  labs(title = "Upper cap", subtitle = "Dashed = nominal 95%", x = "Cap (x surrogate estimate)", y = NULL)
s_floor <- melt(sweep[varied == "floor"], id.vars = c("value", "fill_plants"), measure.vars = c("coverage", "true_below", "true_above"),
                value.name = "i_value")
s_floor[, value := factor(value, levels = floors, labels = c("No floor", "Observed\nrichness", "Surrogate\nestimate"))]
s_floor[, variable := factor(variable, levels = c("true_above", "true_below", "coverage"),
                             labels = c("Truth above upper", "Truth below lower", "Inside"))]
p3 <- ggplot(s_floor, aes(value, i_value, fill = variable)) +
  geom_col(width = 0.7) + facet_wrap(~ fill_plants, labeller = label_both) +
  scale_fill_manual(values = c("Truth above upper" = "#CC79A7", "Truth below lower" = "#E69F00", "Inside" = "grey70"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 100, 20)) + theme_minimal(base_size = 11) +
  labs(title = "Lower floor", subtitle = "Current: observed richness", x = NULL, y = "Runs (%)")
s_cell <- by_group[grouping == "cells_sampled"][, group := factor(group, levels = c("5-7", "8-15", "16-30", "31-100", "101-500", ">500"))]
p4 <- ggplot(s_cell, aes(group, coverage, color = fill_plants, group = fill_plants)) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "grey40") + geom_line() + geom_point(aes(size = n)) +
  scale_size_area(max_size = 4, name = "runs") + base +
  labs(title = "Current bounds, by cells sampled", subtitle = "Dashed = nominal 95%", x = "Cells sampled", y = NULL)
fig <- (p1 | p2) / (p3 | p4) + plot_layout(guides = "collect") +
  plot_annotation(title = "How the prediction bounds affect coverage of the true richness",
                  subtitle = "Held-out simulation designs, all truths. One choice varied at a time; the others at 95% level, 6x cap, observed-richness floor (dotted lines).")
for (ext in c("svg", "png")) ggsave(file.path(out_dir, paste0("bounds_appraisal.", ext)), fig, width = 11.5, height = 8.5, dpi = 150)
message("Wrote ", out_dir)
