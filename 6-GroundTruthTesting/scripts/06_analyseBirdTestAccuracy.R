# 06_analyseBirdTestAccuracy.R — Stage 6, ground-truth test 2: what makes a good estimate?
#
# Relates the accuracy of every GBIF bird test (04_runBirdTests.R) to the
# biological, sampling and model characteristics of its dataset, in the spirit
# of the step 5 analysis of simulated data (5-SensitivityTesting/scripts/
# 5-IDParamSens.2.R: per-level accuracy summaries, Type III partial eta-squared
# variable importance, per-variable plots, parameter comparisons). Here the
# "truth" is the BirdLife range-map community (the groups are taken as
# perfectly known), and the samples are real GBIF data, filtered and
# subsampled by 03_buildBirdTestInputs.R.
#
# ── Accuracy measures (dependent variables) ─────────────────────────────────────
# surrogate = plant-surrogate gamma BEFORE the observed-richness floor (the
#             model's own prediction; the floored value is kept as well)
# total     = surrogate + sampling extension (the model's final estimate)
#   *_bias_prop       estimate / truth                (step 5's bias_prop)
#   *_signed_prop_error  estimate / truth - 1         (step 5's signed_prop_error)
#   *_abs_prop_error  |estimate / truth - 1|           (step 5's abs_prop_error)
# Step 5 scores the UNFLOORED surrogate (AmAni.manager.R extract_gamma_file()),
# as surr_* does here. Summaries and models use the baseline fit (all three
# log-normal parameters); the fit-parameter variants are in the data table.
#   *_log2_ratio      log2(estimate / truth); 0 = exact, +1 = 2x too high,
#                     -1 = half. Symmetric for over- and underestimates, so
#                     it is the measure used to rank tests.
#   *_abs_log2_error  |log2 ratio|
#   total_pi_log2_width  log2(upper / lower) of the extension's 95% interval
#                     (precision: 1 = the upper bound is twice the lower)
#   total_pi_covers   truth inside [lower, upper] (NA when the model reports no
#                     upper bound, which happens; counted as n_pi_upper_missing)
#   ext_gain          surrogate - total |log2 error| (> 0: the extension helped)
#   ext_correction_ratio  correction applied / correction needed
#                     (needed = truth / floored surrogate)
#
# ── Dataset characteristics (independent variables) ─────────────────────────────
# Biological (from the range maps)
#   log_truth_species        log true gamma of the test's species set
#   truth_mean_log_range     mean log range size (cells) of the true species
#   sample_mean_log_range    mean log range size of the species in the sample
#   sample_cell_endemism_log mean log weighted endemism of the sampled cells
#                            (sum of 1 / range size of the community's species)
#   true_cell_richness       mean true species richness of the sampled cells
# Sampling
#   log_n_cells, log_records_per_cell (log_n_records is their sum, so it is
#                            kept in the data table but not used as an IV)
#   prop_species_total       species in the sample / truth (known completeness)
#   chao2_completeness       regional Chao2 completeness (as the model computes it)
#   chao1_comp_mean / _sd    per-cell Chao1 completeness (compute_cell_stats())
#   true_cell_comp_mean      mean of species observed / true species per cell
#   singleton_prop           share of sampled species with a single record
#   cell_cover_prop          sampled cells / cells the true species occupy
#   spacing_ratio            mean nearest-neighbour distance between sampled
#                            cells / the mean of the same for random draws of as
#                            many cells from the Stage 1 grid (step 5's measure,
#                            8-PlotSignificantEffects.R; < 1 clustered, 1 random).
#                            clark_evans (the analytic version) is kept in the
#                            data table only.
#   sample_mean_range_cells  mean number of sample cells per sampled species
#                            (step 5's sample_mean_range_size)
#   records_per_cell, chao1_comp_median  kept in the data table for the figures
#   hull_prop                convex-hull area of the sampled cells / that of the
#                            whole grid (spatial spread)
# Model
#   fill_plants              plant range filling (TRUE / FALSE)
#   animal_fit_stage         log-normal fit the model reached (3-par, 2-par,
#                            amplitude only)
#   delta_meanlog, ratio_sdlog  animal shape shift fitted by the model
#
# Variables correlated |r| > gt_collinear_r with one listed earlier (known
# share of species sampled and number of cells first, then the order above) are dropped
# from the multivariable models (logged). Tests are not independent (filling
# on/off pairs share inputs, nested filters share cells), so p-values are
# descriptive, not formal tests.
#
# ── Output: 6-GroundTruthTesting/output/accuracy/ ───────────────────────────────
#   bird_accuracy_data.csv          one row per test: design, IVs, DVs
#   bird_accuracy_by_level.csv      accuracy per test family x level x filling
#   bird_config_ranking.csv         configurations ranked by median |log2 error|
#   bird_best_worst_tests.csv       the best and worst single tests per estimator
#   bird_variable_importance.csv    Type III partial eta-squared, per DV
#   bird_univariate_effects.csv     Spearman rho and lm slope of each IV, per DV
#   bird_fill_plants_paired.csv     filling on vs off, paired by input
#   bird_accuracy_trees.txt         regression trees: conditions of good / bad estimates
#   bird_accuracy_plots.pdf         figures
#
# Usage: after 04_runBirdTests.R (works on whatever tests have finished)
#   Rscript 6-GroundTruthTesting/scripts/06_analyseBirdTestAccuracy.R

if (!exists("gt_collinear_r")) gt_collinear_r <- 0.9

suppressMessages({
  library(data.table)
  library(sf)
  library(ggplot2)
  library(car)
  library(rpart)
})

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
})
gt_root <- gt_project_root()
animals <- file.path(gt_root, "2-ModellingAnimals")
out_dir <- file.path(gt_root, "6-GroundTruthTesting", "output")
acc_dir <- file.path(out_dir, "accuracy")
dir.create(acc_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(animals, "scripts", "utils", "computeCellStats.R"))
sf_use_s2(FALSE)

design <- fread(file.path(out_dir, "bird_test_design.csv"))
for (col in c("completeness_floor", "n_cells_filtered", "band_cap", "block", "rank_from", "quarter",
              "clustering", "rep", "n_sites_design", "truth_mean_range_cells", "source_input"))
  if (!col %in% names(design)) design[, (col) := NA]
if (!"fit_params" %in% names(design)) design[, fit_params := "amplitude, meanlog, sdlog"]
if (!"set" %in% names(design)) design[, set := "main"]
fit_all <- "amplitude, meanlog, sdlog"

# ═════════════════════════════════════════════════════════════════════════════
# 1. MODEL OUTPUT: gamma report + sampling extension report of each test
# ═════════════════════════════════════════════════════════════════════════════
read_ext_report <- function(am_dir) {
  f <- list.files(am_dir, pattern = "^sampling_extension_report_.*\\.txt$", full.names = TRUE)
  g <- list.files(am_dir, pattern = "^gamma_richnessfromSPRICH.*\\.txt$", full.names = TRUE)
  stage <- NA_character_; ml_status <- NA_character_
  if (length(g)) {
    x <- readLines(g[which.max(file.info(g)$mtime)], warn = FALSE)
    s <- grep("^Animal log-normal fit stage:", x, value = TRUE)
    if (length(s)) stage <- if (grepl("^Animal log-normal fit stage:\\s*amplitude only", s[1])) "amplitude only" else
      if (grepl("2-parameter", sub("\\[.*$", "", s[1]))) "2-par" else
      if (grepl("3-parameter", sub("\\[.*$", "", s[1]))) "3-par" else "other"
    # Was the animal meanlog fitted, or the plant value used (step 5's
    # delta_meanlog_status: "active" vs fallback "not estimable")?
    m <- grep("^delta_meanlog:", x, value = TRUE)
    if (length(m)) ml_status <- if (grepl("not estimable|fallback", m[1])) "plant value" else "fitted"
  }
  out <- data.table(animal_fit_stage = stage, meanlog_status = ml_status,
                    delta_meanlog = NA_real_, ratio_sdlog = NA_real_,
                    ext_partial_gamma = NA_real_, ext_correction = NA_real_,
                    ext_pred_shortfall = NA_real_)
  if (!length(f)) return(out)
  x <- readLines(f[which.max(file.info(f)$mtime)], warn = FALSE)
  num <- function(key) gt_num_after(x, paste0("^\\s*", key, ":"))
  out[, `:=`(delta_meanlog = num("delta_meanlog"), ratio_sdlog = num("ratio_sdlog"),
             ext_partial_gamma = num("partialGamma"), ext_correction = num("correction_factor"),
             ext_pred_shortfall = num("abs_prop_error"))]
  out
}

message("Reading model reports ...")
reports <- rbindlist(lapply(design$test_id, function(id) {
  am <- file.path(out_dir, "tests", id, "animal_model")
  cbind(as.data.table(gt_read_gamma_report(am)), read_ext_report(am))
}))
res <- cbind(design, reports)
n_done <- res[!is.na(report), .N]
message("  ", n_done, " of ", nrow(res), " tests have a gamma report")
if (n_done < 10) stop("Too few finished tests to analyse (", n_done, ").")

# ═════════════════════════════════════════════════════════════════════════════
# 2. TRUTH: range-map communities
# ═════════════════════════════════════════════════════════════════════════════
runs     <- as.data.table(gt_bird_runs())
range_of <- runs[dataset == "ranges", setNames(data_file, group)]
groups   <- names(range_of)
grid_sf  <- gt_stage1_grid(gt_root)
grid_ids <- grid_sf$grid_id

rng <- rbindlist(lapply(groups, function(g)
  unique(fread(file.path(animals, range_of[[g]]), select = c("species", "grid_id")))[, group := g]))
range_cells <- rng[, .(range_cells = uniqueN(grid_id)), by = species]     # whole range-map extent
rng <- rng[grid_id %in% grid_ids]                                          # cells the model can see
rng[range_cells, range_cells := i.range_cells, on = "species"]
quarters <- fread(file.path(out_dir, "bird_species_range_quarters.csv"))

# Community (for cell endemism) and truth set (what the test should estimate)
community_of <- function(g) if (g == "pooled") rng else rng[group == g]
truth_of <- function(g, q) {
  if (g != "pooled") return(rng[group == g])
  if (is.na(q) || q == "all") rng[species %in% quarters$species] else rng[species %in% quarters[quarter == q, species]]
}

# GBIF dataset names -> current backbone names (the range data use the latter)
name_map <- rbindlist(lapply(groups, function(g) {
  f <- file.path(animals, "data", "allBirds_fromRanges", "output", sprintf("gbif_%s_names_current_backbone.csv", g))
  if (file.exists(f)) fread(f)[!is.na(accepted)] else NULL
}))
name_map <- unique(name_map, by = "name")

# ═════════════════════════════════════════════════════════════════════════════
# 3. SPATIAL REFERENCE: cell centroids, grid area, grid hull
# ═════════════════════════════════════════════════════════════════════════════
xy_all    <- st_coordinates(st_centroid(st_geometry(grid_sf)))
grid_xy   <- data.table(grid_id = grid_ids, X = xy_all[, 1], Y = xy_all[, 2])
grid_area <- sum(as.numeric(st_area(grid_sf)))
hull_area <- function(xy) {
  if (nrow(xy) < 3) return(0)
  as.numeric(st_area(st_convex_hull(st_multipoint(as.matrix(xy)))))
}
grid_hull <- hull_area(grid_xy[, .(X, Y)])
#' Mean distance from each point to its nearest neighbour (chunked for memory)
mean_nn <- function(xy) {
  xy <- as.matrix(xy); n <- nrow(xy)
  if (n < 2) return(NA_real_)
  nn <- numeric(n)
  for (s in seq(1, n, by = 1000)) {
    i <- s:min(n, s + 999)
    d <- sqrt(outer(xy[i, 1], xy[, 1], "-")^2 + outer(xy[i, 2], xy[, 2], "-")^2)
    d[cbind(seq_along(i), i)] <- Inf
    nn[i] <- apply(d, 1, min)
  }
  mean(nn)
}

#' Random expectation of mean_nn() for n cells of the Stage 1 grid
#'
#' As 5-SensitivityTesting/scripts/8-PlotSignificantEffects.R
#' (compute_sample_spacing()): mean nearest-neighbour distance of n_random_draws
#' random draws of n cells from the whole grid (30 draws for n > 500). The
#' spacing ratio of a sample is its own mean_nn() / this value (1 = random,
#' < 1 = clustered).
#'
#' @param n_values Integer. Numbers of cells.
#' @param n_random_draws Integer. Default 200.
#' @param seed Integer. Default 4318 (as step 5).
#' @return Named numeric (names = n).
expected_nn <- function(n_values, n_random_draws = 200, seed = 4318) {
  set.seed(seed)
  xy_mat <- as.matrix(grid_xy[, .(X, Y)])
  n_values <- sort(unique(n_values))
  setNames(vapply(n_values, function(n) {
    reps <- if (n > 500) 30 else n_random_draws
    mean(replicate(reps, mean_nn(xy_mat[sample(nrow(xy_mat), n), , drop = FALSE])))
  }, numeric(1)), n_values)
}

# ═════════════════════════════════════════════════════════════════════════════
# 4. DATASET CHARACTERISTICS (one per input file)
# ═════════════════════════════════════════════════════════════════════════════
inputs <- unique(design[, .(input_id, data_file, group, quarter, n_cells)])
message("Characterising ", nrow(inputs), " input datasets ...")
exp_nn <- expected_nn(inputs$n_cells[inputs$n_cells >= 2])
chars <- rbindlist(lapply(seq_len(nrow(inputs)), function(k) {
  inp <- inputs[k]
  d <- fread(file.path(animals, inp$data_file), select = c("species", "grid_id"))
  if (inp$group != "pooled") {
    acc <- name_map$accepted[match(d$species, name_map$name)]
    d[, species := fifelse(is.na(acc), species, acc)]
  }
  comm  <- community_of(inp$group)
  truth <- truth_of(inp$group, inp$quarter)
  cells <- unique(d$grid_id)

  # Sampling completeness, as the model computes it
  cs <- compute_cell_stats(as.data.frame(d[, .(grid_id, Morphotype = species)]), method = "Chao1", verbose = FALSE)
  ch2 <- compute_chao2_completeness(cs$spp_abund)
  comp <- cs$cell_stats$completeness

  # True completeness per cell
  obs_cell  <- d[, .(n_obs = uniqueN(species)), by = grid_id]
  true_cell <- truth[grid_id %in% cells, .(n_true = uniqueN(species)), by = grid_id]
  tc <- merge(obs_cell, true_cell, by = "grid_id", all.x = TRUE)

  # Endemism of the sampled cells, within the community
  cell_end <- comm[grid_id %in% cells, .(we = sum(1 / range_cells)), by = grid_id]

  # Range sizes of the species in the sample and in the truth set
  samp_rs  <- range_cells[species %in% unique(d$species), range_cells]
  truth_rs <- range_cells[species %in% unique(truth$species), range_cells]

  xy <- grid_xy[match(cells, grid_id), .(X, Y)]
  n  <- length(cells)
  rec_per_sp <- d[, .N, by = species]$N
  data.table(
    input_id                 = inp$input_id,
    truth_mean_log_range     = mean(log(truth_rs)),
    sample_mean_log_range    = if (length(samp_rs)) mean(log(samp_rs)) else NA_real_,
    sample_cell_endemism_log = mean(log(cell_end$we)),
    true_cell_richness       = mean(tc$n_true, na.rm = TRUE),
    log_n_records            = log(nrow(d)),
    log_records_per_cell     = log(nrow(d) / n),
    chao2_completeness       = ch2$completeness,
    chao1_comp_mean          = mean(comp, na.rm = TRUE),
    chao1_comp_sd            = if (n > 1) sd(comp, na.rm = TRUE) else NA_real_,
    true_cell_comp_mean      = mean(pmin(tc$n_obs / tc$n_true, 1), na.rm = TRUE),
    singleton_prop           = mean(rec_per_sp == 1),
    cell_cover_prop          = n / uniqueN(truth$grid_id),
    clark_evans              = mean_nn(xy) / (0.5 * sqrt(grid_area / n)),
    # step 5 measures (8-PlotSignificantEffects.R)
    spacing_ratio            = if (n >= 2) mean_nn(xy) / exp_nn[[as.character(n)]] else NA_real_,
    sample_mean_range_cells  = mean(d[, uniqueN(grid_id), by = species]$V1),   # cells per species in the sample
    records_per_cell         = nrow(d) / n,
    chao1_comp_median        = median(comp, na.rm = TRUE),
    hull_prop                = hull_area(xy) / grid_hull
  )
}))

# ═════════════════════════════════════════════════════════════════════════════
# 5. ANALYSIS TABLE: IVs + DVs
# ═════════════════════════════════════════════════════════════════════════════
res <- merge(res, chars, by = "input_id", sort = FALSE)
res[, `:=`(log_truth_species = log(truth_species), log_n_cells = log(n_cells),
           prop_species_total = n_species / truth_species,
           fill_plants = as.character(fill_plants))]
res[, level := fcase(family == "richness",        "full data",
                     family == "truth_endemism",  as.character(quarter),
                     family == "cells",           sprintf("%02d cells", n_sites_design),
                     family == "completeness",    sprintf("comp >= %.1f", completeness_floor),
                     family == "band",            sprintf("0.15-%.2f", band_cap),
                     family == "endemism_blocks", sprintf("block %d", block),   # ranks differ by group: see rank_from
                     family == "clustering",      as.character(clustering))]
res[fit_params != fit_all, level := paste0(level, " | fit ", fit_params)]

l2 <- function(est) log2(est / res$truth_species)
res[, `:=`(
  surr_bias_prop       = surrogate_estimate / truth_species,
  surr_signed_prop_error = surrogate_estimate / truth_species - 1,    # step 5's figures (unfloored, as its best_estimate)
  surr_abs_prop_error  = abs(surrogate_estimate / truth_species - 1),
  total_signed_prop_error = total_estimate / truth_species - 1,
  surr_log2_ratio      = l2(surrogate_estimate),
  surrfl_log2_ratio    = l2(surrogate_reported),          # after the observed-richness floor
  total_bias_prop      = total_estimate / truth_species,
  total_abs_prop_error = abs(total_estimate / truth_species - 1),
  total_log2_ratio     = l2(total_estimate),
  total_pi_log2_width  = log2(total_upper / total_lower),
  total_pi_covers      = truth_species >= total_lower & truth_species <= total_upper
)]
res[, `:=`(surr_abs_log2_error = abs(surr_log2_ratio), total_abs_log2_error = abs(total_log2_ratio))]
res[, ext_gain := surr_abs_log2_error - total_abs_log2_error]
res[, ext_correction_ratio := ext_correction / (truth_species / surrogate_reported)]

iv_groups <- list(
  biological = c("log_truth_species", "truth_mean_log_range", "sample_mean_log_range",
                 "sample_cell_endemism_log", "true_cell_richness"),
  sampling   = c("log_n_cells", "prop_species_total", "chao2_completeness", "chao1_comp_mean",
                 "true_cell_comp_mean", "log_records_per_cell", "chao1_comp_sd",
                 "singleton_prop", "cell_cover_prop", "spacing_ratio", "hull_prop"),
  model      = c("fill_plants", "animal_fit_stage", "delta_meanlog", "ratio_sdlog"))
iv_all <- unlist(iv_groups, use.names = FALSE)
iv_type <- setNames(rep(names(iv_groups), lengths(iv_groups)), iv_all)

dv_main <- c(surrogate_log2_ratio = "surr_log2_ratio", surrogate_abs_log2_error = "surr_abs_log2_error",
             total_log2_ratio = "total_log2_ratio", total_abs_log2_error = "total_abs_log2_error",
             total_pi_log2_width = "total_pi_log2_width")

fwrite(res, file.path(acc_dir, "bird_accuracy_data.csv"))
# Summaries and models use the baseline fit (all three parameters): the
# fit-parameter variants have no extension and are compared in
# 08_plotParameterEffects.R
ok_all <- res[!is.na(report)]
ok <- ok_all[fit_params == fit_all]

# ═════════════════════════════════════════════════════════════════════════════
# 6. ACCURACY BY TEST FAMILY, LEVEL AND FILLING; BEST AND WORST
# ═════════════════════════════════════════════════════════════════════════════
summ <- function(d) d[, .(
  n_tests                   = .N,
  median_surr_bias_prop     = median(surr_bias_prop, na.rm = TRUE),
  median_surr_abs_log2      = median(surr_abs_log2_error, na.rm = TRUE),
  surr_floor_rate           = mean(floor_triggered, na.rm = TRUE),
  median_total_bias_prop    = median(total_bias_prop, na.rm = TRUE),
  median_total_abs_log2     = median(total_abs_log2_error, na.rm = TRUE),
  median_total_pi_log2_width = median(total_pi_log2_width, na.rm = TRUE),
  total_pi_coverage         = mean(total_pi_covers, na.rm = TRUE),
  n_pi_upper_missing        = sum(!is.na(total_estimate) & is.na(total_upper)),
  median_ext_gain           = median(ext_gain, na.rm = TRUE)),
  by = .(family, level, fill_plants, group)]
by_level <- summ(ok)[order(family, group, level, fill_plants)]
fwrite(by_level, file.path(acc_dir, "bird_accuracy_by_level.csv"))

config <- ok[, .(n_tests = .N, n_groups = uniqueN(group),
                 median_surr_abs_log2 = median(surr_abs_log2_error, na.rm = TRUE),
                 median_total_abs_log2 = median(total_abs_log2_error, na.rm = TRUE),
                 total_pi_coverage = mean(total_pi_covers, na.rm = TRUE)),
             by = .(family, level, fill_plants)]
config[, `:=`(rank_surrogate = frank(median_surr_abs_log2, na.last = "keep"),
              rank_total = frank(median_total_abs_log2, na.last = "keep"))]
fwrite(config[order(rank_total)], file.path(acc_dir, "bird_config_ranking.csv"))

best_worst <- rbindlist(lapply(c(surrogate = "surr_abs_log2_error", total = "total_abs_log2_error"), function(dv) {
  d <- ok[!is.na(get(dv))][order(get(dv))]
  k <- min(15, floor(nrow(d) / 2))
  rbind(cbind(rank = "best", head(d, k)), cbind(rank = "worst", tail(d, k)[.N:1]))[,
    c("rank", "test_id", "family", "level", "group", "fill_plants", "truth_species",
      "surrogate_estimate", "total_estimate", "total_lower", "total_upper", dv,
      "n_cells", "prop_species_total", "chao2_completeness", "clark_evans", "animal_fit_stage"), with = FALSE][,
    `:=`(estimator = sub("_abs.*$", "", dv), abs_log2_error = get(dv))][, (dv) := NULL]
}), fill = TRUE)
fwrite(best_worst, file.path(acc_dir, "bird_best_worst_tests.csv"))

# ═════════════════════════════════════════════════════════════════════════════
# 7. VARIABLE IMPORTANCE (step 5 method: Type III partial eta-squared)
# ═════════════════════════════════════════════════════════════════════════════
# Drop IVs without variance, with > 50% NA, or correlated > gt_collinear_r with
# an IV listed earlier in iv_all (order = priority).
iv_priority <- unique(c("prop_species_total", "log_n_cells", iv_all))   # step 5's key sampling IVs first
usable_ivs <- function(d) {
  keep <- character(0)
  for (iv in iv_priority) {
    v <- d[[iv]]
    if (is.null(v) || mean(is.na(v)) > 0.5 || uniqueN(na.omit(v)) < 2) next
    if (!is.numeric(v) && any(table(v) < 3)) next
    if (is.numeric(v)) {
      num_kept <- keep[vapply(keep, function(k) is.numeric(d[[k]]), logical(1))]
      r <- vapply(num_kept, function(k) abs(suppressWarnings(cor(v, d[[k]], use = "pairwise.complete.obs"))), numeric(1))
      if (length(r) && any(r > gt_collinear_r, na.rm = TRUE)) {
        message("    dropping ", iv, " (|r| > ", gt_collinear_r, " with ", num_kept[which.max(r)], ")"); next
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
vi_ivs <- usable_ivs(ok)
vi <- rbindlist(lapply(dv_main, function(dv) rank_vi(ok, dv, vi_ivs)))
fwrite(vi, file.path(acc_dir, "bird_variable_importance.csv"))

uni <- rbindlist(lapply(dv_main, function(dv) rbindlist(lapply(iv_all, function(iv) {
  d <- ok[!is.na(get(dv)) & !is.na(get(iv))]
  if (nrow(d) < 8 || uniqueN(d[[iv]]) < 2) return(NULL)
  if (is.numeric(d[[iv]])) {
    fit <- lm(d[[dv]] ~ d[[iv]])
    data.table(DV = dv, IV = iv, IV_type = iv_type[[iv]], n = nrow(d),
               spearman_rho = suppressWarnings(cor(d[[dv]], d[[iv]], method = "spearman")),
               lm_slope = coef(fit)[2], lm_r2 = summary(fit)$r.squared,
               lm_p = summary(fit)$coefficients[2, 4])
  } else {
    fit <- lm(d[[dv]] ~ factor(d[[iv]]))
    data.table(DV = dv, IV = iv, IV_type = iv_type[[iv]], n = nrow(d), spearman_rho = NA_real_,
               lm_slope = NA_real_, lm_r2 = summary(fit)$r.squared,
               lm_p = anova(fit)[["Pr(>F)"]][1])
  }
}))))
fwrite(uni, file.path(acc_dir, "bird_univariate_effects.csv"))

# ═════════════════════════════════════════════════════════════════════════════
# 8. PLANT FILLING: paired comparison (same input, filling on vs off)
# ═════════════════════════════════════════════════════════════════════════════
pair <- dcast(ok, input_id + family + level + group ~ fill_plants,
              value.var = c("surr_abs_log2_error", "total_abs_log2_error", "total_pi_log2_width"))
setnames(pair, gsub("_TRUE$", "_fillT", gsub("_FALSE$", "_fillF", names(pair))))
paired_test <- function(a, b) {
  k <- !is.na(a) & !is.na(b)
  if (sum(k) < 3) return(list(n = sum(k), median_diff = NA_real_, p = NA_real_, share_fill_better = NA_real_))
  list(n = sum(k), median_diff = median(a[k] - b[k]),
       p = suppressWarnings(wilcox.test(a[k], b[k], paired = TRUE)$p.value),
       share_fill_better = mean(a[k] < b[k]))
}
fill_tab <- rbindlist(lapply(c("surr_abs_log2_error", "total_abs_log2_error", "total_pi_log2_width"), function(m) {
  rbindlist(lapply(c("all", unique(pair$family), unique(pair$group)), function(s) {
    d <- if (s == "all") pair else pair[family == s | group == s]
    cbind(measure = m, subset = s, as.data.table(paired_test(d[[paste0(m, "_fillT")]], d[[paste0(m, "_fillF")]])))
  }))
}))
fwrite(fill_tab, file.path(acc_dir, "bird_fill_plants_paired.csv"))

# ═════════════════════════════════════════════════════════════════════════════
# 9. REGRESSION TREES: which conditions give the best and worst estimates?
# ═════════════════════════════════════════════════════════════════════════════
tree_ivs <- c(iv_all, "group")
sink(file.path(acc_dir, "bird_accuracy_trees.txt"))
cat("Regression trees (rpart, anova; minbucket = 5) of |log2(estimate / truth)|.\n",
    "Each leaf: n tests and their mean |log2 error| (0 = exact, 1 = 2-fold off).\n\n", sep = "")
trees <- list()
for (dv in c("surr_abs_log2_error", "total_abs_log2_error", "total_pi_log2_width")) {
  d <- as.data.frame(ok[!is.na(get(dv)), c(dv, tree_ivs), with = FALSE])
  for (iv in tree_ivs) if (is.character(d[[iv]])) d[[iv]] <- factor(d[[iv]])
  if (nrow(d) < 20) next
  t <- rpart(as.formula(paste(dv, "~ .")), data = d, method = "anova",
             control = rpart.control(minbucket = 5, cp = 0.01))
  trees[[dv]] <- t
  cat("════", dv, "════\n"); print(t)
  cat("\nVariable importance:\n"); print(round(t$variable.importance, 3)); cat("\n\n")
}
sink()

# ═════════════════════════════════════════════════════════════════════════════
# 10. FIGURES
# ═════════════════════════════════════════════════════════════════════════════
message("Figures ...")
th <- theme_bw() + theme(legend.position = "bottom")
fam_cols <- c(richness = "black", truth_endemism = "#e7298a", cells = "#1f78b4", completeness = "#1b9e77",
              band = "#d95f02", endemism_blocks = "#7570b3", clustering = "#66a61e")
pages <- list()

# 10a. Calibration: estimate vs truth
cal <- rbind(ok[, .(test_id, family, fill_plants, truth_species, estimator = "surrogate (before floor)", est = surrogate_estimate)],
             ok[, .(test_id, family, fill_plants, truth_species, estimator = "surrogate + extension", est = total_estimate)])
pages$calibration <- ggplot(cal[!is.na(est) & est > 0], aes(truth_species, est, colour = family, shape = fill_plants)) +
  geom_abline(linetype = "dashed") + geom_point(alpha = 0.7) +
  scale_x_log10() + scale_y_log10() + facet_wrap(~ estimator) + scale_colour_manual(values = fam_cols) +
  labs(x = "true richness (range maps)", y = "estimate", title = "Calibration (dashed = exact)") + th

# 10b. Error by family and level
lv <- melt(ok, id.vars = c("test_id", "family", "level", "fill_plants", "group"),
           measure.vars = c("surr_log2_ratio", "total_log2_ratio"), variable.name = "estimator", value.name = "log2_ratio")
lv[, estimator := fifelse(estimator == "surr_log2_ratio", "surrogate", "surrogate + extension")]
pages$levels <- ggplot(lv[!is.na(log2_ratio)], aes(level, log2_ratio, colour = group, shape = fill_plants)) +
  geom_hline(yintercept = 0, linetype = "dashed") + geom_point(position = position_dodge(width = 0.5)) +
  facet_grid(estimator ~ family, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "log2(estimate / truth)", title = "Error by test family and level") +
  th + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))

# 10c. Variable importance
if (nrow(vi)) {
  pages$vi <- ggplot(vi, aes(reorder(IV, partial_eta_sq), partial_eta_sq, fill = IV_type)) +
    geom_col() + coord_flip() + facet_wrap(~ DV, nrow = 1) +
    labs(x = NULL, y = "partial eta-squared (Type III)", fill = NULL,
         title = "Variable importance (one model per DV, all usable IVs)") + th
}

# 10d. Each IV against each estimator's error
num_ivs <- iv_all[vapply(iv_all, function(iv) is.numeric(ok[[iv]]), logical(1))]
for (dv in c("surr_log2_ratio", "total_log2_ratio", "total_pi_log2_width")) {
  d <- melt(ok[, c("test_id", "family", "fill_plants", dv, num_ivs), with = FALSE],
            id.vars = c("test_id", "family", "fill_plants", dv), variable.name = "IV", value.name = "x")
  d <- d[!is.na(x) & !is.na(get(dv))]
  d[, IV := factor(paste0(IV, " [", iv_type[as.character(IV)], "]"),
                   levels = paste0(num_ivs, " [", iv_type[num_ivs], "]"))]
  pages[[paste0("iv_", dv)]] <- ggplot(d, aes(x, .data[[dv]])) +
    { if (dv != "total_pi_log2_width") geom_hline(yintercept = 0, linetype = "dashed") } +
    geom_point(aes(colour = family, shape = fill_plants), alpha = 0.6, size = 1.2) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey30", linewidth = 0.5) +
    facet_wrap(~ IV, scales = "free_x") + scale_colour_manual(values = fam_cols) +
    labs(x = NULL, y = dv, title = paste(dv, "against each dataset characteristic")) + th
}

# 10e. Plant filling, paired
pp <- melt(pair, id.vars = c("input_id", "family", "level", "group"),
           measure.vars = c("surr_abs_log2_error_fillF", "surr_abs_log2_error_fillT",
                            "total_abs_log2_error_fillF", "total_abs_log2_error_fillT"))
pp[, `:=`(estimator = fifelse(grepl("^surr", variable), "surrogate", "surrogate + extension"),
          fill = fifelse(grepl("fillT$", variable), "filled", "not filled"))]
pages$fill <- ggplot(pp[!is.na(value)], aes(factor(fill, levels = c("not filled", "filled")), value, group = input_id, colour = group)) +
  geom_line(alpha = 0.5) + geom_point(size = 1) + facet_wrap(~ estimator) +
  labs(x = "plant range filling", y = "|log2(estimate / truth)|", title = "Plant filling, paired by input dataset") + th

# 10f. Extension: correction applied vs needed, and interval coverage
pages$ext <- ggplot(ok[!is.na(ext_correction)], aes(truth_species / surrogate_reported, ext_correction, colour = family)) +
  geom_abline(linetype = "dashed") + geom_point(alpha = 0.7) + scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = fam_cols) +
  labs(x = "correction needed (truth / floored surrogate)", y = "correction applied by the extension",
       title = "Sampling extension calibration (dashed = perfect)") + th
ci <- ok[!is.na(total_estimate)][order(total_log2_ratio)][, idx := .I]
pages$pi <- ggplot(ci, aes(idx, colour = total_pi_covers)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_linerange(aes(ymin = total_lower / truth_species, ymax = total_upper / truth_species), alpha = 0.6) +
  geom_point(aes(y = total_estimate / truth_species), size = 0.8) + scale_y_log10() +
  scale_colour_manual(values = c(`TRUE` = "#1b9e77", `FALSE` = "#d95f02"), name = "interval covers truth") +
  labs(x = "test (sorted by error)", y = "estimate / truth (95% interval)",
       title = sprintf("Extension intervals: %.0f%% cover the truth", 100 * mean(ci$total_pi_covers, na.rm = TRUE))) + th

png_dir <- file.path(acc_dir, "plots")
dir.create(png_dir, showWarnings = FALSE)
for (nm in names(pages)) ggsave(file.path(png_dir, paste0(nm, ".png")), pages[[nm]], width = 13, height = 8.5, dpi = 110)
pdf(file.path(acc_dir, "bird_accuracy_plots.pdf"), width = 13, height = 8.5)
for (p in pages) print(p)
for (dv in names(trees)) {
  plot(trees[[dv]], uniform = TRUE, margin = 0.08, main = paste("Regression tree:", dv))
  text(trees[[dv]], use.n = TRUE, cex = 0.7)
}
invisible(dev.off())

# ═════════════════════════════════════════════════════════════════════════════
# 11. CONSOLE SUMMARY
# ═════════════════════════════════════════════════════════════════════════════
cat("\n== Median |log2 error| (0 = exact, 1 = 2-fold): surrogate ",
    round(median(ok$surr_abs_log2_error, na.rm = TRUE), 2), ", total ",
    round(median(ok$total_abs_log2_error, na.rm = TRUE), 2), "; interval coverage ",
    round(100 * mean(ok$total_pi_covers, na.rm = TRUE)), "%\n", sep = "")
cat("\n== Best configurations (total model):\n")
print(head(config[order(rank_total), .(family, level, fill_plants, n_tests, median_surr_abs_log2, median_total_abs_log2, total_pi_coverage)], 8))
cat("\n== Worst configurations (total model):\n")
print(head(config[order(-rank_total), .(family, level, fill_plants, n_tests, median_surr_abs_log2, median_total_abs_log2, total_pi_coverage)], 8))
cat("\n== Top 5 variables per DV (partial eta-squared):\n")
print(vi[, head(.SD, 5), by = DV][, .(DV, IV, IV_type, partial_eta_sq = round(partial_eta_sq, 3), std_coef = round(std_coef, 3))])
cat("\n== Plant filling (median paired difference filled - unfilled; < 0 = filling better):\n")
print(fill_tab[subset == "all"])
message("\nWrote ", acc_dir)
